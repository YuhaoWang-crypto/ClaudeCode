# Copyright 2026.  Apache-2.0.
"""watermark_adapter 的端到端验证。

跑：PATH=<venv>/bin:$PATH pytest test_adapter.py -q

验证四件事：
  1. HF generate() 路径真的能嵌入可检测的水印
  2. 自己写的采样循环路径与已验证的核心实现逐位一致
  3. strict 检查确实能拦住 "warper 跑在水印之后" 这个坑
  4. 那个坑如果不拦住，代价有多大（定量）
"""

from __future__ import annotations

import numpy as np
import pytest
import torch

from synthid_bio_min import SynthIDBio
from watermark_adapter import (
    Calibrator,
    WatermarkLogitsProcessor,
    apply_warpers,
    entropy_preflight,
    watermark_step,
)

V = 64          # 玩具词表
NGRAM = 4
KEYS = tuple(range(25))
PROMPT_LEN = 4
GEN_LEN = 180
N_SEQ = 60


# ---------------------------------------------------------------------------
# 一个随机初始化的小 GPT2：不需要下载权重，但走的是真实 generate() 代码路径
# ---------------------------------------------------------------------------
@pytest.fixture(scope="module")
def model():
    from transformers import GPT2Config, GPT2LMHeadModel

    torch.manual_seed(0)
    cfg = GPT2Config(vocab_size=V, n_positions=256, n_embd=32, n_layer=2, n_head=2)
    return GPT2LMHeadModel(cfg).eval()


@pytest.fixture(scope="module")
def wm():
    return SynthIDBio(ngram_len=NGRAM, keys=KEYS, vocab_size=V)


def _prompts(n, seed=1):
    rng = np.random.default_rng(seed)
    return torch.as_tensor(rng.integers(0, V, size=(n, PROMPT_LEN)), dtype=torch.long)


def _gen(model, proc, prompts, seed):
    from transformers import GenerationConfig

    torch.manual_seed(seed)
    kw = dict(do_sample=True, temperature=1.0, top_k=0, top_p=1.0,
              max_new_tokens=GEN_LEN, min_new_tokens=GEN_LEN,
              generation_config=GenerationConfig(pad_token_id=0))
    if proc is not None:
        proc.reset()
        kw["logits_processor"] = [proc]
    with torch.no_grad():
        out = model.generate(prompts, **kw)
    return out.cpu().numpy().astype(np.int64)


# ===========================================================================
# 1. HF 路径能嵌入可检测水印
# ===========================================================================
def test_hf_generate_is_detectable(model, wm):
    prompts = _prompts(N_SEQ)
    proc = WatermarkLogitsProcessor(wm, temperature=1.0, top_k=0)

    null = _gen(model, None, prompts, seed=10)
    marked = _gen(model, proc, prompts, seed=10)

    assert proc.n_watermarked > 0.8 * proc.n_steps, "绝大多数步都该真正加上水印"

    cal = Calibrator(wm).fit(list(null))
    s_null = cal.scores_
    s_wm = np.array([wm.mean_score(x) for x in marked])

    sigma = (s_wm.mean() - s_null.mean()) / s_null.std(ddof=1)
    thr = cal.threshold(0.01)
    tpr = float((s_wm >= thr).mean())

    print(f"\n  零分布 {s_null.mean():.4f}±{s_null.std(ddof=1):.4f}  "
          f"水印 {s_wm.mean():.4f}  间距 {sigma:.1f}σ  TPR@1%FPR {tpr:.3f}")

    assert abs(s_null.mean() - 0.5) < 0.02, "非水印序列应落在 0.5 附近"
    assert sigma > 5.0
    assert tpr > 0.9


# ===========================================================================
# 2. 自写循环路径 == 已验证的核心实现
# ===========================================================================
def test_manual_loop_matches_core(wm):
    rng_probs = np.random.default_rng(7)
    table = rng_probs.random((V, V)) + 0.05
    table /= table.sum(axis=1, keepdims=True)

    def step_probs(prefix):
        return table[prefix[-1]] if len(prefix) else np.full(V, 1.0 / V)

    # (a) 核心实现
    core = wm.generate(step_probs, length=120, rng=np.random.default_rng(3),
                       watermark=True)

    # (b) 适配层：同样的随机数流 + 同样的跳过规则
    rng = np.random.default_rng(3)
    hist: list[int] = []
    out: list[int] = []
    for t in range(120):
        p = step_probs(np.array(out, dtype=np.int64))
        logits = np.log(np.maximum(p, 1e-300))
        if t < NGRAM - 1:
            probs = apply_warpers(logits)       # 这几步核心也不加水印
        else:
            probs, _ = watermark_step(wm, logits, out, hist)
        out.append(int(rng.choice(V, p=probs)))

    assert np.array_equal(core, np.array(out, dtype=np.int64))


# ===========================================================================
# 3. strict 检查拦得住 warper 顺序坑
# ===========================================================================
@pytest.mark.parametrize("bad", [
    dict(temperature=0.5),
    dict(top_k=10),
    dict(top_p=0.9),
    dict(num_beams=2),
    dict(do_sample=False),
])
def test_strict_rejects_bad_generate_config(model, wm, bad):
    from transformers import GenerationConfig

    proc = WatermarkLogitsProcessor(wm, strict=True)
    kw = dict(do_sample=True, temperature=1.0, top_k=0, top_p=1.0,
              max_new_tokens=5, logits_processor=[proc],
              generation_config=GenerationConfig(pad_token_id=0))
    kw.update(bad)
    with pytest.raises(ValueError):
        with torch.no_grad():
            model.generate(_prompts(2), **kw)


# ===========================================================================
# 4. 这个坑如果不拦，代价多大？
# ===========================================================================
def test_warper_order_breaks_nondistortionary(model, wm):
    """warper 顺序错了，损失的不是检测力，而是非扭曲性。

    反直觉但可复现：错误顺序的检测 σ 反而更高（事后拉尖会放大水印已造成的
    偏置）。代价体现在分布保真度上。

    这里同时测两个量，因为它们的说服力不同：

    - **token 边缘分布的 TVD**：非扭曲水印真正承诺保持的就是这个（对密钥取
      期望后边缘不变），所以它是判断"非扭曲性还在不在"的正确指标。
    - **ΔNLL**：方便但**没有固定符号**。展开是
      E_q[−log p] − E_p[−log p] = KL(q‖p) + H(q) − H(p)；竞赛采样会降低熵，
      所以熵项为负，整体可正可负（在 ZymCTRL 上实测就是负的）。这里只用它做
      同一模型下两种配置的相对比较，不解读绝对符号。
    """
    from transformers import GenerationConfig

    T = 0.5

    def nll(ids):
        """序列在**原模型**(温度 T) 下的平均负对数似然，逐条返回。"""
        t = torch.as_tensor(ids)
        with torch.no_grad():
            lg = model(t).logits[:, :-1]
        lp = torch.log_softmax(lg.double() / T, dim=-1)
        return (-lp.gather(-1, t[:, 1:, None]).squeeze(-1)).mean(1).numpy()

    def marginal(ids):
        c = np.bincount(ids[:, PROMPT_LEN:].ravel(), minlength=V).astype(float)
        return c / c.sum()

    d_right, d_wrong, sig, tvd = [], [], [], []
    for seed in range(3):
        rng = np.random.default_rng(100 + seed)
        prompts = torch.as_tensor(rng.integers(0, V, size=(N_SEQ, PROMPT_LEN)),
                                  dtype=torch.long)
        base_kw = dict(do_sample=True, top_k=0, top_p=1.0,
                       max_new_tokens=GEN_LEN, min_new_tokens=GEN_LEN,
                       generation_config=GenerationConfig(pad_token_id=0))

        torch.manual_seed(seed)
        with torch.no_grad():
            null = model.generate(prompts, temperature=T, **base_kw)
        null = null.cpu().numpy().astype(np.int64)

        # 正确：适配层自己做温度，水印是最后一道变换
        right = _gen(model, WatermarkLogitsProcessor(wm, temperature=T, strict=False),
                     prompts, seed=seed)

        # 错误：水印先做，HF 的温度 warper 跟在后面又拉尖一次
        wrong_proc = WatermarkLogitsProcessor(wm, temperature=1.0, strict=False)
        wrong_proc.reset()
        torch.manual_seed(seed)
        with torch.no_grad():
            wrong = model.generate(prompts, temperature=T,
                                   logits_processor=[wrong_proc], **base_kw)
        wrong = wrong.cpu().numpy().astype(np.int64)

        n0 = nll(null).mean()
        d_right.append(nll(right).mean() - n0)
        d_wrong.append(nll(wrong).mean() - n0)

        m0 = marginal(null)
        tvd.append((0.5 * np.abs(marginal(right) - m0).sum(),
                    0.5 * np.abs(marginal(wrong) - m0).sum()))

        s0 = np.array([wm.mean_score(x) for x in null])
        sig.append(tuple(
            (np.array([wm.mean_score(x) for x in a]).mean() - s0.mean()) / s0.std(ddof=1)
            for a in (right, wrong)))

    d_right, d_wrong = np.array(d_right), np.array(d_wrong)
    tvd = np.array(tvd)
    print(f"\n  检测间距 (正确, 错误): "
          + ", ".join(f"({a:.1f}σ, {b:.1f}σ)" for a, b in sig))
    print(f"  边缘分布 TVD  正确 {tvd[:,0].mean():.4f}±{tvd[:,0].std(ddof=1):.4f}   "
          f"错误 {tvd[:,1].mean():.4f}±{tvd[:,1].std(ddof=1):.4f}")
    print(f"  ΔNLL(仅作相对比较) 正确 {d_right.mean():+.4f}±{d_right.std(ddof=1):.4f}   "
          f"错误 {d_wrong.mean():+.4f}±{d_wrong.std(ddof=1):.4f}")

    # 主判据：非扭曲承诺保持的是 token 边缘分布
    assert (tvd[:, 1] > tvd[:, 0]).all(), \
        "错误顺序应当每个种子都把边缘分布推得更远"
    # 次判据：ΔNLL 的相对比较（符号本身不解读）
    assert (d_wrong > d_right).all(), "错误顺序应当一致地更偏离原模型"


# ===========================================================================
# 5. 事前体检能识别出低熵
# ===========================================================================
def test_entropy_preflight_flags_low_entropy():
    rng = np.random.default_rng(5)
    base = rng.random(V) * 4.0

    def logits_fn(prefix):
        return base

    hot = entropy_preflight(logits_fn, V, temperature=1.0, n_steps=150)
    cold = entropy_preflight(logits_fn, V, temperature=0.05, n_steps=150)

    for name, r in [("T=1.00", hot), ("T=0.05", cold)]:
        print(f"\n  {name}: {r['mean_entropy_bits']:.2f} bit, "
              f"跳过率 {r['context_skip_rate']:.0%}, "
              f"估计 {r['estimated_sigma_at_len200_D25']:.1f}σ\n    -> {r['verdict']}")

    assert cold["mean_entropy_bits"] < hot["mean_entropy_bits"]
    assert cold["estimated_sigma_at_len200_D25"] < hot["estimated_sigma_at_len200_D25"]
    # 低温下模型反复落在同一上下文上 -> 大量步被跳过，这才是水印真正失效的原因
    assert cold["context_skip_rate"] > hot["context_skip_rate"]
    assert "嵌不进去" in cold["verdict"]
    assert "充足" in hot["verdict"]
