# Copyright 2026.  Apache-2.0.
"""把 SynthIDBio 水印接到一个真实的开源蛋白语言模型：ZymCTRL (AI4PD, 710M)。

ZymCTRL 是 GPT2 架构的自回归酶序列生成模型，按 EC 号条件生成。选它的原因：
  - 自回归（竞赛采样的硬性前提）
  - 标准 GPT2LMHeadModel，直接走 model.generate()
  - 官方推荐采样参数是 top_k=9 + repetition_penalty=1.2 —— 一个**低熵**设置，
    正好用来检验"熵不够水印就嵌不进去"这条结论在真实模型上成不成立

注意 ESM-2 / Nucleotide Transformer 这类**掩码**语言模型接不了这个水印：
竞赛采样要求严格左到右的自回归解码。

本脚本做六件事：
  1. 事前体检（entropy_preflight）给出预测
  2. 在两档采样设置下生成水印 / 非水印序列
  3. **只用氨基酸序列**检测（不需要 EC 号 prompt）—— 这才是真实场景
  4. 校准阈值，给 AUC / TPR / σ
  5. 质量代价：原模型下的 NLL + 氨基酸组成偏移
  6. 错误密钥对照 + 点突变鲁棒性

用法：
    HF_HOME=<cache> python demo4_zymctrl.py --out results/demo4_zymctrl.json
"""

from __future__ import annotations

import argparse
import json
import pathlib
import sys
import time
import warnings

warnings.filterwarnings("ignore")

import numpy as np
import torch

sys.path.insert(0, str(pathlib.Path(__file__).parent))
from synthid_bio_min import SynthIDBio  # noqa: E402
from watermark_adapter import (  # noqa: E402
    Calibrator,
    WatermarkLogitsProcessor,
    entropy_preflight,
)

MODEL = "AI4PD/ZymCTRL"
EC = "4.2.1.1"          # carbonic anhydrase，ZymCTRL 自带示例
SEQ_LEN = 160
MIN_LEN = 80      # <end> 截断后短于此长度的序列丢弃
BATCH = 16
KEYS_DISTINCT = tuple(range(25))
KEYS_REPEATED = tuple([0] * 25)


# ---------------------------------------------------------------------------
def load():
    from transformers import AutoModelForCausalLM, AutoTokenizer

    tok = AutoTokenizer.from_pretrained(MODEL)
    mdl = AutoModelForCausalLM.from_pretrained(MODEL).eval()
    return tok, mdl


def generate(mdl, tok, n, *, proc=None, top_k=0, rep_pen=1.0, seed=0, cache=None):
    """生成 n 条序列，返回 (token_ids 数组, 氨基酸字符串列表)。只取生成的部分。"""
    from transformers import GenerationConfig

    if cache is not None and cache.exists():
        d = json.loads(cache.read_text())
        if d.get("n_requested") == n:
            print(f"    复用 {cache.name} ({len(d['seqs'])} 条)")
            return [np.array(x, dtype=np.int64) for x in d["ids"]], d["seqs"]

    prompt = tok(f"{EC}<sep><start>", return_tensors="pt").input_ids
    plen = prompt.shape[1]
    gc = GenerationConfig(pad_token_id=tok.eos_token_id)

    ids_all, t0 = [], time.time()
    done = 0
    while done < n:
        b = min(BATCH, n - done)
        pr = prompt.repeat(b, 1)
        kw = dict(
            do_sample=True, temperature=1.0, top_p=1.0,   # 中性：warper 跑在水印之后
            top_k=0,                                       # 同上，真正的 top_k 在 proc 里
            repetition_penalty=rep_pen,                    # 这个跑在水印之前，安全
            max_new_tokens=SEQ_LEN, min_new_tokens=SEQ_LEN,
            attention_mask=torch.ones_like(pr), generation_config=gc,
        )
        if proc is not None:
            proc.reset()
            kw["logits_processor"] = [proc]
        else:
            # 无水印对照：top_k 交给 HF 自己做（此时没有水印可破坏）
            kw["top_k"] = top_k
        torch.manual_seed(seed + done)
        with torch.no_grad():
            out = mdl.generate(pr, **kw)
        ids_all.append(out[:, plen:].cpu().numpy().astype(np.int64))
        done += b
        print(f"    {done}/{n}  ({time.time()-t0:.0f}s)", flush=True)

    ids = np.concatenate(ids_all)
    # ZymCTRL 用 <end> 标记蛋白结束。强制 min_new_tokens 会让它越过 <end>
    # 继续吐出下一条记录的 EC 号头，那段不是蛋白序列。这里统一截断。
    END = tok.get_vocab()["<end>"]
    rows = []
    for r in ids:
        hit = np.flatnonzero(r == END)
        rows.append(r[: hit[0]] if len(hit) else r)
    ids = [r for r in rows if len(r) >= MIN_LEN]
    n_drop = len(rows) - len(ids)
    n_trunc = sum(1 for r in rows if len(r) < SEQ_LEN)
    if n_trunc:
        print(f"    在 <end> 处截断 {n_trunc} 条，丢弃过短的 {n_drop} 条")
    seqs = [tok.decode(r).replace(" ", "") for r in ids]
    if cache is not None:
        cache.parent.mkdir(parents=True, exist_ok=True)
        cache.write_text(json.dumps({"n_requested": n,
                                     "ids": [r.tolist() for r in ids], "seqs": seqs}))
    return ids, seqs


def nll_under_base(mdl, tok, ids, batch=16):
    """生成序列在**原模型完整分布**下的平均 NLL。

    两组用完全相同的方式评估，所以差值可比。刻意不复现采样时的 top_k 和
    repetition_penalty：那两者依赖采样历史，在评估端重建会引入 -inf
    （生成时 rep_pen 改变了 top-9 的成员，评估时不加就会有 token 掉到截断之外）。
    在完整分布上算既干净又是更严格的保真度度量。

    **ΔNLL 没有固定符号，别当成保真度指标用。** 展开一下就清楚：

        E_q[-log p] - E_p[-log p] = KL(q‖p) + H(q) - H(p)

    竞赛采样把质量推向 g=1 的一半，会**降低**熵，于是 H(q) < H(p)。
    当熵的下降盖过 KL 时 ΔNLL 就是负的 —— 实测 ZymCTRL 上确实如此
    (−0.10 / −0.21)。所以非扭曲性该看的是 token 边缘分布的 TVD
    （下面的 aa_composition_tvd），那才是它真正承诺保持的东西。
    """
    prompt = tok(f"{EC}<sep><start>", return_tensors="pt").input_ids
    P = prompt.shape[1]
    out = []
    for i in range(0, len(ids), batch):
        grp = ids[i : i + batch]
        L = max(len(r) for r in grp)
        pad = np.zeros((len(grp), L), dtype=np.int64)
        msk = np.zeros((len(grp), L), dtype=bool)
        for j, r in enumerate(grp):
            pad[j, : len(r)] = r
            msk[j, : len(r)] = True
        chunk = torch.as_tensor(pad)
        full = torch.cat([prompt.repeat(len(grp), 1), chunk], dim=1)
        with torch.no_grad():
            lg = mdl(full).logits[:, P - 1 : -1].double()
        lp = torch.log_softmax(lg, dim=-1)
        nl = -lp.gather(-1, chunk[:, :, None]).squeeze(-1).numpy()
        m = msk.astype(float)
        out.append((nl * m).sum(1) / m.sum(1))
    return np.concatenate(out)


def aa_composition(seqs, alphabet="ACDEFGHIKLMNPQRSTVWY"):
    c = np.array([[s.count(a) for a in alphabet] for s in seqs], dtype=float).sum(0)
    return c / c.sum()


def detect_stats(wm, ids_wm, cal, label):
    s = np.array([wm.mean_score(x) for x in ids_wm])
    null = cal.scores_
    thr1 = cal.threshold(0.01)
    globals()['_last_thr1'] = thr1
    # AUC（Mann-Whitney）
    allv = np.concatenate([null, s])
    r = allv.argsort().argsort().astype(float) + 1
    auc = (r[len(null):].sum() - len(s) * (len(s) + 1) / 2) / (len(s) * len(null))
    return {
        "condition": label,
        "mean_g": float(s.mean()), "std": float(s.std(ddof=1)),
        "sigma": float((s.mean() - null.mean()) / null.std(ddof=1)),
        "auc": float(auc),
        "tpr_at_fpr1pct": float((s >= thr1).mean()),
        "n": len(s),
    }


# ===========================================================================
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=pathlib.Path,
                    default=pathlib.Path(__file__).parent / "results/demo4_zymctrl.json")
    ap.add_argument("--cache", type=pathlib.Path,
                    default=pathlib.Path("/tmp/claude-0/s/160072429615/scratchpad/zym_cache"))
    ap.add_argument("--n-null", type=int, default=96)
    ap.add_argument("--n-wm", type=int, default=64)
    args = ap.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)

    print(f"加载 {MODEL} …")
    tok, mdl = load()
    V = mdl.config.vocab_size
    prompt = tok(f"{EC}<sep><start>", return_tensors="pt").input_ids
    PLEN = prompt.shape[1]
    print(f"  vocab={V}  prompt_len={PLEN}  seq_len={SEQ_LEN}")

    wm_d = SynthIDBio(ngram_len=4, keys=KEYS_DISTINCT, vocab_size=V)
    wm_r = SynthIDBio(ngram_len=4, keys=KEYS_REPEATED, vocab_size=V)
    report: dict = {"model": MODEL, "vocab_size": V, "seq_len": SEQ_LEN,
                    "ec": EC, "n_null": args.n_null, "n_wm": args.n_wm}

    # --- 1. 事前体检 -------------------------------------------------------
    print("\n[1] 事前体检：这个模型在两档采样设置下还剩多少水印余量")

    def logits_fn(prefix):
        inp = torch.cat([prompt[0], torch.as_tensor(prefix, dtype=torch.long)])[None]
        with torch.no_grad():
            return mdl(inp).logits[0, -1].numpy()

    pre = {}
    for tag, tk in [("full (top_k=0)", 0), ("官方推荐 (top_k=9)", 9)]:
        r = entropy_preflight(logits_fn, V, ngram_len=4, temperature=1.0,
                              top_k=tk, n_steps=120, seed=0)
        pre[tag] = r
        print(f"  {tag}: {r['mean_entropy_bits']:.2f} bit, "
              f"跳过率 {r['context_skip_rate']:.0%}, "
              f"估计 {r['estimated_sigma_at_len200_D25']:.1f}σ")
        print(f"      -> {r['verdict']}")
    report["preflight"] = pre

    # --- 2. 生成 -----------------------------------------------------------
    conds = [
        # (标签, top_k, 水印器, num_leaves)
        ("full_N2",   0, wm_d, 2),
        ("topk9_N2",  9, wm_d, 2),
        ("topk9_N25", 9, wm_r, 25),
    ]
    nulls, marked = {}, {}
    for tk in (0, 9):
        print(f"\n[2] 生成非水印对照 (top_k={tk}) …")
        nulls[tk] = generate(mdl, tok, args.n_null, top_k=tk, rep_pen=1.2, seed=1000 + tk,
                             cache=args.cache / f"null_topk{tk}.json")
    for label, tk, w, nl in conds:
        print(f"\n[2] 生成水印序列 {label} …")
        w2 = SynthIDBio(ngram_len=4, keys=w.keys, vocab_size=V, num_leaves=nl)
        proc = WatermarkLogitsProcessor(w2, temperature=1.0, top_k=tk,
                                        prompt_len=PLEN, strict=False)
        marked[label] = generate(mdl, tok, args.n_wm, proc=proc, rep_pen=1.2,
                                 seed=2000, cache=args.cache / f"wm_{label}.json")

    # --- 3+4. 只用氨基酸序列检测 + 校准 ------------------------------------
    print("\n[3/4] 检测（只用氨基酸序列，不需要 EC 号 prompt）")
    # 用 tokenizer 把裸序列重新编码，证明不依赖生成时的 token 流
    def reencode(seqs):
        return [np.array(tok(s).input_ids, dtype=np.int64) for s in seqs]

    det_rows = []
    for label, tk, w, nl in conds:
        w_det = SynthIDBio(ngram_len=4, keys=w.keys, vocab_size=V)  # 检测不需要 num_leaves
        cal = Calibrator(w_det).fit(reencode(nulls[tk][1]))
        row = detect_stats(w_det, reencode(marked[label][1]), cal, label)
        thr1 = _last_thr1
        row.update(null_mean=float(cal.scores_.mean()),
                   null_std=float(cal.scores_.std(ddof=1)),
                   thr_1pct=float(thr1), top_k=tk, num_leaves=nl)
        det_rows.append(row)
        print(f"  {label:10s} g={row['mean_g']:.4f}  零分布 {row['null_mean']:.4f}"
              f"±{row['null_std']:.4f}  {row['sigma']:5.1f}σ  AUC {row['auc']:.4f}"
              f"  TPR@1%FPR {row['tpr_at_fpr1pct']:.3f}")
    report["detection"] = det_rows
    report["sequence_counts"] = {
        **{f"null_topk{k}": {"n": len(v[1]),
                             "len_median": int(np.median([len(x) for x in v[0]])),
                             "len_min": int(min(len(x) for x in v[0]))}
           for k, v in nulls.items()},
        **{f"wm_{k}": {"n": len(v[1]),
                       "len_median": int(np.median([len(x) for x in v[0]])),
                       "len_min": int(min(len(x) for x in v[0]))}
           for k, v in marked.items()},
    }
    print("  各组实际条数 / 长度中位数:",
          {k: f"{v['n']}条/{v['len_median']}aa" for k, v in report["sequence_counts"].items()})

    # 证明"从 token 流打分"和"从裸序列重编码打分"完全一致
    lbl = conds[0][0]
    a = np.array([wm_d.mean_score(x) for x in marked[lbl][0]])
    b = np.array([wm_d.mean_score(x) for x in reencode(marked[lbl][1])])
    report["token_stream_vs_reencoded_maxdiff"] = float(np.abs(a - b).max())
    print(f"  token 流打分 vs 裸序列重编码打分，最大偏差 "
          f"{report['token_stream_vs_reencoded_maxdiff']:.2e}")

    # --- 5. 质量代价 -------------------------------------------------------
    print("\n[5] 质量代价")
    qual = []
    for label, tk, w, nl in conds:
        n0 = nll_under_base(mdl, tok, nulls[tk][0])
        n1 = nll_under_base(mdl, tok, marked[label][0])
        comp0, comp1 = aa_composition(nulls[tk][1]), aa_composition(marked[label][1])
        row = {"condition": label,
               "nll_null": float(n0.mean()), "nll_wm": float(n1.mean()),
               "d_nll": float(n1.mean() - n0.mean()),
               "nll_null_sem": float(n0.std(ddof=1) / np.sqrt(len(n0))),
               "nll_wm_sem": float(n1.std(ddof=1) / np.sqrt(len(n1))),
               "aa_composition_tvd": float(0.5 * np.abs(comp1 - comp0).sum())}
        qual.append(row)
        print(f"  {label:10s} NLL {row['nll_null']:.4f} -> {row['nll_wm']:.4f} "
              f"(Δ{row['d_nll']:+.4f}, SEM≈{row['nll_wm_sem']:.4f})  "
              f"氨基酸组成 TVD {row['aa_composition_tvd']:.4f}")
    report["quality"] = qual

    # --- 6. 错误密钥 + 鲁棒性 ---------------------------------------------
    print("\n[6] 错误密钥对照 + 点突变鲁棒性")
    wrong = SynthIDBio(ngram_len=4, keys=tuple(range(100, 125)), vocab_size=V)
    wk = []
    for label, tk, w, nl in conds:
        ids_m = reencode(marked[label][1])
        wk.append({"condition": label,
                   "right_key": float(np.mean([SynthIDBio(ngram_len=4, keys=w.keys,
                                                          vocab_size=V).mean_score(x)
                                               for x in ids_m])),
                   "wrong_key": float(np.mean([wrong.mean_score(x) for x in ids_m]))})
        print(f"  {label:10s} 正确密钥 {wk[-1]['right_key']:.4f}  "
              f"错误密钥 {wk[-1]['wrong_key']:.4f}")
    report["wrong_key"] = wk

    lbl, tk = "topk9_N25", 9
    w_det = SynthIDBio(ngram_len=4, keys=KEYS_REPEATED, vocab_size=V)
    cal = Calibrator(w_det).fit(reencode(nulls[tk][1]))
    thr = cal.threshold(0.01)
    AA = [tok.get_vocab()[a] for a in "ACDEFGHIKLMNPQRSTVWY"]
    rng = np.random.default_rng(0)
    rob = []
    base = reencode(marked[lbl][1])          # 变长，逐条处理
    for rate in (0.0, 0.05, 0.10, 0.20, 0.30, 0.50):
        mut = []
        for r in base:
            q = r.copy()
            m = rng.random(len(q)) < rate
            q[m] = rng.choice(AA, size=int(m.sum()))
            mut.append(q)
        s = np.array([w_det.mean_score(x) for x in mut])
        rob.append({"mutation_rate": rate, "mean_g": float(s.mean()),
                    "tpr": float((s >= thr).mean())})
        print(f"  突变 {rate:4.0%}: g={s.mean():.4f}  TPR@1%FPR {rob[-1]['tpr']:.3f}")
    report["robustness_mutation"] = rob

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2, ensure_ascii=False))
    print(f"\n写入 {args.out}")


if __name__ == "__main__":
    main()
