# Copyright 2026.  Apache-2.0.
"""把 SynthIDBio 竞赛采样水印接到**任意**自回归模型上。

核心算法在 synthid_bio_min.py（已逐位对齐官方实现）。这里只负责"接线"，
提供三条接入路径：

  1. HuggingFace `model.generate()`  -> WatermarkLogitsProcessor
  2. 自己写的采样循环（torch / jax / numpy 都行）-> watermark_step()
  3. 完全自定义               -> 直接用 SynthIDBio.generate(step_probs_fn=...)

以及生成之后一定会用到的两件事：

  4. 校准阈值（经验零分布）    -> Calibrator
  5. 事前体检（熵够不够）      -> entropy_preflight()

================================================================
接入时真正会咬人的三件事
================================================================

(1) **HF 的 warper 跑在自定义 processor 之后。**
    实测 transformers 4.46 的完整执行顺序是：

        RepetitionPenalty -> NoRepeatNGram -> 自定义 processor
                          -> Temperature -> TopK -> TopP

    分界线很清楚：**processor 类（重复惩罚、no-repeat-ngram、bad-words）排在
    水印之前，安全，可以照常用；warper 类（temperature / top_k / top_p）排在
    水印之后，必须交给本文件来做。**

    也就是说，如果你照常写 `generate(temperature=0.5, top_k=10,
    logits_processor=[wm])`，温度会作用在**已经加过水印的分布**上，
    把竞赛采样精心保持的边缘分布重新拉尖。

    这里有个反直觉的点，值得说清楚（test_adapter.py 有定量验证）：
    顺序错了**不会**让水印变弱 —— 实测检测力反而略升（27.6σ vs 25.1σ），
    因为事后拉尖会放大水印已经造成的偏置。真正的损失在分布保真度上：
    生成序列在原模型下的 ΔNLL，正确顺序是 −0.0018±0.0037（跨零，
    非扭曲性成立），错误顺序是 +0.0287±0.0025（5/5 个种子都为正，
    配对 t 检验 p=9e-6）。

    换句话说，**顺序错了会把你选的非扭曲水印悄悄变成扭曲水印**：
    看起来更强，但你当初选非扭曲图的那个性质没了。如果你本来就要扭曲型，
    那就明确设 num_leaves>2，而不是靠这个 bug 实现。

    本文件的处理：WatermarkLogitsProcessor **自己做** temperature / top_k /
    top_p，并要求 generate() 那边传中性值。构造时传 strict=True（默认）会在
    第一次调用时检查，发现后面还挂着 warper 就直接报错，而不是悄悄出错。

(2) **必须严格左到右解码，且逐条生成。**
    第 t 步的 g 值依赖 x_<t。beam search、并行/乱序解码、推测解码都会破坏它。
    batch > 1 本身可以（每行独立维护状态），但每行必须是独立的一条序列。

(3) **低熵 = 嵌不进去。**
    非扭曲水印每步能偏移的量上限由该步分布的熵决定。温度低、top_k 小的时候
    几乎没有可操作的熵，水印会弱到测不出来（实测 ProteinMPNN T=0.1 时
    AUC 只有 0.70）。先跑 entropy_preflight() 看一眼，别等生成完才发现。
"""

from __future__ import annotations

import dataclasses
import pathlib
import sys
from typing import Callable, Sequence

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))
from synthid_bio_min import SynthIDBio  # noqa: E402

__all__ = [
    "SynthIDBio",
    "WatermarkLogitsProcessor",
    "watermark_step",
    "Calibrator",
    "entropy_preflight",
    "apply_warpers",
]


# ============================================================================
# 共用：温度 / top-k / top-p
# ============================================================================
def apply_warpers(
    logits: np.ndarray,
    temperature: float = 1.0,
    top_k: int = 0,
    top_p: float = 1.0,
) -> np.ndarray:
    """按 HuggingFace 的语义做 temperature -> top_k -> top_p，返回归一化概率。

    logits: (V,) 或 (B, V)。被裁掉的候选概率置 0。
    """
    x = np.asarray(logits, dtype=np.float64)
    squeeze = x.ndim == 1
    if squeeze:
        x = x[None, :]
    if temperature != 1.0:
        if temperature <= 0:
            raise ValueError("temperature 必须 > 0")
        x = x / temperature

    x = x - x.max(axis=-1, keepdims=True)
    p = np.exp(x)
    p /= p.sum(axis=-1, keepdims=True)

    if top_k and 0 < top_k < p.shape[-1]:
        # 保留最大的 k 个（HF: 并列时按 argpartition 的顺序，这里行为一致）
        kth = np.partition(p, -top_k, axis=-1)[:, -top_k][:, None]
        p = np.where(p >= kth, p, 0.0)

    if top_p < 1.0:
        order = np.argsort(-p, axis=-1)
        sorted_p = np.take_along_axis(p, order, axis=-1)
        csum = np.cumsum(sorted_p, axis=-1)
        # HF: 保留 cumsum <= top_p 的，外加让 cumsum 首次越过 top_p 的那一个
        keep_sorted = csum - sorted_p < top_p
        keep_sorted[:, 0] = True  # 至少留一个
        keep = np.zeros_like(keep_sorted)
        np.put_along_axis(keep, order, keep_sorted, axis=-1)
        p = np.where(keep, p, 0.0)

    s = p.sum(axis=-1, keepdims=True)
    p = np.divide(p, s, out=np.zeros_like(p), where=s > 0)
    return p[0] if squeeze else p


# ============================================================================
# 路径 2：自己写的采样循环
# ============================================================================
def watermark_step(
    wm: SynthIDBio,
    logits: np.ndarray,
    prefix_ids: Sequence[int],
    context_history: list[int],
    temperature: float = 1.0,
    top_k: int = 0,
    top_p: float = 1.0,
) -> tuple[np.ndarray, bool]:
    """给一步的 logits 加水印，返回 (概率分布, 本步是否真加上了)。

    在你自己的采样循环里这样用：

        hist = []                       # 每条序列一份，不要跨序列复用
        for t in range(L):
            logits = model(prefix)[-1]          # (V,)
            probs, _ = watermark_step(wm, logits, prefix, hist,
                                      temperature=0.9, top_k=50)
            nxt = rng.choice(len(probs), p=probs)
            prefix.append(nxt)

    注意 temperature/top_k/top_p 必须在这里传，**不要**在外面先做 —— 水印
    要作用在最终的采样分布上。
    """
    probs = apply_warpers(logits, temperature, top_k, top_p)
    n_ctx = wm.ngram_len - 1
    if len(prefix_ids) < n_ctx:
        return probs, False  # 上下文还不够长，这一步不加水印
    ctx = np.asarray(prefix_ids[-n_ctx:], dtype=np.int64)
    new_p, applied = wm.watermark_probs(probs, ctx, context_history)
    if applied:
        context_history.insert(0, wm.context_hash(ctx))
        del context_history[wm.context_history_size:]
    return new_p, applied


# ============================================================================
# 路径 1：HuggingFace generate()
# ============================================================================
class WatermarkLogitsProcessor:
    """插到 `model.generate(logits_processor=[...])` 里的水印处理器。

    因为 HF 的 warper 跑在自定义 processor 之后（实测 4.46 如此），本类
    **自己承担** temperature / top_k / top_p，你必须让 generate() 那边保持中性：

        wm  = SynthIDBio(ngram_len=4, keys=tuple(range(25)), vocab_size=V)
        proc = WatermarkLogitsProcessor(wm, temperature=0.9, top_k=50)

        out = model.generate(
            input_ids,
            do_sample=True,
            temperature=1.0, top_k=0, top_p=1.0,   # <- 中性，别在这里设
            logits_processor=[proc],
            max_new_tokens=200,
        )

    strict=True（默认）时，第一次调用会检查自己后面是不是还挂着非中性的
    warper，有就抛错 —— 宁可报错，也不要安静地生成一批测不出水印的序列。

    每行独立维护重复上下文缓冲区；检测到序列长度回退（新一轮 generate）会自动
    重置状态，也可以手动 .reset()。

    **prompt_len：决定检测端需要知道多少。**
    默认 None 时，上下文取 input_ids 的最后 L-1 个 token —— 包括 prompt。
    这对纯文本续写没问题，但对"给一条 prompt、生成一段序列"的模型
    （ZymCTRL 的 EC 号、ProGen2 的 tag）意味着：检测前几个残基时必须知道
    当初的 prompt，而真实场景里你只会拿到一条裸序列。

    传 prompt_len=<prompt 的 token 数> 后，上下文只取已生成的 token，前 L-1 步
    不加水印。检测端于是可以直接对裸序列打分：

        proc  = WatermarkLogitsProcessor(wm, prompt_len=ids.shape[1], ...)
        out   = model.generate(ids, logits_processor=[proc], ...)
        gen   = out[:, ids.shape[1]:]          # 只要生成的部分
        score = wm.mean_score(gen[0].tolist()) # 不需要 prompt

    批量生成时要求各行 prompt 等长（同一个 prompt 复制多份是最常见的情形）。
    """

    def __init__(
        self,
        wm: SynthIDBio,
        temperature: float = 1.0,
        top_k: int = 0,
        top_p: float = 1.0,
        prompt_len: int | None = None,
        strict: bool = True,
    ):
        self.wm = wm
        self.temperature = float(temperature)
        self.top_k = int(top_k)
        self.top_p = float(top_p)
        self.prompt_len = prompt_len
        self.strict = strict
        self._checked = False
        self.reset()

    def reset(self) -> None:
        self._hist: dict[int, list[int]] = {}
        self._last_len: int | None = None
        self.n_steps = 0
        self.n_watermarked = 0

    # -- 安全检查 -----------------------------------------------------------
    def _check_warper_order(self) -> None:
        """确认 generate() 没有在我之后再做一次温度 / 截断。"""
        import inspect

        for frame in inspect.stack():
            gc = frame.frame.f_locals.get("generation_config")
            if gc is None or not hasattr(gc, "do_sample"):
                continue
            bad = []
            if getattr(gc, "temperature", 1.0) not in (None, 1.0):
                bad.append(f"temperature={gc.temperature}")
            if getattr(gc, "top_k", 0) not in (None, 0):
                bad.append(f"top_k={gc.top_k}")
            if getattr(gc, "top_p", 1.0) not in (None, 1.0):
                bad.append(f"top_p={gc.top_p}")
            if getattr(gc, "num_beams", 1) not in (None, 1):
                raise ValueError(
                    "水印要求严格左到右逐条解码，不能用 beam search "
                    f"(num_beams={gc.num_beams})。"
                )
            if not getattr(gc, "do_sample", True):
                raise ValueError(
                    "do_sample=False（贪心解码）下水印无法嵌入："
                    "竞赛采样是靠改变采样分布生效的。"
                )
            if bad:
                raise ValueError(
                    "HuggingFace 的 warper 跑在自定义 processor 之后，所以 "
                    f"generate() 里的 {', '.join(bad)} 会作用在已加水印的分布上。"
                    "后果不是水印变弱，而是非扭曲性失效 —— 等于悄悄变成了扭曲型"
                    "水印（检测力略升，但模型分布被改变）。请把这些参数改为中性值 "
                    "(temperature=1.0, top_k=0, top_p=1.0)，"
                    f"并在 WatermarkLogitsProcessor 里设置"
                    f"（当前：temperature={self.temperature}, top_k={self.top_k}, "
                    f"top_p={self.top_p}）。确定要绕过请传 strict=False。"
                )
            return

    # -- 主入口 -------------------------------------------------------------
    def __call__(self, input_ids, scores):
        if self.strict and not self._checked:
            self._checked = True
            self._check_warper_order()

        import torch

        seq_len = int(input_ids.shape[1])
        if self._last_len is not None and seq_len <= self._last_len:
            self.reset()          # 新一轮 generate
            self._checked = True
        self._last_len = seq_len

        ids = input_ids.detach().cpu().numpy().astype(np.int64)
        logits = scores.detach().cpu().numpy().astype(np.float64)
        out = np.empty_like(logits)

        n_ctx = self.wm.ngram_len - 1
        # prompt_len 给定时，上下文只取**已生成**的 token，prompt 不参与。
        # 这样检测端拿到裸序列（例如一条 FASTA）就能验，不需要知道 prompt。
        n_avail = seq_len - self.prompt_len if self.prompt_len is not None else seq_len

        for b in range(ids.shape[0]):
            probs = apply_warpers(logits[b], self.temperature, self.top_k, self.top_p)
            self.n_steps += 1
            if n_avail >= n_ctx:
                hist = self._hist.setdefault(b, [])
                ctx = ids[b, -n_ctx:]
                probs, applied = self.wm.watermark_probs(probs, ctx, hist)
                if applied:
                    hist.insert(0, self.wm.context_hash(ctx))
                    del hist[self.wm.context_history_size:]
                    self.n_watermarked += 1
            # 回到 log 空间：后续 softmax 恢复这个分布；被裁掉的给 -inf
            with np.errstate(divide="ignore"):
                out[b] = np.where(probs > 0, np.log(probs), -np.inf)

        return torch.as_tensor(out, dtype=scores.dtype, device=scores.device)


# ============================================================================
# 4. 阈值校准
# ============================================================================
@dataclasses.dataclass
class Calibrator:
    """用一批**非水印**序列建经验零分布，给出目标 FPR 下的阈值。

    别用解析 z 检验：相邻位置的 g 值不独立，低复杂度序列会把零分布推歪，
    z 检验给出的 p 值会乐观好几个数量级（见 README 坑 5）。

        cal = Calibrator(wm).fit(non_watermarked_token_id_lists)
        thr = cal.threshold(0.001)          # 0.1% FPR
        cal.decide(seq_ids, fpr=0.001)      # -> dict
    """

    wm: SynthIDBio
    scores_: np.ndarray | None = None

    def fit(self, sequences: Sequence[Sequence[int]]) -> "Calibrator":
        s = [self.wm.mean_score(np.asarray(x, dtype=np.int64)) for x in sequences]
        s = np.array([v for v in s if np.isfinite(v)], dtype=np.float64)
        if len(s) < 100:
            print(
                f"[warn] 零分布只有 {len(s)} 条。1% FPR 至少要几百条，"
                "0.1% 要几千条，否则阈值本身就是噪声。论文用了约 350 万条。",
                file=sys.stderr,
            )
        self.scores_ = s
        return self

    def threshold(self, fpr: float) -> float:
        if self.scores_ is None:
            raise RuntimeError("先调用 fit()")
        n = len(self.scores_)
        if fpr < 1.0 / n:
            print(
                f"[warn] 目标 FPR {fpr:.2%} 比零分布的分辨率 1/{n}={1/n:.2%} 还细，"
                "阈值等于取最大值，不可信。",
                file=sys.stderr,
            )
        return float(np.quantile(self.scores_, 1.0 - fpr))

    def decide(self, token_ids: Sequence[int], fpr: float = 0.01) -> dict:
        score = self.wm.mean_score(np.asarray(token_ids, dtype=np.int64))
        thr = self.threshold(fpr)
        emp_p = float((self.scores_ >= score).mean()) if self.scores_ is not None else float("nan")
        return {
            "score": score,
            "threshold": thr,
            "watermarked": bool(score >= thr),
            "empirical_p": emp_p,
            "null_mean": float(self.scores_.mean()),
            "null_std": float(self.scores_.std(ddof=1)),
            "sigma": (score - float(self.scores_.mean())) / float(self.scores_.std(ddof=1)),
        }


# ============================================================================
# 5. 事前体检：这个模型 / 这组采样参数，水印嵌得进去吗？
# ============================================================================
def entropy_preflight(
    logits_fn: Callable[[Sequence[int]], np.ndarray],
    vocab_size: int,
    ngram_len: int = 4,
    temperature: float = 1.0,
    top_k: int = 0,
    top_p: float = 1.0,
    n_steps: int = 200,
    n_traj: int = 8,
    seed: int = 0,
) -> dict:
    """在真正生成之前，先估一下这个模型 + 这组采样参数还剩多少水印余量。

    测两件事，低熵下它们会同时恶化：

    (a) **每步可操作的熵**。非扭曲竞赛每层把 g=1 的质量从 m 推到 m + m(1-m)，
        单步增益正比于 E[m(1-m)]。分布越尖这个量越小。

    (b) **重复上下文跳过率**。低温下模型容易陷进重复片段，上下文 L-gram 一旦
        在缓冲区里出现过，那一步就完全不加水印。这是低熵真正的杀手 ——
        光看熵会高估水印强度，因为被跳过的步根本没有贡献。

    logits_fn(prefix) -> (V,) **未经**温度处理的原始 logits。

    n_traj 必须 > 1。单条轨迹的估计方差极大：实测在 ZymCTRL (top_k=9) 上，
    单轨迹可能落进一个低熵区给出 0.17 bit / 0.6σ，而真实序列的平均熵是
    1.26 bit、实测间距 5.4σ —— 低估了近 10 倍。默认跑 8 条独立轨迹取平均。
    """
    from synthid_bio_min import accumulate_hash

    ent, gain, topp = [], [], []
    n_skipped = n_scored_steps = 0
    n_ctx = ngram_len - 1

    for traj in range(max(1, n_traj)):
        rng = np.random.default_rng(seed + 9973 * traj)
        prefix: list[int] = []
        seen: set[int] = set()
        for t in range(n_steps):
            p = apply_warpers(np.asarray(logits_fn(prefix), dtype=np.float64),
                              temperature, top_k, top_p)
            nz = p[p > 0]
            ent.append(float(-(nz * np.log2(nz)).sum()))
            topp.append(float(p.max()))

            if len(prefix) >= n_ctx:
                n_scored_steps += 1
                h = int(accumulate_hash(np.int64(0),
                                        np.asarray(prefix[-n_ctx:], dtype=np.int64)))
                if h in seen:
                    n_skipped += 1
                    gain.append(0.0)    # 这一步被跳过，对水印零贡献
                else:
                    seen.add(h)
                    g = rng.integers(0, 2, size=len(p)).astype(np.float64)
                    m = float((g * p).sum())
                    gain.append(m * (1.0 - m))
            prefix.append(int(rng.choice(len(p), p=p)))

    ent = np.array(ent)
    gain = np.array(gain) if gain else np.zeros(1)
    n_scored = max(n_scored_steps, 1)
    mean_gain = float(gain.mean())           # 已把被跳过的步按 0 计入
    # 非扭曲、单层下每步 g 值期望 ≈ 0.5 + E[m(1-m)]；D 层逐层衰减，
    # 实测全层均值约为单层的 0.85 倍（见 README 坑 1）。
    est_score = 0.5 + 0.85 * mean_gain
    # 零分布 std ≈ sqrt(0.25 / (n_pos · D))，n_pos≈200、D=25 时约 0.0071；
    # 实测经验零分布比这个略宽，取 0.011 做保守估计。
    est_sigma = (est_score - 0.5) / 0.011

    out = {
        "mean_entropy_bits": float(ent.mean()),
        "median_entropy_bits": float(np.median(ent)),
        "mean_top1_prob": float(np.mean(topp)),
        "context_skip_rate": n_skipped / n_scored,
        "n_trajectories": max(1, n_traj),
        "entropy_bits_std_across_steps": float(ent.std(ddof=1)),
        "mean_single_layer_gain": mean_gain,
        "estimated_nondistortionary_score": est_score,
        "estimated_sigma_at_len200_D25": est_sigma,
    }

    # 判据以估计的间距为准（熵只是中间量），跳过率单独预警
    if est_sigma < 3.0:
        out["verdict"] = (
            "非扭曲水印基本嵌不进去。要么升温 / 放宽 top_k，要么改用扭曲型"
            "（num_leaves>2，接受分布被改变），要么准备好用 g 值过滤多生成几倍候选。"
        )
    elif est_sigma < 8.0:
        out["verdict"] = (
            "水印偏弱但可用。务必用经验零分布校准阈值（Calibrator），别信解析 z 检验。"
        )
    else:
        out["verdict"] = "余量充足，非扭曲水印可用。"

    if out["context_skip_rate"] > 0.2:
        out["verdict"] += (
            f" 另外有 {out['context_skip_rate']:.0%} 的步因上下文重复被跳过 —— "
            "序列重复性偏高，这部分长度对水印零贡献，实际会比估计更弱。"
        )
    out["note"] = (
        "这是上界性质的粗估：只模拟单层 g 值、假设序列长 200、深度 25，"
        "且用的是模型自采样的轨迹（prompt 条件下）。实测在 ZymCTRL 上它给出 "
        "7.5σ 而实际是 5.4σ —— 当上界看，别当点估计。真要拿数就按 "
        "Calibrator 跑一批真实序列。"
    )
    return out
