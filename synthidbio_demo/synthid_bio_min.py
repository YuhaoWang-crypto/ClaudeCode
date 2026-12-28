# Copyright 2026.  Apache-2.0.
"""SynthID-Bio 序列水印的最小化、从零实现（纯 NumPy，无 torch / jax 依赖）。

这份文件是对 google-deepmind/synthidbio 中 `synthid_text` 的逐位等价重写，
目的是把算法本身讲清楚。等价性由 test_equivalence.py 对照官方实现验证。

================================================================
算法总览
================================================================
设自回归生成模型在第 t 步给出词表上的分布 p_t(v | x_<t)。
水印不改模型、不改训练，只改"采样"这一步。

1) 上下文与伪随机 g 值
   取前 (L-1) 个已生成 token 作为上下文 c_t = x_{t-L+1..t-1}（L = ngram_len）。
   对每个候选 token v 和每一层水印密钥 k_d（d = 1..D），用一个带密钥的哈希
   函数 H 把 (c_t, v, k_d) 映射成一个伪随机比特：

       g_d(c_t, v) = H(IV, c_t, v, k_d) ∈ {0, 1}

   H 是一个线性同余生成器（LCG）的累积哈希，IV = SHA256(keys)。
   关键性质：生成方和检测方只要拿着同一组 keys，就能对任意序列**无需模型、
   无需日志**地重算出完全相同的 g 值。没有 keys 则 g 值不可预测。

2) 嵌入 = 竞赛采样（tournament sampling）
   朴素做法是"只采 g=1 的 token"，但那会严重扭曲分布。SynthID 用 D 层竞赛：
   每层把候选按 g_d 分成两组，偏好 g_d=1 的一组，但偏好程度恰好使得
   **边缘分布保持不变**（num_leaves=2 时为非扭曲 / non-distortionary）：

       m_d = Σ_v p(v) · g_d(v)                （该层 g=1 的概率质量）
       p(v) ← p(v) · (1 + g_d(v) - m_d)       （逐层更新，d = 1..D）

   num_leaves = N > 2 时切换到扭曲版本（distortionary），把每层等价于
   "抽 N 个样本取 g=1 者"：

       p(v) ← p(v) · (1 - (1-m_d)^N) / m_d     if g_d(v) = 1
       p(v) ← p(v) · (1 - m_d)^(N-1)           if g_d(v) = 0

   N 越大水印越强、对分布的扭曲也越大。低温采样（T=0.1）下分布本身很尖，
   非扭曲版几乎没有可操作的熵，所以官方示例在 T=0.1 时用 N=25 + 重复密钥。

3) 重复上下文跳过
   若上下文 c_t 的哈希在最近 context_history_size 个上下文中出现过，则该步
   **不加水印**。这避免在重复/低复杂度片段上反复推同一个方向而破坏序列质量
   （也是检测端必须用同样规则算 mask 的原因）。

4) 检测 = g 值均值检验
   给定一条待测序列 x（只需要序列本身），对每个位置重算 D 个 g 值，取均值：

       score(x) = (1 / (D · n)) Σ_t Σ_d g_d(c_t, x_t)

   零假设（非本模型生成）下每个 g ~ Bernoulli(0.5)，故 score ≈ 0.5。
   水印序列下 score 显著偏大。num_leaves=2 且模型分布均匀时的理论期望为

       E[score] = 0.5 + 0.25 · (1 - 1/|V|)

   |V| = 21 时为 0.7381 —— 与官方在真实蛋白上观测到的 ~0.72-0.80 吻合。

   本文件给出两种判定：
   - 解析 z 检验（把 D·n 个 g 值当独立 Bernoulli(0.5)）；
   - 经验零分布（拿一批非水印序列打分，取分位数做阈值）—— 更稳健，推荐。
"""

from __future__ import annotations

import dataclasses
import hashlib

import numpy as np

# ProteinMPNN 的 21 字母表：20 种氨基酸 + X（mask / 未知）
PROTEIN_ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"

# LCG 参数（newlib / musl）
_LCG_MULT = np.int64(6364136223846793005)
_LCG_INCR = np.int64(1)


def accumulate_hash(current: np.ndarray, data: np.ndarray) -> np.ndarray:
    """沿 data 的最后一维累积哈希，int64 自然溢出回绕。

    满足 f(x, data[:T]) = f(f(x, data[:T-1]), data[T])，所以上下文哈希可以增量更新。
    current: (...,)   data: (..., n)  ->  (...,)
    """
    current = np.asarray(current, dtype=np.int64)
    data = np.asarray(data, dtype=np.int64)
    with np.errstate(over="ignore"):
        for i in range(data.shape[-1]):
            current = current + data[..., i]
            current = current * _LCG_MULT
            current = current + _LCG_INCR
    return current


def _get_gvals(ngram_keys: np.ndarray, num_apply_hash: int = 12) -> np.ndarray:
    """把哈希值碾成 {0,1} 的 g 值。

    反复 rehash 并右移，最后取第 30 位的奇偶 —— 等价于一个（相对廉价的）
    伪随机比特提取器。
    """
    shift = 64 // num_apply_hash  # = 5
    ones = np.ones(ngram_keys.shape + (1,), dtype=np.int64)
    h = np.asarray(ngram_keys, dtype=np.int64)
    for _ in range(num_apply_hash):
        h = accumulate_hash(h, ones) >> shift  # 算术右移，保留符号
    return (h >> 30) % 2


# ----------------------------------------------------------------------------
# 非扭曲 / 扭曲竞赛采样的概率更新
# ----------------------------------------------------------------------------
def update_probs(probs: np.ndarray, g_values: np.ndarray) -> np.ndarray:
    """非扭曲竞赛（num_leaves=2）。probs: (V,)  g_values: (V, D)  ->  (V,)"""
    p = probs.astype(np.float64).copy()
    for d in range(g_values.shape[-1]):
        g = g_values[:, d].astype(np.float64)
        m = float((g * p).sum())
        p = p * (1.0 + g - m)
    return p


def update_probs_distortionary(
    probs: np.ndarray, g_values: np.ndarray, num_leaves: int
) -> np.ndarray:
    """扭曲竞赛（num_leaves=N>2）：每层等价于抽 N 个样本取 g=1 者。"""
    p = probs.astype(np.float64).copy()
    for d in range(g_values.shape[-1]):
        g = g_values[:, d].astype(np.float64)
        m = float((g * p).sum())
        if m <= 0.0:
            continue  # 该层没有任何 g=1 的质量，跳过（与官方 where 分支一致）
        coeff_in = (1.0 - (1.0 - m) ** num_leaves) / m
        coeff_out = (1.0 - m) ** (num_leaves - 1)
        p = p * np.where((g == 1.0) & (p > 0.0), coeff_in, coeff_out)
    return p


# ----------------------------------------------------------------------------
# 水印器：生成端 + 检测端共用同一套 g 值计算
# ----------------------------------------------------------------------------
@dataclasses.dataclass
class SynthIDBio:
    """SynthID-Bio 序列水印器。

    参数与官方 CLI 一一对应：
      ngram_len            -> --ngram_len            上下文窗口 L
      keys                 -> --watermark_keys       每层一个密钥，len(keys) = 深度 D
      context_history_size -> --context_history_size 重复上下文缓冲区
      num_leaves           -> --num_leaves           竞赛分叉数 N
      vocab_size           -> --watermark_top_k      蛋白为 21
    """

    ngram_len: int = 4
    keys: tuple[int, ...] = tuple(range(25))
    context_history_size: int = 1024
    num_leaves: int = 2
    vocab_size: int = 21

    def __post_init__(self):
        key_arr = np.asarray(self.keys, dtype=np.int64)
        digest = hashlib.sha256(key_arr.tobytes()).digest()
        # 与官方一致：big-endian 解释整个摘要，再对 int64 最大值取模
        self.hash_iv = int.from_bytes(digest, byteorder="big") % np.iinfo(np.int64).max
        self._key_arr = key_arr

    @property
    def depth(self) -> int:
        return len(self.keys)

    # -- g 值 ---------------------------------------------------------------
    def g_values_for_candidates(self, context: np.ndarray) -> np.ndarray:
        """给定上下文 (L-1,)，返回全词表所有候选的 g 值 (V, D)。生成端用。"""
        h_ctx = accumulate_hash(np.int64(self.hash_iv), context)
        cand = np.arange(self.vocab_size, dtype=np.int64)[:, None]      # (V, 1)
        h_cand = accumulate_hash(np.full(self.vocab_size, h_ctx), cand)  # (V,)
        h = accumulate_hash(h_cand[:, None], self._key_arr[None, :, None])  # (V, D)
        return _get_gvals(h)

    def context_hash(self, context: np.ndarray) -> int:
        return int(accumulate_hash(np.int64(self.hash_iv), context))

    def g_values_for_sequence(self, token_ids: np.ndarray) -> np.ndarray:
        """给定整条序列，返回每个可打分位置的 g 值 (n - L + 1, D)。检测端用。"""
        ids = np.asarray(token_ids, dtype=np.int64)
        n = len(ids)
        if n < self.ngram_len:
            return np.zeros((0, self.depth), dtype=np.int64)
        # 滑窗取出所有 L-gram
        ngrams = np.stack([ids[i : i + self.ngram_len] for i in range(n - self.ngram_len + 1)])
        h = accumulate_hash(np.full(len(ngrams), np.int64(self.hash_iv)), ngrams)  # (n',)
        h = accumulate_hash(h[:, None], self._key_arr[None, :, None])              # (n', D)
        return _get_gvals(h)

    # -- 生成端 -------------------------------------------------------------
    def watermark_probs(
        self, probs: np.ndarray, context: np.ndarray, context_history: list[int]
    ) -> tuple[np.ndarray, bool]:
        """对一步的分布加水印。返回 (新分布, 本步是否真的加了水印)。"""
        ctx_h = self.context_hash(context)
        if ctx_h in context_history:
            return probs, False  # 重复上下文 -> 跳过，保护序列质量
        g = self.g_values_for_candidates(context)
        if self.num_leaves == 2:
            new_p = update_probs(probs, g)
        else:
            new_p = update_probs_distortionary(probs, g, self.num_leaves)
        # 官方实现走 log 空间，非有限值被置为 -1e12，再 softmax -> 等价于把
        # 浮点累积误差产生的微小负概率截断为 0。这里显式照做。
        new_p = np.where(np.isfinite(new_p), new_p, 0.0)
        new_p = np.clip(new_p, 0.0, None)
        s = new_p.sum()
        return (new_p / s if s > 0 else probs), True

    def generate(
        self,
        step_probs_fn,
        length: int,
        rng: np.random.Generator,
        watermark: bool = True,
        skip_first_ngram_calls: bool = True,
    ) -> np.ndarray:
        """按左到右自回归采样一条序列。

        step_probs_fn(prefix: np.ndarray) -> probs (V,)  由调用方提供，
        代表任意自回归模型（ProteinMPNN、蛋白语言模型、玩具模型都行）。
        注意：水印要求**严格左到右**解码，因为第 t 步的 g 值依赖 x_<t。
        """
        out: list[int] = []
        context_history: list[int] = []
        for t in range(length):
            probs = np.asarray(step_probs_fn(np.array(out, dtype=np.int64)), dtype=np.float64)
            probs = probs / probs.sum()
            do_wm = watermark and not (skip_first_ngram_calls and t < self.ngram_len - 1)
            if do_wm:
                # 上下文 = 前 L-1 个 token，不足处用 0 左填充（与官方 state.context 初始化一致）
                ctx = np.zeros(self.ngram_len - 1, dtype=np.int64)
                take = out[-(self.ngram_len - 1):]
                if take:
                    ctx[-len(take):] = take
                probs, applied = self.watermark_probs(probs, ctx, context_history)
                if applied:
                    context_history.insert(0, self.context_hash(ctx))
                    del context_history[self.context_history_size:]
            out.append(int(rng.choice(self.vocab_size, p=probs)))
        return np.array(out, dtype=np.int64)

    # -- 检测端 -------------------------------------------------------------
    def mean_score(self, token_ids: np.ndarray) -> float:
        """官方 `detector_mean.mean_score`：所有位置、所有深度上 g 值的均值。"""
        g = self.g_values_for_sequence(token_ids)
        if g.size == 0:
            return float("nan")
        return float(g.mean())

    def detect(self, token_ids: np.ndarray) -> dict:
        """返回分数 + 解析 z 检验的单边 p 值。"""
        from math import erfc, sqrt

        g = self.g_values_for_sequence(token_ids)
        n_obs = g.size
        if n_obs == 0:
            return {"score": float("nan"), "n_obs": 0, "z": float("nan"), "p_value": 1.0}
        score = float(g.mean())
        # H0: 每个 g ~ Bernoulli(0.5) 且近似独立 -> Var(mean) = 0.25 / n_obs
        z = (score - 0.5) / sqrt(0.25 / n_obs)
        p = 0.5 * erfc(z / sqrt(2.0))  # 单边
        return {"score": score, "n_obs": n_obs, "z": z, "p_value": p}


def expected_mean_g_value(vocab_size: int, num_leaves: int = 2) -> float:
    """均匀模型分布下水印序列的理论期望分数（官方 g_value_expectations）。"""
    if num_leaves == 2:
        return 0.5 + 0.25 * (1 - 1 / vocab_size)
    if num_leaves == 3:
        return 7 / 8 - 3 / (8 * vocab_size)
    raise ValueError("只有 num_leaves=2 或 3 有闭式解")


def encode_protein(seq: str) -> np.ndarray:
    """氨基酸字符串 -> token id（非法字符按 X=20 处理，与官方 compute_g_values 一致）。"""
    table = {aa: i for i, aa in enumerate(PROTEIN_ALPHABET)}
    return np.array([table.get(aa, 20) for aa in seq if aa in table], dtype=np.int64)


def decode_protein(ids: np.ndarray) -> str:
    return "".join(PROTEIN_ALPHABET[i] for i in ids)
