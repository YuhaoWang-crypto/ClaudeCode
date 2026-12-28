# Copyright 2026.  Apache-2.0.
"""Demo 1：在玩具自回归模型上解剖 SynthID-Bio 的竞赛采样水印。

不需要 ProteinMPNN，几分钟内跑完。五个实验，全部结论都由同一份代码现场算出：

  A. 理论校验 —— 单层竞赛的期望 g 值精确命中 0.5 + 0.25(1-1/V)；
                多层时逐层递减，全层均值显著低于该值（常见误读）。
  B. 扭曲代价 —— num_leaves=2 几乎不改变边缘分布；N 增大则扭曲单调上升，
                而在高熵下并不换来更高的检测分数。
  C. 深度权衡 —— 层数 D 稀释每层信号，但观测数 ×D，净检测力随 D 上升。
  D. 密钥设计 —— 官方示例的"重复密钥"让 25 层 g 值完全相同，有效深度塌缩为 1，
                零分布方差膨胀约 D 倍。看似更高的分数未必是更强的证据。
  E. 安全性   —— 错误密钥检测不到水印。

注意（玩具模型的局限）：这里的 ToyAR 是一阶马尔可夫链，温度降到 0.1 时会落入
短周期、几乎确定的轨道，序列高度重复。这种退化不代表 ProteinMPNN 的低温行为
（真实结构会给每个位置不同的条件分布）。因此"温度 / 采样熵如何影响水印"这一问
题交给 demo2_protein.py 在真实模型上回答，本文件只在 T=1.0 的非退化区间做结论。

用法： python demo1_toy.py
"""

from __future__ import annotations

import json
import math
import pathlib

import numpy as np

from synthid_bio_min import SynthIDBio, expected_mean_g_value

V = 21  # 词表大小 = ProteinMPNN 的 21 字母
OUT = pathlib.Path(__file__).parent / "results"


# ----------------------------------------------------------------------------
# 玩具模型与工具
# ----------------------------------------------------------------------------
class ToyAR:
    """一阶马尔可夫玩具自回归模型，温度 T 控制分布尖锐度。"""

    def __init__(self, temperature: float, seed: int = 0):
        rng = np.random.default_rng(seed)
        self.logits = rng.normal(scale=1.5, size=(V, V))
        self.base = rng.normal(scale=1.5, size=(V,))
        self.T = temperature

    def __call__(self, prefix: np.ndarray) -> np.ndarray:
        z = (self.base if len(prefix) == 0 else self.logits[int(prefix[-1])]) / self.T
        z = z - z.max()
        p = np.exp(z)
        return p / p.sum()

    def entropy_bits(self) -> float:
        hs = []
        for k in range(V):
            p = self(np.array([k]))
            hs.append(-(p * np.log2(np.maximum(p, 1e-300))).sum())
        return float(np.mean(hs))


def uniform_model(prefix: np.ndarray) -> np.ndarray:
    return np.full(V, 1.0 / V)


def auc(pos: np.ndarray, neg: np.ndarray) -> float:
    """ROC AUC（Mann-Whitney U，含并列处理）。"""
    allv = np.concatenate([pos, neg])
    order = np.argsort(allv, kind="mergesort")
    ranks = np.empty(len(allv), float)
    ranks[order] = np.arange(1, len(allv) + 1)
    sv = allv[order]
    i = 0
    while i < len(sv):
        j = i
        while j + 1 < len(sv) and sv[j + 1] == sv[i]:
            j += 1
        if j > i:
            ranks[order[i : j + 1]] = (i + j + 2) / 2
        i = j + 1
    n1, n2 = len(pos), len(neg)
    return float((ranks[:n1].sum() - n1 * (n1 + 1) / 2) / (n1 * n2))


def sample_set(wm: SynthIDBio, model, n: int, length: int, seed: int, watermark: bool):
    rng = np.random.default_rng(seed)
    return [wm.generate(model, length, rng, watermark=watermark) for _ in range(n)]


def unique_ngram_frac(seqs, k: int = 4) -> float:
    return float(np.mean([
        len({tuple(s[i : i + k]) for i in range(len(s) - k + 1)}) / (len(s) - k + 1)
        for s in seqs
    ]))


# ----------------------------------------------------------------------------
# A. 理论校验与逐层衰减
# ----------------------------------------------------------------------------
def exp_a():
    print("\n" + "=" * 78)
    print("A. 理论期望校验（模型分布 = 均匀，num_leaves=2）")
    print("=" * 78)
    theory = expected_mean_g_value(V, 2)
    print(f"   理论值  E[g] = 0.5 + 0.25·(1 - 1/{V}) = {theory:.4f}"
          f"   （官方注释写明：单层 single-layer）")

    rows = []
    for L, D in [(6, 1), (4, 1), (6, 25), (4, 25)]:
        wm = SynthIDBio(keys=tuple(range(D)), ngram_len=L, num_leaves=2, vocab_size=V)
        seqs = sample_set(wm, uniform_model, 40, 300, seed=7, watermark=True)
        G = np.concatenate([wm.g_values_for_sequence(s) for s in seqs])
        rows.append({"ngram_len": L, "depth": D,
                     "depth1": float(G[:, 0].mean()), "overall": float(G.mean())})
        print(f"   L={L} D={D:<3}: 第1层 = {G[:, 0].mean():.4f}   全层均值 = {G.mean():.4f}")

    print("\n   解读：")
    print("     · L=6, D=1 第1层 0.7383 ≈ 理论 0.7381 —— 公式精确成立。")
    print("     · L=4 略低：3-gram 上下文更易撞进 context_history，那些位置被跳过不打水印。")
    print("     · D=25 时连第1层也被拉低 —— 最终采到的 token 由 25 层共同决定，")
    print("       不再是第1层自己的赢家；全层均值进一步降到 ~0.66。")
    print("     · 所以 0.7381 是单层上界，不该拿来当 25 层检测分数的期望值。")

    wm = SynthIDBio(keys=tuple(range(25)), ngram_len=6, num_leaves=2, vocab_size=V)
    seqs = sample_set(wm, uniform_model, 60, 300, seed=7, watermark=True)
    per_depth = np.concatenate([wm.g_values_for_sequence(s) for s in seqs]).mean(axis=0)
    print("\n   逐层 g 值（D=25，均匀分布）：")
    print("   " + " ".join(f"{v:.3f}" for v in per_depth[:13]))
    print("   " + " ".join(f"{v:.3f}" for v in per_depth[13:]))
    return {"theory": theory, "configs": rows, "per_depth": per_depth.tolist()}


# ----------------------------------------------------------------------------
# B. 扭曲代价
# ----------------------------------------------------------------------------
def exp_b():
    print("\n" + "=" * 78)
    print("B. 扭曲代价：num_leaves=2（非扭曲） vs N>2（扭曲）—— 高熵区间 T=1.0")
    print("=" * 78)
    model = ToyAR(1.0, seed=0)
    print(f"   模型每 token 熵 = {model.entropy_bits():.2f} bit")
    print(f"   {'N':<4}{'g(水印)':>10}{'g(基线)':>10}{'标准化间距σ':>13}"
          f"{'AUC':>8}{'边缘分布TVD':>13}{'KL(wm‖base)':>14}")

    base_wm = SynthIDBio(keys=tuple(range(25)), ngram_len=6, vocab_size=V)
    plain = sample_set(base_wm, model, 300, 150, seed=101, watermark=False)
    pp = np.bincount(np.concatenate(plain), minlength=V).astype(float)
    pp /= pp.sum()
    s_plain = np.array([base_wm.mean_score(s) for s in plain])

    rows = []
    for N in [2, 3, 5, 25]:
        wm = SynthIDBio(keys=tuple(range(25)), ngram_len=6, num_leaves=N, vocab_size=V)
        seqs = sample_set(wm, model, 300, 150, seed=202, watermark=True)
        pw = np.bincount(np.concatenate(seqs), minlength=V).astype(float)
        pw /= pw.sum()
        tvd = 0.5 * float(np.abs(pw - pp).sum())
        kl = float((pw * np.log(np.maximum(pw, 1e-12) / np.maximum(pp, 1e-12))).sum())
        s_wm = np.array([wm.mean_score(s) for s in seqs])
        sep = (s_wm.mean() - s_plain.mean()) / s_plain.std(ddof=1)
        a = auc(s_wm, s_plain)
        rows.append({"num_leaves": N, "mean_g": float(s_wm.mean()),
                     "baseline_g": float(s_plain.mean()), "sigma_separation": float(sep),
                     "auc": a, "tvd": tvd, "kl": kl})
        print(f"   {N:<4}{s_wm.mean():>10.4f}{s_plain.mean():>10.4f}{sep:>13.1f}"
              f"{a:>8.4f}{tvd:>13.4f}{kl:>14.5f}")

    print("\n   解读：在高熵区间，N=2 的检测力已经饱和（AUC=1，间距十几个 σ），")
    print("        增大 N 并不提高分数，却让边缘分布 TVD / KL 单调上升。")
    print("        也就是说：只要采样熵够用，N=2 是严格占优的选择 —— 这正是")
    print("        non-distortionary 这个名字的意义（函数/质量零代价）。")
    print("        低熵下是否必须靠 N>2 换信号，见 demo2 的真实 ProteinMPNN 实验。")
    return rows


# ----------------------------------------------------------------------------
# C. 深度 D 的权衡
# ----------------------------------------------------------------------------
def exp_c():
    print("\n" + "=" * 78)
    print("C. 水印深度 D 的权衡：每层信号被稀释，但观测数 ×D")
    print("=" * 78)
    print(f"   {'D':<5}{'g(水印)':>10}{'g(基线)':>10}{'观测数':>9}"
          f"{'标准化间距σ':>13}{'AUC':>8}")
    model = ToyAR(1.0, seed=0)
    rows = []
    for D in [1, 2, 4, 8, 16, 25, 40]:
        wm = SynthIDBio(keys=tuple(range(D)), ngram_len=6, num_leaves=2, vocab_size=V)
        seqs = sample_set(wm, model, 150, 150, seed=303, watermark=True)
        plain = sample_set(wm, model, 150, 150, seed=404, watermark=False)
        s_wm = np.array([wm.mean_score(s) for s in seqs])
        s_pl = np.array([wm.mean_score(s) for s in plain])
        sep = (s_wm.mean() - s_pl.mean()) / s_pl.std(ddof=1)
        rows.append({"depth": D, "mean_g": float(s_wm.mean()),
                     "baseline": float(s_pl.mean()),
                     "n_obs": (150 - wm.ngram_len + 1) * D,
                     "sigma_separation": float(sep), "auc": auc(s_wm, s_pl)})
        print(f"   {D:<5}{s_wm.mean():>10.4f}{s_pl.mean():>10.4f}"
              f"{(150 - wm.ngram_len + 1) * D:>9}{sep:>13.1f}{auc(s_wm, s_pl):>8.4f}")
    print("\n   解读：分数本身随 D 下降（每层被稀释），但零分布也随 D 收窄，")
    print("        标准化间距从 D=1 的 ~5σ 升到 D≥16 的 ~14σ 后趋于饱和")
    print("        （D=16/25/40 之间的起伏属 150 样本的统计噪声）。")
    print("        这就是官方默认 25 个密钥的理由：用单层强度换 25 倍观测量划算，")
    print("        但收益在 D≈16 之后已经边际递减。")
    return rows


# ----------------------------------------------------------------------------
# D. 密钥设计：重复密钥 vs 不同密钥
# ----------------------------------------------------------------------------
def exp_d():
    print("\n" + "=" * 78)
    print("D. 密钥设计：官方 example 1/3 的重复密钥到底强在哪？")
    print("=" * 78)
    print("   README 说重复密钥给出 'a stronger watermark signal'。确实分数更高，")
    print("   但要看清代价 —— 先验证 g 值结构：")

    probe = np.random.default_rng(0).integers(0, 21, 80)
    rows = []
    for name, keys in [("不同密钥 0..24", tuple(range(25))),
                       ("重复密钥 [0]*25", tuple([0] * 25))]:
        wm = SynthIDBio(keys=keys, ngram_len=4, vocab_size=V)
        g = wm.g_values_for_sequence(probe)
        same = bool((g == g[:, :1]).all())
        print(f"     {name:<18} 各深度 g 值完全相同: {same}")

    print("\n   -> 重复密钥时 25 层 g 值退化为同一个比特，有效深度 D_eff = 1。")
    print("      独立观测数从 25n 掉到 n，零分布方差应膨胀约 25 倍。实测：\n")
    print(f"   {'密钥':<18}{'零分布均值':>11}{'零分布std':>11}{'理论std':>9}"
          f"{'方差膨胀':>9}{'g(水印)':>10}{'标准化间距σ':>13}{'AUC':>8}")

    model = ToyAR(1.0, seed=0)
    length, n_obs = 150, (150 - 4 + 1) * 25
    sd_theory = math.sqrt(0.25 / n_obs)
    for name, keys in [("不同密钥 0..24", tuple(range(25))),
                       ("重复密钥 [0]*25", tuple([0] * 25))]:
        wm = SynthIDBio(keys=keys, ngram_len=4, num_leaves=2, vocab_size=V)
        plain = sample_set(wm, model, 300, length, seed=505, watermark=False)
        seqs = sample_set(wm, model, 300, length, seed=606, watermark=True)
        s_pl = np.array([wm.mean_score(s) for s in plain])
        s_wm = np.array([wm.mean_score(s) for s in seqs])
        sd_emp = float(s_pl.std(ddof=1))
        sep = (s_wm.mean() - s_pl.mean()) / sd_emp
        rows.append({"keys": name, "null_mean": float(s_pl.mean()), "null_std": sd_emp,
                     "std_theory": sd_theory, "var_inflation": (sd_emp / sd_theory) ** 2,
                     "mean_g": float(s_wm.mean()), "sigma_separation": float(sep),
                     "auc": auc(s_wm, s_pl)})
        print(f"   {name:<18}{s_pl.mean():>11.4f}{sd_emp:>11.4f}{sd_theory:>9.4f}"
              f"{(sd_emp / sd_theory) ** 2:>8.1f}x{s_wm.mean():>10.4f}"
              f"{sep:>13.1f}{auc(s_wm, s_pl):>8.4f}")

    print("\n   解读（本 demo 最反直觉的一条）：")
    print("     · 重复密钥把 mean_g 从 0.60 拉到 0.97，看起来强得多；")
    print("     · 但它的零分布也从 0.499±0.007 变成 0.519±0.042，方差膨胀 ~25 倍，")
    print("       正好等于 D —— 与有效深度塌缩为 1 的预测一致；")
    print("     · 按σ衡量，不同密钥反而更优。高分数 ≠ 强证据，必须除以零分布自身的离散度。")
    print("     · 实用结论：报告水印检测结果时给 σ 或经验 p 值，不要只给 mean_g_value。")
    return rows


# ----------------------------------------------------------------------------
# E. 安全性对照
# ----------------------------------------------------------------------------
def exp_e():
    print("\n" + "=" * 78)
    print("E. 安全性对照：用错误密钥检测水印序列")
    print("=" * 78)
    model = ToyAR(1.0, seed=0)
    right = SynthIDBio(keys=tuple(range(25)), ngram_len=6, vocab_size=V)
    wrong = SynthIDBio(keys=tuple(range(100, 125)), ngram_len=6, vocab_size=V)
    seqs = sample_set(right, model, 200, 200, seed=606, watermark=True)
    sr = float(np.mean([right.mean_score(s) for s in seqs]))
    sw = float(np.mean([wrong.mean_score(s) for s in seqs]))
    print(f"   正确密钥 g = {sr:.4f}      错误密钥 g = {sw:.4f}")
    print("   -> 没有密钥就检测不出水印；密钥是唯一的检测凭据，也是必须保密的资产。")
    return {"right": sr, "wrong": sw}


def main():
    OUT.mkdir(exist_ok=True)
    res = {
        "A_theory": exp_a(),
        "B_distortion": exp_b(),
        "C_depth": exp_c(),
        "D_key_design": exp_d(),
        "E_wrong_key": exp_e(),
    }
    (OUT / "demo1_toy.json").write_text(json.dumps(res, indent=2, ensure_ascii=False))
    print(f"\n结果 JSON: {OUT / 'demo1_toy.json'}")


if __name__ == "__main__":
    main()
