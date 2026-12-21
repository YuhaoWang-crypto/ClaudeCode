"""因素排序、临界点求解与"该测什么数据"的信息价值。

三类排序，回答三个不同的问题，不要混用：

  1) Sobol 指数（对连续落差 gap_pp）
     S1 = 单独固定该因素能消掉多少方差；ST = 含交互的总贡献。
     回答："预测值的不确定性主要来自谁"。

  2) 决策方差归因（对二元失配指示 1{gap>Δ*}）
     同一个 S1 估计量作用在 0/1 变量上。
     回答："决策（保留 or 暂缓）的摇摆主要来自谁"——这与 1) 常常不同。

  3) EVPPI（期望完全部分信息价值，单位 = 实验组数当量）
     把因素排序变成钱：先验下最优决策的期望损失，减去"先精确知道该因素再决策"
     的期望损失。再减去测量本身的代价，得到净值。
     回答："下一步最值得花钱去测的是哪一个"。

决策结构（与"减组核算"表同口径）：
     d = keep  首轮保留该背景组              损失 = cost_keep_arm
     d = defer 按细胞系结论暂缓该背景        损失 = cost_missed * 1{真失配}
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

from .params import COST_MEASURE, quantile_to_value, sample_prior

# ----------------------------------------------------------------------------
# 采样
# ----------------------------------------------------------------------------


def prior_sample(priors: dict, n: int, seed=0) -> dict:
    """seed 可以是整数，也可以直接传一个 Generator。"""
    rng = seed if isinstance(seed, np.random.Generator) else np.random.default_rng(seed)
    return {k: sample_prior(s, n, rng) for k, s in priors.items()}


def saltelli_matrices(priors: dict, n: int, seed: int = 1):
    """Saltelli 设计：返回 (A, B, [AB_i]) 三组参数字典，共 (k+2)*n 次模型评估。"""
    keys = list(priors.keys())
    k = len(keys)
    rng = np.random.default_rng(seed)
    uA, uB = rng.random((n, k)), rng.random((n, k))
    to = lambda u: {key: quantile_to_value(priors[key], u[:, j])
                    for j, key in enumerate(keys)}
    A, B = to(uA), to(uB)
    ABs = []
    for j in range(k):
        u = uA.copy()
        u[:, j] = uB[:, j]
        ABs.append(to(u))
    return keys, A, B, ABs


def sobol_indices(yA: np.ndarray, yB: np.ndarray, yABs: list[np.ndarray],
                  keys: list[str]) -> dict:
    """Saltelli 2010 估计量：S1 (Jansen/Saltelli) 与 ST (Jansen)。"""
    f0 = np.mean(np.concatenate([yA, yB]))
    var = np.var(np.concatenate([yA, yB]), ddof=1)
    out = {}
    for key, yAB in zip(keys, yABs):
        s1 = np.mean(yB * (yAB - yA)) / var if var > 0 else 0.0
        st = 0.5 * np.mean((yA - yAB) ** 2) / var if var > 0 else 0.0
        out[key] = dict(S1=float(s1), ST=float(st))
    out["_meta"] = dict(mean=float(f0), var=float(var))
    return out


# ----------------------------------------------------------------------------
# 决策层：EVPPI
# ----------------------------------------------------------------------------


def expected_loss(p_mis: float | np.ndarray, cost_keep: float,
                  cost_missed: float):
    """两种决策的期望损失，取较小者。"""
    keep = np.full_like(np.asarray(p_mis, dtype=float), cost_keep)
    defer = np.asarray(p_mis, dtype=float) * cost_missed
    return np.minimum(keep, defer)


def evppi(theta: dict, mismatch: np.ndarray, priors: dict,
          cost_keep: float, cost_missed: float, n_bins: int = 40) -> dict:
    """单层分箱估计 EVPPI；净值 = EVPPI - 测量代价。

    EVPPI(x_i) = L_prior - E_{x_i}[ min(cost_keep, P(失配|x_i)*cost_missed) ]
    """
    p_prior = float(np.mean(mismatch))
    L_prior = float(expected_loss(p_prior, cost_keep, cost_missed))
    n = mismatch.size
    out = {}
    for key in priors:
        x = theta[key]
        order = np.argsort(x)
        m_sorted = mismatch[order].astype(float)
        bins = np.array_split(m_sorted, n_bins)
        p_bins = np.array([b.mean() for b in bins])
        w = np.array([b.size for b in bins], dtype=float) / n
        L_post = float(np.sum(w * expected_loss(p_bins, cost_keep, cost_missed)))
        gross = max(L_prior - L_post, 0.0)
        cost = COST_MEASURE[priors[key]["provenance"]]
        out[key] = dict(
            evppi_groups=gross,
            measure_cost_groups=cost,
            net_groups=gross - cost,
            p_mis_lo=float(p_bins.min()),
            p_mis_hi=float(p_bins.max()),
        )
    out["_meta"] = dict(p_prior=p_prior, L_prior=L_prior,
                        prior_decision="keep" if cost_keep <= p_prior * cost_missed
                                       else "defer")
    return out


# ----------------------------------------------------------------------------
# 临界点
# ----------------------------------------------------------------------------


def search_bounds(spec: dict, widen: float = 5.0) -> tuple[float, float]:
    """临界点搜索区间：由先验本身决定，不去物理上无意义的区域找根。

    lognorm → 先验 0.1%/99.9% 分位再外扩 `widen` 倍
    uniform  → 就在 [lo, hi] 内（参数本身有物理上下界）
    """
    if spec["dist"] == "uniform":
        return float(spec["lo"]), float(spec["hi"])
    lo = quantile_to_value(spec, np.array([0.001]))[0] / widen
    hi = quantile_to_value(spec, np.array([0.999]))[0] * widen
    return float(lo), float(hi)


def tipping_point(metric_fn, nominal: dict, key: str, target: float,
                  spec: dict | None = None) -> dict:
    """在其余因素取名义值时，解出使 metric_fn 跨过 target 的 key 值 x*。

    metric_fn(theta_dict_of_arrays) -> 标量数组
    """
    def f(x):
        th = {k: np.array([v]) for k, v in nominal.items()}
        th[key] = np.array([x])
        return float(metric_fn(th)[0]) - target

    x0 = nominal[key]
    lo, hi = search_bounds(spec) if spec is not None else (x0 * 1e-3, x0 * 1e3)
    f_lo, f_hi = f(lo), f(hi)
    if np.sign(f_lo) == np.sign(f_hi):
        return dict(found=False, f_lo=f_lo, f_hi=f_hi, nominal=x0,
                    search_lo=lo, search_hi=hi,
                    note="在先验可信区间内未跨过判据——该因素单独不足以翻转结论")
    xstar = brentq(f, lo, hi, xtol=abs(x0) * 1e-6, rtol=1e-10)
    return dict(
        found=True, x_star=float(xstar), nominal=float(x0),
        search_lo=lo, search_hi=hi,
        margin_log2=float(np.log2(x0 / xstar)),
        direction="越大越易失配" if f_hi > 0 else "越小越易失配",
        f_lo=f_lo, f_hi=f_hi,
    )


def boundary_grid(metric_fn, nominal: dict, kx: str, ky: str,
                  x_range, y_range, nx: int = 60, ny: int = 60):
    """二维失配边界：返回网格与 metric 值矩阵（画等高线用）。"""
    xs = np.geomspace(*x_range, nx)
    ys = np.geomspace(*y_range, ny)
    XX, YY = np.meshgrid(xs, ys)
    th = {k: np.full(XX.size, v) for k, v in nominal.items()}
    th[kx] = XX.ravel()
    th[ky] = YY.ravel()
    Z = metric_fn(th).reshape(XX.shape)
    return xs, ys, Z
