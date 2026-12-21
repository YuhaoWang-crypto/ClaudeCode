"""Demo 4：HeLa / TRAIL / 群体异质性与凋亡准备状态（机制 06 + 23）。

原表第 23 行点出了问题，也点出了缺口：
  "群体均值相同，但少数细胞处于不同凋亡阈值或耐受状态，**尾部决定后续风险**"
  "覆盖稀有群所需样本量**另估**"
这个模块就是去补那个"另估"。

单细胞死亡时间（机制 06 的"凋亡准备状态"）：

    τ_i = τ0 · A_i / (R_i · L_eff)

    A_i  抗凋亡缓冲（Bcl-2 / XIAP），对数正态，几何标准差 σ_A
    R_i  促凋亡通路强度（DR4/5、Bid），对数正态，几何标准差 σ_R
    耐受亚群：占比 q 的细胞其 A 再乘 F_tol

观察窗 T 内死亡 ⟺ τ_i < T。于是

    E(T) = 1 − P(τ > T)

两个对数正态相除仍是对数正态，所以正常亚群有闭式解：
    ln τ ~ Normal( ln(τ0/L_eff),  σ² ),  σ² = ln²σ_A + ln²σ_R
    P(τ > T) = Φ( (ln(τ0/L_eff) − ln T) / σ )

全群是两个对数正态的混合：
    S(T) = (1−q)·Φ(z_normal) + q·Φ(z_tol),  z_tol 把均值平移 ln F_tol

（近似：忽略细胞死亡前的分裂；存活细胞的增殖在配对对照里约掉，
  所以 E 就等于死亡比例。）

本模块给出三样原表没有的定量结果：
  1. bulk 盲区   均值/bulk 活力相同、尾部不同的一对群体能差多远
  2. 观察窗      存活细胞中"真耐受"而非"死得晚"的后验概率随 T 的变化
  3. 样本量      要把两种耐受占比分辨开，需要测多少个细胞、多少个供体
"""

from __future__ import annotations

import numpy as np
from scipy.stats import norm

from .params import D4_DECISION


def _sigma(theta) -> np.ndarray:
    """两个对数正态相除后的对数标准差。"""
    return np.sqrt(np.square(np.log(theta["sigma_A"])) +
                   np.square(np.log(theta["sigma_R"])))


def survival(theta: dict, q, T: float) -> np.ndarray:
    """时间 T 时的存活比例 S(T) = P(τ > T)（正常 + 耐受两亚群的混合）。"""
    sg = _sigma(theta)
    mu = np.log(theta["tau0"] / theta["L_eff"])
    z_norm = (mu - np.log(T)) / sg
    z_tol = (mu + np.log(theta["F_tol"]) - np.log(T)) / sg
    q = np.asarray(q, dtype=float)
    return (1.0 - q) * norm.cdf(z_norm) + q * norm.cdf(z_tol)


def inhibition(theta: dict, q, T: float) -> np.ndarray:
    """相对抑制率 E = 1 − N_药/N_溶剂 = 死亡比例（见模块说明的约分）。"""
    return 1.0 - survival(theta, q, T)


def mismatch_gap(theta: dict, T: float | None = None) -> dict:
    T = D4_DECISION["T_obs_h"] if T is None else T
    Ec = inhibition(theta, theta["q_cellline"], T)
    Et = inhibition(theta, theta["q_tissue"], T)
    return dict(E_cellline=Ec, E_tissue=Et, gap_pp=(Ec - Et) * 100.0)


def p_true_tolerant(theta: dict, q, T: float) -> np.ndarray:
    """存活到 T 的细胞里，有多少是**真耐受**而不是**死得晚**。

        P(耐受 | τ > T) = q·S_tol(T) / S_total(T)

    这是"延迟死亡 vs 持续存活"这个判断的后验，原表第 06、23 行都要它。
    """
    sg = _sigma(theta)
    mu = np.log(theta["tau0"] / theta["L_eff"])
    s_tol = norm.cdf((mu + np.log(theta["F_tol"]) - np.log(T)) / sg)
    s_all = survival(theta, q, T)
    return np.where(s_all > 0, np.asarray(q, dtype=float) * s_tol / s_all, np.nan)


def required_window(theta_scalar: dict, q: float, target: float = 0.90,
                    t_lo: float = 2.0, t_hi: float = 2000.0) -> float:
    """解出使 P(耐受|存活) ≥ target 的最短观察窗 T*。"""
    lo, hi = t_lo, t_hi
    f = lambda t: float(np.ravel(p_true_tolerant(theta_scalar, q, t))[0]) - target
    if f(hi) < 0:
        return float("inf")
    if f(lo) > 0:
        return float(lo)
    for _ in range(80):
        mid = np.sqrt(lo * hi)
        (lo, hi) = (mid, hi) if f(mid) < 0 else (lo, mid)
    return float(np.sqrt(lo * hi))


# ----------------------------------------------------------------------------
# 样本量：原表第 23 行写的"覆盖稀有群所需样本量另估"
# ----------------------------------------------------------------------------


def n_cells_two_proportion(s0: float, s1: float, alpha: float, power: float) -> float:
    """两比例检验每组所需细胞数（正态近似）。

    读出的是"存活比例"，不是耐受占比本身 —— 耐受亚群只把存活比例抬高一点点，
    所以所需样本量由**存活比例之差**决定，而不是由耐受占比之差决定。
    这正是稀有亚群难测的原因。
    """
    if not np.isfinite(s0) or not np.isfinite(s1) or s0 == s1:
        return float("inf")
    za = norm.ppf(1.0 - alpha / 2.0)
    zb = norm.ppf(power)
    sbar = 0.5 * (s0 + s1)
    num = (za * np.sqrt(2.0 * sbar * (1.0 - sbar)) +
           zb * np.sqrt(s0 * (1.0 - s0) + s1 * (1.0 - s1))) ** 2
    return float(num / (s1 - s0) ** 2)


def design_effect(m_cells_per_donor: float, icc: float) -> float:
    """供体/批次聚集造成的设计效应 DEFF = 1 + (m−1)·ICC。"""
    return 1.0 + (m_cells_per_donor - 1.0) * icc


def sample_size_table(theta_scalar: dict, q0: float, q_list, T: float,
                      m_per_donor: float = 500.0) -> list[dict]:
    """给一组耐受占比，算需要多少细胞、多少供体。"""
    dec = D4_DECISION
    s0 = float(np.ravel(survival(theta_scalar, q0, T))[0])
    rows = []
    for q1 in q_list:
        s1 = float(np.ravel(survival(theta_scalar, q1, T))[0])
        n = n_cells_two_proportion(s0, s1, dec["alpha"], dec["power"])
        deff = design_effect(m_per_donor, dec["icc_donor"])
        n_eff = n * deff
        rows.append(dict(
            q_alt=float(q1), s_null=s0, s_alt=s1,
            delta_survival_pp=(s1 - s0) * 100.0,
            n_cells_per_arm=n,
            deff=deff,
            n_cells_per_arm_clustered=n_eff,
            n_donors_per_arm=n_eff / m_per_donor,
        ))
    return rows


# ----------------------------------------------------------------------------
# bulk 盲区：均值一样、尾部不一样
# ----------------------------------------------------------------------------


def bulk_blind_spot(theta_scalar: dict, q_ref: float, T_bulk: float, T_late: float,
                    tol: float = 0.02, n_scan: int = 4001) -> dict:
    """找一对群体：bulk 读数（T_bulk 的活力）几乎相同，但晚期残存差最多。

    自由度是 (q, σ_A)：提高耐受占比会抬高存活，缩小离散度会压低存活，
    两者可以在 bulk 时间点上互相抵消 —— 于是常规活力读数看不出差别，
    而晚期残存和复长风险完全不同。
    """
    s_ref = float(np.ravel(survival(theta_scalar, q_ref, T_bulk))[0])
    late_ref = float(np.ravel(survival(theta_scalar, q_ref, T_late))[0])
    best = None
    for q in np.geomspace(q_ref * 0.2, min(q_ref * 60.0, 0.5), 160):
        lo, hi = 1.05, 6.0
        for sa in np.linspace(lo, hi, n_scan // 160 + 24):
            th = dict(theta_scalar)
            th["sigma_A"] = sa
            s = float(np.ravel(survival(th, q, T_bulk))[0])
            if abs(s - s_ref) > tol:
                continue
            late = float(np.ravel(survival(th, q, T_late))[0])
            d = abs(late - late_ref)
            if best is None or d > best["late_diff"]:
                best = dict(q=float(q), sigma_A=float(sa), s_bulk=s,
                            s_late=late, late_diff=d)
    if best is None:
        return dict(found=False)
    return dict(found=True, q_ref=q_ref, s_bulk_ref=s_ref, s_late_ref=late_ref,
                T_bulk=T_bulk, T_late=T_late, tol=tol,
                fold_residual=best["s_late"] / late_ref if late_ref > 0 else float("inf"),
                **best)


def residual_ratio(theta: dict, T: float | None = None) -> np.ndarray:
    """判据 B：组织情境残存细胞是细胞系情境的几倍。

    原判据（相对抑制率下降 ≥ Δ*）问的是**均值**，这条机制不动均值，只动尾部，
    所以必须换一个问尾部的判据。残存倍数就是"后续复长风险"的直接代理。
    """
    T = D4_DECISION["T_obs_h"] if T is None else T
    s_c = survival(theta, theta["q_cellline"], T)
    s_t = survival(theta, theta["q_tissue"], T)
    return s_t / np.maximum(s_c, 1e-300)


def structural_gap_bound(theta: dict, T: float | None = None) -> np.ndarray:
    """判据 A 的结构上界。

        E_c - E_t = (q_t - q_c)·(Φ_tol - Φ_norm) ≤ q_t

    稀有亚群能把相对抑制率拉低的幅度，**最多就等于它自己的占比**。
    q_t 中位 3% ⇒ 落差最多 3 个百分点，判据 A 要 20 个百分点 —— 差一个数量级。
    这不是样本不够，是判据问错了问题。
    """
    T = D4_DECISION["T_obs_h"] if T is None else T
    sg = _sigma(theta)
    mu = np.log(theta["tau0"] / theta["L_eff"])
    phi_n = norm.cdf((mu - np.log(T)) / sg)
    phi_t = norm.cdf((mu + np.log(theta["F_tol"]) - np.log(T)) / sg)
    return (theta["q_tissue"] - theta["q_cellline"]) * (phi_t - phi_n) * 100.0


def n_cells_for_tail(theta_scalar: dict, q: float, T: float,
                     n_events: float = 30.0) -> dict:
    """换一条读法：直接给每个细胞定死亡时间，从存活者里数耐受细胞。

    要在 T 时刻收集到 n_events 个"真耐受"存活者，需要接种多少细胞。
    对比 bulk 活力路线（要在 ~1% 水平上分辨两个存活比例），这条路线的
    样本量由**事件数**决定，不由比例差决定。
    """
    s_all = float(np.ravel(survival(theta_scalar, q, T))[0])
    p_tol = float(np.ravel(p_true_tolerant(theta_scalar, q, T))[0])
    per_cell = s_all * p_tol
    return dict(T=T, s_all=s_all, p_true_tolerant=p_tol,
                tolerant_survivors_per_cell=per_cell,
                n_cells_seeded=(n_events / per_cell if per_cell > 0
                                else float("inf")),
                n_events=n_events)


def donor_floor(n_cells_unclustered: float, icc: float) -> float:
    """供体数下界：m→∞ 时 n·DEFF/m → n·ICC。

    每个供体多测细胞**压不下去**这个数——聚集的方差来自供体之间，
    不是供体之内。想低于这个数，只能把 ICC 降下来（统一操作、配对设计），
    或者换判据。
    """
    return n_cells_unclustered * icc
