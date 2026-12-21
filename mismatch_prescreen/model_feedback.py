"""Demo 3：RKO / 维莫非尼 / 负反馈解除与 ERK 反弹（机制 01 + 18，旁涉 03）。

原表第 01 行的要害：抑制 RAF 后早期 pERK 确实掉下去，但 ERK 对上游的负反馈
随之解除，EGFR→CRAF 这一支把 ERK 顶回来。**只看早期 pERK 会把"有效"读错。**
第 18 行补了另一半：反弹可能带过冲甚至阻尼振荡，单个时间点无法区分
"持续压制"和"脉冲后恢复"。

两状态模型（S 上游 RTK/RAS→CRAF 活性，E 活性 ERK）：

    f_fb(E) = 1 / (1 + (E/K_fb)^n_fb)          ERK 介导的上游负反馈
    dS/dt   = k_s · R_egfr · f_fb(E) · (1 − S) − kd_s · S
    dE/dt   = k_e · ( v_braf·(1−occ_vem)·B0 + v_craf·S ) − kd_e · E

    occ_vem = D/(D+Ki)  是 BRAF 抑制占有率；EGFR 抑制把 R_egfr 乘上 (1−occ_egfr)。

增殖按 ERK 过阈值：

    dlnN/dt = g_max · E^m/(Ec50^m + E^m) − d_base

情境变量 = R_egfr（EGFR 配体供给 / 受体密度）。常规培养血清贫乏、EGFR 支持弱；
组织里配体充足。这与 D1 的 HGF 是同一类"情境"，所以判据保持一致：
相对抑制率在 72 h 下降超过 Δ* 即判失配。

本模块还提供雅可比与特征值，用来回答第 18 行的问题：
恢复是单调的还是阻尼振荡的？若是振荡，采样间隔必须短到不把脉冲读成持续激活。
"""

from __future__ import annotations

import numpy as np

from .params import D3_FIXED, D3_PRIORS, DECISION


def _arr(theta: dict, n: int) -> dict:
    return {k: np.broadcast_to(np.asarray(v, dtype=float), (n,)).copy()
            for k, v in theta.items()}


def _rates(p, egfr_scale, vem, egfri):
    """返回 (R_eff, occ_vem) —— 情境与药物共同决定的两个输入。"""
    occ = p["vem_occ"] / (1.0 + p["vem_occ"]) if vem else 0.0
    R = p["R_egfr"] * egfr_scale * (1.0 - (p["egfri_occ"] if egfri else 0.0))
    return R, occ


def steady_state(ks, R, kds, Kf, nf, ke, kde, vb, vc, B0, occ, iters: int = 120):
    """稳态的一维求根，代替 200 h 预平衡积分。

        S*(E) = ks·R·fb(E) / (ks·R·fb(E) + kd_s)
        g(E)  = (k_e/kd_e)·( v_braf·(1−occ)·B0 + v_craf·S*(E) ) − E

    fb 随 E 单调下降 ⇒ S* 单调下降 ⇒ g 严格单调下降 ⇒ **根唯一**。
    注意不能用定点迭代：该映射是递减的，增益大时会进入 2-周期而不收敛
    （作者踩过这个坑）。单调性保证二分法必定收敛，所以用二分。
    """
    shape = np.broadcast(np.asarray(ks), np.asarray(R), np.asarray(kds),
                         np.asarray(Kf), np.asarray(nf), np.asarray(vb),
                         np.asarray(vc), np.asarray(occ)).shape
    bc = lambda x: np.broadcast_to(np.asarray(x, dtype=float), shape).astype(float)
    ks, R, kds, Kf, nf = bc(ks), bc(R), bc(kds), bc(Kf), bc(nf)
    vb, vc, occ = bc(vb), bc(vc), bc(occ)

    def g(E):
        fb = 1.0 / (1.0 + np.power(np.maximum(E, 1e-300) / Kf, nf))
        S = ks * R * fb / (ks * R * fb + kds)
        return (ke / kde) * (vb * (1.0 - occ) * B0 + vc * S) - E

    lo = np.full(shape, 1e-9)
    hi = np.maximum((ke / kde) * (vb * B0 + vc), 1.0) * 10.0 + 1.0
    # g(lo) > 0 且 g(hi) < 0 —— 单调下降保证区间有效
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        pos = g(mid) > 0
        lo = np.where(pos, mid, lo)
        hi = np.where(pos, hi, mid)
    E = 0.5 * (lo + hi)
    fb = 1.0 / (1.0 + np.power(np.maximum(E, 1e-300) / Kf, nf))
    S = ks * R * fb / (ks * R * fb + kds)
    return S, E


def simulate(theta: dict, egfr_scale: float, vem: bool, egfri: bool = False,
             t_end: float = 72.0, dt: float = 0.05,
             record: tuple[float, ...] = ()) -> dict:
    """向量化 RK4。细胞数在对数空间积分。"""
    n = max(int(np.size(v)) for v in theta.values())
    p = _arr(theta, n)
    R, occ = _rates(p, egfr_scale, vem, egfri)
    kds, ke, kde = p["kd_s"], D3_FIXED["k_e"], D3_FIXED["kd_e"]
    ks, Kf, nf = p["k_s"], p["K_fb"], p["n_fb"]
    vb, vc, B0 = p["v_braf"], p["v_craf"], D3_FIXED["B0"]
    Ec50, m = p["Ec50"], p["m_prolif"]
    gmax, db = p["g_max"], p["d_base"]

    # 未处理稳态：先把无药系统积到稳态（同一情境下的配对对照）
    def deriv(S, E, Rv, occv):
        fb = 1.0 / (1.0 + np.power(np.maximum(E, 1e-12) / Kf, nf))
        dS = ks * Rv * fb * (1.0 - S) - kds * S
        dE = ke * (vb * (1.0 - occv) * B0 + vc * S) - kde * E
        g = gmax * np.power(np.maximum(E, 1e-12), m) / \
            (np.power(Ec50, m) + np.power(np.maximum(E, 1e-12), m)) - db
        return dS, dE, g

    # 初值 = 同一情境下的未处理稳态（配对对照的起点），解析求得
    S, E = steady_state(ks, R, kds, Kf, nf, ke, kde, vb, vc, B0, 0.0)
    S, E = np.broadcast_to(S, (n,)).astype(float).copy(), np.broadcast_to(E, (n,)).astype(float).copy()
    S0, E0 = S.copy(), E.copy()

    L = np.zeros(n)
    steps = int(round(t_end / dt))
    rec_idx = {int(round(t / dt)): t for t in record}
    traj = {}
    for i in range(steps + 1):
        if i in rec_idx:
            traj[rec_idx[i]] = dict(S=S.copy(), E=E.copy(), logN=L.copy())
        if i == steps:
            break
        k1 = deriv(S, E, R, occ)
        k2 = deriv(S + .5 * dt * k1[0], E + .5 * dt * k1[1], R, occ)
        k3 = deriv(S + .5 * dt * k2[0], E + .5 * dt * k2[1], R, occ)
        k4 = deriv(S + dt * k3[0], E + dt * k3[1], R, occ)
        S = S + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        E = E + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        L = L + dt / 6 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
    return dict(S_end=S, E_end=E, logN_end=L, S0=S0, E0=E0, traj=traj)


def inhibition(theta: dict, egfr_scale: float, t: float,
               egfri: bool = False, dt: float = 0.05) -> np.ndarray:
    veh = simulate(theta, egfr_scale, vem=False, egfri=egfri, t_end=t, dt=dt)["logN_end"]
    dru = simulate(theta, egfr_scale, vem=True, egfri=egfri, t_end=t, dt=dt)["logN_end"]
    return 1.0 - np.exp(np.clip(dru - veh, -700, 700))


def mismatch_gap(theta: dict, t: float | None = None, dt: float = 0.05) -> dict:
    t = DECISION["T_readout_h"] if t is None else t
    Ec = inhibition(theta, D3_FIXED["egfr_cellline"], t, dt=dt)
    Et = inhibition(theta, D3_FIXED["egfr_tissue"], t, dt=dt)
    return dict(E_cellline=Ec, E_tissue=Et, gap_pp=(Ec - Et) * 100.0)


def perk_profile(theta: dict, egfr_scale: float, times, dt: float = 0.05) -> dict:
    """pERK 相对未处理基线的轨迹——实验上就是 WB / MSD 的时间序列。"""
    r = simulate(theta, egfr_scale, vem=True, t_end=max(times), dt=dt,
                 record=tuple(float(t) for t in times))
    base = r["E0"]
    return {t: r["traj"][float(t)]["E"] / base for t in times}


# ----------------------------------------------------------------------------
# 雅可比与特征值：回答第 18 行"是单调恢复还是阻尼振荡"
# ----------------------------------------------------------------------------


def jacobian_eigs(theta: dict, egfr_scale: float, vem: bool = True) -> dict:
    """在给药后的稳态处算雅可比特征值。

    2×2 系统：迹恒为负、行列式恒为正（负反馈），所以不会失稳；
    但判别式可以为负 —— 此时恢复过程是**阻尼振荡**，
    单个时间点的 pERK 无法区分"压住了"和"正好处在波谷"。
    """
    n = max(int(np.size(v)) for v in theta.values())
    p = _arr(theta, n)
    R, occ = _rates(p, egfr_scale, vem, False)
    ks, kds, Kf, nf = p["k_s"], p["kd_s"], p["K_fb"], p["n_fb"]
    ke, kde, vc = D3_FIXED["k_e"], D3_FIXED["kd_e"], p["v_craf"]
    S, E = steady_state(ks, R, kds, Kf, nf, ke, kde, p["v_braf"], vc,
                        D3_FIXED["B0"], occ)
    _, E_untreated = steady_state(ks, R, kds, Kf, nf, ke, kde, p["v_braf"], vc,
                                  D3_FIXED["B0"], 0.0)

    x = np.power(np.maximum(E, 1e-12) / Kf, nf)
    fb = 1.0 / (1.0 + x)
    dfb = -nf * x / (np.maximum(E, 1e-12) * np.square(1.0 + x))

    J11 = -ks * R * fb - kds
    J12 = ks * R * (1.0 - S) * dfb
    J21 = ke * vc
    J22 = np.full(n, -kde)

    tr = J11 + J22
    det = J11 * J22 - J12 * J21
    disc = tr * tr - 4.0 * det
    osc = disc < 0
    sq = np.sqrt(np.maximum(disc, 0.0))
    # 实根时主导的是**慢**的那个 (tr+√disc)/2；只有复根时 Re 才等于 tr/2。
    re = np.where(osc, tr / 2.0, (tr + sq) / 2.0)
    re_fast = np.where(osc, tr / 2.0, (tr - sq) / 2.0)
    im = np.where(osc, np.sqrt(np.maximum(-disc, 0.0)) / 2.0, 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        period = np.where(osc, 2.0 * np.pi / np.maximum(im, 1e-12), np.inf)
        tau = -1.0 / np.where(re < 0, re, -1e-12)
    return dict(trace=tr, det=det, disc=disc, oscillatory=osc,
                re=re, re_fast=re_fast, im=im, period_h=period, relax_h=tau,
                timescale_sep=np.abs(re_fast / np.where(re != 0, re, 1e-12)),
                S_ss=S, E_ss=E, E_ss_rel=E / E_untreated)


def steady_state_curve(theta: dict, egfr_grid: np.ndarray, vem: bool = True):
    """稳态 ERK 随 EGFR 供给的连续化曲线（找阈值穿越点）。"""
    p = _arr(theta, 1)
    out = []
    for g in egfr_grid:
        R, occ = _rates(p, float(g), vem, False)
        _, E = steady_state(p["k_s"], R, p["kd_s"], p["K_fb"], p["n_fb"],
                            D3_FIXED["k_e"], D3_FIXED["kd_e"], p["v_braf"],
                            p["v_craf"], D3_FIXED["B0"], occ)
        out.append(float(np.ravel(E)[0]))
    return np.array(out)
