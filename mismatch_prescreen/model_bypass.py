"""Demo 1：EGFR 抑制 + HGF–MET 旁路的信号→增长 ODE（向量化）。

机制 02（平行通路补偿）与 25（旁分泌与基质细胞）在同一个模型里：
  02 问"能不能绕行"（受体与偶联是否足够）
  25 问"谁提供信号"（HGF 来源与浓度）
两者共用一条基线，正是原表 D1 行写的"两者可在同批次共享匹配基线"。

状态变量（相对单位，未处理稳态归一到 1）：
    A  pAKT 活性
    K  pERK 活性
    N  活细胞数

输入驱动（代数，不进状态）：
    A_egfr = 1 / (1 + gef_depth)                 受抑后残余 EGFR 活性
    A_met  = R_met * HGF/(K_hgf + HGF)           MET 活性

    dA/dt = k_akt * (c_egfr_akt*A_egfr + c_met_akt*A_met + pAKT_basal) - kd_akt*A
    dK/dt = k_erk * (c_egfr_erk*A_egfr + c_met_erk*A_met)              - kd_erk*K
    S     = w_a*A + (1-w_a)*K
    dN/dt = N * ( g_max * S^n/(S50^n + S^n) - d_base )

读出：
    E(t) = 1 - N_drug(t) / N_vehicle(t)      相对抑制率，与"减组核算"表同口径

说明：c_egfr_erk 固定为 1.0 作为 ERK 分支的标度基准（S50 吸收整体标度），
避免与 c_egfr_akt、S50 之间出现完全共线的冗余参数。
"""

from __future__ import annotations

import numpy as np

from .params import D1_FIXED, D1_PRIORS, DECISION

C_EGFR_ERK = 1.0  # ERK 分支标度基准（见模块说明）

PARAM_ORDER = list(D1_PRIORS.keys())


def _as_array(theta: dict, n: int) -> dict:
    return {k: np.broadcast_to(np.asarray(v, dtype=float), (n,)).copy()
            for k, v in theta.items()}


def simulate(theta: dict, hgf_scale: float, drug: bool,
             t_end: float = 72.0, dt: float = 0.25,
             record_times: tuple[float, ...] = ()) -> dict:
    """向量化 RK4。theta 的每个键是长度 n 的数组（或标量）。

    返回 dict：N_end、以及 record_times 上的 N、A、K 轨迹切片。
    """
    n = max(int(np.size(v)) for v in theta.values())
    p = _as_array(theta, n)

    A_egfr = 1.0 / (1.0 + p["gef_depth"]) if drug else np.ones(n)
    hgf = p["HGF"] * hgf_scale
    A_met = p["R_met"] * hgf / (p["K_hgf"] + hgf)

    drive_A = D1_FIXED["k_akt"] * (
        p["c_egfr_akt"] * A_egfr + p["c_met_akt"] * A_met + p["pAKT_basal"]
    )
    drive_K = D1_FIXED["k_erk"] * (
        C_EGFR_ERK * A_egfr + p["c_met_erk"] * A_met
    )
    kdA, kdK = D1_FIXED["kd_akt"], D1_FIXED["kd_erk"]
    w_a = p["w_a"]
    S50, nS = p["S50"], p["n_S"]
    g_max, d_base = p["g_max"], p["d_base"]

    # 初值 = 未处理稳态（药物在 t=0 加入）
    A0 = (D1_FIXED["k_akt"] * (p["c_egfr_akt"] + p["pAKT_basal"])) / kdA
    K0 = np.full(n, (D1_FIXED["k_erk"] * C_EGFR_ERK) / kdK)
    A, K = np.array(A0, dtype=float), np.array(K0, dtype=float)
    # 细胞数在对数空间积分：避免极端 g_max 下溢出/NaN，E 用差值取 exp 求得
    N = np.zeros(n)   # N 变量实际保存 ln(N/N0)

    def deriv(A, K, N):
        dA = drive_A - kdA * A
        dK = drive_K - kdK * K
        S = w_a * A + (1.0 - w_a) * K
        Sp = np.power(np.maximum(S, 1e-12), nS)
        growth = g_max * Sp / (np.power(S50, nS) + Sp) - d_base
        return dA, dK, growth

    steps = int(round(t_end / dt))
    rec_idx = {int(round(t / dt)): t for t in record_times}
    out_traj: dict[float, dict] = {}

    for i in range(steps + 1):
        if i in rec_idx:
            out_traj[rec_idx[i]] = dict(logN=N.copy(), A=A.copy(), K=K.copy())
        if i == steps:
            break
        k1 = deriv(A, K, N)
        k2 = deriv(A + 0.5 * dt * k1[0], K + 0.5 * dt * k1[1], N + 0.5 * dt * k1[2])
        k3 = deriv(A + 0.5 * dt * k2[0], K + 0.5 * dt * k2[1], N + 0.5 * dt * k2[2])
        k4 = deriv(A + dt * k3[0], K + dt * k3[1], N + dt * k3[2])
        A = A + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        K = K + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        N = N + dt / 6 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])

    return dict(logN_end=N, A_end=A, K_end=K, traj=out_traj)


def inhibition(theta: dict, hgf_scale: float, t: float) -> np.ndarray:
    """相对抑制率 E = 1 - N_drug/N_vehicle，在时间 t（同批次、同终点）。"""
    veh = simulate(theta, hgf_scale, drug=False, t_end=t)["logN_end"]
    dru = simulate(theta, hgf_scale, drug=True, t_end=t)["logN_end"]
    # E = 1 - N_drug/N_veh，在对数空间作差后取 exp，数值稳定
    return 1.0 - np.exp(np.clip(dru - veh, -700.0, 700.0))


def mismatch_gap(theta: dict, t: float | None = None) -> dict:
    """情境对比：细胞系 vs 组织背景，返回 E 与下降幅度（百分点）。"""
    t = DECISION["T_readout_h"] if t is None else t
    E_cell = inhibition(theta, hgf_scale=0.0, t=t)
    E_tiss = inhibition(theta, hgf_scale=1.0, t=t)
    return dict(
        E_cellline=E_cell,
        E_tissue=E_tiss,
        gap_pp=(E_cell - E_tiss) * 100.0,
    )


def is_mismatch(theta: dict, t: float | None = None) -> np.ndarray:
    """失配指示函数（事先锁定的判据）。"""
    return mismatch_gap(theta, t)["gap_pp"] > DECISION["DELTA_STAR_pp"]
