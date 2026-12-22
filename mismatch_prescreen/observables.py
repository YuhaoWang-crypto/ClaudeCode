"""每条 demo 里"实验上真能测到"的量，以及它们在模型里怎么算。

分两类：

**直接观测** —— 参数本身就是可测的（先验表里 provenance='measure' 的那些）。
这一类对所有十四条自动可用，quantity 直接写参数名。

**派生观测** —— 模型的输出，实验上测得到，但不是任何单个参数：
pERK 时间曲线、核内药量、H3K27me3 剩余、牵引力、合并 OR ……
**这一类才是标定真正的力量所在**：一条曲线能同时约束好几个参数，
而且能把模型本身证伪（见 calibrate.prior_predictive_check）。

每个函数签名统一为 fn(p: dict) -> float，p 是一个完整的参数字典。
"""

from __future__ import annotations

import numpy as np

from . import (model_bypass, model_clutch, model_cohort, model_feedback,
               model_partition, model_redundancy, model_spatial)
from . import params as P


def _f(x) -> float:
    return float(np.asarray(x).ravel()[0])


# ------------------------------------------------------------- D1 ----------


def _d1(p):
    def perk_at(h):
        return lambda q: _f(model_bypass.simulate(
            {k: np.array([v]) for k, v in q.items()}, t_end=h)["E_rel"])
    out = {}
    try:
        out["gap_72h_pp"] = lambda q: _f(model_bypass.mismatch_gap(
            {k: np.array([v]) for k, v in q.items()})["gap_pp"])
        out["inhibition_cellline_72h"] = lambda q: _f(model_bypass.mismatch_gap(
            {k: np.array([v]) for k, v in q.items()})["E_cellline"])
        out["inhibition_tissue_72h"] = lambda q: _f(model_bypass.mismatch_gap(
            {k: np.array([v]) for k, v in q.items()})["E_tissue"])
    except Exception:                                    # noqa: BLE001
        pass
    return out


# ------------------------------------------------------------- D3 ----------


def _d3(p):
    def perk(h, which):
        def f(q):
            th = {k: np.array([v]) for k, v in q.items()}
            sc = model_feedback.scenario(th, which) if hasattr(
                model_feedback, "scenario") else th
            return _f(model_feedback.perk_profile(th, sc, [h])[h])
        return f
    out = {}
    try:
        g = lambda q: model_feedback.mismatch_gap(
            {k: np.array([v]) for k, v in q.items()})
        out["gap_pp"] = lambda q: _f(g(q)["gap_pp"])
        out["inhibition_cellline"] = lambda q: _f(g(q)["E_cellline"])
        out["inhibition_tissue"] = lambda q: _f(g(q)["E_tissue"])
    except Exception:                                    # noqa: BLE001
        pass
    return out


# ------------------------------------------------------------- D7 ----------


def _d7(p):
    out = {}
    try:
        out["penetration_depth_um"] = lambda q: _f(
            model_spatial.penetration_depth(q, q.get("R_um", 300.0)))
        out["thiele"] = lambda q: _f(model_spatial.thiele(q, q.get("R_um", 300.0)))
    except Exception:                                    # noqa: BLE001
        pass
    return out


# ------------------------------------------------------------- D11 ---------


def _d11_ss(q, which, dose):
    p = model_partition.scenario(dict(q), which)
    return model_partition.steady_state(p, dose)


def _d11(_p):
    D = P.D11_DECISION["dose_uM"]
    return {
        # 整细胞药量 / 培养液药量 —— LC-MS/MS 或荧光定量，最常做的那个
        "cell_accum_cellline": lambda q: _f(_d11_ss(q, "cellline", D)["cell_accum"]),
        "cell_accum_tissue": lambda q: _f(_d11_ss(q, "tissue", D)["cell_accum"]),
        "cell_accum_ratio": lambda q: _f(
            _d11_ss(q, "cellline", D)["cell_accum"]
            / max(_d11_ss(q, "tissue", D)["cell_accum"], 1e-12)),
        # 核内结合药量 —— 需要分级分离或共聚焦定量，贵但直接
        "nuclear_bound_cellline": lambda q: _f(_d11_ss(q, "cellline", D)["B_n"]),
        "nuclear_bound_ratio": lambda q: _f(
            _d11_ss(q, "cellline", D)["B_n"]
            / max(_d11_ss(q, "tissue", D)["B_n"], 1e-12)),
        # 溶酶体占比 —— LysoTracker 共定位
        "lyso_fraction_cellline": lambda q: _lyso_frac(q, "cellline", D),
        "gap_pp": lambda q: model_partition.gap(dict(q), D)["gap_pp"],
        "inhibition_cellline": lambda q: model_partition.gap(dict(q), D)["E_cellline"],
        "inhibition_tissue": lambda q: model_partition.gap(dict(q), D)["E_tissue"],
    }


def _lyso_frac(q, which, dose):
    p = model_partition.scenario(dict(q), which)
    s = model_partition.steady_state(p, dose)
    tot = (p["V_cyt"] * s["D_c"] + p["V_nuc"] * (s["D_n_free"] + s["B_n"])
           + p["V_lyso"] * s["D_l"])
    return float(p["V_lyso"] * s["D_l"] / max(tot, 1e-12))


# ------------------------------------------------------------- D12 ---------


def _d12(_p):
    def mark(which, T=None):
        def f(q):
            p = model_redundancy.scenario(dict(q), which)
            TT = q.get("T_readout", 336.0) if T is None else T
            tr = model_redundancy.mark_trajectory(p, p["dose"], TT)
            M = tr["M"] if isinstance(tr, dict) else tr
            M = np.asarray(M, float)
            M0 = model_redundancy._steady_no_comp(p, 0.0)
            return float(M[-1] / max(M0, 1e-12))
        return f
    return {
        "mark_rel_cellline": mark("cellline"),
        "mark_rel_tissue": mark("tissue"),
        "mark_rel_cellline_72h": mark("cellline", 72.0),
        "mark_rel_tissue_72h": mark("tissue", 72.0),
        "gap_pp": lambda q: model_redundancy.gap(dict(q))["gap_pp"],
        "inhibition_cellline": lambda q: model_redundancy.gap(dict(q))["E_cellline"],
        "inhibition_tissue": lambda q: model_redundancy.gap(dict(q))["E_tissue"],
        "combo_benefit_cellline_pp": lambda q: model_redundancy.four_arms(
            dict(q), "cellline")["combo_benefit_pp"],
        "combo_benefit_tissue_pp": lambda q: model_redundancy.four_arms(
            dict(q), "tissue")["combo_benefit_pp"],
    }


# ------------------------------------------------------------- D13 ---------


def _d13(_p):
    return {
        # 牵引力显微 —— 这一条最该测的派生量
        "traction_plastic": lambda q: _f(model_clutch.traction(
            q, q["E_plastic"], q["ligand_plastic"])),
        "traction_tissue": lambda q: _f(model_clutch.traction(
            q, q["E_tissue"], q["ligand_tissue"])),
        "traction_ratio_tissue_over_plastic": lambda q: _f(
            model_clutch.traction(q, q["E_tissue"], q["ligand_tissue"])
            / np.maximum(model_clutch.traction(
                q, q["E_plastic"], q["ligand_plastic"]), 1e-12)),
        # 牵引力的峰在哪 —— 一条刚度梯度就能定，是最强的约束
        "stiffness_at_peak_traction_kPa": lambda q: float(
            model_clutch.biphasic_check(q)["E_optimal"]),
        "traction_fold_peak_over_plastic": lambda q: float(
            model_clutch.biphasic_check(q)["T_max"]
            / max(_f(model_clutch.traction(q, q["E_plastic"],
                                           q["ligand_plastic"])), 1e-12)),
        # pFAK / 核 YAP —— WB 或 IF，便宜
        "pFAK_plastic": lambda q: _f(model_clutch.pFAK(
            q, q["E_plastic"], q["ligand_plastic"])),
        "pFAK_tissue": lambda q: _f(model_clutch.pFAK(
            q, q["E_tissue"], q["ligand_tissue"])),
        "yap_nuclear_plastic": lambda q: _f(model_clutch.yap_nuclear(
            q, q["E_plastic"], q["ligand_plastic"])),
        "yap_nuclear_tissue": lambda q: _f(model_clutch.yap_nuclear(
            q, q["E_tissue"], q["ligand_tissue"])),
        # 记忆：换基底后核 YAP 的时间曲线 —— 直接定 tau_mem
        "yap_48h_after_replating": lambda q: float(
            model_clutch.memory_trajectory(
                q, [(q["E_plastic"], q["ligand_plastic"], q["T_expand"]),
                    (q["E_tissue"], q["ligand_tissue"], 48.0)])["M_final"]),
        "history_artifact_48h_pp": lambda q: float(
            model_clutch.history_pair(q, 48.0)["history_artifact_pp"]),
        "doublings_tissue_72h": lambda q: float(
            model_clutch.control_growth_penalty(q)["doublings_tissue"]),
        "gap_pp": lambda q: model_clutch.gap(dict(q))["gap_pp"],
        "inhibition_cellline": lambda q: model_clutch.gap(dict(q))["E_cellline"],
        "inhibition_tissue": lambda q: model_clutch.gap(dict(q))["E_tissue"],
    }


# ------------------------------------------------------------- D14 ---------


def _d14(_p):
    def _run(q, fn, reps=40):
        rng = np.random.default_rng(777)
        out = []
        for _ in range(reps):
            out.append(fn(model_cohort.simulate_cohort(dict(q), rng)))
        return float(np.median(out))
    return {
        "pooled_or": lambda q: _run(q, model_cohort.pooled_or),
        "stratified_or": lambda q: _run(q, model_cohort.stratified_or),
        "loco_agreement": lambda q: _run(
            q, lambda co: model_cohort.leave_one_center_out(co)["agreement"]),
        "frac_centers_or_above_1": lambda q: _run(
            q, lambda co: float((model_cohort.per_center_or(co) > 1).mean())),
        # 这三个在既有数据里直接查得到，不用新做实验
        "center_sd_outcome": lambda q: float(q["center_sd_outcome"]),
        "center_sd_exposure": lambda q: float(q["center_sd_exposure"]),
        "prevalence": lambda q: float(q["prevalence"]),
    }


DERIVED = {"D1": _d1, "D3": _d3, "D7": _d7, "D11": _d11, "D12": _d12,
           "D13": _d13, "D14": _d14}

PRIORS = {f"D{i}": getattr(P, f"D{i}_PRIORS", None) for i in range(1, 15)}
FIXED = {f"D{i}": getattr(P, f"D{i}_FIXED", {}) or {} for i in range(1, 15)}
SCENARIO = {f"D{i}": getattr(P, f"D{i}_SCENARIO", {}) or {} for i in range(1, 15)}


def observables_for(demo: str, p: dict) -> dict:
    """某条 demo 的全部可观测量：派生的 + 每个 provenance='measure' 的参数。"""
    demo = demo.upper()
    out = {}
    if demo in DERIVED:
        try:
            out.update(DERIVED[demo](p))
        except Exception:                                # noqa: BLE001
            pass
    pri = PRIORS.get(demo) or {}
    for k, spec in pri.items():
        if spec.get("provenance") in ("measure", "calibrate"):
            fn = (lambda kk: (lambda q: float(q[kk])))(k)
            if k in out:
                # 参数名和派生量撞车过一次（D13 的 E_tissue 既是刚度参数
                # 又曾是"组织相对抑制率"），静默覆盖会毁掉整次标定。
                out[f"param:{k}"] = fn
            else:
                out[k] = fn
    return out


def full_params(demo: str, theta: dict, i: int) -> dict:
    """从向量化的先验样本里取第 i 行，补齐固定量与情境量。"""
    demo = demo.upper()
    p = dict(FIXED.get(demo, {}))
    p.update(SCENARIO.get(demo, {}))
    for k, v in theta.items():
        p[k] = float(np.atleast_1d(v)[i]) if np.ndim(v) else float(v)
    return p


def predict_all(demo: str, theta: dict, quantities: list,
                n: int = None) -> dict:
    """对每个先验样本，算出所有要用到的可观测量。"""
    demo = demo.upper()
    keys = list(theta.keys())
    n = len(np.atleast_1d(theta[keys[0]])) if n is None else n
    preds = {q: np.full(n, np.nan) for q in quantities}
    for i in range(n):
        p = full_params(demo, theta, i)
        obs = observables_for(demo, p)
        for q in quantities:
            fn = obs.get(q)
            if fn is None:
                continue
            try:
                preds[q][i] = float(fn(p))
            except Exception:                            # noqa: BLE001
                pass
    return preds


# ============================================================================
# 向量化预测器：标定要跑几万次模型，逐粒子的 Python 循环撑不住
# ============================================================================
# 第一次恢复检验里，SMC 每阶段要 1200 粒子 × 3 次移动 × 全部可观测量，
# 其中 stiffness_at_peak_traction 一项就是 400 次牵引力求解。逐粒子算
# 三个阶段跑了十分钟。下面把 D13 整条链路按粒子维向量化。
#
# 两个要点：
#   1. 不动点迭代 120 步即可（相对误差 3e-11，见提交记录里的收敛测试）
#   2. 记忆变量用**与逐点版完全相同**的离散形式 M_n = T + (M_0−T)(1−dt/tau)^n，
#      而不是解析的 exp(−t/tau) —— 后者和逐点版差 0.75%，会让两条路径对不上

_ITERS_VEC = 120


def _clutch_vec(p: dict, E):
    """按粒子维向量化的离合器稳态。p 的每个值是长 n 的数组或标量。"""
    E = np.asarray(E, float)
    ks = np.asarray(p["k_sub_coef"]) * E
    N = np.asarray(p["n_clutch"])
    n_eng = np.maximum(N * 0.5, p["n_eng_min"]) * np.ones_like(E)
    T = np.zeros_like(E)
    for _ in range(_ITERS_VEC):
        v = np.asarray(p["v_max"]) / (1.0 + T / np.asarray(p["F_stall"]))
        keff = np.asarray(p["k_c"]) * ks / (n_eng * np.asarray(p["k_c"]) + ks)
        r = np.maximum(keff * v, 1e-12)
        Fb = np.asarray(p["F_b0"]) * np.log1p(r * np.asarray(p["tau_0"])
                                              / np.asarray(p["F_b0"]))
        tb = Fb / r
        frac = tb / (tb + 1.0 / np.asarray(p["k_on"]))
        nn = np.maximum(N * frac, p["n_eng_min"])
        n_eng = 0.6 * n_eng + 0.4 * nn
        T = 0.6 * T + 0.4 * (nn * Fb)
    return T


def _trac_vec(p, E, lig):
    lig = np.asarray(lig, float)
    return _clutch_vec(p, E) * (lig / (np.asarray(p["K_lig"]) + lig))


def _hill_vec(x, K, h):
    a = np.power(np.maximum(x, 0.0), h)
    return a / (np.power(K, h) + a)


def _grow_vec(p, E, lig, drug, M):
    raf = 1.0 / (1.0 + drug / np.asarray(p["IC50_raf"]))
    f = _hill_vec(_trac_vec(p, E, lig), p["T_fak"], p["h_fak"])
    m = f if M is None else M
    raw = raf + np.asarray(p["w_fak"]) * f + np.asarray(p["w_mem"]) * m
    a = raw / (1.0 + raw / np.asarray(p["E_max_erk"]))
    return np.asarray(p["g_max"]) * _hill_vec(a, p["A_star"], p["h_growth"])


def _inh_vec(p, E, lig, M):
    g0 = _grow_vec(p, E, lig, 0.0, M)
    g1 = _grow_vec(p, E, lig, np.asarray(p["dose"]), M)
    return np.where(g0 <= 1e-9, 0.0, np.maximum(0.0, 1.0 - g1 / g0))


def predict_d13_vec(theta: dict) -> dict:
    """D13 的全部可观测量，一次算完所有粒子。"""
    n = len(np.atleast_1d(next(iter(theta.values()))))
    p = {k: np.full(n, v) for k, v in {**FIXED["D13"], **SCENARIO["D13"]}.items()}
    p.update({k: np.asarray(v, float) * np.ones(n) for k, v in theta.items()})

    Ep, Lp = p["E_plastic"], p["ligand_plastic"]
    Et, Lt = p["E_tissue"], p["ligand_tissue"]
    Tp, Tt = _trac_vec(p, Ep, Lp), _trac_vec(p, Et, Lt)

    yap = lambda E, l: _hill_vec(_trac_vec(p, E, l), p["T_yap"], p["h_yap"])
    yp, yt = yap(Ep, Lp), yap(Et, Lt)

    # 记忆：与逐点版同一个离散形式
    dt = 0.5
    def M_after(T_h):
        steps = np.maximum(np.round(T_h / dt), 1).astype(int)
        decay = np.power(1.0 - dt / p["tau_mem"], steps)
        return yt + (yp - yt) * decay
    M_t = M_after(p["T_adapt"])

    Ea = _inh_vec(p, Ep, Lp, yp)
    Eb = _inh_vec(p, Et, Lt, M_t)

    # 牵引力峰值位置：粒子 × 刚度网格
    G = np.geomspace(p["E_scan_lo"][0], p["E_scan_hi"][0], 400)
    TT = _trac_vec({k: (v[:, None] if np.ndim(v) else v) for k, v in p.items()},
                   G[None, :], Lt[:, None])
    i = np.argmax(TT, axis=1)
    Tmax = TT[np.arange(n), i]

    ln2 = np.log(2.0)
    g0p = _grow_vec(p, Ep, Lp, 0.0, yp)
    g0t = _grow_vec(p, Et, Lt, 0.0, M_t)

    # 历史假差异：塑料扩增 vs 软基底扩增，同终末基底同时刻
    M_soft = yt
    art = 100.0 * (_inh_vec(p, Et, Lt, M_soft) - _inh_vec(p, Et, Lt, M_t))

    return {
        "traction_plastic": Tp, "traction_tissue": Tt,
        "traction_ratio_tissue_over_plastic": Tt / np.maximum(Tp, 1e-12),
        "stiffness_at_peak_traction_kPa": G[i],
        "traction_fold_peak_over_plastic": Tmax / np.maximum(Tp, 1e-12),
        "pFAK_plastic": _hill_vec(Tp, p["T_fak"], p["h_fak"]),
        "pFAK_tissue": _hill_vec(Tt, p["T_fak"], p["h_fak"]),
        "yap_nuclear_plastic": yp, "yap_nuclear_tissue": yt,
        "yap_48h_after_replating": M_after(np.full(n, 48.0)),
        "history_artifact_48h_pp": art,
        # 与逐点版 control_growth_penalty 一致：M=None（平衡态约定）
        "doublings_tissue_72h": (_grow_vec(p, Et, Lt, 0.0, None)
                                 * p["T_readout_h"] / ln2),
        "doublings_plastic_72h": (_grow_vec(p, Ep, Lp, 0.0, None)
                                  * p["T_readout_h"] / ln2),
        # 实际跑法：对照也带着塑料记忆
        "doublings_tissue_72h_as_run": g0t * p["T_readout_h"] / ln2,
        "doublings_plastic_72h_as_run": g0p * p["T_readout_h"] / ln2,
        "gap_pp": 100.0 * (Ea - Eb),
        "inhibition_cellline": Ea, "inhibition_tissue": Eb,
    }


VECTORIZED = {"D13": predict_d13_vec}


def predict_fast(demo: str, theta: dict, quantities: list) -> dict:
    """有向量化版就用向量化版，否则退回逐粒子循环。"""
    demo = demo.upper()
    if demo in VECTORIZED:
        allp = VECTORIZED[demo](theta)
        n = len(np.atleast_1d(next(iter(theta.values()))))
        for k, v in theta.items():                 # 参数本身也可以是观测
            allp.setdefault(k, np.asarray(v, float) * np.ones(n))
            allp.setdefault(f"param:{k}", np.asarray(v, float) * np.ones(n))
        return {q: allp.get(q, np.full(n, np.nan)) for q in quantities}
    return predict_all(demo, theta, quantities)
