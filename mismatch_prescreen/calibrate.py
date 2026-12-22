"""标定：把名义参数钉在**可观测、可证伪**的量上，而不是钉在想要的结论上。

D1（HCC827/HGF–MET）
    锚点来自原表《减组核算》自带的示意值：E_细胞系 = 0.75、E_组织 = 0.20。
    自由参数 S50、c_met_akt。拟合后 72 h 落差 55.0 pp，与该表一致。
    可证伪推论：HGF 应使 pAKT 升到未处理基线的约 3.7 倍。

D3（RKO/维莫非尼）
    原表没有给这一条的示意值，所以**不设药效目标**，改为锚定在
    负反馈文献里真正会测的量上：
      · 组织情境下晚期 pERK 恢复到未处理基线的 60%（反馈解除后的反弹）
      · 细胞系情境（血清贫乏、EGFR 支持弱）下晚期 pERK 停在约 15%
      · 增殖的 ERK 阈值 Ec50 取未处理基线 ERK 的 40%
    自由参数只有 v_craf（由第一条锚点解出），Ec50 由第三条直接给定。
    药效落差是**算出来的结果**，不是拟合目标 —— 这一点很重要：
    如果去拟合落差，就没法再用落差去支持任何结论。

运行：python3 -m mismatch_prescreen.calibrate
"""

from __future__ import annotations

import numpy as np

from . import model_bypass as MB
from . import model_feedback as MF
from .params import D1_PRIORS, D3_FIXED, D3_PRIORS, nominal

D1_ANCHOR = (0.75, 0.20)          # 来自原表《减组核算》
# D3 的两个锚点就是**同一条 pERK 时间曲线上的两个点**（组织情境、加维莫非尼）：
D3_ANCHOR_EARLY = 0.20            # 1 h  pERK/基线 —— 反馈还没解除，反映 BRAF 的份额
D3_ANCHOR_LATE = 0.60             # 72 h pERK/基线 —— 反馈解除后的反弹平台
D3_EC50_FRACTION = 0.40           # 增殖阈值取未处理基线 ERK 的比例（给定，不拟合）
#
# 只用一个锚点会退化：晚期比值 0.60 在 v_craf 很大时也成立，但那意味着
# CRAF 压倒 BRAF —— 与 RKO 是 BRAF V600E 系矛盾。早期点把 BRAF 的份额钉住，
# 两个点一起才定出唯一的 (v_craf, K_fb)。


def _scalar(d):
    return {k: np.array([v]) for k, v in d.items()}


def calibrate_d1(verbose=True):
    from scipy.optimize import least_squares
    base = nominal(D1_PRIORS)

    def resid(lx):
        th = _scalar(base)
        th["S50"] = np.array([np.exp(lx[0])])
        th["c_met_akt"] = np.array([np.exp(lx[1])])
        r = MB.mismatch_gap(th)
        return [r["E_cellline"][0] - D1_ANCHOR[0], r["E_tissue"][0] - D1_ANCHOR[1]]

    sol = least_squares(resid, np.log([0.42, 1.25]), xtol=1e-12, ftol=1e-12)
    S50, c_met = np.exp(sol.x)
    th = _scalar(base); th["S50"] = np.array([S50]); th["c_met_akt"] = np.array([c_met])
    r = MB.mismatch_gap(th)
    # 可证伪推论：HGF 把 pAKT 抬到基线的几倍
    base_akt = MB.simulate(th, 0.0, drug=False, t_end=24.0)["A_end"][0]
    hgf_akt = MB.simulate(th, 1.0, drug=False, t_end=24.0)["A_end"][0]
    out = dict(S50=float(S50), c_met_akt=float(c_met),
               E_cellline=float(r["E_cellline"][0]), E_tissue=float(r["E_tissue"][0]),
               gap_pp=float(r["gap_pp"][0]),
               pAKT_fold_by_HGF=float(hgf_akt / base_akt),
               max_resid=float(np.max(np.abs(sol.fun))))
    if verbose:
        print("D1  S50=%.4f  c_met_akt=%.4f   E %.3f/%.3f  落差 %.1f pp  "
              "(残差 %.1e)" % (out["S50"], out["c_met_akt"], out["E_cellline"],
                              out["E_tissue"], out["gap_pp"], out["max_resid"]))
        print("    可证伪推论：HGF 使 pAKT 升到未处理基线的 %.2f 倍"
              % out["pAKT_fold_by_HGF"])
    return out


def _d3_perk(vc, kfb, base, scale, times=(1.0, 72.0)):
    """给定 (v_craf, K_fb)，返回组织情境下 pERK/未处理基线 的若干时间点。"""
    th = _scalar(base)
    th["v_craf"] = np.array([float(vc)])
    th["K_fb"] = np.array([float(kfb)])
    pr = MF.perk_profile(th, scale, list(times), dt=0.02)
    return [float(pr[t][0]) for t in times], th


def calibrate_d3(verbose=True):
    from scipy.optimize import least_squares
    base = nominal(D3_PRIORS)
    tis, cel = D3_FIXED["egfr_tissue"], D3_FIXED["egfr_cellline"]

    def resid(lx):
        (e1, e72), _ = _d3_perk(np.exp(lx[0]), np.exp(lx[1]), base, tis)
        return [e1 - D3_ANCHOR_EARLY, e72 - D3_ANCHOR_LATE]

    best = None
    for vc0 in (0.5, 1.5, 4.0):
        for kf0 in (0.3, 0.8, 2.0):
            try:
                sol = least_squares(resid, np.log([vc0, kf0]),
                                    xtol=1e-12, ftol=1e-12)
            except Exception:
                continue
            c = float(np.sum(np.asarray(sol.fun) ** 2))
            if best is None or c < best[0]:
                best = (c, np.exp(sol.x))
    cost, (vc, kfb) = best

    # Ec50 = 未处理基线 ERK 的固定比例（给定，不拟合）
    th = _scalar(base)
    th["v_craf"] = np.array([vc]); th["K_fb"] = np.array([kfb])
    R, _ = MF._rates(MF._arr(th, 1), tis, False, False)
    _, E0 = MF.steady_state(th["k_s"], R, th["kd_s"], th["K_fb"], th["n_fb"],
                            D3_FIXED["k_e"], D3_FIXED["kd_e"], th["v_braf"],
                            th["v_craf"], D3_FIXED["B0"], 0.0)
    ec50 = float(np.ravel(E0)[0] * D3_EC50_FRACTION)
    th["Ec50"] = np.array([ec50])

    (e1_t, e72_t), _ = _d3_perk(vc, kfb, base, tis)
    (e1_c, e72_c), _ = _d3_perk(vc, kfb, base, cel)
    # BRAF 在基线 ERK 中的份额（可用 siRNA BRAF 或 1 h 抑制直接核对）
    S0, _ = MF.steady_state(th["k_s"], R, th["kd_s"], th["K_fb"], th["n_fb"],
                            D3_FIXED["k_e"], D3_FIXED["kd_e"], th["v_braf"],
                            th["v_craf"], D3_FIXED["B0"], 0.0)
    braf_share = float(th["v_braf"][0] * D3_FIXED["B0"] / np.ravel(E0)[0])
    r = MF.mismatch_gap(th)
    out = dict(v_craf=float(vc), K_fb=float(kfb), Ec50=ec50, fit_cost=cost,
               perk_1h_tissue=e1_t, perk_72h_tissue=e72_t,
               perk_1h_cellline=e1_c, perk_72h_cellline=e72_c,
               braf_share_baseline=braf_share,
               E_cellline=float(r["E_cellline"][0]),
               E_tissue=float(r["E_tissue"][0]),
               gap_pp=float(r["gap_pp"][0]))
    if verbose:
        print("D3  v_craf=%.4f  K_fb=%.4f  Ec50=%.4f  (拟合残差平方和 %.2e)"
              % (vc, kfb, ec50, cost))
        print("    锚点 pERK/基线  组织 1h %.3f（目标 %.2f）· 72h %.3f（目标 %.2f）"
              % (e1_t, D3_ANCHOR_EARLY, e72_t, D3_ANCHOR_LATE))
        print("    细胞系情境       1h %.3f · 72h %.3f" % (e1_c, e72_c))
        print("    可证伪推论：基线 ERK 中 BRAF 占 %.0f%%（siRNA BRAF 可直接核对）"
              % (braf_share * 100))
        print("    **算出来的**药效：E %.3f/%.3f  落差 %.1f pp"
              % (out["E_cellline"], out["E_tissue"], out["gap_pp"]))
    return out


if __name__ == "__main__":
    calibrate_d1()
    print()
    calibrate_d3()
