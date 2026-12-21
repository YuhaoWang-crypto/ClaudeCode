"""Demo 3 主程序：RKO / 维莫非尼 / 负反馈解除（机制 01 + 18）。"""

from __future__ import annotations

import json
import pathlib

import numpy as np
from scipy.optimize import brentq

from . import model_feedback as MF
from . import sensitivity as SA
from .params import D3_FIXED, D3_PRIORS, DECISION, nominal

N_MC = 8000
N_SALTELLI = 1024
RESULTS = pathlib.Path(__file__).resolve().parent.parent / "results"
DT = 0.1


def _gap(theta, t=None):
    return MF.mismatch_gap(theta, t, dt=DT)["gap_pp"]


def run_probability(seed=0):
    theta = SA.prior_sample(D3_PRIORS, N_MC, seed=seed)
    r72 = MF.mismatch_gap(theta, DECISION["T_readout_h"], dt=DT)
    r24 = MF.mismatch_gap(theta, DECISION["T_early_h"], dt=DT)
    mism = r72["gap_pp"] > DECISION["DELTA_STAR_pp"]
    q = lambda a: [float(np.percentile(a, p)) for p in (5, 25, 50, 75, 95)]
    p = float(mism.mean())
    out = dict(
        n_mc=N_MC, delta_star_pp=DECISION["DELTA_STAR_pp"],
        p_mismatch=p,
        p_mismatch_ci95=[p - 1.96 * np.sqrt(p * (1 - p) / N_MC),
                         p + 1.96 * np.sqrt(p * (1 - p) / N_MC)],
        gap_pp_quantiles=q(r72["gap_pp"]),
        E_cellline_quantiles=q(r72["E_cellline"]),
        E_tissue_quantiles=q(r72["E_tissue"]),
        gap_pp_24h_quantiles=q(r24["gap_pp"]),
        p_mismatch_24h=float((r24["gap_pp"] > DECISION["DELTA_STAR_pp"]).mean()),
    )
    h, e = np.histogram(r72["gap_pp"], bins=60, range=(-20, 100))
    out["gap_hist"] = dict(counts=h.tolist(), edges=e.tolist())
    return out, theta, mism


def run_ranking(theta, mism):
    keys, A, B, ABs = SA.saltelli_matrices(D3_PRIORS, N_SALTELLI, seed=31)
    blocks = [A, B] + ABs
    big = {k: np.concatenate([b[k] for b in blocks]) for k in keys}
    g = _gap(big)
    n = N_SALTELLI
    sp = [g[i * n:(i + 1) * n] for i in range(len(blocks))]
    s_cont = SA.sobol_indices(sp[0], sp[1], sp[2:], keys)
    ind = lambda y: (y > DECISION["DELTA_STAR_pp"]).astype(float)
    s_dec = SA.sobol_indices(ind(sp[0]), ind(sp[1]), [ind(y) for y in sp[2:]], keys)
    ev = SA.evppi(theta, mism, D3_PRIORS,
                  DECISION["cost_keep_arm"], DECISION["cost_missed"])
    rows = [dict(key=k, label=D3_PRIORS[k]["label"],
                 provenance=D3_PRIORS[k]["provenance"],
                 assay=D3_PRIORS[k]["assay"], unit=D3_PRIORS[k]["unit"],
                 S1_gap=s_cont[k]["S1"], ST_gap=s_cont[k]["ST"],
                 S1_decision=s_dec[k]["S1"], ST_decision=s_dec[k]["ST"],
                 evppi_groups=ev[k]["evppi_groups"],
                 net_groups=ev[k]["net_groups"],
                 p_mis_range=[ev[k]["p_mis_lo"], ev[k]["p_mis_hi"]])
            for k in keys]
    rows.sort(key=lambda r: -r["ST_decision"])
    return dict(n_saltelli=N_SALTELLI, n_model_evals=(len(keys) + 2) * N_SALTELLI,
                decision=ev["_meta"], rows=rows)


def run_tipping():
    nom = nominal(D3_PRIORS)
    tgt = DECISION["DELTA_STAR_pp"]
    tips = {}
    for k in D3_PRIORS:
        t = SA.tipping_point(_gap, nom, k, tgt, spec=D3_PRIORS[k])
        t.update(label=D3_PRIORS[k]["label"], unit=D3_PRIORS[k]["unit"],
                 provenance=D3_PRIORS[k]["provenance"])
        tips[k] = t
    xs, ys, Z = SA.boundary_grid(_gap, nom, "R_egfr", "K_fb",
                                 (0.05, 20.0), (0.08, 3.0), nx=40, ny=40)
    return dict(target_pp=tgt, nominal=nom, points=tips,
                boundary=dict(r_egfr=xs.tolist(), k_fb=ys.tolist(),
                              gap_pp=Z.tolist()))


def run_dynamics(seed=4):
    """机制 18：恢复是单调的还是阻尼振荡的？采样要多密？"""
    theta = SA.prior_sample(D3_PRIORS, 20000, seed=seed)
    out = {}
    for name, scale in (("cellline", D3_FIXED["egfr_cellline"]),
                        ("tissue", D3_FIXED["egfr_tissue"])):
        e = MF.jacobian_eigs(theta, scale, vem=True)
        a = -(e["trace"] + D3_FIXED["kd_e"])        # = ks·R·fb + kd_s
        b_abs = np.abs(e["det"] - a * D3_FIXED["kd_e"])
        need = (a - D3_FIXED["kd_e"]) ** 2 / 4.0    # 出现振荡所需的 |b|
        kde_needed = a + 2.0 * np.sqrt(np.maximum(b_abs, 0.0))
        q = lambda x: [float(np.percentile(x, p)) for p in (5, 50, 95)]
        out[name] = dict(
            oscillatory_fraction=float(e["oscillatory"].mean()),
            relax_h=q(e["relax_h"]),
            timescale_separation=q(e["timescale_sep"]),
            gain_fold_for_oscillation=q(need / np.maximum(b_abs, 1e-12)),
            erk_turnover_slowdown_for_oscillation=q(
                D3_FIXED["kd_e"] / np.maximum(kde_needed, 1e-12)),
            erk_halflife_now_min=float(np.log(2) / D3_FIXED["kd_e"] * 60),
        )
    # 采样建议：覆盖 exp(-t/τ) 的形状
    tau = out["tissue"]["relax_h"][1]
    out["sampling"] = dict(
        tau_median_h=tau,
        suggested_timepoints_h=[0, round(tau / 2, 1), round(tau, 1),
                                round(2 * tau, 1), round(4 * tau, 1), 24, 72],
        note="单调恢复，不需要密采样；但**必须**有一个 ≥4τ 的晚期点，"
             "否则读不到反弹平台",
    )
    return out


def run_consequence(seed=7):
    nom = nominal(D3_PRIORS)
    th1 = {k: np.array([v]) for k, v in nom.items()}

    # (a) 决策随读出时间翻转的临界时间 t*
    times = [3, 6, 9, 12, 18, 24, 36, 48, 60, 72, 96]
    curve = []
    for t in times:
        r = MF.mismatch_gap(th1, float(t), dt=DT)
        curve.append(dict(t=t, E_cellline=float(r["E_cellline"][0]),
                          E_tissue=float(r["E_tissue"][0]),
                          gap_pp=float(r["gap_pp"][0])))
    f = lambda t: float(MF.mismatch_gap(th1, float(t), dt=DT)["gap_pp"][0]) \
        - DECISION["DELTA_STAR_pp"]
    t_star = float(brentq(f, 3.0, 72.0)) if f(3.0) * f(72.0) < 0 else None

    # (b) pERK 时间曲线：早期看着都"有效"，晚期才分开
    tp = [1, 2, 4, 8, 16, 24, 48, 72]
    perk = {}
    for name, sc in (("cellline", D3_FIXED["egfr_cellline"]),
                     ("tissue", D3_FIXED["egfr_tissue"])):
        pr = MF.perk_profile(th1, sc, tp, dt=0.02)
        perk[name] = [float(pr[t][0]) for t in tp]
    perk["times_h"] = tp
    early_supp = {k: 1 - perk[k][0] for k in ("cellline", "tissue")}

    # (c) 四组设计的预测结果（溶剂/RAFi/EGFRi/联合），这是首轮要摆的组
    arms = {}
    for name, sc in (("cellline", D3_FIXED["egfr_cellline"]),
                     ("tissue", D3_FIXED["egfr_tissue"])):
        arms[name] = dict(
            rafi=float(MF.inhibition(th1, sc, 72.0, dt=DT)[0]),
            rafi_plus_egfri=float(MF.inhibition(th1, sc, 72.0, egfri=True, dt=DT)[0]),
        )
        arms[name]["rescue_pp"] = (arms[name]["rafi_plus_egfri"]
                                   - arms[name]["rafi"]) * 100

    # (d) 同预算回测
    rng = np.random.default_rng(seed)
    pool_n, K = 300, 120
    wide = {k: dict(v) for k, v in D3_PRIORS.items()}
    wide["R_egfr"]["gsd"] = 3.0
    pool = SA.prior_sample(wide, pool_n, seed=seed + 1)
    truth = _gap(pool) > DECISION["DELTA_STAR_pp"]
    n_pos = int(truth.sum())
    ceiling = min(K, n_pos) / max(n_pos, 1)
    measured = [k for k, s in D3_PRIORS.items() if s["provenance"] == "measure"]
    calib = ["v_craf", "K_fb"]

    def score_model(known):
        th = {k: (pool[k] if k in known else np.full(pool_n, nom[k]))
              for k in D3_PRIORS}
        return _gap(th)

    def pick(sc):
        idx = np.argsort(-sc)[:K]
        sel = truth[idx]
        rec = float(sel.sum() / max(n_pos, 1))
        return dict(recall=rec, precision=float(sel.mean()),
                    missed=int(n_pos - sel.sum()),
                    norm_recall=float((rec - K / pool_n) / (ceiling - K / pool_n)))

    methods = {
        "random": (rng.random(pool_n), "随机挑选"),
        "rule_egfr": (pool["R_egfr"], "单变量规则：EGFR 供给"),
        "early_perk": (-np.array([1.0]) * 0, ""),   # 占位，下面替换
        "model_measured": (score_model(measured), "虚拟预筛（仅用可实测量）"),
        "model_calibrated": (score_model(measured + calib), "虚拟预筛（先标定 pERK 曲线）"),
        "oracle": (_gap(pool), "全知上界"),
    }
    # 早期 pERK 抑制率作为打分：这是实验室最常用的"快速读数"
    pr_pool = MF.perk_profile(pool, D3_FIXED["egfr_tissue"], [1.0], dt=0.05)
    methods["early_perk"] = (pr_pool[1.0], "早期 pERK 反弹程度（1 h 读数）")

    bt = {}
    for k, (sc, lab) in methods.items():
        r = pick(sc)
        r["label"] = lab
        bt[k] = r
    backtest = dict(n_pool=pool_n, K=K, n_positive=n_pos,
                    recall_ceiling=float(ceiling),
                    random_recall=K / pool_n, methods=bt)

    groups = dict(
        full_first_round=2 * 4 * 2,     # 4 臂 × 2 情境 × (早/晚各一次破坏性采样)
        prescreen_first_round=4 * 2,    # 只在能区分的那个时间窗摆 4 臂 × 2 情境
        note="四臂 = 溶剂 / RAFi / EGFRi / 联合；原表《首轮设计》RKO 行要求的就是这四组",
    )
    groups["reduction"] = 1 - groups["prescreen_first_round"] / groups["full_first_round"]

    return dict(time_curve=curve, t_star_h=t_star, perk=perk,
                early_suppression=early_supp, arms=arms,
                backtest=backtest, groups=groups)


def main():
    RESULTS.mkdir(exist_ok=True)
    prob, theta, mism = run_probability()
    out = dict(
        demo="D3 RKO / 维莫非尼 / 负反馈解除（机制 01+18）",
        model="两状态负反馈 ODE：ERK ⊣ 上游 RTK/RAS→CRAF；BRAF V600E 受抑后反馈解除",
        readout="相对抑制率 E = 1 - N_drug/N_vehicle（72 h）；情境变量 = EGFR 供给",
        anchors=dict(
            note="锚点是组织情境 pERK 时间曲线的 1 h 与 72 h 两点（见 calibrate.py），"
                 "药效落差是算出来的，不是拟合目标",
        ),
        probability=prob,
        ranking=run_ranking(theta, mism),
        tipping=run_tipping(),
        dynamics=run_dynamics(),
        consequence=run_consequence(),
    )
    (RESULTS / "d3.json").write_text(json.dumps(out, ensure_ascii=False, indent=1))
    return out


if __name__ == "__main__":
    r = main()
    p = r["probability"]
    c = r["consequence"]
    print(f"P(失配) = {p['p_mismatch']:.3f}  落差中位 {p['gap_pp_quantiles'][2]:.0f} pp")
    print(f"决策翻转时间 t* = {c['t_star_h']:.1f} h")
    print(f"组织情境：RAFi 单用 {c['arms']['tissue']['rafi']:.3f} → "
          f"联合 EGFRi {c['arms']['tissue']['rafi_plus_egfri']:.3f} "
          f"(+{c['arms']['tissue']['rescue_pp']:.0f} pp)")
    d = r["dynamics"]
    print(f"阻尼振荡占比：组织 {d['tissue']['oscillatory_fraction']:.3f}；"
          f"弛豫时间中位 {d['tissue']['relax_h'][1]:.1f} h")
