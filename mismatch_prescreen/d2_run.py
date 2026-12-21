"""Demo 2 主程序：二甲双胍 / 肺肿瘤 组织可达暴露（机制 29 + 10 + 30）。"""

from __future__ import annotations

import json
import pathlib

import numpy as np

from . import model_exposure as ME
from . import sensitivity as SA
from .params import D2_DECISION, D2_PRIORS, nominal

N_MC = 50000
N_SALTELLI = 65536
RESULTS = pathlib.Path(__file__).resolve().parent.parent / "results"


def run_probability(seed: int = 0):
    theta = SA.prior_sample(D2_PRIORS, N_MC, seed=seed)
    c = ME.cascade(theta)
    mism = ME.is_mismatch(theta)
    comp = ME.mismatch_components(theta)

    q = lambda a: [float(np.percentile(a, p)) for p in (5, 25, 50, 75, 95)]
    out = dict(
        n_mc=N_MC,
        rho_threshold=D2_DECISION["rho_threshold"],
        tau_min_fraction=D2_DECISION["tau_min_fraction"],
        p_mismatch=float(mism.mean()),
        p_peak_fail=float(comp["peak_fail"].mean()),
        p_duration_fail=float(comp["duration_fail"].mean()),
        rho_peak_quantiles=q(c["rho_peak"]),
        log10_rho_quantiles=q(np.log10(c["rho_peak"])),
        rho_naive_quantiles=q(c["rho_naive"]),
        time_fraction_quantiles=q(c["time_fraction"]),
        fold_needed_quantiles=q(np.clip(c["fold_needed"], 0, None)),
        c_medium_equiv_quantiles=q(c["c_medium_equiv"]),
        # 朴素口径 vs 同口径：差几个数量级
        caliber_shift_log10=float(np.median(np.log10(c["rho_peak"] / c["rho_naive"]))),
    )
    hist, edges = np.histogram(np.log10(c["rho_peak"]), bins=70, range=(-4, 3))
    out["log10_rho_hist"] = dict(counts=hist.tolist(), edges=edges.tolist())
    hist2, edges2 = np.histogram(np.log10(c["rho_naive"]), bins=70, range=(-4, 3))
    out["log10_rho_naive_hist"] = dict(counts=hist2.tolist(), edges=edges2.tolist())
    return out, theta, mism, c


def run_ranking(theta: dict, mism: np.ndarray) -> dict:
    keys, A, B, ABs = SA.saltelli_matrices(D2_PRIORS, N_SALTELLI, seed=21)
    blocks = [A, B] + ABs
    big = {k: np.concatenate([b[k] for b in blocks]) for k in keys}
    y = ME.log10_rho(big)
    ind = ME.is_mismatch(big).astype(float)
    n = N_SALTELLI
    sl = lambda v: [v[i * n:(i + 1) * n] for i in range(len(blocks))]
    ya = sl(y)
    ia = sl(ind)
    s_cont = SA.sobol_indices(ya[0], ya[1], ya[2:], keys)
    s_dec = SA.sobol_indices(ia[0], ia[1], ia[2:], keys)
    ev = SA.evppi(theta, mism, D2_PRIORS,
                  D2_DECISION["cost_keep_arm"], D2_DECISION["cost_missed"])

    rows = []
    for k in keys:
        rows.append(dict(
            key=k, label=D2_PRIORS[k]["label"],
            provenance=D2_PRIORS[k]["provenance"],
            assay=D2_PRIORS[k]["assay"], unit=D2_PRIORS[k]["unit"],
            S1_logrho=s_cont[k]["S1"], ST_logrho=s_cont[k]["ST"],
            S1_decision=s_dec[k]["S1"], ST_decision=s_dec[k]["ST"],
            evppi_groups=ev[k]["evppi_groups"],
            measure_cost_groups=ev[k]["measure_cost_groups"],
            net_groups=ev[k]["net_groups"],
            p_mis_range=[ev[k]["p_mis_lo"], ev[k]["p_mis_hi"]],
            # 对数级联下，方差贡献可解析核对：Var(log10 x_i)/Var(sum)
            var_share_analytic=None,
        ))
    # 乘性级联的解析核对：log10(ρ) 是各因素 log10 的加减，独立先验下
    # S1 应当等于各自对数方差占总对数方差的比例。
    # t_half_h 不出现在 ρ_peak 里（只影响达标时长），所以不进这个解析基线。
    IN_RHO = [k for k in D2_PRIORS if k != "t_half_h"]
    rng = np.random.default_rng(99)
    logvars = {}
    for k in IN_RHO:
        x = SA.prior_sample({k: D2_PRIORS[k]}, 200000, rng)[k]
        logvars[k] = float(np.var(np.log10(x)))
    tot = sum(logvars.values())
    for r in rows:
        r["var_share_analytic"] = (logvars[r["key"]] / tot) if r["key"] in IN_RHO else 0.0
        r["in_rho_peak"] = r["key"] in IN_RHO

    rows.sort(key=lambda r: -r["S1_logrho"])
    return dict(n_saltelli=N_SALTELLI, n_model_evals=(len(keys) + 2) * N_SALTELLI,
                var_log10rho=s_cont["_meta"]["var"],
                mean_log10rho=s_cont["_meta"]["mean"],
                decision=ev["_meta"], rows=rows)


def run_tipping() -> dict:
    nom = nominal(D2_PRIORS)
    tips = {}
    for k in D2_PRIORS:
        t = SA.tipping_point(ME.log10_rho, nom, k, 0.0, spec=D2_PRIORS[k])
        t.update(label=D2_PRIORS[k]["label"], unit=D2_PRIORS[k]["unit"],
                 provenance=D2_PRIORS[k]["provenance"])
        tips[k] = t

    xs, ys, Z = SA.boundary_grid(ME.log10_rho, nom,
                                 "Kp_tissue", "R_cell_vivo",
                                 (0.1, 50.0), (0.1, 100.0), nx=70, ny=70)
    # 名义状态下的缺口
    th1 = {k: np.array([v]) for k, v in nom.items()}
    c = ME.cascade(th1)
    return dict(
        nominal=nom,
        nominal_rho=float(c["rho_peak"][0]),
        nominal_fold_needed=float(c["fold_needed"][0]),
        nominal_time_fraction=float(c["time_fraction"][0]),
        points=tips,
        joint_requirement=dict(
            fold_needed=float(c["fold_needed"][0]),
            nominal_kp_times_rcell=float(nom["Kp_tissue"] * nom["R_cell_vivo"]),
            required_kp_times_rcell=float(nom["Kp_tissue"] * nom["R_cell_vivo"]
                                          * c["fold_needed"][0]),
            note="单个因素在其先验区间内都打不开门控；下式是两个分配项必须联合达到的值",
        ),
        boundary=dict(kp=xs.tolist(), r_cell=ys.tolist(), log10_rho=Z.tolist()),
    )


def run_gate_sweep(seed: int = 5) -> dict:
    """门控对"体外有效浓度锚点"的敏感性。

    二甲双胍的体外有效浓度随终点而变（毫摩尔级的生长抑制 vs 更低浓度的 AMPK 激活）。
    扫描 IC50_medium 的中位数，看门控在哪个锚点上打开——这给出一条可直接落到
    实验设计上的要求：要让体外结论有机会迁移到组织，体外有效浓度必须低到多少。
    """
    rows = []
    for ic50 in [0.3, 1, 3, 10, 30, 100, 300, 1000, 2000, 3000, 10000, 30000]:
        pri = {k: dict(v) for k, v in D2_PRIORS.items()}
        pri["IC50_medium"]["median"] = float(ic50)
        th = SA.prior_sample(pri, 20000, seed=seed)
        cc = ME.cascade(th)
        rows.append(dict(
            ic50_medium_uM=ic50,
            p_mismatch=float(ME.is_mismatch(th).mean()),
            rho_median=float(np.median(cc["rho_peak"])),
            time_fraction_median=float(np.median(cc["time_fraction"])),
        ))
    # 解出 P(失配)=0.5 对应的 IC50 锚点（对数插值）
    xs = np.array([r["ic50_medium_uM"] for r in rows], float)
    ps = np.array([r["p_mismatch"] for r in rows], float)
    ic50_star = float(np.interp(0.5, ps, xs)) if ps.min() < 0.5 < ps.max() else None
    return dict(sweep=rows, ic50_half_mismatch_uM=ic50_star,
                nominal_ic50_uM=D2_PRIORS["IC50_medium"]["median"],
                note="P(失配)=0.5 由对数插值得到；只有当体外有效浓度降到该量级，"
                     "体外结论才有一半机会在靶区被暴露支持")


def run_consequence(theta: dict, c: dict) -> dict:
    """可暂缓组数 + 朴素口径的误导幅度 + 瀑布图数据。"""
    nom = nominal(D2_PRIORS)
    th1 = {k: np.array([v]) for k, v in nom.items()}
    c1 = ME.cascade(th1)

    waterfall = [
        dict(step="血浆 Cmax", value=float(nom["Cmax_plasma"]), unit="µM"),
        dict(step="× 游离分数 fu", value=float(c1["c_interstitial"][0]), unit="µM"),
        dict(step="× 组织分配 Kp", value=float(c1["c_tissue"][0]), unit="µM"),
        dict(step="× 细胞摄取 (OCT/MATE)", value=float(c1["c_cyto_vivo"][0]), unit="µM"),
        dict(step="× 线粒体 Δψm 富集", value=float(c1["c_mito_vivo"][0]), unit="µM"),
    ]
    vitro = [
        dict(step="体外 IC50（培养液）", value=float(nom["IC50_medium"]), unit="µM"),
        dict(step="× 体外细胞摄取", value=float(c1["c_cyto_vitro"][0]), unit="µM"),
        dict(step="× 体外线粒体富集", value=float(c1["c_mito_vitro"][0]), unit="µM"),
    ]

    # 体外浓度梯度中，哪些点落在靶区可达范围之外（同口径折算）
    series = [30.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0, 30000.0]  # µM 培养液
    ceiling95 = float(np.percentile(c["c_medium_equiv"], 95))
    reachable = [s for s in series if s <= ceiling95]
    deferrable = [s for s in series if s > ceiling95]

    return dict(
        waterfall_vivo=waterfall, waterfall_vitro=vitro,
        naive_vs_caliber=dict(
            rho_naive_median=float(np.median(c["rho_naive"])),
            rho_peak_median=float(np.median(c["rho_peak"])),
            log10_shift=float(np.median(np.log10(c["rho_peak"] / c["rho_naive"]))),
        ),
        in_vitro_series_uM=series,
        reachable_ceiling_uM_p95=ceiling95,
        reachable_points=reachable,
        deferrable_points=deferrable,
        deferrable_fraction=len(deferrable) / len(series),
        groups=dict(
            full_dose_series_groups=2 * len(series),
            prescreen_groups=2 * (len(reachable) + 1),   # 可达点 + 1 个机制参照
            note="每个浓度点配溶剂对照，共 2 组；预筛后额外保留 1 个体外机制参照点",
        ),
    )


def main() -> dict:
    RESULTS.mkdir(exist_ok=True)
    prob, theta, mism, c = run_probability()
    out = dict(
        demo="D2 二甲双胍 / 肺肿瘤 组织可达暴露（机制 29+10+30）",
        model="暴露级联 + 同口径比较：血浆→间质→组织→胞质→线粒体 vs 培养液→胞质→线粒体",
        readout="ρ_peak = 靶区线粒体浓度 / 体外 IC50 对应的线粒体浓度；ρ≥1 且达标时间≥50%",
        probability=prob,
        ranking=run_ranking(theta, mism),
        tipping=run_tipping(),
        gate_sweep=run_gate_sweep(),
        consequence=run_consequence(theta, c),
    )
    (RESULTS / "d2.json").write_text(json.dumps(out, ensure_ascii=False, indent=1))
    return out


if __name__ == "__main__":
    r = main()
    p = r["probability"]
    print(f"P(暴露不支持) = {p['p_mismatch']:.3f}  "
          f"(峰值不达标 {p['p_peak_fail']:.3f} / 仅时长不足 {p['p_duration_fail']:.3f})")
    print(f"ρ_peak 中位 {p['rho_peak_quantiles'][2]:.3g} "
          f"[{p['rho_peak_quantiles'][0]:.3g}, {p['rho_peak_quantiles'][4]:.3g}]")
    print(f"同口径 vs 朴素口径 相差 {p['caliber_shift_log10']:+.2f} 个 log10")
    print("log10(ρ) 方差贡献前 4：")
    for row in r["ranking"]["rows"][:4]:
        print(f"  {row['label']:<18} S1 {row['S1_logrho']:.3f} "
              f"(解析 {row['var_share_analytic']:.3f})")
