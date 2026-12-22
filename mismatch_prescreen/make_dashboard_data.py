"""把 results/*.json 裁剪成仪表板要用的那一份（边界网格由页面自己实时算）。"""

from __future__ import annotations

import json
import math
import pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = pathlib.Path(__file__).resolve().parent / "dashboard" / "data.json"


def _clean(o):
    """把 NaN / Inf 换成 null。

    Python 的 json 默认写出裸 NaN，那不是合法 JSON，浏览器 fetch().json() 会直接报错。
    D5 的胱氨酸扫描在溶剂对照不可行处就是 NaN（而且必须是 NaN，不能是 0），
    所以这一步非做不可。
    """
    if isinstance(o, float):
        return None if (math.isnan(o) or math.isinf(o)) else o
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    return o


def _calibration():
    """标定一节的数据。AFM 曲线是**预先算好的查表** —— 后验重加权要在两万个
    先验样本上做，放进浏览器不现实，所以页面上这一张是插值，不是现场重算。
    其余各节仍然是现场计算的。"""
    f = ROOT / "results" / "calibration.json"
    if not f.exists():
        return None
    c = json.loads(f.read_text())
    rec, af, ed = c["recovery"]["D13"], c["afm"], c["ess_demo"]
    return dict(
        afm=dict(curve=af["curve"], rows=af["rows"],
                 threshold_kPa=af["threshold_kPa"], p_star=af["p_star"],
                 p_prior=af["p_prior"],
                 p_above=af["p_reading_above_threshold"],
                 prior_q=af["prior_stiffness_q"],
                 evppi=af["evppi_groups"], cost=af["afm_cost_groups"],
                 net=af["net_groups"], L_no=af["L_no_measure"],
                 L_yes=af["L_with_measure"]),
        ess=dict(n_obs=ed["n_obs"], ess_is=ed["ess_is"], ess_smc=ed["ess_smc"]),
        recovery=dict(prior_q=rec["prior_q"], posterior_q=rec["posterior_q"],
                      truth_gap=rec["truth_gap_pp"], shrink=rec["shrink"],
                      p_prior=rec["p_prior"], p_post=rec["p_posterior"],
                      decision=rec["decision"], n_covered=rec["n_covered"],
                      n_params=rec["n_params"], stages=rec["stages"],
                      n_particles=rec["n_particles"],
                      n_evals=rec["n_model_evals"],
                      prior_predictive=rec["prior_predictive"],
                      n_obs=len(rec["observations"])),
        coverage=[dict(setup="1500 粒子, n_move=3", reps=12, cov=0.848, se=0.025),
                  dict(setup="1500 粒子, n_move=10", reps=10, cov=0.861, se=0.026),
                  dict(setup="6000 粒子, n_move=3", reps=10, cov=0.848, se=0.030)],
    )


def main():
    load = lambda n: json.loads((ROOT / "results" / f"{n}.json").read_text())
    d1, d2, d3, d4 = load("d1"), load("d2"), load("d3"), load("d4")
    d5, d6 = load("d5"), load("d6")
    d7, d8 = load("d7"), load("d8")
    d9, d10 = load("d9"), load("d10")
    d11, d12 = load("d11"), load("d12")
    d13, d14 = load("d13"), load("d14")

    p1 = d1["probability"]
    t1 = d1["tipping"]
    c1 = d1["consequence"]
    out = dict(
        d1=dict(
            p_mismatch=p1["p_mismatch"],
            p_mismatch_ci95=p1["p_mismatch_ci95"],
            p_mismatch_24h=p1["p_mismatch_24h"],
            delta_star_pp=p1["delta_star_pp"],
            n_mc=p1["n_mc"],
            gap_quantiles=p1["gap_pp_quantiles"],
            E_cellline_quantiles=p1["E_cellline_quantiles"],
            E_tissue_quantiles=p1["E_tissue_quantiles"],
            gap_hist=p1["gap_hist"],
            nominal=t1["nominal"],
            tipping={k: {kk: vv for kk, vv in v.items()
                         if kk in ("found", "x_star", "nominal", "margin_log2",
                                   "direction", "label", "unit", "provenance")}
                     for k, v in t1["points"].items()},
            ranking=[{k: r[k] for k in
                      ("key", "label", "provenance", "assay", "unit",
                       "S1_gap", "ST_gap", "S1_decision", "ST_decision",
                       "evppi_groups", "net_groups", "p_mis_range")}
                     for r in d1["ranking"]["rows"]],
            n_model_evals=d1["ranking"]["n_model_evals"],
            time_curve=c1["time_curve"],
            early_vs_late=c1["early_vs_late"],
            survivor_fold=c1["survivor_fold"],
            backtest=c1["backtest"],
            groups=c1["groups"],
            cost_sweep=d1["cost_sweep"],
        ),
        d2=dict(
            p_mismatch=d2["probability"]["p_mismatch"],
            p_peak_fail=d2["probability"]["p_peak_fail"],
            p_duration_fail=d2["probability"]["p_duration_fail"],
            n_mc=d2["probability"]["n_mc"],
            rho_quantiles=d2["probability"]["rho_peak_quantiles"],
            fold_quantiles=d2["probability"]["fold_needed_quantiles"],
            caliber_shift_log10=d2["probability"]["caliber_shift_log10"],
            log10_rho_hist=d2["probability"]["log10_rho_hist"],
            log10_rho_naive_hist=d2["probability"]["log10_rho_naive_hist"],
            nominal=d2["tipping"]["nominal"],
            nominal_rho=d2["tipping"]["nominal_rho"],
            joint_requirement=d2["tipping"]["joint_requirement"],
            tipping={k: {kk: vv for kk, vv in v.items()
                         if kk in ("found", "x_star", "nominal", "label",
                                   "unit", "provenance", "search_lo", "search_hi")}
                     for k, v in d2["tipping"]["points"].items()},
            ranking=[{k: r[k] for k in
                      ("key", "label", "provenance", "assay", "unit",
                       "S1_logrho", "ST_logrho", "var_share_analytic", "in_rho_peak")}
                     for r in d2["ranking"]["rows"]],
            n_model_evals=d2["ranking"]["n_model_evals"],
            gate_sweep=d2["gate_sweep"],
            consequence=d2["consequence"],
        ),
        d3=dict(
            p_mismatch=d3["probability"]["p_mismatch"],
            p_mismatch_ci95=d3["probability"]["p_mismatch_ci95"],
            p_mismatch_24h=d3["probability"]["p_mismatch_24h"],
            delta_star_pp=d3["probability"]["delta_star_pp"],
            n_mc=d3["probability"]["n_mc"],
            gap_quantiles=d3["probability"]["gap_pp_quantiles"],
            E_cellline_quantiles=d3["probability"]["E_cellline_quantiles"],
            E_tissue_quantiles=d3["probability"]["E_tissue_quantiles"],
            gap_hist=d3["probability"]["gap_hist"],
            nominal=d3["tipping"]["nominal"],
            tipping={k: {kk: vv for kk, vv in v.items()
                         if kk in ("found", "x_star", "nominal", "margin_log2",
                                   "direction", "label", "unit", "provenance",
                                   "crossings", "n_crossings", "nominal_side",
                                   "metric_at_nominal")}
                     for k, v in d3["tipping"]["points"].items()},
            ranking=[{k: r[k] for k in
                      ("key", "label", "provenance", "assay", "unit",
                       "S1_gap", "ST_gap", "S1_decision", "ST_decision",
                       "evppi_groups", "net_groups", "p_mis_range")}
                     for r in d3["ranking"]["rows"]],
            n_model_evals=d3["ranking"]["n_model_evals"],
            decision=d3["ranking"]["decision"],
            dynamics=d3["dynamics"],
            time_curve=d3["consequence"]["time_curve"],
            t_star_h=d3["consequence"]["t_star_h"],
            perk=d3["consequence"]["perk"],
            arms=d3["consequence"]["arms"],
            backtest=d3["consequence"]["backtest"],
            groups=d3["consequence"]["groups"],
        ),
        d4=dict(
            criterion_a=d4["criterion_a"],
            p_mismatch=d4["probability"]["p_mismatch"],
            p_mismatch_ci95=d4["probability"]["p_mismatch_ci95"],
            rho_star=d4["probability"]["rho_star"],
            n_mc=d4["probability"]["n_mc"],
            by_time={k: d4["probability"][k]
                     for k in ("T24", "T72", "T168", "T336")},
            log10_ratio_hist=d4["probability"]["log10_ratio_hist"],
            nominal=d4["tipping"]["nominal"],
            ratio_at_nominal=d4["tipping"]["ratio_at_nominal"],
            tipping={k: {kk: vv for kk, vv in v.items()
                         if kk in ("found", "x_star", "nominal", "margin_log2",
                                   "direction", "label", "unit", "provenance",
                                   "crossings", "n_crossings")}
                     for k, v in d4["tipping"]["points"].items()},
            tipping_rho3={k: {kk: vv for kk, vv in v.items()
                              if kk in ("found", "x_star", "nominal",
                                        "margin_log2", "label", "unit")}
                          for k, v in d4["tipping"]["points_rho3"].items()},
            ranking=[{k: r[k] for k in
                      ("key", "label", "provenance", "assay", "unit",
                       "S1_logratio", "ST_logratio", "S1_decision",
                       "ST_decision", "evppi_groups", "net_groups")}
                     for r in d4["ranking"]["rows"]],
            n_model_evals=d4["ranking"]["n_model_evals"],
            decision=d4["ranking"]["decision"],
            window=d4["window"],
            sample_size=d4["sample_size"],
            consequence=d4["consequence"],
            backtest=d4["backtest"],
        ),
        d5=dict(
            p_mismatch=d5["probability"]["p_mismatch"],
            p_mismatch_ci95=d5["probability"]["p_mismatch_ci95"],
            delta_star_pp=d5["probability"]["delta_star_pp"],
            n_mc=d5["probability"]["n_mc"],
            gap_quantiles=d5["probability"]["gap_pp_quantiles"],
            E_cellline_quantiles=d5["probability"]["E_cellline_quantiles"],
            E_tissue_quantiles=d5["probability"]["E_tissue_quantiles"],
            gap_hist=d5["probability"]["gap_hist"],
            probability_viability_frac=d5["probability"]["viability"]["frac_viable"],
            viability=d5["probability"]["viability"],
            glu_efflux_ratio=d5["probability"]["glu_efflux_ratio"],
            nominal=d5["tipping"]["nominal"],
            shadow=d5["shadow_prices"],
            fva=d5["fva"],
            ranking=[{k: r[k] for k in
                      ("key", "label", "provenance", "assay", "unit",
                       "S1_gap", "ST_gap", "S1_decision", "ST_decision",
                       "evppi_groups", "net_groups")}
                     for r in d5["ranking"]["rows"]],
            n_model_evals=d5["ranking"]["n_model_evals"],
            decision=d5["ranking"]["decision"],
            tipping={k: {kk: vv for kk, vv in v.items()
                         if kk in ("found", "x_star", "nominal", "margin_log2",
                                   "direction", "label", "unit", "provenance",
                                   "crossings", "n_crossings", "nominal_side",
                                   "metric_at_nominal")}
                     for k, v in d5["tipping"]["points"].items()},
            cystine_sweep=d5["tipping"]["cystine_sweep"],
            cystine_star=d5["tipping"]["cystine_star"],
            mech11=d5["mech11"],
            consequence=d5["consequence"],
        ),
        d6=dict(
            p_mismatch=d6["probability"]["p_mismatch"],
            p_mismatch_ci95=d6["probability"]["p_mismatch_ci95"],
            p_false_inert=d6["probability"]["p_false_inert"],
            n_candidates=d6["probability"]["n_candidates"],
            top_k=d6["probability"]["top_k"],
            n_experiments=d6["probability"]["n_experiments"],
            n_donors_nominal=d6["probability"]["n_donors_nominal"],
            tau_jurkat_mean=d6["probability"]["tau_jurkat_mean"],
            tau_primary_mean=d6["probability"]["tau_primary_mean"],
            tau_jurkat_quantiles=d6["probability"]["tau_jurkat_quantiles"],
            tau_primary_quantiles=d6["probability"]["tau_primary_quantiles"],
            tau_hist=d6["probability"]["tau_hist"],
            spread=dict(jurkat=d6["probability"]["spread_jurkat_median"],
                        primary=d6["probability"]["spread_primary_median"]),
            within_prior=d6["probability"]["within_prior_rate"],
            ablation=d6["ablation"],
            ranking=[{k: r[k] for k in
                      ("key", "label", "provenance", "assay", "unit",
                       "S1_crn", "ST_crn", "S1_naive", "ST_naive",
                       "evppi_groups", "net_groups")}
                     for r in d6["ranking"]["rows"]],
            method_note_top=d6["ranking"]["method_note"],
            n_model_evals=d6["ranking"]["n_model_evals"],
            method_note=d6["ranking"]["method_note"],
            decision=d6["ranking"]["decision"],
            tipping=d6["tipping"],
            donors=d6["donors"],
            consequence=d6["consequence"],
        ),
        d7=dict(
            title=d7["title"], mechanisms=d7["mechanisms"], model=d7["model"],
            criterion=d7["criterion"], decision=d7["decision"],
            nominal=d7["nominal"],
            p_bulk=d7["probability"]["p_mismatch_bulk"],
            ci_bulk=d7["probability"]["ci_bulk"],
            p_core=d7["probability"]["p_mismatch_core"],
            ci_core=d7["probability"]["ci_core"],
            p_disagree=d7["probability"]["p_bulk_says_fine_core_says_mismatch"],
            ci_disagree=d7["probability"]["ci_disagree"],
            delta_star=d7["probability"]["delta_star"],
            gap_bulk_quantiles=d7["probability"]["gap_bulk_quantiles"],
            gap_core_quantiles=d7["probability"]["gap_core_quantiles"],
            quantile_levels=d7["probability"]["quantile_levels"],
            E_med=dict(mono=d7["probability"]["E_monolayer_median"],
                       sph=d7["probability"]["E_spheroid_median"],
                       core=d7["probability"]["E_core_median"]),
            thiele_quantiles=d7["probability"]["thiele_quantiles"],
            penetration_quantiles=d7["probability"]["penetration_um_quantiles"],
            frac_anoxic=d7["probability"]["frac_anoxic_core"],
            decomposition=d7["decomposition"],
            R_star_bulk=d7["tipping"]["R_star_bulk"],
            R_star_core=d7["tipping"]["R_star_core"],
            R_curve=d7["tipping"]["R_curve"],
            tipping=d7["tipping"]["params"],
            ranking=[{k: r[k] for k in
                      ("key", "label", "provenance", "assay", "unit",
                       "S1_gap", "ST_gap", "S1_decision", "ST_decision",
                       "evppi_groups", "net_groups")}
                     for r in d7["ranking"]["rows"]],
            decision_meta=d7["ranking"]["decision"],
            consequence=d7["consequence"],
            backtest=d7["backtest"],
            selfcheck=d7["selfcheck"],
        ),
        d8=dict(
            title=d8["title"], mechanisms=d8["mechanisms"], model=d8["model"],
            criterion=d8["criterion"], decision=d8["decision"],
            nominal=d8["nominal"], fluctuation_design=d8["fluctuation_design"],
            p_mismatch=d8["probability"]["p_mismatch"],
            ci=d8["probability"]["ci"],
            fold_star=d8["probability"]["fold_star"],
            fold_quantiles=d8["probability"]["fold_quantiles"],
            p_with_drift_off=d8["probability"]["p_with_drift_off"],
            p_with_w_off=d8["probability"]["p_with_w_off"],
            ttp_med=dict(true=d8["probability"]["ttp_true_median_h"],
                         pred=d8["probability"]["ttp_pred_median_h"]),
            nonident=d8["nonidentifiability"],
            fluctuation=d8["fluctuation"],
            washout=d8["washout"],
            loss_rule=d8["loss_rule"],
            drift=d8["drift"],
            schedule=d8["schedule"],
            analytic=d8["analytic"],
            ranking=[{k: r[k] for k in
                      ("key", "label", "provenance", "assay", "unit",
                       "S1_fold", "ST_fold", "S1_decision", "ST_decision",
                       "evppi_groups", "net_groups")}
                     for r in d8["ranking"]["rows"]],
            degeneracy_note=d8["ranking"]["degeneracy_note"],
            ST_sum=d8["ranking"]["ST_sum"],
            tipping=d8["tipping"]["params"],
            nominal_fold=d8["tipping"]["nominal_fold"],
        ),
        d9=dict(
            title=d9["title"], mechanisms=d9["mechanisms"], model=d9["model"],
            criterion=d9["criterion"], decision=d9["decision"],
            nominal=d9["nominal"],
            criterion_pp=d9["probability"]["delta_star_pp"],
            p_prior_display=d9["ranking"]["p_prior"],
            p_capable=d9["probability"]["p_capable"],
            ci_capable=d9["probability"]["ci_capable"],
            p_mismatch=d9["probability"]["p_mismatch"],
            ci=d9["probability"]["ci"],
            missed_fold=d9["probability"]["missed_fold"],
            p_capable_but_missed=d9["probability"]["p_capable_but_missed"],
            p_bistable=d9["probability"]["p_bistable"],
            p_irreversible=d9["probability"]["p_irreversible"],
            gap_quantiles=d9["probability"]["gap_pp_quantiles_capable"],
            S_on_quantiles=d9["probability"]["S_on_quantiles"],
            S_off_quantiles=d9["probability"]["S_off_quantiles"],
            width_reversible=d9["probability"]["width_fold_quantiles_reversible"],
            serum_scan=d9["serum_scan"],
            spike=d9["spike"],
            cycle=d9["cycle"],
            tipping=d9["tipping"]["params"],
            nominal_gap_pp=d9["tipping"]["nominal_gap_pp"],
            ranking=[{k: r[k] for k in
                      ("key", "label", "provenance", "S1_gap", "ST_gap",
                       "S1_decision", "ST_decision", "evppi_groups",
                       "cost_groups", "net_groups")}
                     for r in d9["ranking"]["rows"]],
            control_arm=d9["ranking"]["control_arm"],
            evpi_groups=d9["ranking"]["evpi_groups"],
            p_star=d9["ranking"]["p_star"],
            consequence=d9["consequence"],
            selfcheck=d9["selfcheck"],
        ),
        d10=dict(
            title=d10["title"], mechanisms=d10["mechanisms"], model=d10["model"],
            criterion=d10["criterion"], decision=d10["decision"],
            nominal={**d10["nominal"], **d10["init"]},
            criterion_pp=d10["probability"]["delta_star_pp"],
            n_two_sided=sum(1 for v in d10["tipping"]["params"].values()
                            if isinstance(v, dict) and v.get("two_sided")),
            p_mismatch=d10["probability"]["p_mismatch"],
            ci=d10["probability"]["ci"],
            p_sustained_worse=d10["probability"]["p_sustained_worse"],
            p_pulsatile_worse=d10["probability"]["p_pulsatile_worse"],
            gap_quantiles=d10["probability"]["gap_pp_quantiles"],
            gap_hist=d10["probability"].get("gap_hist"),
            max_auc_rel_diff=d10["probability"]["max_auc_rel_diff"],
            decoder=d10["decoder"],
            population=d10["population"],
            sampling=d10["sampling"],
            ramp=d10["ramp"],
            tipping=d10["tipping"]["params"],
            nominal_gap_pp=d10["tipping"]["nominal_gap_pp"],
            ranking=[{k: r[k] for k in
                      ("key", "label", "provenance", "S1_gap", "ST_gap",
                       "S1_decision", "ST_decision", "evppi_groups",
                       "cost_groups", "net_groups")}
                     for r in d10["ranking"]["rows"]],
            ST_sum=d10["ranking"]["ST_sum_decision"],
            p_star=d10["ranking"]["p_star"],
            consequence=d10["consequence"],
            selfcheck=d10["selfcheck"],
        ),
        d11=dict(
            title=d11["title"], mechanisms=d11["mechanisms"], model=d11["model"],
            criterion=d11["criterion"], decision=d11["decision"],
            nominal=d11["nominal"],
            criterion_pp=d11["probability"]["delta_star_pp"],
            p_mismatch=d11["probability"]["p_mismatch"],
            ci=d11["probability"]["ci"],
            p_tissue_worse=d11["probability"]["p_tissue_worse"],
            p_tissue_better=d11["probability"]["p_tissue_better"],
            gap_quantiles=d11["probability"]["gap_pp_quantiles"],
            gap_hist=d11["probability"]["gap_hist"],
            accum_cellline_q=d11["probability"]["accum_cellline_quantiles"],
            accum_tissue_q=d11["probability"]["accum_tissue_quantiles"],
            direction=d11["direction"],
            sign_theorem=d11["direction"]["sign_theorem"],
            three_arms=d11["three_arms"],
            dose=d11["dose"],
            tipping=d11["tipping"]["params"],
            n_two_sided=d11["tipping"]["n_two_sided"],
            nominal_gap_pp=d11["tipping"]["nominal_gap_pp"],
            ranking=[{k: r[k] for k in ("key", "label", "provenance", "assay", "unit",
                       "S1_gap", "ST_gap", "S1_decision", "ST_decision",
                       "evppi_groups", "cost_groups", "net_groups")}
                     for r in d11["ranking"]["rows"]],
            p_prior=d11["ranking"]["p_prior"],
            p_star=d11["ranking"]["p_star"],
            ST_sum=d11["ranking"]["ST_sum_decision"],
            consequence=d11["consequence"],
            selfcheck=d11["selfcheck"],
        ),
        d12=dict(
            title=d12["title"], mechanisms=d12["mechanisms"], model=d12["model"],
            criterion=d12["criterion"], decision=d12["decision"],
            nominal=d12["nominal"],
            criterion_pp=d12["probability"]["delta_star_pp"],
            p_mismatch=d12["probability"]["p_mismatch"],
            ci=d12["probability"]["ci"],
            p_cellline_over=d12["probability"]["p_cellline_overestimates"],
            p_tissue_over=d12["probability"]["p_tissue_overestimates"],
            gap_quantiles=d12["probability"]["gap_pp_quantiles"],
            gap_hist=d12["probability"]["gap_hist"],
            mark_cellline_q=d12["probability"]["mark_rel_cellline_quantiles"],
            mark_tissue_q=d12["probability"]["mark_rel_tissue_quantiles"],
            decomposition=dict(
                nominal=d12["decomposition"]["nominal"],
                dilution_share_q=d12["decomposition"]["dilution_share_quantiles"],
                paralog_share_q=d12["decomposition"]["paralog_share_quantiles"],
                dilution_dominates=d12["decomposition"]["dilution_dominates"]),
            readout_window=d12["readout_window"],
            division=d12["division"],
            four_arms=d12["four_arms"],
            tipping=d12["tipping"]["params"],
            n_two_sided=d12["tipping"]["n_two_sided"],
            nominal_gap_pp=d12["tipping"]["nominal_gap_pp"],
            ranking=[{k: r[k] for k in ("key", "label", "provenance", "assay", "unit",
                       "S1_gap", "ST_gap", "S1_decision", "ST_decision",
                       "evppi_groups", "cost_groups", "net_groups")}
                     for r in d12["ranking"]["rows"]],
            p_prior=d12["ranking"]["p_prior"],
            p_star=d12["ranking"]["p_star"],
            evpi_groups=d12["ranking"]["evpi_groups"],
            best_measurement_evppi=d12["ranking"]["best_measurement_evppi"],
            ST_sum=d12["ranking"]["ST_sum_decision"],
            consequence=d12["consequence"],
            selfcheck=d12["selfcheck"],
        ),
        d13=dict(
            title=d13["title"], mechanisms=d13["mechanisms"], model=d13["model"],
            criterion=d13["criterion"], decision=d13["decision"],
            nominal=d13["nominal"],
            criterion_pp=d13["probability"]["delta_star_pp"],
            p_mismatch=d13["probability"]["p_mismatch"],
            ci=d13["probability"]["ci"],
            p_tissue_resistant=d13["probability"]["p_tissue_resistant"],
            p_tissue_sensitive=d13["probability"]["p_tissue_sensitive"],
            p_gap_positive=d13["probability"]["p_gap_positive"],
            gap_quantiles=d13["probability"]["gap_pp_quantiles"],
            gap_hist=d13["probability"]["gap_hist"],
            sign=d13["sign"],
            memory=d13["memory"],
            precision=d13["precision"],
            tipping=d13["tipping"]["params"],
            n_two_sided=d13["tipping"]["n_two_sided"],
            n_sign_flipping=d13["tipping"]["n_sign_flipping"],
            nominal_gap_pp=d13["tipping"]["nominal_gap_pp"],
            ranking=[{k: r[k] for k in ("key", "label", "provenance", "assay", "unit",
                       "S1_gap", "ST_gap", "S1_decision", "ST_decision",
                       "evppi_groups", "cost_groups", "net_groups")}
                     for r in d13["ranking"]["rows"]],
            p_prior=d13["ranking"]["p_prior"],
            p_star=d13["ranking"]["p_star"],
            ST_sum=d13["ranking"]["ST_sum_decision"],
            ST_sum_sign=d13["ranking"]["ST_sum_sign"],
            consequence=d13["consequence"],
            selfcheck=d13["selfcheck"],
        ),
        d14=dict(
            title=d14["title"], mechanisms=d14["mechanisms"], model=d14["model"],
            criterion=d14["criterion"], decision=d14["decision"],
            nominal=d14["nominal"],
            p_mismatch=d14["probability"]["p_mismatch"],
            ci=d14["probability"]["ci"],
            p_pooled_positive=d14["probability"]["p_pooled_positive"],
            p_not_transferable=d14["probability"]["p_not_transferable"],
            p_cond=d14["probability"]["p_not_transferable_given_positive"],
            p_near_null_given_positive=d14["probability"]["p_near_null_given_positive"],
            pooled_or_quantiles=d14["probability"]["pooled_or_quantiles"],
            strat_or_quantiles=d14["probability"]["strat_or_quantiles"],
            agreement_quantiles=d14["probability"]["agreement_quantiles"],
            or_hist=d14["probability"]["or_hist"],
            null_slice=d14["null_slice"],
            effect_scan=d14["effect_scan"],
            evalue=d14["evalue"],
            design_power=d14["design_power"],
            tipping=d14["tipping"]["params"],
            n_two_sided=d14["tipping"]["n_two_sided"],
            ranking=[{k: r[k] for k in ("key", "label", "provenance", "assay", "unit",
                       "S1_gap", "ST_gap", "S1_decision", "ST_decision",
                       "evppi_groups", "cost_groups", "net_groups")}
                     for r in d14["ranking"]["rows"]],
            p_prior=d14["ranking"]["p_prior"],
            p_star=d14["ranking"]["p_star"],
            ST_sum=d14["ranking"]["ST_sum_decision"],
            consequence=d14["consequence"],
            selfcheck=d14["selfcheck"],
        ),
        cal=_calibration(),
    )
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(_clean(out), ensure_ascii=False,
                              allow_nan=False, separators=(",", ":")))
    print("wrote", OUT, f"{OUT.stat().st_size / 1024:.1f} KB")


if __name__ == "__main__":
    main()
