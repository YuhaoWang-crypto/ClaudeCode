"""把 results/*.json 裁剪成仪表板要用的那一份（边界网格由页面自己实时算）。"""

from __future__ import annotations

import json
import pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = pathlib.Path(__file__).resolve().parent / "dashboard" / "data.json"


def main():
    load = lambda n: json.loads((ROOT / "results" / f"{n}.json").read_text())
    d1, d2, d3, d4 = load("d1"), load("d2"), load("d3"), load("d4")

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
    )
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, ensure_ascii=False, separators=(",", ":")))
    print("wrote", OUT, f"{OUT.stat().st_size / 1024:.1f} KB")


if __name__ == "__main__":
    main()
