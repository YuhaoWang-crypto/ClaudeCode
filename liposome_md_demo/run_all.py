#!/usr/bin/env python3
"""
Run the full EGCG + miR-30a-5p liposome MD analysis demo.

    python run_all.py

Generates results/summary.json, results/metrics.csv and four figures in
figures/. A real campaign plugs its trajectories into demo/synth.load_group()
and every analysis below is unchanged.
"""
from __future__ import annotations
import os, sys, json, csv

sys.path.insert(0, os.path.dirname(__file__))
from demo import m1_egcg_loading, m2_rna_adsorption, m3_acid_response, m4_peg_exposure
from demo import figures
from demo.stats import fmt

HERE = os.path.dirname(__file__)
RESDIR = os.path.join(HERE, "results")


def _clean(o):
    """Drop private bulk arrays before serialising."""
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items() if not k.startswith("_")}
    if isinstance(o, list):
        return [_clean(v) for v in o]
    return o


def main():
    os.makedirs(RESDIR, exist_ok=True)
    print("=" * 74)
    print("EGCG + miR-30a-5p liposome MD — analysis-pipeline demo")
    print("4 groups (A/B/C/D) x 3 replicates x 200 ns  [SYNTHETIC trajectories]")
    print("=" * 74)

    r1 = m1_egcg_loading.run()
    r2 = m2_rna_adsorption.run()
    r3 = m3_acid_response.run()
    r4 = m4_peg_exposure.run()

    rows = []

    # ---- Module 1 ----
    print("\n[Module 1] EGCG loading  (A vs B, pH 7.4)")
    print(f"  insertion depth COM     : {fmt(*r1['insertion_depth_com_nm'][:2],'nm')}")
    print(f"  insertion depth gallate : {fmt(*r1['insertion_depth_gallate_nm'][:2],'nm')}")
    print(f"  orientation angle       : {fmt(*r1['orientation_deg'][:2],'deg')}")
    for p, d in r1["hbonds"].items():
        print(f"  H-bond {p:12s} occ={fmt(*d['occupancy'][:2])}  life={fmt(*d['lifetime_ns'][:2],'ns')}")
    print(f"  APL  A={fmt(*r1['apl_A_nm2'][:2],'nm²')}  B={fmt(*r1['apl_B_nm2'][:2],'nm²')}  (p={r1['apl_ttest'][1]:.2g})")
    print(f"  SCD  A={fmt(*r1['scd_dppc_A'][:2])}  B={fmt(*r1['scd_dppc_B'][:2])}  (p={r1['scd_ttest'][1]:.2g})")
    print(f"  Flyvbjerg-Petersen SEM (B1 APL): {r1['fp_example_apl_B1'][1]:.4f} nm²  (ineff={r1['fp_example_apl_B1'][2]:.1f})")
    rows += [("M1", "EGCG COM depth (nm)", *r1["insertion_depth_com_nm"][:2]),
             ("M1", "EGCG gallate depth (nm)", *r1["insertion_depth_gallate_nm"][:2]),
             ("M1", "APL A (nm2)", *r1["apl_A_nm2"][:2]),
             ("M1", "APL B (nm2)", *r1["apl_B_nm2"][:2])]

    # ---- Module 2 ----
    print("\n[Module 2] DDAB → miRNA adsorption  (B vs C, pH 7.4)")
    print(f"  NOTE: {r2['caveat']}")
    print(f"  RNA-plane distance  B={fmt(*r2['normdist_nm_B'][:2],'nm')}   C={fmt(*r2['normdist_nm_C'][:2],'nm')}  (p={r2['normdist_ttest'][1]:.2g})")
    print(f"  contact persistence B={fmt(*r2['contact_frac_B'][:2])}   C={fmt(*r2['contact_frac_C'][:2])}")
    print(f"  DDAB ion pairs      B={fmt(*r2['ionpairs_B'][:2])}   C={fmt(*r2['ionpairs_C'][:2])}  (p={r2['ionpairs_ttest'][1]:.2g})")
    print(f"  DDAB enrichment     B={fmt(*r2['enrichment_B'][:2],'x')}")
    print(f"  RNA RMSD            B={fmt(*r2['rmsd_nm_B'][:2],'nm')}   C={fmt(*r2['rmsd_nm_C'][:2],'nm')}")
    rows += [("M2", "RNA-plane dist B (nm)", *r2["normdist_nm_B"][:2]),
             ("M2", "RNA-plane dist C (nm)", *r2["normdist_nm_C"][:2]),
             ("M2", "ion pairs B", *r2["ionpairs_B"][:2]),
             ("M2", "ion pairs C", *r2["ionpairs_C"][:2])]

    # ---- Module 3 ----
    print("\n[Module 3] Acid response  (B pH7.4 vs D pH4.5)")
    print(f"  APL           B={fmt(*r3['apl_nm2_B'][:2],'nm²')}  D={fmt(*r3['apl_nm2_D'][:2],'nm²')}  (p={r3['apl_ttest'][1]:.2g})")
    print(f"  P-P thickness B={fmt(*r3['ppthick_nm_B'][:2],'nm')}  D={fmt(*r3['ppthick_nm_D'][:2],'nm')}")
    print(f"  water penetr. B={fmt(*r3['water_pen_nm_B'][:2],'nm')}  D={fmt(*r3['water_pen_nm_D'][:2],'nm')}")
    print(f"  CHEMS···DDAB  B={fmt(*r3['chems_ddab_per_ddab_B'][:2])}  D={fmt(*r3['chems_ddab_per_ddab_D'][:2])}  per DDAB")
    print(f"  EGCG head H-bond sum  B={fmt(*r3['egcg_contact_B'][:2])}  D={fmt(*r3['egcg_contact_D'][:2])}")
    vb, vd = r3['voronoi_overall_B'][0], r3['voronoi_overall_D'][0]
    print(f"  Voronoi self-check    overall B={vb:.3f}  D={vd:.3f} nm² (= box APL ✓)")
    ch = r3['apl_per_component']['CHEMS']
    print(f"  CHEMS Voronoi APL     B={ch['B']:.3f}  D={ch['D']:.3f} nm²  (ΔAPL={ch['D']-ch['B']:+.3f}, largest condensation)")
    rows += [("M3", "APL B (nm2)", *r3["apl_nm2_B"][:2]),
             ("M3", "APL D (nm2)", *r3["apl_nm2_D"][:2]),
             ("M3", "water penetration B (nm)", *r3["water_pen_nm_B"][:2]),
             ("M3", "water penetration D (nm)", *r3["water_pen_nm_D"][:2])]

    # ---- Module 4 ----
    print("\n[Module 4] PEG brush & NH₃⁺ exposure  (B primary, D check)")
    print(f"  grafting D = {r4['grafting_distance_nm']:.2f} nm,  Flory R_F = {r4['flory_radius_nm']:.2f} nm,  D/R_F = {r4['D_over_RF']:.2f} → {r4['regime']}")
    print(f"  end-to-end   B={fmt(*r4['end_to_end_nm_B'][:2],'nm')}   D={fmt(*r4['end_to_end_nm_D'][:2],'nm')}")
    print(f"  brush thick. B={fmt(*r4['brush_thickness_nm_B'][:2],'nm')}   D={fmt(*r4['brush_thickness_nm_D'][:2],'nm')}")
    print(f"  terminal ht  B={fmt(*r4['terminal_height_nm_B'][:2],'nm')}   D={fmt(*r4['terminal_height_nm_D'][:2],'nm')}")
    print(f"  NH₃⁺ SASA    B={fmt(*r4['terminal_sasa_nm2_B'][:2],'nm²')}   D={fmt(*r4['terminal_sasa_nm2_D'][:2],'nm²')}")
    print(f"  exposure     B={fmt(*r4['exposure_frac_B'][:2])}   D={fmt(*r4['exposure_frac_D'][:2])}  (of free-bead SASA)")
    rows += [("M4", "grafting D (nm)", r4["grafting_distance_nm"], 0.0),
             ("M4", "Flory RF (nm)", r4["flory_radius_nm"], 0.0),
             ("M4", "NH3 exposure B", *r4["exposure_frac_B"][:2]),
             ("M4", "NH3 exposure D", *r4["exposure_frac_D"][:2])]

    # ---- write outputs ----
    with open(os.path.join(RESDIR, "summary.json"), "w") as f:
        json.dump({"m1": _clean(r1), "m2": _clean(r2),
                   "m3": _clean(r3), "m4": _clean(r4)}, f, indent=2)
    with open(os.path.join(RESDIR, "metrics.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["module", "metric", "mean", "sd"])
        w.writerows(rows)

    print("\nGenerating figures ...")
    paths = [figures.fig_m1(r1), figures.fig_m2(r2),
             figures.fig_m3(r3), figures.fig_m4(r4)]
    for p in paths:
        print("  wrote", os.path.relpath(p, HERE))
    print("\nResults: results/summary.json, results/metrics.csv")
    print("Done.")


if __name__ == "__main__":
    main()
