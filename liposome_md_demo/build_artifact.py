#!/usr/bin/env python3
"""Assemble the interactive single-file HTML report from the upgraded pipeline.
Runs m1..m4, extracts the arrays the UI needs, inlines them as JSON, writes
artifact/index.html (self-contained, vanilla JS SVG charts)."""
from __future__ import annotations
import os, json, sys
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from demo import m1_egcg_loading, m2_rna_adsorption, m3_acid_response, m4_peg_exposure
from demo import config as C

HERE = os.path.dirname(__file__)


def rr(x, n=3):
    if isinstance(x, np.ndarray):
        x = x.tolist()
    if isinstance(x, (list, tuple)):
        return [rr(v, n) for v in x]
    return round(float(x), n)


def build_data():
    r1 = m1_egcg_loading.run(); r2 = m2_rna_adsorption.run()
    r3 = m3_acid_response.run(); r4 = m4_peg_exposure.run()

    # ---- m2 time series (mean/sd + per replicate) ----
    ts = r2["_timeseries"]
    t = list(np.round(ts["B"][0]["t"], 1))
    def stack(g, key): return np.vstack([x[key] for x in ts[g]])
    m2 = dict(
        t=t,
        nd_B_mean=rr(stack("B", "normdist").mean(0)), nd_B_sd=rr(stack("B", "normdist").std(0)),
        nd_C_mean=rr(stack("C", "normdist").mean(0)), nd_C_sd=rr(stack("C", "normdist").std(0)),
        nd_B_reps=[rr(x["normdist"]) for x in ts["B"]],
        nd_C_reps=[rr(x["normdist"]) for x in ts["C"]],
        ion_B=rr(stack("B", "ionpairs").mean(0)), ion_C=rr(stack("C", "ionpairs").mean(0)),
        contact_B=rr(r2["contact_frac_B"][:2]), contact_C=rr(r2["contact_frac_C"][:2]),
        ionpairs_B=rr(r2["ionpairs_B"][:2]), ionpairs_C=rr(r2["ionpairs_C"][:2]),
        normdist_B=rr(r2["normdist_nm_B"][:2]), normdist_C=rr(r2["normdist_nm_C"][:2]),
        enrich_B=rr(r2["enrichment_B"][:2]), rmsd_B=rr(r2["rmsd_nm_B"][:2]), rmsd_C=rr(r2["rmsd_nm_C"][:2]),
        caveat=("去除 30 个 DDAB 使膜净电荷 −60 → −90，故 B vs C 反映『含/不含 "
                "DDAB 配方』的整体差异，而非恒定膜电荷下的单因素剥离（方案 1.2 / 3.2）。"),
        p=rr(r2["ionpairs_ttest"][1], 6),
    )

    # ---- m4 terminal-height histogram (B) ----
    th = np.concatenate([x["term_h"] for x in r4["_chains"]["B"]])
    counts, edges = np.histogram(th, bins=22)
    m4 = dict(
        graftD=rr(r4["grafting_distance_nm"], 2), RF=rr(r4["flory_radius_nm"], 2),
        DoverRF=rr(r4["D_over_RF"], 2), regime=r4["regime"],
        hist_edges=rr(edges, 2), hist_counts=[int(c) for c in counts],
        brush_B=rr(r4["brush_thickness_nm_B"][:2]), termh_B=rr(r4["terminal_height_nm_B"][:2]),
        e2e_B=rr(r4["end_to_end_nm_B"][:2]), rg_B=rr(r4["rg_nm_B"][:2]),
        exposure_B=rr(r4["exposure_frac_B"][:2]), exposure_D=rr(r4["exposure_frac_D"][:2]),
        sasa_B=rr(r4["terminal_sasa_nm2_B"][:2]),
    )

    data = dict(
        groups={k: C.GROUPS[k]["label"] for k in "ABCD"},
        palette=C.GROUP_COLOR,
        m1=dict(
            z=rr(r1["density_z"]), com=rr(r1["density_com"], 4), gal=rr(r1["density_gallate"], 4),
            depth_com=rr(r1["insertion_depth_com_nm"][:2]), depth_gal=rr(r1["insertion_depth_gallate_nm"][:2]),
            orient=rr(r1["orientation_deg"][:2]),
            hbonds=[dict(p=p, occ=rr(d["occupancy"][0]), occ_sd=rr(d["occupancy"][1]),
                         life=rr(d["lifetime_ns"][0]), life_sd=rr(d["lifetime_ns"][1]))
                    for p, d in r1["hbonds"].items()],
            apl_A=rr(r1["apl_A_nm2"][:2]), apl_B=rr(r1["apl_B_nm2"][:2]),
            scd_A=rr(r1["scd_dppc_A"][:2]), scd_B=rr(r1["scd_dppc_B"][:2]),
            scdA=rr(r1["scd_profile_A"]), scdB=rr(r1["scd_profile_B"]),
            p_apl=rr(r1["apl_ttest"][1], 4),
        ),
        m2=m2,
        m3=dict(
            components=[dict(name=n, B=rr(v["B"]), D=rr(v["D"]))
                        for n, v in r3["apl_per_component"].items()],
            vorB=rr(r3["voronoi_overall_B"][:2]), vorD=rr(r3["voronoi_overall_D"][:2]),
            apl_B=rr(r3["apl_nm2_B"][:2]), apl_D=rr(r3["apl_nm2_D"][:2]),
            pp_B=rr(r3["ppthick_nm_B"][:2]), pp_D=rr(r3["ppthick_nm_D"][:2]),
            water_B=rr(r3["water_pen_nm_B"][:2]), water_D=rr(r3["water_pen_nm_D"][:2]),
            chems_B=rr(r3["chems_ddab_per_ddab_B"][:2]), chems_D=rr(r3["chems_ddab_per_ddab_D"][:2]),
            egcg_B=rr(r3["egcg_contact_B"][:2]), egcg_D=rr(r3["egcg_contact_D"][:2]),
            p_apl=rr(r3["apl_ttest"][1], 4),
        ),
        m4=m4,
    )
    return data


if __name__ == "__main__":
    data = build_data()
    os.makedirs(os.path.join(HERE, "artifact"), exist_ok=True)
    tpl = open(os.path.join(HERE, "demo", "artifact_template.html"), encoding="utf-8").read()
    html = tpl.replace("/*__DATA__*/", json.dumps(data, ensure_ascii=False))
    out = os.path.join(HERE, "artifact", "index.html")
    open(out, "w", encoding="utf-8").write(html)
    print("wrote", out, f"({os.path.getsize(out)/1024:.0f} KB)")
