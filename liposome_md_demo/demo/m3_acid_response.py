"""
Module 3 - acid-triggered membrane changes & release precursors.
Scheme 3.3. Compares B (CHEMS -1, pH 7.4) and D (CHEMS neutral, pH 4.5).

Observables:
  * area-per-lipid, overall and per component
  * bilayer (P-P) thickness and hydrophobic thickness
  * tail order SCD (DPPC, oleyl alcohol)
  * water penetration depth below the phosphate plane
  * CHEMS carboxyl-O ... DDAB N+ proximity pairs (per DDAB)
  * EGCG-membrane contact frequency (headgroup H-bond sum)
"""

from __future__ import annotations
import numpy as np
from . import config as C, synth, stats
from .geometry import count_pairs_within
from .voronoi import periodic_cell_areas


def _voronoi_apl(tr: synth.Trajectory):
    """Per-component and overall APL from periodic 2-D Voronoi tessellation of
    the labelled headgroup lattice. Returns (overall_mean, {component: mean})."""
    mask = tr.vor_frames >= C.EQUIL_DISCARD_FRAMES
    per_comp = {name: [] for name in C.COMPOSITION}
    overall = []
    for k in np.where(mask)[0]:
        areas = periodic_cell_areas(tr.vor_pts[k], tr.Lx, tr.Ly)
        overall.append(np.nanmean(areas))
        for name in C.COMPOSITION:
            sel = tr.vor_labels == name
            per_comp[name].append(np.nanmean(areas[sel]))
    return float(np.mean(overall)), {n: float(np.mean(v)) for n, v in per_comp.items()}


def _water_penetration(tr: synth.Trajectory):
    """Mean depth (nm) that water penetrates below the phosphate plane:
    average of (half - |z|) over water molecules lying inside the plane."""
    half = tr.phos_half
    absz = np.abs(tr.water_z)
    inside = absz[absz < half]
    if len(inside) == 0:
        return 0.0
    return float((half - inside).mean())


def _chems_ddab_pairs(tr: synth.Trajectory):
    if tr.ddab_N.shape[1] == 0:
        return np.nan
    mask = tr.geo_frames >= C.EQUIL_DISCARD_FRAMES
    per = []
    for k in np.where(mask)[0]:
        n = count_pairs_within(tr.chems_O[k], tr.ddab_N[k], C.IONPAIR_NM)
        per.append(n / tr.ddab_N.shape[1])
    return float(np.mean(per))


def _egcg_contact_freq(tr: synth.Trajectory):
    """Membrane H-bond contact frequency = summed occupancy over headgroup partners."""
    if not tr.has_egcg:
        return np.nan
    head = ["DPPC_PO", "DPPC_CO", "CHEMS"]
    return float(sum(tr.hbond[p].mean() for p in head))


def run():
    B = synth.load_group("B")
    D = synth.load_group("D")
    out = {"module": "3_acid_response", "compare": "B (pH7.4) vs D (pH4.5)"}

    for g, grp in (("B", B), ("D", D)):
        out[f"apl_nm2_{g}"] = stats.replicate_mean_sd(
            [np.mean(tr.apl_t[tr.analysis]) for tr in grp])
        out[f"ppthick_nm_{g}"] = stats.replicate_mean_sd(
            [np.mean(tr.ppthick_t[tr.analysis]) for tr in grp])
        out[f"hydrophobic_nm_{g}"] = stats.replicate_mean_sd(
            [np.mean(tr.ppthick_t[tr.analysis]) - 0.90 for tr in grp])
        out[f"scd_dppc_{g}"] = stats.replicate_mean_sd([np.mean(tr.scd_dppc) for tr in grp])
        out[f"scd_oleyl_{g}"] = stats.replicate_mean_sd([np.mean(tr.scd_oleyl) for tr in grp])
        out[f"water_pen_nm_{g}"] = stats.replicate_mean_sd([_water_penetration(tr) for tr in grp])
        out[f"chems_ddab_per_ddab_{g}"] = stats.replicate_mean_sd([_chems_ddab_pairs(tr) for tr in grp])
        out[f"egcg_contact_{g}"] = stats.replicate_mean_sd([_egcg_contact_freq(tr) for tr in grp])

    # per-component APL from REAL periodic 2-D Voronoi tessellation.
    comp = {name: {} for name in C.COMPOSITION}
    vor_overall = {}
    for g, grp in (("B", B), ("D", D)):
        overalls, percomps = [], []
        for tr in grp:
            o, pc = _voronoi_apl(tr)
            overalls.append(o); percomps.append(pc)
        vor_overall[g] = stats.replicate_mean_sd(overalls)
        for name in C.COMPOSITION:
            comp[name][g] = float(np.mean([pc[name] for pc in percomps]))
    out["apl_per_component"] = comp
    # algorithm self-check: Voronoi overall mean should equal Lx*Ly/256 (box APL)
    out["voronoi_overall_B"] = vor_overall["B"]
    out["voronoi_overall_D"] = vor_overall["D"]

    # key between-group test
    out["apl_ttest"] = stats.welch_t([np.mean(tr.apl_t[tr.analysis]) for tr in B],
                                     [np.mean(tr.apl_t[tr.analysis]) for tr in D])
    out["_profiles"] = {
        "B": {"apl_t": B[0].apl_t.tolist(), "t": B[0].t_ns.tolist()},
        "D": {"apl_t": D[0].apl_t.tolist(), "t": D[0].t_ns.tolist()},
    }
    return out
