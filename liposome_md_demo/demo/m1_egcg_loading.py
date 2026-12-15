"""
Module 1 - EGCG localisation & non-covalent interactions in the membrane.
Scheme 3.1. Compares groups A (no EGCG) and B (+EGCG) at pH 7.4.

Observables (all computed from coordinates / state series):
  * number-density profile of EGCG COM and gallate along the membrane normal
  * insertion depth of COM and gallate below the phosphate plane
  * molecular orientation (COM->gallate vs outward normal)
  * H-bond occupancy and lifetime per partner (P=O, C=O, CHEMS, Chol, oleyl, water)
  * tail order parameter SCD and area-per-lipid, A vs B
"""

from __future__ import annotations
import numpy as np
from . import config as C, synth, stats
from .geometry import density_profile


def _hbond_occ_lifetime(state, dt_ns):  # dt_ns = fine H-bond frame spacing
    """Occupancy = fraction bound; lifetime = mean bound-run length (ns)."""
    occ = float(state.mean())
    # run-length encode the bound (==1) stretches
    runs, cur = [], 0
    for s in state:
        if s == 1:
            cur += 1
        elif cur:
            runs.append(cur); cur = 0
    if cur:
        runs.append(cur)
    life = float(np.mean(runs) * dt_ns) if runs else 0.0
    return occ, life


def run():
    A = synth.load_group("A")
    B = synth.load_group("B")
    out = {"module": "1_egcg_loading", "compare": "A vs B (pH 7.4)"}

    # ---- insertion depth & orientation (B only; A has no EGCG) ----
    depth_com, depth_gal, orient = [], [], []
    com_z_pool, gal_z_pool, phos_pool = [], [], []
    for tr in B:
        depth_com.append(np.mean(tr.egcg_depth_com))
        depth_gal.append(np.mean(tr.egcg_depth_gal))
        orient.append(np.mean(tr.egcg_orient_deg))
        com_z_pool.append(tr.egcg_com_z)
        gal_z_pool.append(tr.egcg_gal_z)
        phos_pool.append(np.full_like(tr.egcg_com_z, np.mean(tr.phos_up_t[tr.analysis])))
    out["insertion_depth_com_nm"] = stats.replicate_mean_sd(depth_com)
    out["insertion_depth_gallate_nm"] = stats.replicate_mean_sd(depth_gal)
    out["orientation_deg"] = stats.replicate_mean_sd(orient)

    # density profile relative to the phosphate plane (z=0 at plane)
    com_rel = np.concatenate(com_z_pool) - np.concatenate(phos_pool)
    gal_rel = np.concatenate(gal_z_pool) - np.concatenate(phos_pool)
    cc, dc = density_profile(com_rel, -2.0, 1.0, nbins=60)
    cg, dg = density_profile(gal_rel, -2.0, 1.0, nbins=60)
    out["density_z"] = cc.tolist()
    out["density_com"] = dc.tolist()
    out["density_gallate"] = dg.tolist()

    # ---- H-bonds (B) ----
    partners = list(B[0].hbond.keys())
    hb = {}
    for p in partners:
        occs, lifes = [], []
        for tr in B:
            o, l = _hbond_occ_lifetime(tr.hbond[p], tr.hbond_dt)
            occs.append(o); lifes.append(l)
        hb[p] = {"occupancy": stats.replicate_mean_sd(occs),
                 "lifetime_ns": stats.replicate_mean_sd(lifes)}
    out["hbonds"] = hb

    # ---- SCD and APL, A vs B ----
    scd_A = [np.mean(tr.scd_dppc) for tr in A]
    scd_B = [np.mean(tr.scd_dppc) for tr in B]
    apl_A = [np.mean(tr.apl_t[tr.analysis]) for tr in A]
    apl_B = [np.mean(tr.apl_t[tr.analysis]) for tr in B]
    out["scd_dppc_A"] = stats.replicate_mean_sd(scd_A)
    out["scd_dppc_B"] = stats.replicate_mean_sd(scd_B)
    out["scd_profile_A"] = np.mean([tr.scd_dppc for tr in A], axis=0).tolist()
    out["scd_profile_B"] = np.mean([tr.scd_dppc for tr in B], axis=0).tolist()
    out["apl_A_nm2"] = stats.replicate_mean_sd(apl_A)
    out["apl_B_nm2"] = stats.replicate_mean_sd(apl_B)
    out["apl_ttest"] = stats.welch_t(apl_A, apl_B)
    out["scd_ttest"] = stats.welch_t(scd_A, scd_B)

    # single-trajectory uncertainty example (Flyvbjerg-Petersen on B rep1 APL)
    out["fp_example_apl_B1"] = stats.flyvbjerg_petersen(B[0].apl_t[B[0].analysis])
    return out
