"""
Module 4 - DSPE-PEG2000-NH2 conformation & terminal-amine accessibility.
Scheme 3.4. Primary analysis on B, cross-checked on D. Pure post-processing of
existing trajectories (no new sampling).

Observables:
  * mean grafting distance D = sqrt(APL / x), Flory radius RF = a N^0.6, regime D/RF
  * per-chain end-to-end distance and radius of gyration
  * brush thickness (95% of PEG monomer height above the phosphate plane)
  * back-folded chain fraction (terminal below chain midpoint)
  * terminal-N height distribution and fractional exposure
  * terminal-NH3+ solvent-accessible surface area (Shrake-Rupley, 0.14 nm probe)
"""

from __future__ import annotations
import numpy as np
from . import config as C, synth, stats
from .geometry import sasa_atom

BEAD_R = 0.20          # coarse EO-monomer bead radius (nm)
TERM_R = 0.155         # terminal N radius (nm)
FREE_SASA = 4 * np.pi * (TERM_R + C.SASA_PROBE_NM) ** 2   # fully exposed reference


def _chain_metrics(tr: synth.Trajectory):
    ch = tr.peg_chains                      # (n_chains, nmono+1, 3)
    z0 = tr.peg_anchor_z
    mono = ch[:, 1:, :]                     # exclude anchor
    # end-to-end & Rg per chain
    e2e = np.linalg.norm(ch[:, -1, :] - ch[:, 0, :], axis=1)
    rg = np.array([np.sqrt(((c - c.mean(0)) ** 2).sum(1).mean()) for c in mono])
    # heights above the anchor plane
    all_z = (mono[:, :, 2] - z0).ravel()
    brush_thick = float(np.percentile(all_z, 95))
    term_h = ch[:, -1, 2] - z0
    mid_h = ch[:, ch.shape[1] // 2, 2] - z0
    backfold = float((term_h < mid_h).mean())

    # SASA of each terminal bead; neighbours = all other beads + nearby headgroups
    allbeads = ch.reshape(-1, 3)
    heads = tr.head_xyz[0]
    sasas = []
    for c in range(ch.shape[0]):
        term = ch[c, -1, :]
        others = np.vstack([np.delete(ch[c], -1, axis=0),
                            np.delete(allbeads, c * ch.shape[1] + (ch.shape[1] - 1), axis=0),
                            heads])
        near = others[np.linalg.norm(others - term, axis=1) < 1.0]
        radii = np.full(len(near), BEAD_R)
        sasas.append(sasa_atom(term, TERM_R, near, radii, probe=C.SASA_PROBE_NM))
    sasas = np.array(sasas)
    return dict(e2e=e2e, rg=rg, brush=brush_thick, backfold=backfold,
                term_h=term_h, sasa=sasas,
                mean_e2e=float(e2e.mean()), mean_rg=float(rg.mean()),
                mean_term_h=float(term_h.mean()), mean_sasa=float(sasas.mean()),
                exposure=float(sasas.mean() / FREE_SASA))


def run():
    B = synth.load_group("B")
    D = synth.load_group("D")
    out = {"module": "4_peg_exposure", "compare": "B (primary), D (cross-check)"}

    # analytic brush-regime estimate (scheme 3.4)
    apl = np.mean([np.mean(tr.apl_t[tr.analysis]) for tr in B])
    x = C.PEG_FRACTION
    Dgraft = float(np.sqrt(apl / x))
    RF = float(C.PEG_KUHN_A_NM * C.PEG_N_MONOMERS ** 0.6)
    out["grafting_distance_nm"] = Dgraft
    out["flory_radius_nm"] = RF
    out["D_over_RF"] = Dgraft / RF
    out["regime"] = "brush" if Dgraft < RF else "mushroom"

    res = {"B": [_chain_metrics(tr) for tr in B], "D": [_chain_metrics(tr) for tr in D]}
    out["_chains"] = res
    for g in ("B", "D"):
        out[f"end_to_end_nm_{g}"] = stats.replicate_mean_sd([r["mean_e2e"] for r in res[g]])
        out[f"rg_nm_{g}"] = stats.replicate_mean_sd([r["mean_rg"] for r in res[g]])
        out[f"brush_thickness_nm_{g}"] = stats.replicate_mean_sd([r["brush"] for r in res[g]])
        out[f"backfold_frac_{g}"] = stats.replicate_mean_sd([r["backfold"] for r in res[g]])
        out[f"terminal_height_nm_{g}"] = stats.replicate_mean_sd([r["mean_term_h"] for r in res[g]])
        out[f"terminal_sasa_nm2_{g}"] = stats.replicate_mean_sd([r["mean_sasa"] for r in res[g]])
        out[f"exposure_frac_{g}"] = stats.replicate_mean_sd([r["exposure"] for r in res[g]])
    out["free_sasa_ref_nm2"] = float(FREE_SASA)
    return out
