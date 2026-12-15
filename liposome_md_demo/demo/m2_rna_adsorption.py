"""
Module 2 - DDAB-driven surface adsorption of miR-30a-5p.
Scheme 3.2. Compares B (+DDAB) and C (DDAB -> DPPC) at pH 7.4.

Observables (computed per frame from coordinates):
  * minimum RNA-lipid heavy-atom distance  (contact if <= 0.45 nm)
  * RNA COM normal distance to the near phosphate plane
  * contact-persistence fraction
  * DDAB N+ ... RNA non-bridging phosphate-O ion pairs (<= 0.45 nm)
  * RNA radius of gyration and backbone RMSD
  * lateral enrichment of DDAB around the RNA footprint
"""

from __future__ import annotations
import numpy as np
from . import config as C, synth, stats
from .geometry import min_distance, radius_of_gyration, rmsd_to_ref


def _dedup_ion_pairs(ddab_N, phosO, cutoff):
    """Count DISTINCT (DDAB, nucleotide) ion pairs. phosO: (n_nt, 2, 3) carries
    OP1/OP2; a nucleotide counts once however many of its oxygens are in range
    (scheme 3.2 de-duplication)."""
    if ddab_N.shape[0] == 0:
        return 0
    n_nt = phosO.shape[0]
    flat = phosO.reshape(n_nt * 2, 3)
    d2 = ((ddab_N[:, None, :] - flat[None, :, :]) ** 2).sum(-1)   # (nddab, 2*nt)
    close = d2 <= cutoff * cutoff
    nt_close = close.reshape(ddab_N.shape[0], n_nt, 2).any(axis=2)  # (nddab, nt)
    return int(nt_close.sum())      # distinct (DDAB, nucleotide) pairs


def _analyse(tr: synth.Trajectory):
    nf = len(tr.geo_frames)
    mindist = np.empty(nf)
    normdist = np.empty(nf)
    ionpairs = np.empty(nf)
    rg = np.empty(nf)
    rmsd = np.empty(nf)
    ref = tr.rna_beads[0]
    for k in range(nf):
        beads = tr.rna_beads[k]
        # lipid heavy-atom cloud the RNA can touch = headgroups (+ DDAB N if any)
        cloud = tr.head_xyz[k]
        if tr.ddab_N.shape[1] > 0:
            cloud = np.vstack([cloud, tr.ddab_N[k]])
        mindist[k] = min_distance(beads, cloud)
        pu = tr.phos_up_t[tr.geo_frames[k]]
        normdist[k] = beads[:, 2].mean() - pu
        ionpairs[k] = _dedup_ion_pairs(tr.ddab_N[k], tr.rna_phosO[k], C.IONPAIR_NM)
        rg[k] = radius_of_gyration(beads)
        rmsd[k] = rmsd_to_ref(beads, ref)

    # restrict scalar summaries to post-equilibration geo frames
    mask = tr.geo_frames >= C.EQUIL_DISCARD_FRAMES
    contact_frac = float((mindist[mask] <= C.CONTACT_RNA_LIPID_NM).mean())

    # lateral DDAB enrichment: local density near RNA footprint / mean density
    enrich = np.nan
    if tr.ddab_N.shape[1] > 0:
        x0, y0 = tr.Lx * 0.5, tr.Ly * 0.5
        rloc = 2.5  # nm RNA-footprint radius
        locs = []
        for k in np.where(mask)[0]:
            d = np.sqrt((tr.ddab_N[k][:, 0] - x0) ** 2 + (tr.ddab_N[k][:, 1] - y0) ** 2)
            local = (d <= rloc).sum() / (np.pi * rloc ** 2)
            glob = tr.ddab_N.shape[1] / (tr.Lx * tr.Ly)
            locs.append(local / glob)
        enrich = float(np.mean(locs))

    return dict(
        t=tr.geo_frames * tr.dt,
        mindist=mindist, normdist=normdist, ionpairs=ionpairs, rg=rg, rmsd=rmsd,
        contact_frac=contact_frac,
        mean_norm=float(normdist[mask].mean()),
        mean_ionpairs=float(ionpairs[mask].mean()),
        mean_rg=float(rg[mask].mean()),
        mean_rmsd=float(rmsd[mask].mean()),
        enrich=enrich,
    )


def run():
    B = synth.load_group("B")
    Cg = synth.load_group("C")
    out = {"module": "2_rna_adsorption", "compare": "B vs C (pH 7.4)"}

    res = {"B": [_analyse(tr) for tr in B], "C": [_analyse(tr) for tr in Cg]}
    out["_timeseries"] = res  # kept for figures

    for g in ("B", "C"):
        out[f"normdist_nm_{g}"] = stats.replicate_mean_sd([r["mean_norm"] for r in res[g]])
        out[f"contact_frac_{g}"] = stats.replicate_mean_sd([r["contact_frac"] for r in res[g]])
        out[f"ionpairs_{g}"] = stats.replicate_mean_sd([r["mean_ionpairs"] for r in res[g]])
        out[f"rg_nm_{g}"] = stats.replicate_mean_sd([r["mean_rg"] for r in res[g]])
        out[f"rmsd_nm_{g}"] = stats.replicate_mean_sd([r["mean_rmsd"] for r in res[g]])
    out["enrichment_B"] = stats.replicate_mean_sd([r["enrich"] for r in res["B"]])

    out["caveat"] = ("Removing 30 DDAB shifts net membrane charge -60 -> -90, so "
                     "B vs C compares with-DDAB vs without-DDAB formulations, not a "
                     "constant-charge single-factor isolation (scheme 1.2 / 3.2).")
    out["normdist_ttest"] = stats.welch_t([r["mean_norm"] for r in res["B"]],
                                          [r["mean_norm"] for r in res["C"]])
    out["ionpairs_ttest"] = stats.welch_t([r["mean_ionpairs"] for r in res["B"]],
                                          [r["mean_ionpairs"] for r in res["C"]])
    return out
