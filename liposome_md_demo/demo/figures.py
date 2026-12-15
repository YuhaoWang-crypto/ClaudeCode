"""Publication-style validation figures. Every figure is watermarked SYNTHETIC
because it is generated from synthetic trajectories (dataviz rule: the note must
travel with the figure, not only live in chat)."""

from __future__ import annotations
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from . import config as C

plt.rcParams.update({
    "figure.dpi": 130, "savefig.dpi": 130,
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
    "axes.edgecolor": "#888", "axes.linewidth": 0.8,
    "axes.grid": True, "grid.color": C.GRID, "grid.linewidth": 0.6,
    "text.color": C.TEXT_PRIMARY, "axes.labelcolor": C.TEXT_PRIMARY,
    "xtick.color": C.TEXT_SECONDARY, "ytick.color": C.TEXT_SECONDARY,
    "legend.frameon": False,
})
CL = C.GROUP_COLOR
OUTDIR = os.path.join(os.path.dirname(os.path.dirname(__file__)), "figures")


def _watermark(fig):
    fig.text(0.5, 0.5, "SYNTHETIC DEMO", fontsize=40, color="#000000",
             alpha=0.06, ha="center", va="center", rotation=30, zorder=0,
             fontweight="bold")
    fig.text(0.995, 0.005, "synthetic trajectories — validates the analysis "
             "pipeline, not production results", fontsize=6,
             color=C.TEXT_SECONDARY, ha="right", va="bottom")


def _save(fig, name):
    os.makedirs(OUTDIR, exist_ok=True)
    _watermark(fig)
    path = os.path.join(OUTDIR, name)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    return path


def _bar(ax, labels, means, sds, colors, ylabel, title):
    x = np.arange(len(labels))
    ax.bar(x, means, yerr=sds, color=colors, width=0.6, capsize=4,
           error_kw=dict(lw=1, ecolor=C.TEXT_SECONDARY))
    ax.set_xticks(x); ax.set_xticklabels(labels)
    ax.set_ylabel(ylabel); ax.set_title(title)


# ----------------------------------------------------------------------------
def fig_m1(r):
    fig, ax = plt.subplots(2, 2, figsize=(9, 6.6))
    z = np.array(r["density_z"])
    ax[0, 0].fill_between([-2, 0], 0, 1, color="#eee", zorder=0)
    ax[0, 0].plot(z, r["density_com"], color=CL["B"], lw=2, label="EGCG COM")
    ax[0, 0].plot(z, r["density_gallate"], color=CL["D"], lw=2, label="gallate")
    ax[0, 0].axvline(0, color=C.TEXT_SECONDARY, ls="--", lw=1)
    ax[0, 0].set_xlabel("z relative to phosphate plane (nm)")
    ax[0, 0].set_ylabel("normalised density")
    ax[0, 0].set_title("(a) EGCG depth distribution (B)")
    ax[0, 0].legend()
    ax[0, 0].text(-1.0, ax[0, 0].get_ylim()[1]*0.9, "membrane\ninterior",
                  color=C.TEXT_SECONDARY, fontsize=7, ha="center")

    m_com, s_com, _ = r["insertion_depth_com_nm"]
    m_gal, s_gal, _ = r["insertion_depth_gallate_nm"]
    _bar(ax[0, 1], ["COM", "gallate"], [m_com, m_gal], [s_com, s_gal],
         [CL["B"], CL["D"]], "depth below phosphate (nm)", "(b) insertion depth (B)")

    partners = list(r["hbonds"].keys())
    occ = [r["hbonds"][p]["occupancy"][0] for p in partners]
    occe = [r["hbonds"][p]["occupancy"][1] for p in partners]
    y = np.arange(len(partners))
    ax[1, 0].barh(y, occ, xerr=occe, color=CL["B"], height=0.6,
                  error_kw=dict(lw=1, ecolor=C.TEXT_SECONDARY))
    ax[1, 0].set_yticks(y); ax[1, 0].set_yticklabels(partners)
    ax[1, 0].set_xlabel("H-bond occupancy"); ax[1, 0].set_title("(c) EGCG H-bonds (B)")
    ax[1, 0].invert_yaxis()

    ax[1, 1].plot(r["scd_profile_A"], color=CL["A"], marker="o", ms=3, label="A (no EGCG)")
    ax[1, 1].plot(r["scd_profile_B"], color=CL["B"], marker="s", ms=3, label="B (+EGCG)")
    ax[1, 1].set_xlabel("carbon index"); ax[1, 1].set_ylabel("-SCD")
    t, p = r["scd_ttest"]
    ax[1, 1].set_title(f"(d) tail order A vs B  (p={p:.2g})")
    ax[1, 1].legend()
    fig.suptitle("Module 1 — EGCG loading & membrane interaction (A vs B)", fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    return _save(fig, "module1_egcg_loading.png")


def fig_m2(r):
    ts = r["_timeseries"]
    fig, ax = plt.subplots(2, 2, figsize=(9, 6.6))

    for g in ("B", "C"):
        t = ts[g][0]["t"]
        nd = np.vstack([x["normdist"] for x in ts[g]])
        ax[0, 0].plot(t, nd.mean(0), color=CL[g], lw=2, label=g)
        ax[0, 0].fill_between(t, nd.mean(0)-nd.std(0), nd.mean(0)+nd.std(0),
                              color=CL[g], alpha=0.2)
    ax[0, 0].axhline(C.CONTACT_RNA_LIPID_NM, color=C.TEXT_SECONDARY, ls=":", lw=1)
    ax[0, 0].set_xlabel("time (ns)"); ax[0, 0].set_ylabel("RNA COM to plane (nm)")
    ax[0, 0].set_title("(a) RNA-membrane distance"); ax[0, 0].legend(title="group")

    for g in ("B", "C"):
        t = ts[g][0]["t"]
        ip = np.vstack([x["ionpairs"] for x in ts[g]])
        ax[0, 1].plot(t, ip.mean(0), color=CL[g], lw=2, label=g)
    ax[0, 1].set_xlabel("time (ns)"); ax[0, 1].set_ylabel("DDAB N⁺···RNA-PO ion pairs")
    ax[0, 1].set_title("(b) ion pairs vs time"); ax[0, 1].legend(title="group")

    cb, cbe, _ = r["contact_frac_B"]; cc, cce, _ = r["contact_frac_C"]
    _bar(ax[1, 0], ["B", "C"], [cb, cc], [cbe, cce], [CL["B"], CL["C"]],
         "contact-persistence fraction", "(c) RNA-lipid contact persistence")

    labels = ["Rg (nm)", "RMSD (nm)"]
    bmean = [r["rg_nm_B"][0], r["rmsd_nm_B"][0]]; bsd = [r["rg_nm_B"][1], r["rmsd_nm_B"][1]]
    cmean = [r["rg_nm_C"][0], r["rmsd_nm_C"][0]]; csd = [r["rg_nm_C"][1], r["rmsd_nm_C"][1]]
    x = np.arange(2); w = 0.35
    ax[1, 1].bar(x-w/2, bmean, w, yerr=bsd, color=CL["B"], capsize=3, label="B")
    ax[1, 1].bar(x+w/2, cmean, w, yerr=csd, color=CL["C"], capsize=3, label="C")
    ax[1, 1].set_xticks(x); ax[1, 1].set_xticklabels(labels)
    ax[1, 1].set_ylabel("nm"); ax[1, 1].set_title("(d) RNA conformation"); ax[1, 1].legend()

    fig.suptitle("Module 2 — DDAB-driven miRNA adsorption (B vs C)", fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    return _save(fig, "module2_rna_adsorption.png")


def fig_m3(r):
    fig, ax = plt.subplots(2, 2, figsize=(9, 6.6))
    p = r["_profiles"]
    ax[0, 0].plot(p["B"]["t"], p["B"]["apl_t"], color=CL["B"], lw=1.2, label="B (pH7.4)")
    ax[0, 0].plot(p["D"]["t"], p["D"]["apl_t"], color=CL["D"], lw=1.2, label="D (pH4.5)")
    ax[0, 0].set_xlabel("time (ns)"); ax[0, 0].set_ylabel("APL (nm²)")
    tt, pp = r["apl_ttest"]
    ax[0, 0].set_title(f"(a) area-per-lipid  (p={pp:.2g})"); ax[0, 0].legend()

    comp = r["apl_per_component"]
    names = list(comp.keys())
    bvals = [comp[n]["B"] for n in names]; dvals = [comp[n]["D"] for n in names]
    x = np.arange(len(names)); w = 0.4
    ax[0, 1].bar(x-w/2, bvals, w, color=CL["B"], label="B")
    ax[0, 1].bar(x+w/2, dvals, w, color=CL["D"], label="D")
    ax[0, 1].set_xticks(x); ax[0, 1].set_xticklabels(names, rotation=40, ha="right", fontsize=7)
    ax[0, 1].set_ylabel("component APL (nm²)"); ax[0, 1].set_title("(b) per-component APL")
    ax[0, 1].legend()

    labels = ["P-P\nthickness", "hydrophobic", "water\npenetration"]
    bmean = [r["ppthick_nm_B"][0], r["hydrophobic_nm_B"][0], r["water_pen_nm_B"][0]]
    bsd = [r["ppthick_nm_B"][1], r["hydrophobic_nm_B"][1], r["water_pen_nm_B"][1]]
    dmean = [r["ppthick_nm_D"][0], r["hydrophobic_nm_D"][0], r["water_pen_nm_D"][0]]
    dsd = [r["ppthick_nm_D"][1], r["hydrophobic_nm_D"][1], r["water_pen_nm_D"][1]]
    x = np.arange(3); w = 0.38
    ax[1, 0].bar(x-w/2, bmean, w, yerr=bsd, color=CL["B"], capsize=3, label="B")
    ax[1, 0].bar(x+w/2, dmean, w, yerr=dsd, color=CL["D"], capsize=3, label="D")
    ax[1, 0].set_xticks(x); ax[1, 0].set_xticklabels(labels)
    ax[1, 0].set_ylabel("nm"); ax[1, 0].set_title("(c) membrane geometry & hydration")
    ax[1, 0].legend()

    labels = ["CHEMS···DDAB\nper DDAB", "EGCG head\nH-bond sum", "SCD DPPC"]
    bmean = [r["chems_ddab_per_ddab_B"][0], r["egcg_contact_B"][0], r["scd_dppc_B"][0]]
    bsd = [r["chems_ddab_per_ddab_B"][1], r["egcg_contact_B"][1], r["scd_dppc_B"][1]]
    dmean = [r["chems_ddab_per_ddab_D"][0], r["egcg_contact_D"][0], r["scd_dppc_D"][0]]
    dsd = [r["chems_ddab_per_ddab_D"][1], r["egcg_contact_D"][1], r["scd_dppc_D"][1]]
    x = np.arange(3); w = 0.38
    ax[1, 1].bar(x-w/2, bmean, w, yerr=bsd, color=CL["B"], capsize=3, label="B")
    ax[1, 1].bar(x+w/2, dmean, w, yerr=dsd, color=CL["D"], capsize=3, label="D")
    ax[1, 1].set_xticks(x); ax[1, 1].set_xticklabels(labels, fontsize=7)
    ax[1, 1].set_ylabel("count / value"); ax[1, 1].set_title("(d) ion pairing & drug contact")
    ax[1, 1].legend()

    fig.suptitle("Module 3 — Acid-triggered membrane change (B vs D)", fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    return _save(fig, "module3_acid_response.png")


def fig_m4(r):
    ch = r["_chains"]
    fig, ax = plt.subplots(2, 2, figsize=(9, 6.6))

    ax[0, 0].bar(["grafting D", "Flory R_F"], [r["grafting_distance_nm"], r["flory_radius_nm"]],
                 color=[CL["B"], CL["D"]], width=0.55)
    ax[0, 0].set_ylabel("nm")
    ax[0, 0].set_title(f"(a) brush regime: D/R_F = {r['D_over_RF']:.2f} → {r['regime']}")
    ax[0, 0].axhline(r["flory_radius_nm"], color=C.TEXT_SECONDARY, ls=":", lw=1)

    th_B = np.concatenate([x["term_h"] for x in ch["B"]])
    ax[0, 1].hist(th_B, bins=25, color=CL["B"], alpha=0.85)
    bt = r["brush_thickness_nm_B"][0]
    ax[0, 1].axvline(bt, color=C.TEXT_PRIMARY, ls="--", lw=1.2, label=f"brush edge {bt:.1f} nm")
    ax[0, 1].set_xlabel("terminal-N height above plane (nm)")
    ax[0, 1].set_ylabel("chains"); ax[0, 1].set_title("(b) terminal-NH₃⁺ height (B)")
    ax[0, 1].legend()

    labels = ["end-to-end", "Rg", "terminal\nheight"]
    bmean = [r["end_to_end_nm_B"][0], r["rg_nm_B"][0], r["terminal_height_nm_B"][0]]
    bsd = [r["end_to_end_nm_B"][1], r["rg_nm_B"][1], r["terminal_height_nm_B"][1]]
    dmean = [r["end_to_end_nm_D"][0], r["rg_nm_D"][0], r["terminal_height_nm_D"][0]]
    dsd = [r["end_to_end_nm_D"][1], r["rg_nm_D"][1], r["terminal_height_nm_D"][1]]
    x = np.arange(3); w = 0.38
    ax[1, 0].bar(x-w/2, bmean, w, yerr=bsd, color=CL["B"], capsize=3, label="B")
    ax[1, 0].bar(x+w/2, dmean, w, yerr=dsd, color=CL["D"], capsize=3, label="D")
    ax[1, 0].set_xticks(x); ax[1, 0].set_xticklabels(labels)
    ax[1, 0].set_ylabel("nm"); ax[1, 0].set_title("(c) PEG chain dimensions"); ax[1, 0].legend()

    eb, ebe, _ = r["exposure_frac_B"]; ed, ede, _ = r["exposure_frac_D"]
    _bar(ax[1, 1], ["B", "D"], [eb, ed], [ebe, ede], [CL["B"], CL["D"]],
         "NH₃⁺ SASA / free-bead SASA", "(d) terminal-amine exposure")
    ax[1, 1].axhline(1.0, color=C.TEXT_SECONDARY, ls=":", lw=1)
    ax[1, 1].set_ylim(0, 1.05)

    fig.suptitle("Module 4 — PEG brush & terminal-amine exposure (B, D)", fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    return _save(fig, "module4_peg_exposure.png")
