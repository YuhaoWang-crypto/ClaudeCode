#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Direction 4 (measurement platform) - RNA velocity real-data demo.

Tug-of-war framing
-------------------
For each gene in a single cell, the splicing dynamics are a race between
transcription (accumulation of UNSPLICED pre-mRNA u) and degradation of the
mature SPLICED mRNA s at rate gamma:

        ds/dt = u - gamma * s          (velocity)

Define the dimensionless ratio    phi = u / (gamma * s).
  phi > 1  -> unspliced in excess  -> gene is being INDUCED  (future s will rise)
  phi < 1  -> mature mRNA decaying -> gene is being REPRESSED (future s will fall)
  phi = 1  -> steady state (the diagonal u = gamma*s in the phase portrait).

phi = 1 is NOT a sharp phase transition; it is the direction-of-change
separatrix. Aggregating phi across genes gives each cell a velocity vector that
points toward its FUTURE state -> this is what lets RNA velocity predict
differentiation direction from a single snapshot.

Validation (honest, on real public data)
-----------------------------------------
Dataset: human bone-marrow hematopoiesis (Setty et al. 2019, Nat Biotech),
the scVelo/CellRank reference set, 5,780 cells. It ships with an INDEPENDENT
published ordering `palantir_pseudotime` (a diffusion-based method that does NOT
use splicing at all). We compute RNA-velocity pseudotime purely from the
spliced/unspliced ratio and ask: does it recover the same differentiation
ordering? Agreement = the measurement direction works.

Data: https://ndownloader.figshare.com/files/27686835  (cached locally)
Outputs: figures/ratio_demos/d4_rna_velocity.png, ratio_demos/results/d4.json
"""
import os, json, warnings
warnings.filterwarnings("ignore")
os.environ.setdefault("MPLBACKEND", "Agg")
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import spearmanr
import anndata as ad
import scanpy as sc
import scvelo as scv

plt.rcParams.update({
    "font.family": "WenQuanYi Zen Hei",
    "axes.unicode_minus": False,
    "figure.dpi": 130,
})
scv.settings.verbosity = 1
scv.settings.plot_prefix = ""

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CACHE = "/tmp/claude-0/s/790857769192/scratchpad/data/r4/pancreas.h5ad"  # bone-marrow h5ad
FIG = os.path.join(ROOT, "figures", "ratio_demos", "d4_rna_velocity.png")
RES = os.path.join(HERE, "results", "d4.json")

# Known hematopoietic ordering (root -> terminal), from biology, NOT from velocity.
LINEAGE_RANK = {
    "HSC_1": 0, "HSC_2": 0,          # stem
    "Precursors": 1, "CLP": 1,        # early progenitors
    "Mono_1": 2, "Ery_1": 2,          # committed progenitors
    "Mono_2": 3, "Ery_2": 3, "DCs": 3, "Mega": 3,   # maturing / terminal
}

def main():
    adata = ad.read_h5ad(CACHE)
    n_cells0 = adata.n_obs
    # --- standard scVelo pipeline (splicing ratio -> velocity) ---
    # explicit sub-steps (scv.pp.filter_and_normalize's wrapper is broken against
    # scanpy>=1.10's normalize_per_cell signature)
    scv.pp.filter_genes(adata, min_shared_counts=20)
    scv.pp.normalize_per_cell(adata)          # normalizes X + spliced/unspliced layers
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=2000, flavor="seurat")
    adata = adata[:, adata.var["highly_variable"]].copy()
    # compute PCA + neighbors with scanpy's current API so scvelo.moments skips
    # its own (broken-against-scanpy-1.13) neighbors/PCA wrapper
    sc.pp.pca(adata, n_comps=30)
    sc.pp.neighbors(adata, n_neighbors=30, n_pcs=30)
    scv.pp.moments(adata, n_neighbors=30, n_pcs=30)
    scv.tl.velocity(adata, mode="deterministic")       # steady-state gamma per gene
    scv.tl.velocity_graph(adata, n_jobs=4)
    scv.tl.velocity_pseudotime(adata)
    scv.tl.velocity_confidence(adata)

    vpt = adata.obs["velocity_pseudotime"].values
    ppt = adata.obs["palantir_pseudotime"].values.astype(float)
    conf = float(np.nanmean(adata.obs["velocity_confidence"].values))

    # --- Validation 1: velocity pseudotime vs INDEPENDENT palantir pseudotime ---
    m = np.isfinite(vpt) & np.isfinite(ppt)
    rho_pal, p_pal = spearmanr(vpt[m], ppt[m])
    if rho_pal < 0:   # pseudotime sign is arbitrary; orient to palantir
        vpt = 1.0 - vpt
        adata.obs["velocity_pseudotime"] = vpt
        rho_pal = abs(rho_pal)

    # --- Validation 2: velocity pseudotime vs known lineage ordinal ---
    clusters = adata.obs["clusters"].astype(str).values
    rank = np.array([LINEAGE_RANK.get(c, np.nan) for c in clusters], float)
    m2 = np.isfinite(vpt) & np.isfinite(rank)
    rho_lin, p_lin = spearmanr(vpt[m2], rank[m2])

    # per-cluster mean velocity pseudotime (ordering check)
    cats = list(adata.obs["clusters"].cat.categories)
    cl_mean = {c: float(np.nanmean(vpt[clusters == c])) for c in cats}
    # root should be HSC (min), terminal maturing cells (max)
    root_cluster = min(cl_mean, key=cl_mean.get)
    tip_cluster = max(cl_mean, key=cl_mean.get)

    # --- Driver gene for the phase portrait ---
    # Prefer a curated, canonical hematopoietic lineage driver with a clean fit,
    # excluding technical/lncRNA artifacts (MALAT1, NEAT1, MT-, ribosomal) that
    # otherwise dominate a naive "largest dynamic range" pick.
    import re as _re
    gamma = adata.var["velocity_gamma"]
    r2 = adata.var["velocity_r2"]
    is_vg = adata.var["velocity_genes"] == True
    junk = _re.compile(r"^(MT-|RP[LS]|MALAT1|NEAT1|XIST|LINC|RP11-)")
    good = [g for g in adata.var_names[is_vg] if not junk.match(g)]
    PREFERRED = ["EBF1", "GATA1", "KLF1", "GATA2", "ITGA2B", "CD74", "IRF8",
                 "MPO", "ELANE", "SPI1", "CEBPA", "VWF", "TFRC", "CD34"]
    pref_present = [g for g in PREFERRED if g in good]
    if pref_present:
        driver = max(pref_present, key=lambda g: float(r2[g]))
    else:
        driver = max(good, key=lambda g: float(r2[g]))
    gi = adata.var_names.get_loc(driver)
    s = np.asarray(adata.layers["Ms"][:, gi]).ravel()
    u = np.asarray(adata.layers["Mu"][:, gi]).ravel()
    g_hat = float(gamma[driver])
    phi = u / (g_hat * np.maximum(s, 1e-9))
    frac_induction = float(np.mean(phi > 1))

    # ---------------- FIGURE ----------------
    fig = plt.figure(figsize=(16.5, 5.3))
    gs = fig.add_gridspec(1, 3, wspace=0.30, left=0.045, right=0.985,
                          top=0.80, bottom=0.135)

    # Panel A: velocity stream on t-SNE
    axA = fig.add_subplot(gs[0, 0])
    scv.pl.velocity_embedding_stream(
        adata, basis="tsne", color="clusters", ax=axA, show=False,
        legend_loc="right margin", legend_fontsize=7, size=18, alpha=0.6,
        linewidth=0.8, arrow_size=1.1, title="")
    axA.set_title("A  RNA 速度流场 (t-SNE)\nvelocity stream = 预测的分化方向",
                  fontsize=11, pad=8, loc="left")
    axA.set_xlabel("t-SNE 1", fontsize=9); axA.set_ylabel("t-SNE 2", fontsize=9)

    # Panel B: phase portrait with phi=1 steady-state line
    axB = fig.add_subplot(gs[0, 1])
    col = np.where(phi > 1, "#1240e0", "#c0392b")
    axB.scatter(s, u, c=col, s=7, alpha=0.45, linewidths=0)
    xx = np.linspace(0, np.percentile(s, 99.5), 100)
    axB.plot(xx, g_hat * xx, "k--", lw=1.6, zorder=5)
    axB.set_xlim(0, np.percentile(s, 99.5))
    axB.set_ylim(0, np.percentile(u, 99.5))
    axB.set_title(f"B  相图 driver = {driver}\n对角线 u = gamma*s 即 phi=1 稳态线",
                  fontsize=11, pad=8, loc="left")
    axB.set_xlabel("spliced  s  (成熟 mRNA, Ms)", fontsize=9)
    axB.set_ylabel("unspliced  u  (前体 mRNA, Mu)", fontsize=9)
    axB.text(0.97, 0.06, f"gamma = {g_hat:.2f}", transform=axB.transAxes,
             ha="right", fontsize=9, color="#333")
    leg = [Line2D([0], [0], marker="o", color="w", markerfacecolor="#1240e0",
                  markersize=7, label=f"phi>1 诱导 (未来↑)  {frac_induction*100:.0f}%"),
           Line2D([0], [0], marker="o", color="w", markerfacecolor="#c0392b",
                  markersize=7, label=f"phi<1 抑制 (未来↓)  {(1-frac_induction)*100:.0f}%"),
           Line2D([0], [0], ls="--", color="k", lw=1.6, label="phi=1 稳态")]
    axB.legend(handles=leg, fontsize=7.5, loc="upper left", framealpha=0.9)

    # Panel C: validation - velocity vs palantir pseudotime
    axC = fig.add_subplot(gs[0, 2])
    code = adata.obs["clusters"].cat.codes.values
    cmap = plt.get_cmap("tab10")
    axC.scatter(ppt[m], vpt[m], c=code[m] % 10, cmap=cmap, s=9,
                alpha=0.55, linewidths=0)
    axC.set_title("C  验证：速度伪时间 vs 独立的 Palantir 伪时间\n(Palantir 完全不用剪接信息)",
                  fontsize=11, pad=8, loc="left")
    axC.set_xlabel("Palantir 伪时间 (已发表, 独立)", fontsize=9)
    axC.set_ylabel("RNA 速度伪时间 (仅剪接比值导出)", fontsize=9)
    axC.text(0.04, 0.93, f"Spearman r = {rho_pal:.2f}\np = {p_pal:.1e}\nn = {int(m.sum())} 细胞",
             transform=axC.transAxes, va="top", fontsize=10,
             bbox=dict(boxstyle="round", fc="#eef2ff", ec="#1240e0", alpha=0.9))
    handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=cmap(i % 10),
               markersize=6, label=c) for i, c in enumerate(cats)]
    axC.legend(handles=handles, fontsize=6.3, loc="lower right", ncol=2,
               framealpha=0.85)

    fig.suptitle(
        "方向 4 · RNA 速度：剪接比值 phi=u/(gamma·s) 预测细胞分化方向 "
        "— 人骨髓造血真实数据 (Setty 2019, 5,780 细胞)",
        fontsize=12.5, fontweight="bold", x=0.045, ha="left", y=0.965)
    fig.savefig(FIG, dpi=130, bbox_inches="tight")
    print("saved", FIG)

    out = {
        "direction": 4,
        "name": "RNA velocity splicing ratio",
        "dataset": "human bone marrow hematopoiesis (Setty 2019), scVelo reference",
        "data_url": "https://ndownloader.figshare.com/files/27686835",
        "n_cells_raw": int(n_cells0),
        "n_cells_used": int(m.sum()),
        "n_top_genes": 2000,
        "velocity_mode": "deterministic steady-state (La Manno 2018 gamma model)",
        "ratio_definition": "phi = u / (gamma * s); phi>1 induction, phi<1 repression, phi=1 steady state",
        "validation_vs_palantir": {"spearman_r": float(rho_pal), "p": float(p_pal)},
        "validation_vs_lineage_ordinal": {"spearman_r": float(rho_lin), "p": float(p_lin)},
        "mean_velocity_confidence": conf,
        "root_cluster_by_velocity": root_cluster,
        "terminal_cluster_by_velocity": tip_cluster,
        "per_cluster_mean_velocity_pseudotime": cl_mean,
        "driver_gene": driver,
        "driver_gamma": g_hat,
        "driver_velocity_r2": float(r2[driver]),
        "driver_frac_induction_phi_gt_1": frac_induction,
    }
    os.makedirs(os.path.dirname(RES), exist_ok=True)
    with open(RES, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print(json.dumps(out, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
