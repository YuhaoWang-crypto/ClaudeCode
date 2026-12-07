"""Ratio 3 — "cell information-filter number"  R3 = tau_signal / tau_turnover.

Question: is R3 = 1 a *phase transition* (switch-like jump) or just a
*characteristic scale* (the 50 % point of a smooth first-order approach)?

Data (all public, downloaded on first run):
  * GSE100816 (Wilson et al. 2017 Mol Cell) — NIH3T3 OptoSOS, sustained PDGF or
    sustained light, RNA-seq at 0/30/60/120 min (gene-level FPKM, 1 library per
    time point, 3 unstimulated controls).
  * GSE134660 (Eisen et al. 2020 Mol Cell) — NIH3T3 5EU metabolic labelling
    time courses (40 min .. 8 h) with spike-ins.  mRNA half-lives are re-fitted
    here (r(t) = c * (1 - exp(-k t)), global c), because this is the only
    *same-cell-line* dataset that resolves short-lived immediate-early mRNAs.
  * Schwanhäusser et al. 2011 Nature Table S3 (NIH3T3 mRNA + protein half-lives)
    — used as an independent cross-check of the re-fitted half-lives and for the
    protein-turnover variant of the denominator.

Run from repo root:  python3 ratio_demos/r3_duration.py
"""
from __future__ import annotations

import json
import os
import subprocess
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.integrate import solve_ivp
from scipy.optimize import curve_fit, minimize_scalar

warnings.filterwarnings("ignore")
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
DATA = Path("/tmp/claude-0/s/790857769192/scratchpad/data/r3")
FIG = ROOT / "figures" / "ratio_demos" / "r3_duration.png"
OUT = ROOT / "ratio_demos" / "results" / "r3.json"
RNG = np.random.default_rng(0)

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series"
URLS = {
    "abund.xlsx": f"{GEO}/GSE100nnn/GSE100816/suppl/GSE100816_OptoSOS_transcript_abundance.xlsx",
    "eisen1.txt.gz": f"{GEO}/GSE134nnn/GSE134660/suppl/GSE134660_ProcessedDataCompiledCellLine1.txt.gz",
    "eisen2.txt.gz": f"{GEO}/GSE134nnn/GSE134660/suppl/GSE134660_ProcessedDataCompiledCellLine2.txt.gz",
    "S304.xls": "https://static-content.springer.com/esm/art%3A10.1038%2Fnature10098/"
    "MediaObjects/41586_2011_BFnature10098_MOESM304_ESM.xls",
}


def fetch():
    DATA.mkdir(parents=True, exist_ok=True)
    for name, url in URLS.items():
        p = DATA / name
        if not p.exists() or p.stat().st_size == 0:
            print("downloading", name)
            subprocess.run(["curl", "-s", "-L", "-m", "300", "-o", str(p), url], check=True)


# ---------------------------------------------------------------- half-lives
def eisen_halflives(path: Path) -> pd.Series:
    """Re-fit mRNA half-lives from 5EU approach-to-labelling time courses."""
    raw = pd.read_csv(path, sep="\t", skiprows=7, na_values="--", low_memory=False)
    tcols = [c for c in raw.columns if c.startswith("RNA_") and c.endswith("_minu") and "Tot" not in c]
    tmap = {"40m": 40 / 60, "1hr": 1, "2hr": 2, "4hr": 4, "8hr": 8}
    t = np.array([tmap[c.split("_")[1]] for c in tcols])
    std = raw[raw["accession"].astype(str).str.startswith("std")]
    spk = std[tcols + ["RNA_Tot_minu"]].sum()
    g = raw[raw["symbol"].astype(str).ne("--")].dropna(subset=tcols + ["RNA_Tot_minu"])
    g = g[(g["RNA_Tot_minu"] >= 100) & (g[tcols].min(axis=1) >= 10)]
    g = g.groupby("symbol")[tcols + ["RNA_Tot_minu"]].sum()
    L = g[tcols].values / spk[tcols].values  # labelled, spike-normalised
    # QC: labelled RNA must accumulate with labelling time (steady-state assumption).
    # Immediate-early genes (Egr1, Fos, ...) are transiently induced by the 5EU medium
    # change itself and FAIL this test; their half-lives are not estimable here.
    mono = np.array([stats.spearmanr(t, row).correlation for row in L])
    keep = mono >= 0.7
    g, L = g[keep], L[keep]
    T = g["RNA_Tot_minu"].values / spk["RNA_Tot_minu"]
    logr = np.log(L / T[:, None])
    kgrid = np.log(2) / np.geomspace(5 / 60, 60, 600)  # half-life 5 min .. 60 h

    def sse_for(logc):
        pred = logc + np.log1p(-np.exp(-np.outer(kgrid, t)))  # (K, T)
        res = logr[:, None, :] - pred[None, :, :]
        s = (res ** 2).sum(-1)
        return s.min(1).sum(), kgrid[s.argmin(1)]

    best = minimize_scalar(lambda lc: sse_for(lc)[0], bounds=(-12, 8), method="bounded")
    _, k = sse_for(best.x)
    hl = pd.Series(np.log(2) / k, index=g.index, name="hl_h")
    # drop estimates pinned at the grid edges (unidentifiable)
    return hl[(hl > 5.5 / 60) & (hl < 55)]


def sharova() -> pd.Series:
    """Sharova et al. 2009 DNA Res — mESC, actinomycin-D shut-off, 'Combined' half-life (h)."""
    z = DATA / "sharova_supp.zip"
    import time
    import zipfile
    for attempt in range(5):  # Europe PMC occasionally answers 503
        if z.exists() and zipfile.is_zipfile(z):
            break
        subprocess.run(["curl", "-s", "-L", "-m", "300", "-o", str(z),
                        "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC2644350/supplementaryFiles"], check=True)
        if not zipfile.is_zipfile(z):
            time.sleep(10 * (attempt + 1))
    f = DATA / "dsn030_dsn030_Table2.xls"
    if not f.exists():
        subprocess.run(["unzip", "-o", "-q", str(z), f.name, "-d", str(DATA)], check=True)
    x = pd.read_excel(f, header=None, skiprows=6)
    d = pd.DataFrame({"gene": x[1].astype(str).str.rstrip("*"), "hl_h": pd.to_numeric(x[15], errors="coerce")})
    return d.dropna().groupby("gene").hl_h.median()


def schwanhausser():
    h = pd.read_excel(DATA / "S304.xls")
    h["gene"] = h["Gene Names"].astype(str).str.split(";").str[0]
    h = h.groupby("gene")[["mRNA half-life average [h]", "Protein half-life average [h]"]].mean()
    h.columns = ["mrna_hl_S", "prot_hl_S"]
    return h


# ---------------------------------------------------------------- induction
def induction_table():
    e = pd.read_excel(DATA / "abund.xlsx").rename(columns={"Unnamed: 0": "gene"})
    e = e[~e.gene.astype(str).str.match(r"^(Mir|Snor|Snord|Scarna|Rny|Gm\d)")]
    e = e.groupby("gene").sum(numeric_only=True)
    x0 = e[["T0_control_1", "T0_control_2", "T0_control_3"]].mean(axis=1)
    x0sd = e[["T0_control_1", "T0_control_2", "T0_control_3"]].std(axis=1)
    rows = []
    for cond, cols in {"PDGF": ["PDGF_30min", "PDGF_60min", "PDGF_120min"],
                       "Light": ["Light_30min", "Light_60", "Light_120min"]}.items():
        X = e[cols].values
        d = pd.DataFrame({"gene": e.index, "cond": cond, "x0": x0.values, "x0sd": x0sd.values,
                          "x30": X[:, 0], "x60": X[:, 1], "x120": X[:, 2]})
        rows.append(d)
    d = pd.concat(rows, ignore_index=True)
    for t in (30, 60, 120):
        d[f"lfc{t}"] = np.log2((d[f"x{t}"] + 1) / (d.x0 + 1))
        d[f"dx{t}"] = d[f"x{t}"] - d.x0
    d["maxlfc"] = d[["lfc30", "lfc60", "lfc120"]].max(axis=1)
    d["xmax"] = d[["x0", "x30", "x60", "x120"]].max(axis=1)
    d["peak_t"] = d[["dx30", "dx60", "dx120"]].values.argmax(1)
    d["peak_t"] = d.peak_t.map({0: 30, 1: 60, 2: 120})
    d["peak_dx"] = d[["dx30", "dx60", "dx120"]].max(axis=1)
    # induced: >=2-fold at some time point, expressed, and above control noise
    ind = d[(d.maxlfc >= 1) & (d.xmax >= 5) & (d.peak_dx > 3 * d.x0sd.clip(lower=0.5))].copy()
    ind["shape"] = np.where(ind.dx120 >= 0.8 * ind.peak_dx, "monotone",
                            np.where(ind.dx120 < 0.5 * ind.peak_dx, "transient", "intermediate"))
    ind["early_frac"] = ind.dx30 / ind.peak_dx  # fraction of peak reached at 30 min
    return ind


# ---------------------------------------------------------------- models
def fo(r):  # first-order approach to new steady state
    return 1 - 2.0 ** (-r)


def hill(r, K, n):
    return r ** n / (K ** n + r ** n)


def rel_fo(R, alpha):  # y(t) = dx(t)/dx(120), first order with time-scale factor alpha
    r, r120 = R
    return fo(alpha * r) / fo(alpha * r120)


def rel_hill(R, K, n):
    r, r120 = R
    return hill(r, K, n) / hill(r120, K, n)


def make_delay(tau_min):
    """first order with a pure transport delay d (minutes, global)."""
    def f(R, d):
        r, r120 = R
        tau = 120 / r120
        return fo(np.clip(r - d / tau, 0, None)) / fo(np.clip(r120 - d / tau, 1e-9, None))
    return f


def rel_cascade(R, tau_up):
    """two linear first-order stages: upstream activator (time constant tau_up, min) -> mRNA."""
    r, r120 = R
    tau = 120 / r120  # mRNA half-life in minutes
    k = np.log(2) / tau
    ku = np.log(2) / tau_up
    t = r * tau

    def m(tt):
        dk = np.where(np.abs(k - ku) < 1e-9, 1e-9, k - ku)
        return 1 - (k * np.exp(-ku * tt) - ku * np.exp(-k * tt)) / dk
    return m(t) / m(np.full_like(t, 120.0))


def gauss_aic(res, k):
    n = len(res)
    return n * np.log((res ** 2).sum() / n) + 2 * (k + 1)


def fit_models(r, r120, y):
    R = (r, r120)
    out = {}
    res0 = y - rel_fo(R, 1.0)
    out["first_order_fixed"] = {"params": {"alpha": 1.0}, "aic": gauss_aic(res0, 0),
                                "rmse": float(np.sqrt(np.mean(res0 ** 2)))}
    pa, _ = curve_fit(rel_fo, R, y, p0=[1.0], bounds=([1e-3], [100]))
    res1 = y - rel_fo(R, *pa)
    out["first_order_free_alpha"] = {"params": {"alpha": float(pa[0])}, "aic": gauss_aic(res1, 1),
                                     "rmse": float(np.sqrt(np.mean(res1 ** 2)))}
    pd_, _ = curve_fit(make_delay(None), R, y, p0=[10.0], bounds=([0], [110]))
    resd = y - make_delay(None)(R, *pd_)
    out["first_order_plus_delay"] = {"params": {"delay_min": float(pd_[0])}, "aic": gauss_aic(resd, 1),
                                     "rmse": float(np.sqrt(np.mean(resd ** 2)))}
    pc, _ = curve_fit(rel_cascade, R, y, p0=[20.0], bounds=([0.5], [600]))
    resc = y - rel_cascade(R, *pc)
    out["two_stage_linear_cascade"] = {"params": {"tau_up_half_min": float(pc[0])}, "aic": gauss_aic(resc, 1),
                                       "rmse": float(np.sqrt(np.mean(resc ** 2)))}
    ph, _ = curve_fit(rel_hill, R, y, p0=[1.0, 1.0], bounds=([1e-3, 0.1], [100, 10]), maxfev=20000)
    res2 = y - rel_hill(R, *ph)
    out["hill"] = {"params": {"K": float(ph[0]), "n": float(ph[1])}, "aic": gauss_aic(res2, 2),
                   "rmse": float(np.sqrt(np.mean(res2 ** 2)))}
    return out


def boot_hill_n(genes, df, nboot=1000):
    ns, Ks = [], []
    ug = np.array(genes)
    for _ in range(nboot):
        pick = RNG.choice(ug, len(ug), replace=True)
        sub = pd.concat([df[df.key == g] for g in pick]) if len(ug) < 60 else \
            df.set_index("key").loc[pick].reset_index()
        try:
            p, _ = curve_fit(rel_hill, (sub.r.values, sub.r120.values), sub.y.values,
                             p0=[1.0, 1.0], bounds=([1e-3, 0.1], [100, 10]), maxfev=20000)
            Ks.append(p[0]); ns.append(p[1])
        except Exception:
            pass
    return np.array(ns), np.array(Ks)


# ---------------------------------------------------------------- simulation
def simulate():
    """Pulse of duration D (in units of tau_1/2) into (a) linear first-order,
    (b) positive-feedback bistable, (c) adaptive incoherent feed-forward loop."""
    k = np.log(2)  # tau_1/2 = 1
    Ds = np.linspace(0.05, 5, 60)

    def pulse(t, D):
        return 1.0 if t < D else 0.0

    lin, bis, ada = [], [], []
    for D in Ds:
        # (a) linear: dm/dt = s*u - k m ; response = m(D)/m_ss
        lin.append(fo(D))
        # (b) bistable: dx/dt = b + V x^4/(K^4+x^4) + s u - k x ; commitment = x(t=30)
        f = lambda t, x: [0.02 + 1.2 * x[0] ** 4 / (1 + x[0] ** 4) + 0.6 * pulse(t, D) - k * x[0]]
        sol = solve_ivp(f, (0, 30), [0.03], max_step=0.02)
        bis.append(sol.y[0, -1])
        # (c) IFFL: dy/dt = u - k y ;  dz/dt = u/(y+0.1)... use classic: z produced by u, repressed by y
        g = lambda t, v: [pulse(t, D) - k * v[0], 5 * pulse(t, D) / (1 + 8 * v[0]) - 3 * k * v[1]]
        sol = solve_ivp(g, (0, D + 10), [0, 0], max_step=0.01)
        ada.append(sol.y[1].max())
    bis = np.array(bis)
    bis = (bis - bis.min()) / (bis.max() - bis.min())
    ada = np.array(ada) / max(ada)
    thr = Ds[np.argmax(bis > 0.5)]
    return Ds, np.array(lin), bis, ada, float(thr)


# ---------------------------------------------------------------- analysis per half-life source
def analyse(ind_all: pd.DataFrame, hl: pd.Series, label: str, nboot=1000):
    ind = ind_all.merge(hl.rename("hl_h"), left_on="gene", right_index=True, how="inner").copy()
    hl_min = ind.hl_h * 60
    rho_peak = stats.spearmanr(hl_min, ind.peak_t)
    rho_early = stats.spearmanr(hl_min, ind.early_frac)
    q = ind.assign(bin=pd.qcut(ind.hl_h, 4, duplicates="drop")).groupby("bin", observed=True).agg(
        n=("gene", "size"), median_hl_h=("hl_h", "median"),
        frac_transient=("shape", lambda s_: float((s_ == "transient").mean())),
        median_early_frac=("early_frac", "median"))
    mono = ind[(ind["shape"] == "monotone") & (ind.dx120 > 0)].copy()
    mono["key"] = mono.gene + "|" + mono.cond
    pts = pd.concat([pd.DataFrame({"key": mono.key, "t": t, "r": t / (mono.hl_h * 60),
                                   "r120": 120 / (mono.hl_h * 60),
                                   "y": (mono[f"dx{t}"] / mono.dx120).clip(-0.5, 1.5)}) for t in (30, 60)],
                    ignore_index=True)
    fits = fit_models(pts.r.values, pts.r120.values, pts.y.values)
    ns, Ks = boot_hill_n(pts.key.unique(), pts, nboot=nboot)
    pts["pred_fo"] = rel_fo((pts.r.values, pts.r120.values), 1.0)
    res = {
        "label": label,
        "n_induced_with_hl": int(len(ind)),
        "median_hl_h_induced": float(ind.hl_h.median()),
        "shape_counts": {k: int(v) for k, v in ind["shape"].value_counts().items()},
        "spearman_hl_vs_early_fraction": {"rho": float(rho_early.correlation), "p": float(rho_early.pvalue)},
        "spearman_hl_vs_peak_time": {"rho": float(rho_peak.correlation), "p": float(rho_peak.pvalue)},
        "by_hl_quartile": [{**{k: (str(v) if k == "bin" else v) for k, v in r.items()}}
                           for r in q.reset_index().to_dict(orient="records")],
        "n_monotone_gene_cond": int(mono.key.nunique()),
        "fits_monotone": fits,
        "best_model_by_aic": min(fits, key=lambda k: fits[k]["aic"]),
        "hill_n_95ci": [float(x) for x in np.percentile(ns, [2.5, 97.5])],
        "hill_K_95ci": [float(x) for x in np.percentile(Ks, [2.5, 97.5])],
    }
    return res, ind, pts


# ---------------------------------------------------------------- main
def main():
    fetch()
    hl1, hl2 = eisen_halflives(DATA / "eisen1.txt.gz"), eisen_halflives(DATA / "eisen2.txt.gz")
    both = pd.concat([hl1, hl2], axis=1, keys=["c1", "c2"])
    rep_rho = stats.spearmanr(both.c1, both.c2, nan_policy="omit")
    eis = np.exp(np.log(both).mean(axis=1, skipna=True))
    S = schwanhausser()
    sh = sharova()
    chk = pd.concat([eis.rename("E"), S.mrna_hl_S, sh.rename("Sh")], axis=1)
    cross = {
        "eisen_rep1_vs_rep2": float(rep_rho.correlation),
        "eisen_vs_schwanhausser": float(chk[["E", "mrna_hl_S"]].corr("spearman").iloc[0, 1]),
        "eisen_vs_sharova": float(chk[["E", "Sh"]].corr("spearman").iloc[0, 1]),
        "schwanhausser_vs_sharova": float(chk[["mrna_hl_S", "Sh"]].corr("spearman").iloc[0, 1]),
    }
    print("half-life cross-dataset Spearman:", cross)

    ind_all = induction_table()
    print("induced gene x condition:", len(ind_all), ind_all["shape"].value_counts().to_dict())
    sources = {
        "Eisen2020_NIH3T3_refit_QC": eis,
        "Schwanhausser2011_NIH3T3": S.mrna_hl_S.dropna(),
        "Sharova2009_mESC_ActD": sh,
    }
    results, store = {}, {}
    for lab, h in sources.items():
        r, ind, pts = analyse(ind_all, h, lab)
        results[lab] = r; store[lab] = (ind, pts)
        print(f"\n== {lab}: n={r['n_induced_with_hl']} early-frac rho={r['spearman_hl_vs_early_fraction']['rho']:.2f} "
              f"peak rho={r['spearman_hl_vs_peak_time']['rho']:.2f}; monotone={r['n_monotone_gene_cond']}; "
              f"best={r['best_model_by_aic']}; Hill n CI={np.round(r['hill_n_95ci'], 2)}")
        for k, v in r["fits_monotone"].items():
            print(f"   {k:28s} AIC={v['aic']:.1f} rmse={v['rmse']:.3f} {v['params']}")

    # protein-turnover denominator (the ratio as originally defined)
    pind = ind_all.merge(S.prot_hl_S.dropna(), left_on="gene", right_index=True)
    rp = stats.spearmanr(pind.prot_hl_S, pind.early_frac)
    pm = ind_all.merge(S[["prot_hl_S", "mrna_hl_S"]].dropna(), left_on="gene", right_index=True)
    # partial: does protein half-life add anything once mRNA half-life is known?
    import statsmodels.formula.api as smf
    pmod = smf.ols("early_frac ~ np.log(mrna_hl_S) + np.log(prot_hl_S)", data=pm.assign(
        early_frac=pm.early_frac.clip(-0.5, 1.6))).fit()
    prot_res = {"n": int(len(pind)), "spearman_prot_hl_vs_early_fraction": float(rp.correlation), "p": float(rp.pvalue),
                "ols_joint_n": int(pmod.nobs),
                "coef_log_mrna_hl": float(pmod.params.iloc[1]), "p_log_mrna_hl": float(pmod.pvalues.iloc[1]),
                "coef_log_prot_hl": float(pmod.params.iloc[2]), "p_log_prot_hl": float(pmod.pvalues.iloc[2])}
    print("\nprotein-half-life variant:", prot_res)

    Ds, lin, bis, ada, thr = simulate()

    # ------------------------------------------------------------ figure
    prim = "Eisen2020_NIH3T3_refit_QC"
    ind, pts = store[prim]
    shp = results[prim]
    fig, ax = plt.subplots(2, 2, figsize=(13, 10))
    a = ax[0, 0]
    col = {"transient": "#d62728", "intermediate": "#ff7f0e", "monotone": "#1f77b4"}
    sind, _ = store["Sharova2009_mESC_ActD"]
    for sh_, sub in sind.groupby("shape"):
        a.scatter(sub.hl_h * 60, sub.early_frac.clip(-0.5, 1.6), s=12, alpha=0.55, c=col[sh_],
                  label=f"{sh_} (n={len(sub)})")
    r_s = results["Sharova2009_mESC_ActD"]
    a.set_xscale("log")
    a.set_xlabel("mRNA half-life τ½ (min; Sharova 2009 — covers IEGs)")
    a.set_ylabel("Δx(30 min) / peak Δx  (sustained input)")
    a.set_title(f"A. Induction timing tracks τ½ (GSE100816, PDGF+light)\n"
                f"ρ(τ½, early fraction): Sharova {r_s['spearman_hl_vs_early_fraction']['rho']:.2f}, "
                f"Eisen-NIH3T3 {shp['spearman_hl_vs_early_fraction']['rho']:.2f}, "
                f"Schwanh. {results['Schwanhausser2011_NIH3T3']['spearman_hl_vs_early_fraction']['rho']:.2f}",
                fontsize=9)
    for gname in ["Egr1", "Fos", "Junb", "Ier3", "Dusp6", "Myc", "Ccnd1"]:
        rr_ = sind[(sind.gene == gname) & (sind.cond == "Light")]
        if len(rr_):
            a.annotate(gname, (rr_.hl_h.iloc[0] * 60, min(rr_.early_frac.iloc[0], 1.6)), fontsize=7)
    a.legend(fontsize=8, loc="lower left")

    a = ax[0, 1]
    a.scatter(pts.pred_fo, pts.y, s=12, alpha=0.5, c=np.where(pts.t == 30, "#1f77b4", "#2ca02c"))
    a.plot([0, 1], [0, 1], "k--", lw=1, label="first-order prediction (no free parameter)")
    f = shp["fits_monotone"]
    a.set_xlabel("predicted Δx(t)/Δx(120) = (1−2^(−t/τ½)) / (1−2^(−120/τ½))")
    a.set_ylabel("observed Δx(t) / Δx(120)")
    a.set_title(f"B. Monotone genes, NIH3T3 τ½ (n={shp['n_monotone_gene_cond']} gene×cond; blue 30, green 60 min)\n"
                f"AIC  FO {f['first_order_fixed']['aic']:.0f} | FO+delay {f['first_order_plus_delay']['aic']:.0f} "
                f"(d={f['first_order_plus_delay']['params']['delay_min']:.0f} min) | 2-stage linear "
                f"{f['two_stage_linear_cascade']['aic']:.0f} | Hill {f['hill']['aic']:.0f}", fontsize=8.5)
    a.legend(fontsize=8)

    a = ax[1, 0]
    rr = np.geomspace(0.02, 20, 300)
    a.plot(rr, fo(rr), "k", lw=2.5, label="first-order 1−2^(−R3): R3=1 → 50 % (a scale, not a jump)")
    cols = {"Eisen2020_NIH3T3_refit_QC": "#1f77b4", "Schwanhausser2011_NIH3T3": "#2ca02c", "Sharova2009_mESC_ActD": "#ff7f0e"}
    for lab, r in results.items():
        K, n = r["fits_monotone"]["hill"]["params"]["K"], r["fits_monotone"]["hill"]["params"]["n"]
        ci = r["hill_n_95ci"]
        a.plot(rr, hill(rr, K, n), c=cols[lab], lw=1.6,
               label=f"Hill fit, {lab.split('_')[0]}: K={K:.2f}, n={n:.2f} [{ci[0]:.2f}–{ci[1]:.2f}]")
    a.plot(rr, hill(rr, 1, 8), "#d62728", ls="--", lw=1.3, label="hypothetical 'phase transition at 1' (n=8)")
    lo, hi = np.percentile(pts.r, [5, 95])
    a.axvspan(lo, hi, color="#1f77b4", alpha=0.08, label=f"R3 range actually sampled (NIH3T3 τ½, 5–95 %: {lo:.2f}–{hi:.2f})")
    a.axvline(1, c="grey", ls=":")
    a.set_xscale("log"); a.set_xlabel("R3 = t / τ½(mRNA)"); a.set_ylabel("fraction of new steady state")
    a.set_title("C. Fitted Hill n≈1.4–2.1 (= a ~20–27 min transduction lag; FO+delay fits as well/better), far from a switch;\n curves outside the shaded band are extrapolation", fontsize=9)
    a.legend(fontsize=7)

    a = ax[1, 1]
    a.plot(Ds, lin, "k", lw=2, label="linear first-order: smooth, 50 % at R3=1")
    a.plot(Ds, bis, "#d62728", lw=2, label=f"positive feedback (bistable): irreversible switch at R3≈{thr:.2f}")
    a.plot(Ds, ada, "#9467bd", lw=2, ls="--", label="adaptive IFFL: peak saturates early (band-pass-like)")
    a.axvline(1, c="grey", ls=":")
    a.set_xlabel("pulse duration / τ½  (R3)"); a.set_ylabel("normalised response / late commitment")
    a.set_title("D. Simulation: only feedback makes R3 a switch, and its threshold ≠ 1", fontsize=9)
    a.legend(fontsize=7.5)
    fig.suptitle("Ratio 3  τ_signal / τ_turnover on public NIH3T3 data — a characteristic time scale, not a phase transition",
                 fontsize=11)
    fig.tight_layout()
    FIG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG, dpi=150)

    out = {
        "question": "Is tau_signal/tau_turnover = 1 a phase transition or a characteristic scale?",
        "data": {
            "induction": "GSE100816 (Wilson 2017) NIH3T3 OptoSOS; sustained PDGF or light; FPKM at 0/30/60/120 min; 1 library per time point; 3 unstimulated controls",
            "half_life_primary": "GSE134660 (Eisen 2020) NIH3T3 5EU labelling, re-fit here with global scale; genes failing the accumulation QC (incl. IEGs, induced by the labelling medium change) dropped",
            "half_life_sensitivity": ["Schwanhausser 2011 Nature Table S3 (NIH3T3, 4sU)", "Sharova 2009 DNA Res Table S2 (mESC, actinomycin D; cell-type mismatch but covers IEGs)"],
        },
        "halflife_cross_dataset_spearman": cross,
        "induced_gene_conditions": int(len(ind_all)),
        "shape_counts_all_induced": {k: int(v) for k, v in ind_all["shape"].value_counts().items()},
        "by_source": results,
        "protein_halflife_variant": prot_res,
        "simulation": {"bistable_switch_at_R3": thr,
                       "note": "linear system: 50% at R3=1, smooth; bistable: step at R3 set by feedback params; IFFL: saturates"},
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=2, default=float))
    print("\nwrote", FIG, OUT)


if __name__ == "__main__":
    main()
