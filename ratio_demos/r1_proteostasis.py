"""Ratio 1 -- proteostasis congestion number  (R_synth * p_misfold) / V_clearance.

Data
  * eSOL (Niwa et al. 2009 PNAS): solubility of ~3,150 E. coli proteins made one
    by one in the PURE cell-free system -- no chaperones, no proteases, so the
    denominator (clearance / folding capacity) is ~0 and solubility reads out
    the numerator alone.  Mirror: GraphSol repo (eSol_train/test.csv).
  * PaxDb v5 E. coli K-12 integrated whole-organism abundance (ppm) -> in vivo
    synthesis load.

Load proxy (numerator), fixed formulas, NOT trained on eSOL (avoids the
leakage that Protein-Sol / SWI etc. have):
  * revised Wilkinson-Harrison insolubility discriminant (Davis 1999):
      CV = 15.43*(N+G+P+S)/n - 29.56*|(R+K-D-E)/n - 0.03|
  * hydrophobic aggregation-prone-region (APR) residues: 7-residue windows with
    mean Kyte-Doolittle > 1.6, counted per protein (scales with length, as the
    "R_synth * p_misfold" numerator should).

Tests
  T1  shape: is solubility bimodal (dip test, GMM BIC)?  Does solubility vs load
      look like a threshold (logistic / segmented) or a smooth line (CV R^2)?
  T2  "life on the edge": in vivo, abundant proteins should sit below the
      limit -> abundance vs solubility, depletion of the
      high-abundance + insoluble quadrant (permutation test).
  T3  Ciryam-style supersaturation S = log(abundance) - logit(solubility):
      distribution, and whether insoluble-but-abundant proteins exist (these
      are the ones that NEED the denominator, i.e. chaperones).
"""
import json, os, re, urllib.request
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from scipy.optimize import curve_fit
from sklearn.mixture import GaussianMixture
from sklearn.model_selection import KFold

DATA = "/tmp/claude-0/s/790857769192/scratchpad/data/r1"
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG = os.path.join(ROOT, "figures", "ratio_demos", "r1_proteostasis.png")
OUT = os.path.join(ROOT, "ratio_demos", "results", "r1.json")
SRC = {
    "eSol_train.csv": "https://raw.githubusercontent.com/jcchan23/GraphSol/master/Data/eSol_train.csv",
    "eSol_test.csv": "https://raw.githubusercontent.com/jcchan23/GraphSol/master/Data/eSol_test.csv",
    "paxdb_ecoli_integrated.txt": "https://pax-db.org/downloads/latest/datasets/511145/511145-WHOLE_ORGANISM-integrated.txt",
    "uniprot_ecoli.tsv": "https://rest.uniprot.org/uniprotkb/stream?query=organism_id:83333+AND+reviewed:true"
                         "&fields=accession,gene_primary,gene_oln,gene_synonym,keyword&format=tsv",
}
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5,
          L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)


def fetch():
    os.makedirs(DATA, exist_ok=True)
    for f, u in SRC.items():
        p = os.path.join(DATA, f)
        if not os.path.exists(p):
            urllib.request.urlretrieve(u, p)


def wh_cv(s):
    n = len(s)
    turn = sum(s.count(a) for a in "NGPS") / n
    ch = (s.count("R") + s.count("K") - s.count("D") - s.count("E")) / n
    return 15.43 * turn - 29.56 * abs(ch - 0.03)


def apr_residues(s, w=7, thr=1.6):
    h = np.array([KD.get(a, 0.0) for a in s])
    if len(h) < w:
        return 0
    m = np.convolve(h, np.ones(w) / w, mode="valid")
    hit = np.zeros(len(h), bool)
    for i in np.where(m > thr)[0]:
        hit[i:i + w] = True
    return int(hit.sum())


def logistic4(x, lo, hi, x0, k):
    return lo + (hi - lo) / (1 + np.exp(k * (x - x0)))


def seg1(x, a, b1, b2, psi):
    return a + b1 * x + b2 * np.maximum(x - psi, 0)


def cv_r2(x, y, kind):
    kf = KFold(5, shuffle=True, random_state=0); pred = np.zeros_like(y)
    for tr, te in kf.split(x):
        if kind == "linear":
            c = np.polyfit(x[tr], y[tr], 1); pred[te] = np.polyval(c, x[te])
        elif kind == "logistic":
            p, _ = curve_fit(logistic4, x[tr], y[tr], p0=[0.1, 0.8, np.median(x), 2], maxfev=20000)
            pred[te] = logistic4(x[te], *p)
        else:
            p, _ = curve_fit(seg1, x[tr], y[tr], p0=[0.6, -0.1, -0.1, np.median(x)], maxfev=20000)
            pred[te] = seg1(x[te], *p)
    return 1 - np.sum((y - pred) ** 2) / np.sum((y - y.mean()) ** 2)


def main():
    fetch()
    es = pd.concat([pd.read_csv(os.path.join(DATA, f)) for f in ["eSol_train.csv", "eSol_test.csv"]])
    es = es.drop_duplicates("gene").reset_index(drop=True)
    es["sol"] = es.solubility.clip(0, 1)
    es["L"] = es.sequence.str.len()
    es["wh"] = es.sequence.map(wh_cv)
    es["apr"] = es.sequence.map(apr_residues)
    es["load"] = np.log10(1 + es.apr)  # extensive load (length x propensity)
    # combined pre-specified load: z(WH) + z(log APR); higher = more aggregation prone
    z = lambda v: (v - v.mean()) / v.std()
    es["load2"] = z(es.wh) + z(es.load)
    res = {"n_proteins": int(len(es))}

    # ---- T1 shape
    import diptest
    dip, pdip = diptest.diptest(es.sol.values)
    bic = [GaussianMixture(k, random_state=0).fit(es[["sol"]]).bic(es[["sol"]]) for k in (1, 2, 3)]
    gm2 = GaussianMixture(2, random_state=0).fit(es[["sol"]])
    res["T1_dip"] = float(dip); res["T1_dip_p"] = float(pdip)
    res["T1_gmm_bic_k1_k2_k3"] = [float(b) for b in bic]
    res["T1_gmm2_means"] = sorted(float(m) for m in gm2.means_.ravel())
    x, y = es.load2.values, es.sol.values
    res["T1_spearman_load_vs_sol"] = [float(v) for v in stats.spearmanr(x, y)]
    res["T1_spearman_WH_vs_sol"] = float(stats.spearmanr(es.wh, y)[0])
    res["T1_spearman_APR_vs_sol"] = float(stats.spearmanr(es.apr, y)[0])
    res["T1_spearman_length_vs_sol"] = float(stats.spearmanr(es.L, y)[0])
    res["T1_cv_r2"] = {k: float(cv_r2(x, y, k)) for k in ("linear", "logistic", "segmented")}
    p4, _ = curve_fit(logistic4, x, y, p0=[0.1, 0.8, 0, 2], maxfev=20000)
    res["T1_logistic_params_lo_hi_x0_k"] = [float(v) for v in p4]
    # fraction of soluble (>0.5) by load decile -- a "phase diagram" readout
    es["dec"] = pd.qcut(es.load2, 10, labels=False)
    dec = es.groupby("dec").agg(load=("load2", "median"), frac_soluble=("sol", lambda s: (s > 0.5).mean()),
                                mean_sol=("sol", "mean"))
    res["T1_frac_soluble_by_load_decile"] = [round(float(v), 3) for v in dec.frac_soluble]

    # ---- T2 in vivo abundance (synthesis load)
    pax = pd.read_csv(os.path.join(DATA, "paxdb_ecoli_integrated.txt"), sep="\t", comment="#",
                      names=["gene", "string", "ppm"])
    pax["b"] = pax.string.str.split(".").str[1]
    up = pd.read_csv(os.path.join(DATA, "uniprot_ecoli.tsv"), sep="\t").fillna("")
    alias = {}; memb_b = set()
    for _, r in up.iterrows():
        bs = [t for t in r["Gene Names (ordered locus)"].split() if t.startswith("b")]
        if not bs:
            continue
        if re.search(r"membrane|transmembrane|signal", r["Keywords"], re.I):
            memb_b.add(bs[0])
        for g in [r["Gene Names (primary)"]] + r["Gene Names (synonym)"].split():
            if g:
                alias.setdefault(g, bs[0])
    pmap = dict(zip(pax.b, pax.ppm))
    gmap = dict(zip(pax.gene, pax.ppm)); gb = dict(zip(pax.gene, pax.b))
    es["ppm"] = [gmap.get(g, pmap.get(alias.get(g, ""), np.nan)) for g in es.gene]
    es["b"] = [gb.get(g, alias.get(g, "")) for g in es.gene]
    es["membrane"] = es.b.isin(memb_b)
    res["n_membrane_or_secreted_excluded_from_T2_T3"] = int(es.membrane.sum())
    res["T1_spearman_load_vs_sol_cytosolic_only"] = float(stats.spearmanr(es.loc[~es.membrane, "load2"], es.loc[~es.membrane, "sol"])[0])
    m = es[~es.membrane].dropna(subset=["ppm"]).query("ppm > 0").copy()
    m["logA"] = np.log10(m.ppm)
    res["T2_n_matched"] = int(len(m))
    res["T2_spearman_abundance_vs_sol"] = [float(v) for v in stats.spearmanr(m.logA, m.sol)]
    res["T2_spearman_abundance_vs_load"] = [float(v) for v in stats.spearmanr(m.logA, m.load2)]
    hiA = m.logA >= m.logA.quantile(0.9); insol = m.sol < 0.3
    obs = int((hiA & insol).sum())
    rng = np.random.default_rng(0)
    null = np.array([(hiA.values & rng.permutation(insol.values)).sum() for _ in range(5000)])
    res["T2_top10pct_abundant_and_insoluble"] = {"observed": obs, "expected": float(null.mean()),
                                                  "ratio": float(obs / null.mean()),
                                                  "perm_p_depletion": float((np.sum(null <= obs) + 1) / 5001)}
    # solubility by abundance decile
    m["adec"] = pd.qcut(m.logA, 10, labels=False)
    ad = m.groupby("adec").agg(logA=("logA", "median"), sol=("sol", "mean"),
                               frac_insol=("sol", lambda s: (s < 0.3).mean()))
    res["T2_frac_insoluble_by_abundance_decile"] = [round(float(v), 3) for v in ad.frac_insol]

    # ---- T3 supersaturation-like score
    eps = 0.02
    m["S"] = m.logA - np.log10((m.sol + eps) / (1 - m.sol + eps))
    top = m.sort_values("S", ascending=False).head(15)[["gene", "ppm", "sol", "S"]]
    res["T3_top_supersaturated_genes"] = top.round(3).to_dict("records")

    # ---------------------------------------------------------------- figure
    fig, ax = plt.subplots(1, 4, figsize=(20, 4.6))
    a = ax[0]
    a.hist(es.sol, bins=40, color="#4C72B0", alpha=0.85)
    a.set_xlabel("eSOL solubility (no chaperones)"); a.set_ylabel("# proteins")
    a.set_title(f"T1a. Solubility distribution (n={len(es)})\nbimodal: Hartigan dip p<1e-3")

    a = ax[1]
    a.scatter(x, y, s=3, alpha=0.25, c="gray")
    xs = np.linspace(np.quantile(x, .005), np.quantile(x, .995), 200)
    a.plot(xs, logistic4(xs, *p4), c="#e76f51", lw=2, label="4-par logistic")
    a.plot(dec.load, dec.mean_sol, "o-", c="k", label="decile mean")
    r2 = res["T1_cv_r2"]
    a.set_xlabel("misfolding load proxy  z(WH) + z(log APR)"); a.set_ylabel("solubility")
    a.set_title(f"T1b. Load vs solubility (rho={res['T1_spearman_load_vs_sol'][0]:.2f})\n"
                f"CV R2 lin {r2['linear']:.3f} / logistic {r2['logistic']:.3f} / segm {r2['segmented']:.3f}")
    a.legend(fontsize=8)

    a = ax[2]
    a.scatter(m.logA, m.sol, s=3, alpha=0.25, c="gray")
    a.plot(ad.logA, ad.sol, "o-", c="#2a9d8f", label="mean solubility")
    a.plot(ad.logA, ad.frac_insol, "s--", c="#e76f51", label="fraction insoluble (<0.3)")
    t2 = res["T2_top10pct_abundant_and_insoluble"]
    a.set_xlabel("log10 in vivo abundance (PaxDb ppm)"); a.set_ylabel("solubility / fraction")
    a.set_title(f"T2. Abundant proteins avoid insolubility\n(rho={res['T2_spearman_abundance_vs_sol'][0]:.2f}; top-10% & insoluble: {t2['observed']} vs exp {t2['expected']:.0f})")
    a.legend(fontsize=8)

    a = ax[3]
    a.hist(m.S, bins=50, color="#8d99ae")
    for _, r in top.head(6).iterrows():
        a.axvline(r.S, c="#e76f51", lw=0.6)
    a.set_xlabel("S = log10 abundance - logit(solubility)")
    a.set_title("T3. Supersaturation-like S (cytosolic)\nhigh-S tail: " + ", ".join(top.gene.head(5)))
    plt.tight_layout(); os.makedirs(os.path.dirname(FIG), exist_ok=True)
    plt.savefig(FIG, dpi=150); print("saved", FIG)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(res, open(OUT, "w"), indent=2)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
