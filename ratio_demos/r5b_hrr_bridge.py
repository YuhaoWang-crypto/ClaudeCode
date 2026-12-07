"""Ratio 5 bridge -- heart-rate recovery (HRR) ratio on NHANES CVX.

Purpose: integrate the external report "Bio_Ratios_Validation_CN" (which tested
ratio 5 as first-minute HR recovery fraction f1 predicting the NEXT minute's HR)
with our long-horizon NHANES mortality analysis (r5_resilience.py).

  Part A  independent replication of the external report:
          train 2001-02, test 2003-04; predict 2nd-minute recovery HR from
          resting pulse + end-of-exercise HR, then + f1, then + absolute drop.
  Part B  extension to the endpoint ratio 5 actually claims (decompensation):
          f1 vs all-cause mortality (NCHS linked mortality to 2019), adults
          18-49 in CVX 1999-2004; linear vs spline Cox, ratio vs drop form,
          and is f1 = 1 ("back to rest") special?

f1 = (HR_end - HR_rec1) / (HR_end - HR_rest)
"""
import json, os, urllib.request
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.duration.hazard_regression import PHReg
from scipy import stats

DATA = "/tmp/claude-0/s/790857769192/scratchpad/data/r5"
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG = os.path.join(ROOT, "figures", "ratio_demos", "r5b_hrr_bridge.png")
OUT = os.path.join(ROOT, "ratio_demos", "results", "r5b.json")
NH = "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{y}/DataFiles/{f}.xpt"
LMF = ("https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/"
       "NHANES_{a}_{b}_MORT_2019_PUBLIC.dat")
CYC = {1999: ("", "CVX", "BPX", "DEMO"), 2001: ("_B", "CVX_B", "BPX_B", "DEMO_B"),
       2003: ("_C", "CVX_C", "BPX_C", "DEMO_C")}


def get(path, url):
    if not os.path.exists(path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        urllib.request.urlretrieve(url, path)
    return path


def read_lmf(path):
    colspecs = [(0, 6), (14, 15), (15, 16), (42, 45), (45, 48)]
    names = ["SEQN", "ELIGSTAT", "MORTSTAT", "PERMTH_INT", "PERMTH_EXM"]
    d = pd.read_fwf(path, colspecs=colspecs, names=names, na_values=["."], dtype=str)
    for c in names:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    return d


def load():
    rows = []
    for y, (_, cvx, bpx, demo) in CYC.items():
        c = pd.read_sas(get(f"{DATA}/{cvx}.xpt", NH.format(y=y, f=cvx)))
        b = pd.read_sas(get(f"{DATA}/{bpx}.xpt", NH.format(y=y, f=bpx)))[["SEQN", "BPXPLS"]]
        d = pd.read_sas(get(f"{DATA}/{demo}.xpt", NH.format(y=y, f=demo)))[["SEQN", "RIDAGEEX", "RIDAGEYR", "RIAGENDR"]]
        m = read_lmf(get(f"{DATA}/LMF_{y}.dat", LMF.format(a=y, b=y + 1)))
        x = c.merge(b, on="SEQN", how="left").merge(d, on="SEQN", how="left").merge(m, on="SEQN", how="left")
        x["cycle"] = y
        rows.append(x)
    return pd.concat(rows, ignore_index=True)


def cohort(df):
    """Inclusion as described in the external report."""
    q = df[(df.CVDEXSTS == 1) & (df.CVDS2TIM >= 3 - 1e-6) & (df.CVDR1TIM >= 1 - 1e-6) & (df.CVDR2TIM >= 1 - 1e-6)]
    q = q.dropna(subset=["BPXPLS", "CVDS2HR", "CVDR1HR", "CVDR2HR"])
    q = q[q.CVDS2HR > q.BPXPLS].copy()
    q["rest"], q["end"], q["r1"], q["r2"] = q.BPXPLS, q.CVDS2HR, q.CVDR1HR, q.CVDR2HR
    q["f1"] = (q.end - q.r1) / (q.end - q.rest)
    q["hrdrop"] = q.end - q.r1
    q["age"] = q.RIDAGEYR; q["male"] = (q.RIAGENDR == 1).astype(int)
    return q


def main():
    df = load()
    q = cohort(df)
    res = {}

    # ---------------- Part A: replication
    tr, te = q[q.cycle == 2001], q[q.cycle == 2003]
    res["A_n_train_test"] = [int(len(tr)), int(len(te))]
    forms = {"base": "r2 ~ rest + end", "+f1": "r2 ~ rest + end + f1", "+drop": "r2 ~ rest + end + hrdrop"}
    err = {}
    for k, f in forms.items():
        m = smf.ols(f, tr).fit()
        err[k] = np.abs(te.r2 - m.predict(te)).values
    res["A_MAE_test"] = {k: float(v.mean()) for k, v in err.items()}
    rng = np.random.default_rng(0); n = len(te); bs = {"base-f1": [], "f1-drop": []}
    for _ in range(2000):
        i = rng.integers(0, n, n)
        bs["base-f1"].append(err["base"][i].mean() - err["+f1"][i].mean())
        bs["f1-drop"].append(err["+f1"][i].mean() - err["+drop"][i].mean())
    res["A_paired_boot_CI95"] = {k: [float(np.mean(v)), *map(float, np.percentile(v, [2.5, 97.5]))] for k, v in bs.items()}
    res["A_external_report_values"] = {"n_train": 2596, "n_test": 2513, "MAE_base": 7.09, "MAE_f1": 5.91, "MAE_drop": 5.83}

    # ---------------- Part B: mortality
    s = q[(q.age >= 18) & (q.ELIGSTAT == 1)].dropna(subset=["MORTSTAT", "PERMTH_EXM"]).copy()
    s = s[s.PERMTH_EXM > 0]
    s["t"] = s.PERMTH_EXM / 12.0
    res["B_n"] = int(len(s)); res["B_deaths"] = int(s.MORTSTAT.sum())
    res["B_median_followup_y"] = float(s.t.median())
    s["f1_z"] = (s.f1 - s.f1.mean()) / s.f1.std()
    s["drop_z"] = (s.hrdrop - s.hrdrop.mean()) / s.hrdrop.std()
    cov = ["age", "male", "rest", "end"]

    def cox(cols, data=s):
        X = data[cols].astype(float)
        r = PHReg(data.t.values, X.values, status=data.MORTSTAT.values, ties="efron").fit()
        return r, X.columns.tolist()

    out = {}
    for lab, v in [("f1", "f1_z"), ("drop", "drop_z")]:
        r, cols = cox(cov + [v]); j = cols.index(v)
        out[lab] = {"HR_per_SD": float(np.exp(r.params[j])),
                    "CI95": [float(np.exp(r.params[j] - 1.96 * r.bse[j])), float(np.exp(r.params[j] + 1.96 * r.bse[j]))],
                    "p": float(r.pvalues[j]), "llf": float(r.llf)}
    r0, _ = cox(cov)
    out["covariates_only_llf"] = float(r0.llf)
    res["B_cox"] = out
    # spline non-linearity for f1 (natural cubic spline via patsy cr, df=4)
    from patsy import dmatrix
    sp = dmatrix("cr(f1, df=4) - 1", s, return_type="dataframe")
    sp.columns = [f"sp{i}" for i in range(sp.shape[1])]
    ss = pd.concat([s.reset_index(drop=True), sp.reset_index(drop=True)], axis=1)
    rs, _ = cox(cov + list(sp.columns)[:-1] + [], ss)  # drop one column for identifiability with no intercept? keep df-1
    rl, _ = cox(cov + ["f1"], ss)
    lrt = 2 * (rs.llf - rl.llf); dfd = (sp.shape[1] - 1) - 1
    res["B_f1_spline_LRT"] = {"LRT": float(lrt), "df": int(dfd), "p": float(stats.chi2.sf(max(lrt, 0), dfd))}
    # is f1 = 1 special? hinge at 1
    ss["hinge1"] = np.maximum(ss.f1 - 1, 0)
    rh, cols = cox(cov + ["f1", "hinge1"], ss)
    res["B_hinge_at_1"] = {"slope_change_logHR": float(rh.params[cols.index("hinge1")]),
                           "p": float(rh.pvalues[cols.index("hinge1")]),
                           "frac_f1_ge_1": float((s.f1 >= 1).mean())}
    # observed death rate by f1 quintile
    s["qf"] = pd.qcut(s.f1, 5, labels=False)
    g = s.groupby("qf").agg(f1=("f1", "median"), deaths=("MORTSTAT", "sum"), py=("t", "sum"), age=("age", "mean"))
    g["rate1000"] = g.deaths / g.py * 1000
    res["B_rate_by_f1_quintile"] = g.round(3).reset_index().to_dict("records")

    # ---------------- figure
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.6))
    a = ax[0]
    ks = list(res["A_MAE_test"]); vs = [res["A_MAE_test"][k] for k in ks]
    ext = [7.09, 5.91, 5.83]
    xx = np.arange(3)
    a.bar(xx - 0.2, vs, 0.4, label="this replication", color="#1240e0")
    a.bar(xx + 0.2, ext, 0.4, label="external report", color="#9fb3f5")
    a.set_xticks(xx, ["rest+end", "+ f1 (ratio)", "+ drop (difference)"])
    for i, v in enumerate(vs):
        a.text(i - 0.2, v + 0.08, f"{v:.2f}", ha="center", fontsize=9)
    a.set_ylabel("MAE, 2nd-minute recovery HR (bpm)"); a.set_ylim(0, 8.5); a.legend(fontsize=8)
    a.set_title(f"A. Replication: train 2001-02 (n={len(tr)}), test 2003-04 (n={len(te)})\nratio and plain difference are equivalent")
    a = ax[1]
    a.hist(s.f1.clip(-0.5, 2), bins=60, color="#8d99ae")
    a.axvline(1, c="r", ls="--", lw=1, label="f1 = 1 (back to resting pulse)")
    a.set_xlabel("f1 = (end - rec1) / (end - rest)"); a.set_ylabel("# adults 18-49")
    a.set_title(f"B1. f1 distribution (n={len(s)})\n{100 * res['B_hinge_at_1']['frac_f1_ge_1']:.2f}% at or above 1"); a.legend(fontsize=8)
    a = ax[2]
    a.plot(g.f1, g.rate1000, "o-", c="#1240e0")
    for _, r in g.iterrows():
        a.annotate(f"{int(r.deaths)} deaths", (r.f1, r.rate1000), textcoords="offset points", xytext=(4, 6), fontsize=8)
    c1 = res["B_cox"]["f1"]
    a.set_xlabel("f1 quintile (median)"); a.set_ylabel("deaths / 1000 person-years")
    a.set_title(f"B2. Mortality to 2019 ({res['B_deaths']} deaths): HR {c1['HR_per_SD']:.2f}/SD (p={c1['p']:.1e})\n"
                f"spline non-linearity p={res['B_f1_spline_LRT']['p']:.2f}; f1=1 reached by {100 * res['B_hinge_at_1']['frac_f1_ge_1']:.2f}% only")
    plt.tight_layout(); os.makedirs(os.path.dirname(FIG), exist_ok=True); plt.savefig(FIG, dpi=150)
    json.dump(res, open(OUT, "w"), indent=2)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
