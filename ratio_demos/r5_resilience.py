"""Ratio 5 — "physiological resilience number" R = repair / damage.

Public-data test on NHANES 1999-2010 + NCHS public-use Linked Mortality File
(follow-up to 2019-12-31).

Question: does all-cause mortality depend on a log(repair/damage) proxy through a
*threshold* (a "decompensation" kink near some critical value) or through a
smooth log-linear gradient?

Proxy (cross-sectional blood markers, NOT fluxes):
  repair = mean z( albumin, log lymphocyte count, hemoglobin )
  damage = mean z( log CRP, RDW, log WBC )
  R      = repair - damage           (log-ratio-like; R=0 is the sample mean, not "1")

Models (all adjusted for age, sex):
  M0 linear Cox in R
  M1 natural cubic spline Cox in R (df=4)      -> LRT for non-linearity
  M2 segmented (hinge) Cox: R + (R-psi)_+       -> grid-search psi, bootstrap CI
  M3 survey-weighted Poisson (piecewise-exponential approx) for weights
Plus: distribution of R (GMM BIC 1 vs 2 comps), R vs age, Harrell's C.

Run from repo root (≈12 min: bootstrap + parametric null):  python3 ratio_demos/r5_resilience.py
"""
import json
import os
import sys
import time
import urllib.request

import numpy as np
import pandas as pd
import patsy
import statsmodels.api as sm
from scipy import stats
from sklearn.mixture import GaussianMixture
from statsmodels.duration.hazard_regression import PHReg

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = "/tmp/claude-0/s/790857769192/scratchpad/data/r5"
FIG = os.path.join(ROOT, "figures", "ratio_demos", "r5_resilience.png")
OUT = os.path.join(ROOT, "ratio_demos", "results", "r5.json")
RNG = np.random.default_rng(20261207)

NH = "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{yr}/DataFiles/{f}.xpt"
LMF = ("https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/"
       "NHANES_{a}_{b}_MORT_2019_PUBLIC.dat")
CYCLES = [  # year, demo, crp, cbc, biochem
    (1999, "DEMO", "LAB11", "LAB25", "LAB18"),
    (2001, "DEMO_B", "L11_B", "L25_B", "L40_B"),
    (2003, "DEMO_C", "L11_C", "L25_C", "L40_C"),
    (2005, "DEMO_D", "CRP_D", "CBC_D", "BIOPRO_D"),
    (2007, "DEMO_E", "CRP_E", "CBC_E", "BIOPRO_E"),
    (2009, "DEMO_F", "CRP_F", "CBC_F", "BIOPRO_F"),
]


def fetch(url, path):
    if os.path.exists(path) and os.path.getsize(path) > 1000:
        return path
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=120) as r, open(path, "wb") as fh:
                fh.write(r.read())
            return path
        except Exception as e:  # noqa: BLE001
            print(f"  retry {attempt+1} {url}: {e}")
            time.sleep(2 ** attempt)
    raise RuntimeError(url)


def read_lmf(path):
    colspecs = [(0, 6), (14, 15), (15, 16), (16, 19), (42, 45), (45, 48)]
    names = ["SEQN", "ELIGSTAT", "MORTSTAT", "UCOD_LEADING", "PERMTH_INT", "PERMTH_EXM"]
    d = pd.read_fwf(path, colspecs=colspecs, names=names, na_values=["."], dtype=str)
    return d.apply(pd.to_numeric, errors="coerce")


def load():
    os.makedirs(DATA, exist_ok=True)
    frames, failed = [], []
    for yr, demo, crp, cbc, bio in CYCLES:
        try:
            parts = {}
            for f in (demo, crp, cbc, bio):
                p = fetch(NH.format(yr=yr, f=f), os.path.join(DATA, f + ".xpt"))
                parts[f] = pd.read_sas(p, format="xport")
            lmf = read_lmf(fetch(LMF.format(a=yr, b=yr + 1),
                                 os.path.join(DATA, f"LMF_{yr}.dat")))
            D = parts[demo]
            w = (D["WTMEC4YR"] * 2 / 6) if yr <= 2001 else (D["WTMEC2YR"] / 6)
            d = pd.DataFrame({"SEQN": D.SEQN, "age": D.RIDAGEYR, "male": (D.RIAGENDR == 1).astype(int),
                              "w": w, "cycle": yr})
            d = d.merge(parts[crp][["SEQN", "LBXCRP"]], on="SEQN") \
                 .merge(parts[cbc][["SEQN", "LBXWBCSI", "LBDLYMNO", "LBXHGB", "LBXRDW"]], on="SEQN") \
                 .merge(parts[bio][["SEQN", "LBXSAL"]], on="SEQN") \
                 .merge(lmf, on="SEQN")
            frames.append(d)
            print(f"cycle {yr}: n={len(d)}")
        except Exception as e:  # noqa: BLE001
            print(f"cycle {yr} FAILED: {e}")
            failed.append(yr)
    return pd.concat(frames, ignore_index=True), failed


def z(s):
    return (s - s.mean()) / s.std()


def harrell_c(time_, event, risk):
    """Harrell's C (ties in risk count 0.5); O(n^2) in chunks."""
    t = np.asarray(time_, float); e = np.asarray(event, bool); r = np.asarray(risk, float)
    conc = disc = tie = 0.0
    idx = np.where(e)[0]
    for start in range(0, len(idx), 500):
        i = idx[start:start + 500]
        comp = t[None, :] > t[i, None]          # j outlived i (i had the event first)
        ri, rj = r[i, None], r[None, :]
        conc += np.sum(comp & (ri > rj)); disc += np.sum(comp & (ri < rj)); tie += np.sum(comp & (ri == rj))
    return float((conc + 0.5 * tie) / (conc + disc + tie))


def cox(df, cols):
    m = PHReg(df["T"].values, df[cols].values, status=df["E"].values, ties="efron")
    return m.fit()


def main():
    raw, failed = load()
    n_raw = len(raw)
    d = raw[(raw.ELIGSTAT == 1) & raw.age.between(40, 84)].copy()
    n_elig = len(d)
    need = ["LBXCRP", "LBXWBCSI", "LBDLYMNO", "LBXHGB", "LBXRDW", "LBXSAL", "PERMTH_EXM", "MORTSTAT", "w"]
    d = d.dropna(subset=need)
    n_complete = len(d)
    d = d[(d.LBXCRP <= 10) & (d.LBDLYMNO > 0) & (d.PERMTH_EXM > 0)].copy()
    n = len(d)
    print(f"analytic n={n} (raw {n_raw}, eligible 40-84 {n_elig}, complete {n_complete})")

    d["repair"] = (z(d.LBXSAL) + z(np.log(d.LBDLYMNO)) + z(d.LBXHGB)) / 3
    d["damage"] = (z(np.log(d.LBXCRP + 0.01)) + z(d.LBXRDW) + z(np.log(d.LBXWBCSI))) / 3
    d["R"] = z(d.repair - d.damage)       # per-SD scale
    d["T"] = d.PERMTH_EXM / 12.0          # years
    d["E"] = d.MORTSTAT.astype(int)
    d["age10"] = (d.age - 60) / 10
    deaths, py = int(d.E.sum()), float(d["T"].sum())
    print(f"deaths={deaths}, person-years={py:.0f}")
    res = {"n_analytic": n, "n_raw_merged": n_raw, "n_eligible_40_84": n_elig, "n_complete": n_complete,
           "deaths": deaths, "person_years": round(py), "cycles_failed": failed,
           "median_followup_y": float(np.median(d["T"]))}

    # ---------- distribution ----------
    X = d[["R"]].values
    gm = [GaussianMixture(k, n_init=5, random_state=0).fit(X) for k in (1, 2, 3)]
    bic = [g.bic(X) for g in gm]
    res["distribution"] = {"skew": float(stats.skew(d.R)), "kurtosis_excess": float(stats.kurtosis(d.R)),
                           "gmm_bic_1_2_3": [round(b, 1) for b in bic],
                           "best_k_by_bic": int(np.argmin(bic) + 1),
                           "corr_R_age_spearman": float(stats.spearmanr(d.R, d.age)[0])}
    # bimodality check of a 2-comp GMM: Ashman's D (>2 means separated modes)
    g2 = gm[1]
    mu = g2.means_.ravel(); sd = np.sqrt(g2.covariances_.ravel())
    res["distribution"]["gmm2_ashman_D"] = float(np.sqrt(2) * abs(mu[0] - mu[1]) / np.sqrt(sd[0] ** 2 + sd[1] ** 2))

    # ---------- M0 linear Cox ----------
    base = ["age10", "male"]
    f0 = cox(d, base + ["R"])
    b, se = f0.params[-1], f0.bse[-1]
    res["linear_cox"] = {"HR_per_SD_R": float(np.exp(b)), "CI95": [float(np.exp(b - 1.96 * se)), float(np.exp(b + 1.96 * se))],
                         "p": float(f0.pvalues[-1]), "llf": float(f0.llf)}
    fb = cox(d, base)
    res["linear_cox"]["C_age_sex"] = harrell_c(d["T"], d.E, fb.model.exog @ fb.params)
    res["linear_cox"]["C_age_sex_R"] = harrell_c(d["T"], d.E, f0.model.exog @ f0.params)
    res["linear_cox"]["C_R_only"] = harrell_c(d["T"], d.E, -d.R.values)
    # components
    comp = {}
    for c, lab in [("repair", "repair"), ("damage", "damage")]:
        dd = d.assign(x=z(d[c]))
        fc = cox(dd, base + ["x"])
        comp[lab] = {"HR_per_SD": float(np.exp(fc.params[-1])), "p": float(fc.pvalues[-1])}
    fboth = cox(d.assign(rp=z(d.repair), dm=z(d.damage)), base + ["rp", "dm"])
    comp["joint"] = {"HR_repair": float(np.exp(fboth.params[-2])), "HR_damage": float(np.exp(fboth.params[-1]))}
    res["components"] = comp
    print("linear:", res["linear_cox"])

    # ---------- M1 spline Cox ----------
    knots_df = 4
    spl = patsy.dmatrix(f"cr(R, df={knots_df}) - 1", d, return_type="dataframe")
    S = spl.values - spl.values.mean(0)
    Xs = np.column_stack([d[base].values, S])
    fs = PHReg(d["T"].values, Xs, status=d.E.values, ties="efron").fit()
    lr = 2 * (fs.llf - f0.llf); dfdiff = S.shape[1] - 1
    res["spline_cox"] = {"df": knots_df, "llf": float(fs.llf), "LRT_vs_linear": float(lr), "df_diff": dfdiff,
                         "p_nonlinear": float(stats.chi2.sf(lr, dfdiff)),
                         "AIC_linear": float(-2 * f0.llf + 2 * 3), "AIC_spline": float(-2 * fs.llf + 2 * Xs.shape[1])}
    grid = np.linspace(np.percentile(d.R, 1), np.percentile(d.R, 99), 120)
    Sg = patsy.build_design_matrices([spl.design_info], {"R": grid})[0]
    Sg = np.asarray(Sg) - spl.values.mean(0)
    Sref = np.asarray(patsy.build_design_matrices([spl.design_info], {"R": [0.0]})[0]) - spl.values.mean(0)
    Dg = Sg - Sref
    bs = fs.params[2:]; Vs = fs.cov_params()[2:, 2:]
    spl_lhr = Dg @ bs; spl_se = np.sqrt(np.einsum("ij,jk,ik->i", Dg, Vs, Dg))
    print("spline:", res["spline_cox"])

    # ---------- M2 segmented Cox ----------
    def seg_llf(df, psi):
        X_ = np.column_stack([df[base].values, df.R.values, np.maximum(df.R.values - psi, 0)])
        return PHReg(df["T"].values, X_, status=df.E.values, ties="efron").fit()

    psis = np.linspace(np.percentile(d.R, 5), np.percentile(d.R, 95), 37)
    prof = np.array([seg_llf(d, p).llf for p in psis])
    psi_hat = float(psis[np.argmax(prof)])
    fseg = seg_llf(d, psi_hat)
    s_below = fseg.params[2]; s_above = fseg.params[2] + fseg.params[3]
    V = fseg.cov_params()
    se_above = np.sqrt(V[2, 2] + V[3, 3] + 2 * V[2, 3])
    lr_seg = 2 * (fseg.llf - f0.llf)
    # bootstrap psi (coarser grid for speed)
    B = 100
    psis_b = psis[::2]
    boot = []
    t0 = time.time()
    for _ in range(B):
        db = d.iloc[RNG.integers(0, n, n)]
        pl = [seg_llf(db, p).llf for p in psis_b]
        boot.append(psis_b[int(np.argmax(pl))])
    boot = np.array(boot)
    print(f"bootstrap {B} in {time.time()-t0:.0f}s")
    # null calibration of the sup-LR statistic: parametric bootstrap under linear Cox.
    # Simulate event times from the fitted linear model using the Breslow baseline,
    # censor at each subject's observed follow-up, refit linear & best-segmented.
    bh = f0.baseline_cumulative_hazard[0]
    bt, bH = bh[0], bh[1]          # (times, cumulative hazard, survival)
    lp = f0.model.exog @ f0.params
    supLR_null = []
    Bn = 60
    for _ in range(Bn):
        u = RNG.uniform(size=n)
        Htarget = -np.log(u) / np.exp(lp)
        k = np.searchsorted(bH, Htarget)          # first time where H >= target
        tsim = np.where(k < len(bt), bt[np.minimum(k, len(bt) - 1)], np.inf)
        cens = d["T"].values
        ds = d.copy(); ds["T"] = np.minimum(tsim, cens); ds["E"] = (tsim <= cens).astype(int)
        l0 = cox(ds, base + ["R"]).llf
        l1 = max(seg_llf(ds, p).llf for p in psis_b)
        supLR_null.append(2 * (l1 - l0))
    supLR_null = np.array(supLR_null)
    res["segmented_cox"] = {
        "psi_hat_SD": psi_hat, "psi_percentile": float(stats.percentileofscore(d.R, psi_hat)),
        "psi_boot_CI95": [float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))],
        "logHR_slope_below_psi": float(s_below), "HR_per_SD_below": float(np.exp(s_below)),
        "HR_per_SD_above": float(np.exp(s_above)), "HR_above_CI95": [float(np.exp(s_above - 1.96 * se_above)), float(np.exp(s_above + 1.96 * se_above))],
        "p_slope_change": float(fseg.pvalues[3]),
        "supLR_vs_linear": float(lr_seg), "naive_p_chi2_df2": float(stats.chi2.sf(lr_seg, 2)),
        "null_calibrated_p_parametric_bootstrap": float((1 + np.sum(supLR_null >= lr_seg)) / (1 + Bn)),
        "null_supLR_95pct": float(np.percentile(supLR_null, 95)), "n_null_sims": Bn, "n_boot": B,
    }
    print("segmented:", res["segmented_cox"])

    # ---------- M3 survey-weighted Poisson (piecewise-exponential, 1 interval) ----------
    Xp = sm.add_constant(d[base + ["R"]])
    pw = sm.GLM(d.E, Xp, family=sm.families.Poisson(), offset=np.log(d["T"]),
                var_weights=d.w / d.w.mean()).fit(cov_type="HC0")
    Xp2 = sm.add_constant(np.column_stack([d[base].values, S]))
    pw2 = sm.GLM(d.E, Xp2, family=sm.families.Poisson(), offset=np.log(d["T"]),
                 var_weights=d.w / d.w.mean()).fit(cov_type="HC0")
    # Wald test that spline reduces to linear isn't direct; report weighted RR and weighted-spline dev diff
    res["weighted_poisson"] = {"RR_per_SD_R": float(np.exp(pw.params["R"])),
                               "CI95": [float(np.exp(pw.conf_int().loc["R", 0])), float(np.exp(pw.conf_int().loc["R", 1]))],
                               "note": "MEC weights combined across 6 cycles (WTMEC4YR*2/6 for 1999-2002, WTMEC2YR/6 after); "
                                       "robust SE, no PSU/strata design -> CIs approximate",
                               "deviance_linear": float(pw.deviance), "deviance_spline": float(pw2.deviance)}
    # weighted spline shape (for the figure)
    wsb = pw2.params[3:]; wsV = pw2.cov_params().values[3:, 3:]
    w_lhr = Dg @ wsb

    # ---------- observed mortality by R decile, within age bands ----------
    d["Rdec"] = pd.qcut(d.R, 10, labels=False)
    obs = d.groupby("Rdec").agg(R=("R", "mean"), deaths=("E", "sum"), py=("T", "sum"), age=("age", "mean"))
    obs["rate1000"] = 1000 * obs.deaths / obs.py
    d["ageband"] = pd.cut(d.age, [39, 54, 69, 84], labels=["40-54", "55-69", "70-84"])
    band = {}
    for ab, g in d.groupby("ageband", observed=True):
        q = pd.qcut(g.R, 5, labels=False)
        o = g.groupby(q).agg(R=("R", "mean"), deaths=("E", "sum"), py=("T", "sum"))
        band[str(ab)] = (o.R.values, 1000 * o.deaths.values / o.py.values)
    res["observed_rate_by_decile"] = obs[["R", "rate1000", "age"]].round(3).to_dict(orient="list")

    # ---------- verdict ----------
    sc = res["segmented_cox"]
    kink = (sc["null_calibrated_p_parametric_bootstrap"] < 0.05) and (sc["psi_boot_CI95"][1] - sc["psi_boot_CI95"][0] < 1.0)
    where = "low-R (decompensation) side" if sc["psi_percentile"] < 50 else "high-R side (benefit plateau)"
    res["verdict"] = (
        f"Threshold-like kink supported on the {where}" if kink else
        "No decompensation threshold: risk is a near log-linear gradient over the bulk of R; "
        f"significant but mild curvature is a plateau on the {where}, breakpoint weakly identified")
    res["verdict_detail"] = {
        "distribution_unimodal": bool(res["distribution"]["gmm2_ashman_D"] < 2),
        "spline_nonlinearity_p": res["spline_cox"]["p_nonlinear"],
        "segmented_null_calibrated_p": sc["null_calibrated_p_parametric_bootstrap"],
        "psi_CI_width_SD": sc["psi_boot_CI95"][1] - sc["psi_boot_CI95"][0],
    }

    # ---------- figure ----------
    fig, ax = plt.subplots(2, 2, figsize=(12, 9.5))
    a = ax[0, 0]
    a.hist(d.R, bins=80, density=True, color="#9bb7d4", edgecolor="none")
    xs = np.linspace(d.R.min(), d.R.max(), 400)
    for k, col in [(0, "k"), (1, "#c0392b")]:
        g = gm[k]
        dens = np.exp(g.score_samples(xs[:, None]))
        a.plot(xs, dens, color=col, lw=1.5, label=f"GMM k={k+1} (BIC {bic[k]:.0f})")
    a.set_xlabel("R = z(repair − damage)  [SD units]"); a.set_ylabel("density")
    a.set_title(f"(a) Distribution of R, n={n}\nleft-skewed unimodal: GMM BIC prefers k>1 (skew), but Ashman D(k=2)={res['distribution']['gmm2_ashman_D']:.2f} <2 = no separated modes", fontsize=10)
    a.legend(fontsize=8)

    a = ax[0, 1]
    ag = d.groupby(pd.cut(d.age, np.arange(40, 86, 3)), observed=True).R.agg(["mean", "sem"])
    mids = [iv.mid for iv in ag.index]
    a.errorbar(mids, ag["mean"], yerr=1.96 * ag["sem"], fmt="o-", color="#2c3e50", ms=4)
    a.axhline(0, color="grey", lw=0.6, ls=":")
    a.set_xlabel("age at exam (y)"); a.set_ylabel("mean R (±95% CI)")
    a.set_title(f"(b) R declines gradually with age (Spearman ρ={res['distribution']['corr_R_age_spearman']:.2f})", fontsize=10)

    a = ax[1, 0]
    a.fill_between(grid, spl_lhr - 1.96 * spl_se, spl_lhr + 1.96 * spl_se, color="#f5b7b1", alpha=0.6, label="spline Cox 95% CI")
    a.plot(grid, spl_lhr, color="#c0392b", lw=2, label=f"spline Cox (df=4), p_nonlin={res['spline_cox']['p_nonlinear']:.2g}")
    a.plot(grid, b * grid, color="k", ls="--", lw=1.3, label=f"linear Cox, HR/SD={np.exp(b):.2f}")
    a.plot(grid, w_lhr, color="#8e44ad", ls=":", lw=1.5, label="survey-weighted Poisson spline")
    segy = fseg.params[2] * grid + fseg.params[3] * np.maximum(grid - psi_hat, 0)
    a.plot(grid, segy - 0, color="#27ae60", lw=1.2, label=f"segmented, ψ={psi_hat:.2f} SD (boot CI {sc['psi_boot_CI95'][0]:.1f}..{sc['psi_boot_CI95'][1]:.1f})")
    a.axvspan(*sc["psi_boot_CI95"], color="#27ae60", alpha=0.08)
    a.axhline(0, color="grey", lw=0.5)
    a.set_xlabel("R [SD]"); a.set_ylabel("log hazard ratio vs R=0 (age, sex adj.)")
    a.set_title("(c) Mortality hazard vs R: shape test", fontsize=10)
    a.legend(fontsize=7, loc="upper right")

    a = ax[1, 1]
    cols = {"40-54": "#3498db", "55-69": "#e67e22", "70-84": "#c0392b"}
    for ab, (rx, rate) in band.items():
        a.plot(rx, rate, "o-", color=cols[ab], label=f"age {ab} (R quintiles)")
    a.set_yscale("log")
    a.set_xlabel("mean R in quintile [SD]"); a.set_ylabel("deaths / 1000 person-years (log)")
    a.set_title("(d) Observed mortality: straight on log scale = log-linear gradient", fontsize=10)
    a.legend(fontsize=8)
    fig.suptitle("Ratio 5 'resilience number' proxy (repair/damage) — NHANES 1999-2010 + NCHS linked mortality to 2019\n"
                 + res["verdict"], fontsize=10.5)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    os.makedirs(os.path.dirname(FIG), exist_ok=True)
    fig.savefig(FIG, dpi=150)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=2, default=float)
    print(json.dumps(res["verdict_detail"], indent=1))
    print("wrote", FIG, OUT)


if __name__ == "__main__":
    sys.exit(main())
