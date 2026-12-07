"""Ratio 4 -- condensation number  (c * z * eps) / kT  on LLPSDB v2.0.

Question: does phase separation behave like crossing a dimensionless threshold
built from concentration (c), multivalency (z, "stickers") and screening /
temperature?  And is the threshold at 1 (log = 0)?

Data: LLPSDB v2.0 "Unambiguous" Phase_separation / No_phase_separation sets
(bio-comp.org.cn/llpsdbv2), single-protein systems only (no RNA/DNA partner).

Tests
  A. Raw user formula  X_user = log c + log z - log T  (no fitting) -> AUC.
  B. Grouped (by protein) 5-fold CV logistic models: conc only / sequence only /
     conc + sequence / + salt, T, crowder.  Out-of-fold AUC.
  C. Dimensionless collapse: from the full model, log(c / c_sat_hat).  Where is
     the out-of-fold 50% point, and how steep is the transition?
  D. Within-experiment contrasts (same Entry ID, Yes vs No rows):
       - concentration-only series: is PS monotone in c (sharp threshold)?
       - sequence-only changes (mutants at equal c/salt/T): does the PS variant
         carry more aromatic/Arg stickers?  (sign test)
"""
import io, json, os, re, sys, zipfile, urllib.request
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline

DATA = "/tmp/claude-0/s/790857769192/scratchpad/data/r4"
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG = os.path.join(ROOT, "figures", "ratio_demos", "r4_llps.png")
OUT = os.path.join(ROOT, "ratio_demos", "results", "r4.json")
URL = "https://bio-comp.org.cn/llpsdbv2/download/{}.zip"
SETS = {"Yes": "Phase_separation_Unambiguous", "No": "No_phase_separation_Unambiguous"}


def load():
    frames = []
    for lab, name in SETS.items():
        p = os.path.join(DATA, name, name, "LLPS.xls")
        if not os.path.exists(p):
            os.makedirs(os.path.join(DATA, name), exist_ok=True)
            raw = urllib.request.urlopen(URL.format(name), timeout=180).read()
            zipfile.ZipFile(io.BytesIO(raw)).extractall(os.path.join(DATA, name))
        d = pd.read_excel(p)
        d["ps"] = int(lab == "Yes")
        frames.append(d)
    return pd.concat(frames, ignore_index=True)


# ---------------------------------------------------------------- parsing ---
def seq_of(s):
    s = str(s)
    lines = [l for l in s.splitlines() if not l.startswith(">")]
    return re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "", "".join(lines).upper())


UNIT = {"nm": 1e-3, "µm": 1.0, "μm": 1.0, "um": 1.0, "mm": 1e3}


def conc_uM(s, L):
    s = str(s).replace("～", "-").replace("~", "-").replace("–", "-")
    m = re.search(r"([\d.]+)\s*(?:-\s*([\d.]+))?\s*(nM|µM|μM|uM|mM|mg/ml|mg/mL|g/L)", s)
    if not m:
        return np.nan
    a = float(m.group(1)); b = float(m.group(2)) if m.group(2) else a
    v = np.sqrt(a * b) if a > 0 and b > 0 else max(a, b)
    u = m.group(3).lower()
    if u in ("mg/ml", "g/l"):
        mw = 110.0 * L  # g/mol
        return v / mw * 1e6 if L else np.nan
    return v * UNIT[u]


def salt_mM(s):
    s = str(s)
    if s.strip() in ("-", "", "nan"):
        return 0.0
    tot = 0.0; hit = False
    for m in re.finditer(r"([\d.]+)\s*(mM|M|µM|μM)\s*([A-Za-z0-9()]+)", s):
        val, u, salt = float(m.group(1)), m.group(2), m.group(3)
        if not re.match(r"(Na|K|Li|Mg|Ca|NH4)", salt):
            continue
        tot += val * {"mM": 1, "M": 1e3, "µM": 1e-3, "μM": 1e-3}[u]; hit = True
    return tot if hit else np.nan


def temp_C(s):
    s = str(s).strip()
    if s.upper() == "RT":
        return 22.0
    if re.search(r"[-~]|cool|heat|≤|＜|<|>", s):
        return np.nan
    m = re.search(r"([\d.]+)\s*℃", s)
    return float(m.group(1)) if m else np.nan


def features(df):
    df = df.copy()
    df["seq"] = df["Sequence"].map(seq_of)
    df["L"] = df["seq"].str.len()
    df["aro"] = df["seq"].map(lambda q: sum(q.count(a) for a in "YFW"))
    df["arg"] = df["seq"].str.count("R")
    df["z"] = df["aro"] + df["arg"]  # sticker valence (aromatic + Arg)
    df["ncpr"] = (df["seq"].str.count("[KR]") - df["seq"].str.count("[DE]")) / df["L"]
    df["c_uM"] = [conc_uM(s, L) for s, L in zip(df["Solute concentration"], df["L"])]
    df["salt"] = df["Salt concentration"].map(salt_mM)
    df["T"] = df["Temperature"].map(temp_C)
    df["crowd"] = (~df["Crowding agent"].astype(str).str.strip().isin(["-", "nan", ""])).astype(int)
    df["prot"] = df["Protein ID"].astype(str).str.split(";").str[0]
    return df


def main():
    raw = load()
    ct = raw["Components type"].astype(str).str.replace(" ", "").str.lower()
    single = raw[(ct == "protein(1)") & (raw["Nucleic acid"].astype(str).str.strip().isin(["-", "nan"]))]
    df = features(single)
    df = df[(df.L >= 20) & (df.z > 0)]
    df = df.dropna(subset=["c_uM", "salt", "T"]).query("c_uM > 0")
    df["logc"] = np.log10(df.c_uM)
    df["logz"] = np.log10(df.z)
    df["logsalt"] = np.log10(1 + df.salt)
    df["invT"] = 1000.0 / (df["T"] + 273.15)
    res = {"n_conditions": int(len(df)), "n_PS": int(df.ps.sum()), "n_noPS": int((1 - df.ps).sum()),
           "n_proteins": int(df.prot.nunique())}
    print(res)

    # ---------- A. raw user formula, no fitting
    x_user = df.logc + df.logz - np.log10(df["T"] + 273.15)
    res["A_auc_user_formula_raw"] = float(roc_auc_score(df.ps, x_user))
    res["A_auc_logc_only_raw"] = float(roc_auc_score(df.ps, df.logc))
    res["A_auc_logz_only_raw"] = float(roc_auc_score(df.ps, df.logz))

    # ---------- B. grouped CV logistic
    models = {
        "conc": ["logc"],
        "seq": ["logz", "ncpr"],
        "conc+seq": ["logc", "logz", "ncpr"],
        "full": ["logc", "logz", "ncpr", "logsalt", "invT", "crowd"],
    }
    gkf = GroupKFold(n_splits=5)
    oof = {k: np.zeros(len(df)) for k in models}
    oof_X = np.zeros(len(df))
    y = df.ps.values
    for tr, te in gkf.split(df, y, df.prot):
        for k, cols in models.items():
            m = make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000))
            m.fit(df.iloc[tr][cols], y[tr])
            oof[k][te] = m.predict_proba(df.iloc[te][cols])[:, 1]
        # out-of-fold dimensionless coordinate log(c/c_sat_hat)
        cols = models["full"]
        lr = LogisticRegression(max_iter=5000, C=1e6).fit(df.iloc[tr][cols], y[tr])
        b = dict(zip(cols, lr.coef_[0]))
        eta = lr.intercept_[0] + df.iloc[te][cols].values @ lr.coef_[0]
        oof_X[te] = eta / b["logc"]  # = log10 c - log10 c_sat_hat
    res["B_cv_auc"] = {k: float(roc_auc_score(y, v)) for k, v in oof.items()}

    # full-data coefficients (interpretation)
    import statsmodels.api as sm
    Xf = sm.add_constant(df[models["full"]])
    fit = sm.Logit(y, Xf).fit(disp=0, cov_type="cluster", cov_kwds={"groups": pd.factorize(df.prot)[0]})
    res["B_full_coef"] = {k: [float(fit.params[k]), float(fit.pvalues[k])] for k in Xf.columns}

    # ---------- C. collapse onto log(c/c_sat_hat)
    df["X"] = oof_X
    bins = np.quantile(df.X, np.linspace(0, 1, 13))
    df["bin"] = pd.cut(df.X, bins, include_lowest=True)
    curve = df.groupby("bin", observed=True).agg(x=("X", "median"), p=("ps", "mean"), n=("ps", "size"))
    # fit 2-parameter logistic in X: P = 1/(1+exp(-k (X - x0)))
    l2 = LogisticRegression(C=1e6).fit(df[["X"]], y)
    k_slope = float(l2.coef_[0][0]); x0 = float(-l2.intercept_[0] / k_slope)
    res["C_oof_midpoint_log10"] = x0
    res["C_oof_slope_per_log10"] = k_slope
    res["C_auc_oof_X"] = float(roc_auc_score(y, df.X))
    res["C_width_10_90_decades"] = float(2 * np.log(9) / k_slope)

    # ---------- D1. within-entry concentration series
    key = ["Entry ID", "seq", "salt", "T", "crowd", "Buffer", "other molecules"]
    mono, tot, gaps = 0, 0, []
    for _, g in df.groupby(key, dropna=False):
        if g.ps.nunique() < 2 or g.c_uM.nunique() < 2:
            continue
        tot += 1
        lo_yes, hi_no = g.loc[g.ps == 1, "logc"].min(), g.loc[g.ps == 0, "logc"].max()
        if lo_yes > hi_no:
            mono += 1
            gaps.append(lo_yes - hi_no)
        elif lo_yes == hi_no:
            pass
    res["D1_conc_series_n"] = tot
    res["D1_conc_series_monotone_frac"] = float(mono / tot) if tot else None
    res["D1_median_bracket_decades"] = float(np.median(gaps)) if gaps else None
    # permutation null: shuffle PS labels within each series
    rng = np.random.default_rng(0)
    series = [g for _, g in df.groupby(key, dropna=False) if g.ps.nunique() == 2 and g.c_uM.nunique() >= 2]
    null = []
    for _ in range(1000):
        k = 0
        for g in series:
            p = rng.permutation(g.ps.values)
            if g.logc.values[p == 1].min() > g.logc.values[p == 0].max():
                k += 1
        null.append(k / len(series))
    null = np.array(null)
    res["D1_null_monotone_frac_mean"] = float(null.mean())
    res["D1_perm_p"] = float((np.sum(null >= res["D1_conc_series_monotone_frac"]) + 1) / (len(null) + 1))

    # ---------- D2. matched sequence changes (same paper, same c/salt/T/crowder)
    df["logc_r"] = df.logc.round(2)
    key2 = ["PMID", "logc_r", "salt", "T", "crowd"]
    out = {"aro": [0, 0, 0], "z": [0, 0, 0]}
    for _, g in df.groupby(key2, dropna=False):
        if g.ps.nunique() < 2 or g.seq.nunique() < 2:
            continue
        for v in out:
            dy, dn = g.loc[g.ps == 1, v].mean(), g.loc[g.ps == 0, v].mean()
            out[v][0 if dy > dn else (1 if dy < dn else 2)] += 1
    res["D2_matched_seq_contrasts"] = {
        v: {"PS_more": w, "PS_fewer": l, "tie": t,
            "sign_test_p": float(stats.binomtest(w, w + l).pvalue) if w + l else None}
        for v, (w, l, t) in out.items()}

    # ---------- D3. matched salt series: is the sign of the salt effect universal?
    key3 = ["Entry ID", "seq", "logc_r", "T", "crowd"]
    lower, higher = 0, 0
    for _, g in df.groupby(key3, dropna=False):
        if g.ps.nunique() < 2 or g.salt.nunique() < 2:
            continue
        if g.loc[g.ps == 1, "salt"].mean() < g.loc[g.ps == 0, "salt"].mean():
            lower += 1
        else:
            higher += 1
    res["D3_salt_series"] = {"PS_at_lower_salt": lower, "PS_at_higher_salt": higher}

    # ---------------------------------------------------------- figure ---
    fig, ax = plt.subplots(1, 4, figsize=(20, 4.6))
    a = ax[0]
    names = ["raw user\nformula", "conc", "seq", "conc+seq", "full"]
    vals = [res["A_auc_user_formula_raw"]] + [res["B_cv_auc"][k] for k in ["conc", "seq", "conc+seq", "full"]]
    a.bar(names, vals, color=["#999999", "#4C72B0", "#4C72B0", "#4C72B0", "#2a9d8f"])
    a.axhline(0.5, ls="--", c="k", lw=0.8)
    for i, v in enumerate(vals):
        a.text(i, v + 0.01, f"{v:.2f}", ha="center")
    a.set_ylim(0.4, 0.9); a.set_ylabel("AUC (PS vs no-PS)")
    a.set_title(f"A/B. Predicting LLPS (n={len(df)} conditions,\n{df.prot.nunique()} proteins, protein-grouped CV)")

    a = ax[1]
    a.scatter(curve.x, curve.p, s=np.clip(curve.n, 10, 200), c="#2a9d8f", zorder=3)
    xs = np.linspace(df.X.quantile(0.01), df.X.quantile(0.99), 200)
    a.plot(xs, 1 / (1 + np.exp(-k_slope * (xs - x0))), c="k")
    a.axvline(0, c="r", ls="--", lw=1, label="c = c_sat_hat (ratio = 1)")
    a.axvline(x0, c="gray", ls=":", lw=1, label=f"fitted 50% point = {x0:+.2f}")
    a.set_xlabel("out-of-fold log10(c / c_sat_hat)"); a.set_ylabel("fraction phase-separated")
    a.set_title(f"C. Collapse onto dimensionless axis\n10-90% width = {res['C_width_10_90_decades']:.1f} decades")
    a.legend(fontsize=8, loc="upper left")

    a = ax[2]
    sel = df.groupby("prot").filter(lambda g: g.ps.nunique() == 2 and len(g) >= 15)
    top = sel.prot.value_counts().index[:6]
    for i, p in enumerate(top):
        g = sel[sel.prot == p]
        jitter = (np.random.default_rng(i).random(len(g)) - 0.5) * 0.25
        a.scatter(g.logc, i + jitter + 0.15 * (g.ps - 0.5) * 2, c=np.where(g.ps == 1, "#e76f51", "#264653"), s=10)
    a.set_yticks(range(len(top)))
    a.set_yticklabels([df.loc[df.prot == p, "Protein name"].iloc[0][:14] for p in top])
    a.set_xlabel("log10 concentration (uM)")
    a.set_title("D. Per-protein: PS (orange) vs no-PS (dark)\nthresholds differ by protein & condition")

    a = ax[3]
    d2 = res["D2_matched_seq_contrasts"]["z"]; d3 = res["D3_salt_series"]
    labels = ["conc series\nmonotone", "conc series\n(perm. null)", "mutant w/ more\nstickers is PS", "PS at\nlower salt"]
    vals = [res["D1_conc_series_monotone_frac"], res["D1_null_monotone_frac_mean"],
            d2["PS_more"] / (d2["PS_more"] + d2["PS_fewer"]),
            d3["PS_at_lower_salt"] / (d3["PS_at_lower_salt"] + d3["PS_at_higher_salt"])]
    a.bar(labels, vals, color=["#2a9d8f", "#bbbbbb", "#2a9d8f", "#e9c46a"])
    a.axhline(0.5, ls="--", c="k", lw=0.8)
    ns = [f"n={res['D1_conc_series_n']}", "1000 perms", f"n={d2['PS_more'] + d2['PS_fewer']}",
          f"n={d3['PS_at_lower_salt'] + d3['PS_at_higher_salt']}"]
    for i, (v, t) in enumerate(zip(vals, ns)):
        a.text(i, v + 0.02, f"{v:.2f}\n{t}", ha="center", fontsize=8)
    a.set_ylim(0, 1.05); a.set_ylabel("fraction")
    a.set_title("E. Within-experiment tests: c & z behave as predicted,\nsalt (eps) sign is NOT universal")
    plt.tight_layout(); os.makedirs(os.path.dirname(FIG), exist_ok=True)
    plt.savefig(FIG, dpi=150); print("saved", FIG)

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(res, open(OUT, "w"), indent=2, ensure_ascii=False)
    print(json.dumps(res, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
