"""Ratio 2 ("immune clearance number") demo.

R2 = k_kill * [E] * f_infiltration / r_tumor

Part A (mechanism): Kuznetsov et al. 1994 CTL-tumor model (BioModels BIOMD0000000762).
  - parameters cross-checked against the curated BioModels file (dimensional -> nondimensional)
  - initial-condition grid -> outcome map (dormant vs escape): the separatrix is a curve
  - the user's ratio x/(alpha*(1-beta*y)) evaluated at t=0 vs outcome: how often does
    "ratio > 1 => tumor controlled" get it right?
  - at EVERY equilibrium the ratio equals exactly 1 (it is the tumor nullcline), so
    "ratio ~ 1" marks a steady state, not *which* steady state.

Part B (data): TCGA SKCM (Xena HiSeqV2, log2(RSEM+1)) + TCGA-CDR OS + ABSOLUTE purity.
  log-ratio proxy R = CYT + CD8 (- exhaustion) - proliferation
  Cox PH: linear vs natural-spline (LRT for non-linearity), hinge/segmented breakpoint search
  (Davies upper bound), bootstrap CI of the breakpoint, purity-adjusted model.

Part C (optional ICB): Hugo et al. 2016 (GSE78220), anti-PD-1 melanoma, logistic response ~ R.

Run from repo root:  python3 ratio_demos/r2_immune.py
"""
import gzip
import json
import os
import re
import urllib.request
import warnings

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.stats import chi2, norm, mannwhitneyu
import statsmodels.api as sm
from statsmodels.duration.hazard_regression import PHReg
from patsy import dmatrix

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")
RNG = np.random.default_rng(20261207)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = "/tmp/claude-0/s/790857769192/scratchpad/data/r2"
FIG = os.path.join(ROOT, "figures", "ratio_demos", "r2_immune.png")
OUT = os.path.join(ROOT, "ratio_demos", "results", "r2.json")
for d in (DATA, os.path.dirname(FIG), os.path.dirname(OUT)):
    os.makedirs(d, exist_ok=True)

URLS = {
    "HiSeqV2.gz": "https://tcga.xenahubs.net/download/TCGA.SKCM.sampleMap/HiSeqV2.gz",
    "Survival_SupplementalTable_S1_20171025_xena_sp":
        "https://pancanatlas.xenahubs.net/download/Survival_SupplementalTable_S1_20171025_xena_sp",
    # PanCanAtlas ABSOLUTE purity/ploidy (TCGA_mastercalls.abs_tables_JSedit.fixed.txt)
    "absolute_purity.txt": "https://api.gdc.cancer.gov/data/4f277128-f793-4354-a13d-30cc7fe9f6b5",
    "Kuznetsov1994.xml":
        "https://www.ebi.ac.uk/biomodels/model/download/BIOMD0000000762?filename=Kuznetsov1994.xml",
    "GSE78220_PatientFPKM.xlsx":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE78nnn/GSE78220/suppl/GSE78220_PatientFPKM.xlsx",
    "GSE78220_series_matrix.txt.gz":
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE78nnn/GSE78220/matrix/GSE78220_series_matrix.txt.gz",
}


def fetch(name):
    path = os.path.join(DATA, name)
    if not os.path.exists(path) or os.path.getsize(path) < 100:
        print(f"  downloading {name} ...")
        urllib.request.urlretrieve(URLS[name], path)
    return path


RES = {}

# =============================================================================
# Part A. Kuznetsov 1994 model
# =============================================================================
print("== Part A: Kuznetsov 1994 CTL-tumor model ==")
# published nondimensional parameters (Kuznetsov et al. 1994, Bull Math Biol 56:295)
P = dict(sigma=0.1181, rho=1.131, eta=20.19, mu=0.00311, delta=0.3743, alpha=1.636, beta=0.002)

# cross-check against the curated SBML (dimensional); E0 = T0 = 1e6 cells, t0 = 1/(n*T0)
xcheck = {}
try:
    sb = open(fetch("Kuznetsov1994.xml")).read()
    dim = {}
    for pid in ["p", "g", "m", "n", "d", "s", "a", "b"]:
        mm = re.search(r'<parameter[^>]*id="%s"[^>]*value="([^"]+)"' % pid, sb) or \
             re.search(r'<parameter[^>]*value="([^"]+)"[^>]*id="%s"' % pid, sb)
        dim[pid] = float(mm.group(1))
    T0 = E0 = 1e6
    nT0 = dim["n"] * T0
    derived = dict(sigma=dim["s"] / (dim["n"] * E0 * T0), rho=dim["p"] / nT0, eta=dim["g"] / T0,
                   mu=dim["m"] / dim["n"], delta=dim["d"] / nT0, alpha=dim["a"] / nT0, beta=dim["b"] * T0)
    xcheck = {k: dict(published=P[k], from_sbml=round(v, 5),
                      rel_err=round(abs(v - P[k]) / P[k], 4)) for k, v in derived.items()}
    xcheck["_sbml_dimensional"] = dim
    print("  SBML cross-check (max rel err):", max(v["rel_err"] for k, v in xcheck.items() if not k.startswith("_")))
except Exception as e:  # noqa
    xcheck = {"error": f"SBML not fetched/parsed: {e}"}
    print("  SBML cross-check failed:", e)
RES["kuznetsov_param_crosscheck"] = xcheck


def rhs(t, z, p=P):
    x, y = z
    dx = p["sigma"] + p["rho"] * x * y / (p["eta"] + y) - p["mu"] * x * y - p["delta"] * x
    dy = p["alpha"] * y * (1 - p["beta"] * y) - x * y
    return [dx, dy]


# --- equilibria: on the y-nullcline (y>0): x = alpha(1-beta y); plug into x-nullcline
def g_eq(y, p=P):
    x = p["alpha"] * (1 - p["beta"] * y)
    return p["sigma"] + p["rho"] * x * y / (p["eta"] + y) - p["mu"] * x * y - p["delta"] * x


ys = np.linspace(1e-6, 1 / P["beta"] - 1e-6, 200001)
gv = g_eq(ys)
roots = [brentq(g_eq, ys[i], ys[i + 1]) for i in np.where(np.sign(gv[:-1]) != np.sign(gv[1:]))[0]]
eqs = []
for y in roots:
    x = P["alpha"] * (1 - P["beta"] * y)
    # Jacobian
    h = 1e-7
    J = np.zeros((2, 2))
    f0 = np.array(rhs(0, [x, y]))
    for j in range(2):
        z = np.array([x, y], float); z[j] += h
        J[:, j] = (np.array(rhs(0, z)) - f0) / h
    ev = np.linalg.eigvals(J)
    kind = "stable" if np.all(ev.real < 0) else ("saddle" if np.prod(np.sign(ev.real)) < 0 else "unstable")
    ratio = x / (P["alpha"] * (1 - P["beta"] * y))  # == 1 by construction
    eqs.append(dict(x=round(x, 4), y=round(y, 3), type=kind, eig=[complex(e).real for e in ev],
                    ratio_at_eq=round(ratio, 6)))
# tumor-free equilibrium
x_tf = P["sigma"] / P["delta"]
eqs.insert(0, dict(x=round(x_tf, 4), y=0.0, type="saddle (y unstable since x<alpha)" if x_tf < P["alpha"] else "stable",
                   ratio_at_eq=round(x_tf / P["alpha"], 4)))
for e in eqs:
    print("  equilibrium:", e)
RES["kuznetsov_equilibria"] = eqs
stable_y = sorted(e["y"] for e in eqs if e["type"] == "stable")
y_dorm, y_esc = stable_y[0], stable_y[-1]
y_split = np.sqrt(max(y_dorm, 1e-3) * y_esc)  # geometric midpoint for classification

# --- grid of initial conditions
nx, ny = 70, 70
x0s = np.linspace(0.02, 4.0, nx)
y0s = np.logspace(-1, np.log10(480), ny)
outcome = np.zeros((ny, nx), int)  # 1 = dormant/controlled, 0 = escape
for i, y0 in enumerate(y0s):
    for j, x0 in enumerate(x0s):
        sol = solve_ivp(rhs, (0, 400), [x0, y0], method="LSODA", rtol=1e-7, atol=1e-10)
        outcome[i, j] = int(sol.y[1, -1] < y_split)
XX, YY = np.meshgrid(x0s, y0s)
ratio_net = XX / (P["alpha"] * (1 - P["beta"] * YY))   # kill rate / net per-capita growth
ratio_int = XX / P["alpha"]                              # kill rate / intrinsic growth rate
pred_net = (ratio_net > 1).astype(int)
acc_net = float((pred_net == outcome).mean())
fp = float(((pred_net == 1) & (outcome == 0)).sum() / max((pred_net == 1).sum(), 1))  # ratio>1 but escapes
fn = float(((pred_net == 0) & (outcome == 1)).sum() / max((pred_net == 0).sum(), 1))  # ratio<1 but controlled
# best single threshold on the ratio (is ANY ratio cut-off a good classifier?)
best = max(((float(((ratio_net > c).astype(int) == outcome).mean()), c)
            for c in np.quantile(ratio_net, np.linspace(0.01, 0.99, 197))))
RES["kuznetsov_grid"] = dict(
    grid=f"{nx}x{ny}", x0_range=[0.02, 4.0], y0_range=[0.1, 480],
    frac_controlled=float(outcome.mean()),
    rule_ratio_gt_1_accuracy=round(acc_net, 4),
    frac_escape_among_ratio_gt_1=round(fp, 4),
    frac_controlled_among_ratio_lt_1=round(fn, 4),
    best_single_ratio_cutoff=round(best[1], 3), best_cutoff_accuracy=round(best[0], 4),
    classification_threshold_y=round(float(y_split), 2),
)
print("  grid:", RES["kuznetsov_grid"])

# example trajectories: same initial ratio, different outcome
traj_examples = []
for (x0, y0) in [(1.2, 5.0), (1.2, 150.0), (0.8, 2.0), (0.8, 400.0)]:
    sol = solve_ivp(rhs, (0, 200), [x0, y0], method="LSODA", rtol=1e-8, atol=1e-10, dense_output=True)
    tt = np.linspace(0, 200, 2000)
    traj_examples.append((x0, y0, tt, sol.sol(tt)))

# =============================================================================
# Part B. TCGA SKCM
# =============================================================================
print("== Part B: TCGA SKCM ==")
with gzip.open(fetch("HiSeqV2.gz"), "rt") as fh:
    ex = pd.read_csv(fh, sep="\t", index_col=0)
surv = pd.read_csv(fetch("Survival_SupplementalTable_S1_20171025_xena_sp"), sep="\t", index_col=0)
pur = pd.read_csv(fetch("absolute_purity.txt"), sep="\t")
pur = pur.set_index("array")["purity"]

CYT = ["GZMA", "PRF1"]
CD8 = ["CD8A", "CD8B"]
EXH = ["PDCD1", "HAVCR2", "TOX"]
PRO = ["MKI67", "TOP2A", "CCNB1", "BUB1", "PCNA", "MCM2", "CDK1", "AURKA"]
for g in CYT + CD8 + EXH + PRO:
    assert g in ex.index, g
sc = pd.DataFrame({
    "cyt": ex.loc[CYT].mean(), "cd8": ex.loc[CD8].mean(),
    "exh": ex.loc[EXH].mean(), "pro": ex.loc[PRO].mean()})
sc["R"] = sc.cyt + sc.cd8 - sc.pro              # log2 numerator - log2 denominator
sc["R_exh"] = sc.cyt + sc.cd8 - sc.exh - sc.pro  # with exhaustion penalty
sc["stype"] = [s[13:15] for s in sc.index]
sc["patient"] = [s[:12] for s in sc.index]
# one sample per patient: prefer metastatic (06) as it is the majority, else primary (01)
sc = sc[sc.stype.isin(["01", "06"])].sort_values("stype", ascending=False)
sc = sc[~sc.patient.duplicated()]
d = sc.join(surv[["OS", "OS.time", "age_at_initial_pathologic_diagnosis"]], how="inner")
d = d.rename(columns={"OS.time": "time", "age_at_initial_pathologic_diagnosis": "age"})
d["age"] = pd.to_numeric(d.age, errors="coerce")
d = d.dropna(subset=["time", "OS", "age"])
d = d[d.time > 0]
d["met"] = (d.stype == "06").astype(int)
d["purity"] = pur.reindex(d.index).values
print(f"  n={len(d)} patients, events={int(d.OS.sum())}, metastatic={d.met.sum()}, purity available={d.purity.notna().sum()}")
for col in ["R", "R_exh"]:
    d[col + "_z"] = (d[col] - d[col].mean()) / d[col].std()


def cox(df, cols, var_df=None):
    X = df[cols].values if var_df is None else np.column_stack([var_df, df[cols].values])
    m = PHReg(df.time.values, X, status=df.OS.values, ties="efron").fit(disp=0)
    return m


def cox_summary(df, rcol, covs):
    m = cox(df, [rcol] + covs)
    hr = float(np.exp(m.params[0]))
    ci = np.exp(m.conf_int()[0])
    return dict(HR_per_SD=round(hr, 3), CI95=[round(float(ci[0]), 3), round(float(ci[1]), 3)],
                p=float(m.pvalues[0]), loglik=float(m.llf))


def nonlinearity_lrt(df, rcol, covs, k=4):
    lin = cox(df, [rcol] + covs)
    spl = dmatrix(f"cr(x, df={k}) - 1", {"x": df[rcol].values}, return_type="dataframe").values
    nl = cox(df, covs, var_df=spl)
    stat = 2 * (nl.llf - lin.llf)
    return dict(spline_df=k, LRT=round(float(stat), 3), df=k - 1, p=float(chi2.sf(stat, k - 1)),
                AIC_linear=round(-2 * lin.llf + 2 * (1 + len(covs)), 2),
                AIC_spline=round(-2 * nl.llf + 2 * (k + len(covs)), 2))


def hinge_profile(df, rcol, covs, grid):
    """segmented Cox: beta1*R + beta2*(R-psi)_+ ; returns signed sqrt-LRT vs linear for each psi."""
    lin = cox(df, [rcol] + covs)
    out = []
    for psi in grid:
        h = np.maximum(df[rcol].values - psi, 0)
        m = cox(df, [rcol] + covs, var_df=h[:, None])
        lrt = max(2 * (m.llf - lin.llf), 0)
        out.append((psi, lrt, np.sign(m.params[0]) * np.sqrt(lrt), m))
    return lin, out


def davies_bound(prof):
    s = np.array([p[2] for p in prof])
    lrt = np.array([p[1] for p in prof])
    u = lrt.max()
    V = np.abs(np.diff(s)).sum()
    return float(min(1.0, chi2.sf(u, 1) + V * np.exp(-u / 2) / np.sqrt(2 * np.pi)))


covs_base = ["age", "met"]
B = {}
for rcol in ["R_z", "R_exh_z"]:
    B[rcol] = dict(
        univariate=cox_summary(d, rcol, []),
        adj_age_met=cox_summary(d, rcol, covs_base),
        nonlinearity=nonlinearity_lrt(d, rcol, covs_base),
    )
dp = d.dropna(subset=["purity"]).copy()
for rcol in ["R_z", "R_exh_z"]:
    B[rcol]["adj_age_met_purity"] = dict(n=len(dp), **cox_summary(dp, rcol, covs_base + ["purity"]))
# component check: is the 'ratio' better than its numerator alone?
d["num_z"] = ((d.cyt + d.cd8) - (d.cyt + d.cd8).mean()) / (d.cyt + d.cd8).std()
d["pro_z"] = (d.pro - d.pro.mean()) / d.pro.std()
B["numerator_only"] = cox_summary(d, "num_z", covs_base)
B["denominator_only"] = cox_summary(d, "pro_z", covs_base)
mboth = cox(d, ["num_z", "pro_z"] + covs_base)
B["num_and_den_jointly"] = dict(HR_num=round(float(np.exp(mboth.params[0])), 3), p_num=float(mboth.pvalues[0]),
                                HR_den=round(float(np.exp(mboth.params[1])), 3), p_den=float(mboth.pvalues[1]))

# segmented / hinge breakpoint search on R_z
grid = np.quantile(d.R_z, np.linspace(0.1, 0.9, 41))
lin, prof = hinge_profile(d, "R_z", covs_base, grid)
ibest = int(np.argmax([p[1] for p in prof]))
psi_hat = float(prof[ibest][0])
p_davies = davies_bound(prof)
# bootstrap CI of psi (patient resampling)
boot_psi = []
for b in range(200):
    db = d.sample(len(d), replace=True, random_state=int(RNG.integers(1e9)))
    try:
        _, pr = hinge_profile(db, "R_z", covs_base, grid)
        boot_psi.append(float(pr[int(np.argmax([p[1] for p in pr]))][0]))
    except Exception:
        pass
boot_psi = np.array(boot_psi)
# raw-scale breakpoint (log2 units) and where 'ratio=1' (R=0) sits
psi_raw = psi_hat * d.R.std() + d.R.mean()
B["segmented_R"] = dict(
    psi_hat_z=round(psi_hat, 3), psi_hat_log2=round(float(psi_raw), 3),
    sup_LRT=round(float(prof[ibest][1]), 3), davies_p_upper_bound=round(p_davies, 4),
    boot_psi_z_CI95=[round(float(np.quantile(boot_psi, .025)), 3), round(float(np.quantile(boot_psi, .975)), 3)],
    boot_n=int(len(boot_psi)),
    R_log2_range=[round(float(d.R.min()), 2), round(float(d.R.max()), 2)],
    R_log2_eq_0_quantile=round(float((d.R < 0).mean()), 3),
    note="R=0 (log2 ratio 0) is NOT a natural threshold: gene sets have arbitrary scale/offset.")

# max-statistic dichotomy with permutation null (optimism-corrected association test)
cuts = np.quantile(d.R_z, np.linspace(0.2, 0.8, 25))


def maxstat(rvals):
    best_ = 0
    for c in cuts:
        dd = d.assign(g=(rvals > c).astype(float))
        m = cox(dd, ["g"] + covs_base)
        best_ = max(best_, float(m.tvalues[0] ** 2))
    return best_


obs_ms = maxstat(d.R_z.values)
perm = np.array([maxstat(RNG.permutation(d.R_z.values)) for _ in range(300)])
B["maxstat_dichotomy"] = dict(obs_max_wald=round(obs_ms, 3), perm_p=float((1 + (perm >= obs_ms).sum()) / 301),
                              naive_p=float(chi2.sf(obs_ms, 1)), n_perm=300)
RES["tcga_skcm"] = dict(n=int(len(d)), events=int(d.OS.sum()), n_metastatic=int(d.met.sum()),
                        genes=dict(CYT=CYT, CD8=CD8, EXH=EXH, PRO=PRO),
                        corr_R_purity=round(float(dp[["R", "purity"]].corr().iloc[0, 1]), 3), **B)
print(json.dumps(RES["tcga_skcm"], indent=1, default=float)[:3000])

# spline curve for plotting
spl_basis = dmatrix("cr(x, df=4) - 1", {"x": d.R_z.values}, return_type="dataframe")
msp = cox(d, covs_base, var_df=spl_basis.values)
xg = np.linspace(np.quantile(d.R_z, .02), np.quantile(d.R_z, .98), 200)
Bg = dmatrix(spl_basis.design_info, {"x": xg}, return_type="dataframe").values
lp = Bg @ msp.params[:4]
lp0 = Bg[np.argmin(np.abs(xg - 0))] @ msp.params[:4]
loghr_curve = lp - lp0
# pointwise CI via delta method
V = msp.cov_params()[:4, :4]
Bc = Bg - Bg[np.argmin(np.abs(xg - 0))]
se = np.sqrt(np.einsum("ij,jk,ik->i", Bc, V, Bc))

# =============================================================================
# Part C. ICB cohort: Hugo 2016 (GSE78220)
# =============================================================================
print("== Part C: Hugo 2016 anti-PD-1 (GSE78220) ==")
try:
    fp_ = pd.read_excel(fetch("GSE78220_PatientFPKM.xlsx")).set_index("Gene")
    fp_ = fp_[[c for c in fp_.columns if c.endswith("baseline")]]
    fp_.columns = [c.split(".")[0] for c in fp_.columns]
    lg = np.log2(fp_ + 1)
    with gzip.open(fetch("GSE78220_series_matrix.txt.gz"), "rt") as fh:
        lines = [l.rstrip("\n").split("\t") for l in fh if l.startswith("!Sample_")]
    titles = [t.strip('"') for t in next(l for l in lines if l[0] == "!Sample_title")[1:]]
    meta = {t: {} for t in titles}
    for l in lines:
        if l[0] == "!Sample_characteristics_ch1":
            for t, v in zip(titles, l[1:]):
                v = v.strip('"')
                if ":" in v:
                    k, val = v.split(":", 1)
                    meta[t][k.strip()] = val.strip()
    meta = pd.DataFrame(meta).T
    meta["resp"] = meta["anti-pd-1 response"].isin(["Partial Response", "Complete Response"]).astype(int)
    # one baseline per patient (Pt27A/27B -> keep 27A)
    keep = [c for c in lg.columns if c in meta.index and c != "Pt27B"]
    h = pd.DataFrame({"cyt": lg.loc[CYT, keep].mean(), "cd8": lg.loc[CD8, keep].mean(),
                      "exh": lg.loc[EXH, keep].mean(), "pro": lg.loc[PRO, keep].mean()})
    h["R"] = h.cyt + h.cd8 - h.pro
    h["R_exh"] = h.R - h.exh
    h["resp"] = meta.loc[keep, "resp"].values
    C = dict(n=int(len(h)), responders=int(h.resp.sum()))
    for col in ["R", "R_exh", "cyt"]:
        z = (h[col] - h[col].mean()) / h[col].std()
        lm = sm.Logit(h.resp.values, sm.add_constant(z.values)).fit(disp=0)
        mw = mannwhitneyu(h.loc[h.resp == 1, col], h.loc[h.resp == 0, col])
        from sklearn.metrics import roc_auc_score
        C[col] = dict(OR_per_SD=round(float(np.exp(lm.params[1])), 3), p_logit=float(lm.pvalues[1]),
                      AUC=round(float(roc_auc_score(h.resp, h[col])), 3), p_MWU=float(mw.pvalue))
    RES["icb_hugo2016"] = C
    print(" ", C)
except Exception as e:  # noqa
    RES["icb_hugo2016"] = {"error": str(e)}
    h = None
    print("  ICB part skipped:", e)

# =============================================================================
# Figure
# =============================================================================
fig, ax = plt.subplots(2, 3, figsize=(17, 10.5))
a = ax[0, 0]
a.contourf(XX, YY, outcome, levels=[-0.5, 0.5, 1.5], colors=["#f4b6a6", "#a6d0f4"], alpha=.9)
a.contour(XX, YY, ratio_net, levels=[1], colors="k", linestyles="--", linewidths=2)
a.set_yscale("log")
for e in eqs:
    if e["y"] > 0:
        a.plot(e["x"], max(e["y"], .1), "o" if e["type"] == "stable" else "x", c="k", ms=9, mew=2)
a.set_xlabel("initial effector cells x0 (units 1e6)")
a.set_ylabel("initial tumor cells y0 (units 1e6)")
a.set_title("Kuznetsov 1994: outcome map\nblue=controlled/dormant, red=escape;  dashed = 'ratio=1' line")
a.text(0.03, 0.03, f"rule 'ratio>1 => control' accuracy = {acc_net:.2f}\n"
                   f"escape despite ratio>1: {fp:.0%}\ncontrolled despite ratio<1: {fn:.0%}",
       transform=a.transAxes, fontsize=9, bbox=dict(fc="w", alpha=.85))

a = ax[0, 1]
cols_ = ["tab:blue", "tab:red", "tab:green", "tab:purple"]
for (x0, y0, tt, zz), c in zip(traj_examples, cols_):
    r0 = x0 / (P["alpha"] * (1 - P["beta"] * y0))
    a.plot(tt, zz[1], c=c, label=f"x0={x0}, y0={y0}, ratio0={r0:.2f}")
a.set_yscale("log"); a.set_xlabel("time (nondim.)"); a.set_ylabel("tumor y(t)")
a.set_title("Bistability: same/similar initial ratio,\nopposite fates (outcome depends on tumor burden)")
a.legend(fontsize=8)

a = ax[0, 2]
yy = np.linspace(0.01, 499, 4000)
a.plot(yy, P["alpha"] * (1 - P["beta"] * yy), "k--", label="tumor nullcline  x = alpha(1-beta*y)  <=> ratio = 1")
# x-nullcline: x = sigma / (delta + mu y - rho y/(eta+y))
den = P["delta"] + P["mu"] * yy - P["rho"] * yy / (P["eta"] + yy)
xn = np.where(den > 0, P["sigma"] / den, np.nan)
a.plot(yy, xn, "g-", label="effector nullcline")
for e in eqs:
    a.plot(e["y"], e["x"], "o" if e["type"] == "stable" else "x", c="k", ms=9, mew=2)
    a.annotate(f"{e['type'].split()[0]}\n(y={e['y']:.1f}, ratio={e['ratio_at_eq']:.2f})", (e["y"], e["x"]),
               fontsize=7, xytext=(5, 8), textcoords="offset points")
a.set_xscale("symlog", linthresh=1); a.set_ylim(0, 3.5)
a.set_xlabel("tumor y"); a.set_ylabel("effector x")
a.set_title("Every tumor-bearing equilibrium has ratio = 1\n(dormant AND escape): ratio=1 is a nullcline, not a switch")
a.legend(fontsize=7, loc="upper right")

a = ax[1, 0]
a.plot(xg, loghr_curve, "b-", label="natural spline (df=4)")
a.fill_between(xg, loghr_curve - 1.96 * se, loghr_curve + 1.96 * se, color="b", alpha=.15)
blin = cox(d, ["R_z"] + covs_base).params[0]
a.plot(xg, blin * xg, "k--", label=f"linear (HR/SD={np.exp(blin):.2f})")
a.axvline(psi_hat, c="r", ls=":", label=f"best hinge psi={psi_hat:.2f} (Davies p<={p_davies:.2f})")
a.axvspan(*B["segmented_R"]["boot_psi_z_CI95"], color="r", alpha=.07)
a.set_xlabel("R = log2[CYT x CD8 / proliferation]  (z-score)")
a.set_ylabel("log HR (OS) vs R_z=0")
nl = B["R_z"]["nonlinearity"]
a.set_title(f"TCGA SKCM (n={len(d)}, {int(d.OS.sum())} deaths): OS ~ R\n"
            f"non-linearity LRT p={nl['p']:.2f}; adj. age+met")
a.legend(fontsize=8)
a.rug = None

a = ax[1, 1]
from statsmodels.duration.survfunc import SurvfuncRight
qs = pd.qcut(d.R_z, 4, labels=["Q1 low", "Q2", "Q3", "Q4 high"])
for lab, c in zip(qs.cat.categories, ["tab:red", "tab:orange", "tab:green", "tab:blue"]):
    s = d[qs == lab]
    sf = SurvfuncRight(s.time.values / 365.25, s.OS.values)
    a.step(sf.surv_times, sf.surv_prob, where="post", c=c, label=f"{lab} (n={len(s)})")
a.set_xlabel("years"); a.set_ylabel("overall survival"); a.set_xlim(0, 15)
a.set_title("Kaplan-Meier by R quartile: graded, not a single cliff")
a.legend(fontsize=8)

a = ax[1, 2]
if h is not None and "error" not in RES["icb_hugo2016"]:
    for k_, (lab, c) in enumerate([(0, "tab:red"), (1, "tab:blue")]):
        vals = h.loc[h.resp == lab, "R"]
        a.scatter(np.full(len(vals), k_) + RNG.normal(0, .05, len(vals)), vals, c=c, s=40)
        a.boxplot(vals, positions=[k_], widths=.4, showfliers=False)
    a.set_xticks([0, 1]); a.set_xticklabels(["non-responder (PD)", "responder (CR/PR)"])
    a.set_ylabel("R = log2 CYT + CD8 - prolif (log2 FPKM)")
    Cr = RES["icb_hugo2016"]["R"]
    a.set_title(f"Hugo 2016 anti-PD-1 (n={RES['icb_hugo2016']['n']}): AUC={Cr['AUC']:.2f}, "
                f"p={Cr['p_MWU']:.2f}\n(small cohort; low power)")
else:
    a.text(.5, .5, "ICB cohort not available", ha="center")
plt.tight_layout()
plt.savefig(FIG, dpi=150)
print("figure ->", FIG)

with open(OUT, "w") as f:
    json.dump(RES, f, indent=1, default=lambda o: float(o) if isinstance(o, (np.floating, np.integer)) else str(o))
print("results ->", OUT)
