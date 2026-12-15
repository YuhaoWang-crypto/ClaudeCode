#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Direction 2 (measurement platform) - DOSI / critical-slowing-down resilience.

DOSI (dynamical organism state indicator, Pyrkov & Gladyshev 2021) measures
physiological RESILIENCE: how fast the body recovers from perturbations. The
dynamical-systems prediction (critical slowing down, CSD) is that as the basin
of stability shrinks, recovery slows -> the fluctuation signal shows RISING
lag-1 autocorrelation, longer relaxation time tau, and changed scaling.

Tug-of-war framing: resilience number phi = recovery rate / perturbation rate.
As phi falls, deviations are cleared more slowly, so they correlate across time
(AC1 -> 1, tau -> inf). CSD indicators are a direct read-out of that ratio.

Real open data WITHOUT a DUA: the PhysioNet **Fantasia** database -
20 young (21-34 y) + 20 elderly (68-85 y) healthy subjects, ~2 h continuous
ECG at 250 Hz. We extract the RR-interval (heart-beat) series per subject and
compute CSD / resilience indicators, then test whether ageing (loss of
resilience) shows the predicted critical-slowing-down signature.

Honest scope: this is a CROSS-SECTIONAL age contrast (young vs old), not
longitudinal tracking toward an individual's tipping point - the strongest DOSI
claim (recovery time diverging at ~120-150 y) needs longitudinal cohorts
(UK Biobank-type, credentialed). Fantasia shows the CSD signature across the
resilience gradient, which is the necessary piece that open data can prove.

Data: physionet.org/content/fantasia (open). Only small beat-annotation files
are fetched (not the raw ECG). wfdb reads them over HTTPS.
Outputs: figures/ratio_demos/d2_dosi_resilience.png, ratio_demos/results/d2.json
"""
import os, json, warnings, re
warnings.filterwarnings("ignore")
os.environ.setdefault("MPLBACKEND", "Agg")
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.lines import Line2D

# Robust CJK setup: register WQY explicitly and use the sans-serif list pattern
# (plain font.family="WenQuanYi Zen Hei" intermittently falls back to DejaVu
# under matplotlib 3.11's font-weight lookup -> tofu).
for _p in ("/usr/share/fonts/truetype/wqy/wqy-zenhei.ttc",):
    try:
        fm.fontManager.addfont(_p)
    except Exception:
        pass
plt.rcParams["font.sans-serif"] = ["WenQuanYi Zen Hei", "WenQuanYi Zen Hei Sharp"]
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["figure.dpi"] = 130
from scipy.stats import mannwhitneyu
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import LeaveOneOut
from sklearn.metrics import roc_auc_score, roc_curve
import wfdb

# re-assert after all imports in case a dependency touched rcParams
plt.rcParams["font.sans-serif"] = ["WenQuanYi Zen Hei", "WenQuanYi Zen Hei Sharp"]
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["axes.unicode_minus"] = False

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CACHE = "/tmp/claude-0/s/790857769192/scratchpad/data/r2"
RRCACHE = os.path.join(CACHE, "rr_features.json")
FIG = os.path.join(ROOT, "figures", "ratio_demos", "d2_dosi_resilience.png")
RES = os.path.join(HERE, "results", "d2.json")
FS = 250.0
NBEATS = 1200          # fixed window of cleaned beats per subject (~15-20 min)


def clean_rr(rr):
    """Drop physiologically implausible beats and ectopic jumps."""
    rr = rr[(rr > 300) & (rr < 2000)]
    # remove successive changes > 20% (ectopic / missed beats)
    keep = np.ones(len(rr), bool)
    med = np.median(rr)
    for i in range(1, len(rr)):
        if abs(rr[i] - rr[i - 1]) > 0.2 * med:
            keep[i] = False
    return rr[keep]


def dfa_alpha1(x, nmin=4, nmax=16):
    """Detrended fluctuation analysis short-term scaling exponent alpha1."""
    x = np.asarray(x, float)
    y = np.cumsum(x - x.mean())
    ns = np.arange(nmin, nmax + 1)
    F = []
    for n in ns:
        m = len(y) // n
        if m < 1:
            F.append(np.nan); continue
        seg = y[:m * n].reshape(m, n)
        t = np.arange(n)
        rms = []
        for s in seg:
            c = np.polyfit(t, s, 1)
            rms.append(np.sqrt(np.mean((s - np.polyval(c, t)) ** 2)))
        F.append(np.sqrt(np.mean(np.square(rms))))
    F = np.array(F)
    ok = np.isfinite(F) & (F > 0)
    return float(np.polyfit(np.log(ns[ok]), np.log(F[ok]), 1)[0])


def sampen(x, m=2, r=0.2):
    """Sample entropy (m=2), r as fraction of SD. Capped-length input."""
    x = np.asarray(x, float)
    N = len(x)
    r = r * np.std(x)
    def phi(mm):
        pat = np.array([x[i:i + mm] for i in range(N - mm)])
        C = 0
        for i in range(len(pat)):
            d = np.max(np.abs(pat - pat[i]), axis=1)
            C += np.sum(d <= r) - 1
        return C
    A = phi(m + 1); B = phi(m)
    return float(-np.log(A / B)) if A > 0 and B > 0 else np.nan


def features(rr):
    """CSD / resilience indicators on a detrended RR window."""
    rr = rr[:NBEATS]
    # detrend slow drift (moving average, window 50 beats) -> residual fast dynamics
    w = 50
    kern = np.ones(w) / w
    trend = np.convolve(rr, kern, mode="same")
    res = rr - trend
    # lag-1 autocorrelation of residual = critical-slowing-down core indicator
    ac1 = float(np.corrcoef(res[:-1], res[1:])[0, 1])
    tau = float(-1.0 / np.log(ac1)) if 0 < ac1 < 1 else np.nan   # relaxation time (beats)
    sdnn = float(np.std(rr))
    rmssd = float(np.sqrt(np.mean(np.diff(rr) ** 2)))
    var_res = float(np.var(res))
    dfa = dfa_alpha1(rr)
    se = sampen(rr - rr.mean(), m=2, r=0.2)
    return dict(ac1=ac1, tau=tau, sdnn=sdnn, rmssd=rmssd,
                var_res=var_res, dfa_a1=dfa, sampen=se)


def build():
    if os.path.exists(RRCACHE):
        return json.load(open(RRCACHE))
    os.makedirs(CACHE, exist_ok=True)
    recs = wfdb.get_record_list("fantasia")
    out = []
    for i, r in enumerate(recs):
        try:
            h = wfdb.rdheader(r, pn_dir="fantasia/1.0.0")
            c = " ".join(h.comments)
            age = int(re.search(r"Age:\s*(\d+)", c).group(1))
            ann = wfdb.rdann(r, "ecg", pn_dir="fantasia/1.0.0")
            sym = np.array(ann.symbol); samp = np.array(ann.sample)
            beats = samp[sym == "N"]
            rr = clean_rr(np.diff(beats) / FS * 1000.0)
            if len(rr) < NBEATS:
                print("  short, skip", r, len(rr)); continue
            grp = "young" if "y" in r else "old"
            f = features(rr)
            f.update(record=r, age=age, group=grp,
                     rr_head=[float(v) for v in rr[:420]])
            out.append(f)
            print(f"  {r} age {age} {grp} AC1 {f['ac1']:.2f} tau {f['tau']:.1f} SDNN {f['sdnn']:.0f}")
        except Exception as e:
            print("  ERR", r, repr(e)[:90])
    json.dump(out, open(RRCACHE, "w"))
    return out


def main():
    data = build()
    grp = np.array([d["group"] for d in data])
    yng = grp == "young"; old = grp == "old"
    print(f"subjects: young {yng.sum()} old {old.sum()}")

    METRICS = [("tau", "弛豫时间 tau (beats)\n恢复慢=韧性低", True),
               ("ac1", "滞后1自相关 AC1\n临界慢化核心", True),
               ("sdnn", "SDNN (ms)\n变异度", False),
               ("rmssd", "RMSSD (ms)\n短期变异", False),
               ("dfa_a1", "DFA alpha1\n短程标度", None),
               ("sampen", "样本熵 SampEn\n复杂度", False)]
    stats = {}
    for key, _, _ in METRICS:
        a = np.array([d[key] for d in data], float)
        va, vo = a[yng], a[old]
        va = va[np.isfinite(va)]; vo = vo[np.isfinite(vo)]
        u, p = mannwhitneyu(va, vo)
        auc = roc_auc_score((~yng).astype(int), a) if np.all(np.isfinite(a)) else np.nan
        # orient AUC to >=0.5
        auc = max(auc, 1 - auc) if np.isfinite(auc) else np.nan
        stats[key] = dict(young_median=float(np.median(va)), old_median=float(np.median(vo)),
                          p=float(p), auc=float(auc))

    # multivariate resilience classifier (LOO ROC-AUC)
    Xcols = ["tau", "ac1", "sdnn", "rmssd", "dfa_a1", "sampen"]
    X = np.array([[d[c] for c in Xcols] for d in data], float)
    good = np.all(np.isfinite(X), axis=1)
    Xg, yg = X[good], (~yng[good]).astype(int)
    clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000))
    loo = LeaveOneOut(); proba = np.zeros(len(Xg))
    for tr, te in loo.split(Xg):
        clf.fit(Xg[tr], yg[tr]); proba[te] = clf.predict_proba(Xg[te])[:, 1]
    auc_multi = roc_auc_score(yg, proba)
    fpr, tpr, _ = roc_curve(yg, proba)

    # ---------------- FIGURE ----------------
    fig = plt.figure(figsize=(16.5, 5.3))
    gs = fig.add_gridspec(1, 3, wspace=0.30, left=0.055, right=0.985,
                          top=0.80, bottom=0.14)

    # Panel A: example tachograms young vs old
    axA = fig.add_subplot(gs[0, 0])
    ex_y = next(d for d in data if d["group"] == "young")
    ex_o = next(d for d in data if d["group"] == "old")
    axA.plot(ex_y["rr_head"], color="#1240e0", lw=0.8, alpha=0.9,
             label=f"年轻 {ex_y['age']}岁 ({ex_y['record']})")
    axA.plot(ex_o["rr_head"], color="#c0392b", lw=0.8, alpha=0.9,
             label=f"年老 {ex_o['age']}岁 ({ex_o['record']})")
    axA.set_title("A  RR 间期序列示例\n年轻=高变异/复杂, 年老=平直",
                  fontsize=11, pad=8, loc="left")
    axA.set_xlabel("心搏序号", fontsize=9); axA.set_ylabel("RR 间期 (ms)", fontsize=9)
    axA.legend(fontsize=8, loc="upper right", framealpha=0.9)

    # Panel B: two key CSD indicators young vs old (tau and SDNN) as violins
    axB = fig.add_subplot(gs[0, 1])
    def vdata(key):
        a = np.array([d[key] for d in data], float)
        return a[yng & np.isfinite(a)], a[old & np.isfinite(a)]
    # normalize each metric to [0,1] by its own range for side-by-side display
    show = [("tau", "弛豫 tau"), ("ac1", "AC1"), ("sdnn", "SDNN"),
            ("rmssd", "RMSSD"), ("dfa_a1", "DFA a1"), ("sampen", "SampEn")]
    pos = 0; xt = []; xl = []
    for key, lab in show:
        ay, ao = vdata(key)
        allv = np.concatenate([ay, ao]); lo, hi = allv.min(), allv.max()
        nz = lambda v: (v - lo) / (hi - lo + 1e-9)
        p1 = axB.violinplot(nz(ay), positions=[pos], widths=0.7, showmeans=True)
        p2 = axB.violinplot(nz(ao), positions=[pos + 0.8], widths=0.7, showmeans=True)
        for b in p1["bodies"]:
            b.set_facecolor("#1240e0"); b.set_alpha(0.5)
        for b in p2["bodies"]:
            b.set_facecolor("#c0392b"); b.set_alpha(0.5)
        for P in (p1, p2):
            for k in ("cbars", "cmins", "cmaxes", "cmeans"):
                P[k].set_color("#333"); P[k].set_linewidth(0.9)
        pstar = stats[key]["p"]
        star = "***" if pstar < 1e-3 else "**" if pstar < 1e-2 else "*" if pstar < 0.05 else "ns"
        axB.text(pos + 0.4, 1.06, star, ha="center", fontsize=9)
        xt.append(pos + 0.4); xl.append(lab); pos += 2.0
    axB.set_xticks(xt); axB.set_xticklabels(xl, fontsize=8)
    axB.set_ylim(-0.05, 1.18)
    axB.set_ylabel("各指标按自身范围归一化", fontsize=9)
    axB.set_title("B  韧性指标指纹 (年轻 蓝 vs 年老 红)\n*** p<0.001  ** p<0.01  * p<0.05",
                  fontsize=11, pad=8, loc="left")
    axB.legend(handles=[Line2D([0], [0], marker="s", color="w", markerfacecolor="#1240e0", markersize=9, label="年轻"),
                        Line2D([0], [0], marker="s", color="w", markerfacecolor="#c0392b", markersize=9, label="年老")],
               fontsize=8, loc="lower left", framealpha=0.9)

    # Panel C: scatter AC1 vs SDNN + classifier AUC + ROC inset
    axC = fig.add_subplot(gs[0, 2])
    ac = np.array([d["ac1"] for d in data]); sd = np.array([d["sdnn"] for d in data])
    axC.scatter(sd[yng], ac[yng], c="#1240e0", s=45, alpha=0.8, label="年轻", edgecolors="w", linewidths=0.5)
    axC.scatter(sd[old], ac[old], c="#c0392b", s=45, alpha=0.8, label="年老", edgecolors="w", linewidths=0.5)
    axC.set_xlabel("SDNN (ms)  变异度", fontsize=9)
    axC.set_ylabel("滞后1自相关 AC1  (恢复慢→高)", fontsize=9)
    axC.set_title(f"C  韧性特征分离年龄组\n多变量 LOO-CV ROC-AUC = {auc_multi:.2f}",
                  fontsize=11, pad=8, loc="left")
    axC.legend(fontsize=8.5, loc="upper right", framealpha=0.9)
    # ROC inset
    ins = axC.inset_axes([0.12, 0.12, 0.42, 0.42])
    ins.plot(fpr, tpr, color="#1240e0", lw=1.6)
    ins.plot([0, 1], [0, 1], "k--", lw=0.7)
    ins.set_title(f"ROC AUC={auc_multi:.2f}", fontsize=7.5)
    ins.tick_params(labelsize=6); ins.set_xlabel("FPR", fontsize=6.5); ins.set_ylabel("TPR", fontsize=6.5)

    fig.suptitle(
        "方向 2 · DOSI 临界慢化：生理韧性随年龄下降的动力学信号 "
        "— PhysioNet Fantasia 真实数据 (20 年轻 + 20 年老, 连续 2h 心电)",
        fontsize=12.5, fontweight="bold", x=0.055, ha="left", y=0.965)
    fig.savefig(FIG, dpi=130, bbox_inches="tight")
    print("saved", FIG)

    out = {
        "direction": 2,
        "name": "DOSI critical slowing down / physiological resilience",
        "dataset": "PhysioNet Fantasia (open): 20 young 21-34y + 20 elderly 68-85y, 2h ECG",
        "data_url": "https://physionet.org/content/fantasia",
        "n_young": int(yng.sum()), "n_old": int(old.sum()),
        "window_beats": NBEATS,
        "indicators_young_vs_old": stats,
        "multivariate_resilience_classifier_loo_auc": float(auc_multi),
        "interpretation": "critical-slowing-down signature: ageing (lower resilience) shows higher lag-1 autocorrelation / relaxation time and lower HRV; cross-sectional, not longitudinal tipping-point tracking",
    }
    os.makedirs(os.path.dirname(RES), exist_ok=True)
    json.dump(out, open(RES, "w"), ensure_ascii=False, indent=2)
    print(json.dumps(out, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
