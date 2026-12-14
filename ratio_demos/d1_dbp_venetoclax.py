#!/usr/bin/env python3
"""Direction 1 (Dynamic BH3 Profiling) real-data check:
does BCL2-family expression predict venetoclax sensitivity in AML patients?

BH3 profiling measures mitochondrial apoptotic priming (how close a cell is to
the death threshold, set by the BCL2 / MCL1 tug-of-war). The venetoclax-response
prediction task it feeds has strong open data. Here we use BeatAML (Bottomly
2022), ~700 primary AML patients with matched ex-vivo drug response AND RNA-seq.

Public data (companion files to the paper, Git-LFS on GitHub):
  beataml_probit_curve_fits_v4_dbgap.txt   ex-vivo drug AUC per patient x drug
  beataml_waves1to4_norm_exp_dbgap.txt     normalised RNA-seq (gene x sample)
Served from media.githubusercontent.com (the LFS media host).

Lower drug AUC = more killing = MORE sensitive. We test BCL2 (the venetoclax
target), MCL1 (the classic resistance axis) and the BCL2-MCL1 priming ratio.
"""
import os, json, subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import roc_auc_score, roc_curve

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "results", "_cache")
os.makedirs(CACHE, exist_ok=True)
MEDIA = "https://media.githubusercontent.com/media/biodev/beataml2.0_data/main"
GENES = ["BCL2", "MCL1", "BCL2L1"]


def fetch_drug():
    path = os.path.join(CACHE, "beataml_drug.txt")
    if not os.path.exists(path) or os.path.getsize(path) < 1e6:
        subprocess.run(["curl", "-sSL", "-m", "300", "-o", path,
                        f"{MEDIA}/beataml_probit_curve_fits_v4_dbgap.txt"],
                       check=True)
    return path


def fetch_expr_genes():
    """Stream the 281 MB expression file; keep only header + GENES rows."""
    path = os.path.join(CACHE, "beataml_expr_bcl2.tsv")
    if os.path.exists(path) and os.path.getsize(path) > 1000:
        return path
    url = f"{MEDIA}/beataml_waves1to4_norm_exp_dbgap.txt"
    want = set(GENES)
    with open(path, "w") as out:
        p = subprocess.Popen(["curl", "-sSL", "-m", "600", url],
                             stdout=subprocess.PIPE, bufsize=1, text=True)
        for i, line in enumerate(p.stdout):
            if i == 0:
                out.write(line)
            else:
                f2 = line.split("\t", 2)
                if len(f2) > 1 and f2[1] in want:
                    out.write(line)
        p.stdout.close(); p.wait()
    return path


def main():
    d = pd.read_csv(fetch_drug(), sep="\t")
    v = d[d.inhibitor == "Venetoclax"].dropna(
        subset=["dbgap_rnaseq_sample", "auc"]).drop_duplicates("dbgap_rnaseq_sample")

    e = pd.read_csv(fetch_expr_genes(), sep="\t")
    samples = [c for c in e.columns if c.startswith("BA")]
    ex = e.set_index("display_label")[samples].T.reset_index(names="sample")

    m = v[["dbgap_rnaseq_sample", "auc"]].merge(
        ex, left_on="dbgap_rnaseq_sample", right_on="sample")
    m["BCL2_MCL1"] = m["BCL2"] - m["MCL1"]          # log-space ratio
    m["BCL2_BCL2L1"] = m["BCL2"] - m["BCL2L1"]
    n = len(m)

    corrs = {}
    for g in GENES + ["BCL2_MCL1", "BCL2_BCL2L1"]:
        r, p = spearmanr(m[g], m.auc)
        corrs[g] = {"spearman_r": float(r), "p": float(p)}

    # sensitive (bottom AUC tertile) vs resistant (top tertile)
    lo, hi = m.auc.quantile([1/3, 2/3])
    sub = m[(m.auc <= lo) | (m.auc >= hi)].copy()
    y = (sub.auc <= lo).astype(int).values          # 1 = sensitive
    cv = StratifiedKFold(5, shuffle=True, random_state=0)

    def cv_auc(cols):
        X = sub[cols].values
        pipe = make_pipeline(StandardScaler(),
                             LogisticRegression(max_iter=1000))
        pr = cross_val_predict(pipe, X, y, cv=cv, method="predict_proba")[:, 1]
        return roc_auc_score(y, pr), pr

    models = {
        "BCL2 alone": ["BCL2"],
        "BCL2-MCL1 priming ratio": ["BCL2_MCL1"],
        "3-gene (BCL2+MCL1+BCL2L1)": GENES,
    }
    roc = {}
    for name, cols in models.items():
        auc, pr = cv_auc(cols)
        fpr, tpr, _ = roc_curve(y, pr)
        roc[name] = {"cv_roc_auc": float(auc),
                     "fpr": fpr.tolist(), "tpr": tpr.tolist()}

    res = {
        "direction": 1, "name": "Dynamic BH3 Profiling -> venetoclax response",
        "data_source": "BeatAML (Bottomly 2022), public LFS companion files; "
                       "ex-vivo drug AUC + matched RNA-seq",
        "n_patients": int(n), "auc_median": float(m.auc.median()),
        "correlations": corrs,
        "classification_tertiles": {"n_used": int(len(sub)),
                                    "auc_lo": float(lo), "auc_hi": float(hi),
                                    "models": {k: v["cv_roc_auc"]
                                               for k, v in roc.items()}},
        "finding": (
            f"In {n} primary AML patients with matched ex-vivo venetoclax "
            f"response and RNA-seq, BCL2 expression predicts sensitivity "
            f"(Spearman r={corrs['BCL2']['spearman_r']:+.2f}, "
            f"p={corrs['BCL2']['p']:.0e}; lower AUC = more killing), and MCL1 "
            f"predicts RESISTANCE (r={corrs['MCL1']['spearman_r']:+.2f}, "
            f"p={corrs['MCL1']['p']:.0e}) -- the textbook venetoclax escape "
            f"axis. The BCL2-MCL1 priming ratio tracks sensitivity "
            f"(r={corrs['BCL2_MCL1']['spearman_r']:+.2f}). A 5-fold "
            f"cross-validated logistic model separates sensitive vs resistant "
            f"patients with ROC-AUC "
            f"{roc['3-gene (BCL2+MCL1+BCL2L1)']['cv_roc_auc']:.2f}. Open data "
            f"alone reproduces the mechanism and gives a usable predictor."),
    }
    with open(os.path.join(HERE, "results", "d1.json"), "w") as fh:
        json.dump(res, fh, indent=2, ensure_ascii=False)

    # ---------------- figure ----------------
    plt.rcParams.update({"font.family": "WenQuanYi Zen Hei",
                         "axes.unicode_minus": False})
    INK, MUTE = "#1a1f2b", "#5b6474"
    SENS, RES = "#1240e0", "#c0392b"
    fig, (axA, axB, axC) = plt.subplots(1, 3, figsize=(15.5, 5.0), dpi=150)
    fig.patch.set_facecolor("white")

    # A: BCL2 vs AUC scatter
    axA.scatter(m.BCL2, m.auc, s=14, c=MUTE, alpha=0.5, edgecolors="none")
    z = np.polyfit(m.BCL2, m.auc, 1)
    xx = np.linspace(m.BCL2.min(), m.BCL2.max(), 50)
    axA.plot(xx, np.polyval(z, xx), color=RES, lw=2.3)
    axA.set_xlabel("BCL2 表达（标准化 RNA-seq）", fontsize=9.5, color=INK)
    axA.set_ylabel("Venetoclax AUC（越低越敏感 →）", fontsize=9.5, color=INK)
    axA.invert_yaxis()
    axA.set_title("A · BCL2 越高 → 越敏感", fontsize=11, fontweight="bold",
                  color=INK, loc="left", pad=14)
    axA.text(0, 1.02, f"BeatAML 真实 AML 患者 n={n} · Spearman "
             f"r={corrs['BCL2']['spearman_r']:+.2f}, p={corrs['BCL2']['p']:.0e}",
             transform=axA.transAxes, fontsize=8, color=MUTE, va="bottom")

    # B: correlation bars
    order = ["BCL2", "BCL2_MCL1", "BCL2L1", "MCL1"]
    labels = ["BCL2\n(靶点)", "BCL2÷MCL1\n(预备度比值)", "BCL2L1\n(BCL-xL)",
              "MCL1\n(耐药轴)"]
    rs = [corrs[g]["spearman_r"] for g in order]
    cols = [SENS if r < 0 else RES for r in rs]
    axB.bar(range(len(order)), rs, color=cols, alpha=0.85)
    axB.axhline(0, color="#888", lw=0.8)
    axB.set_xticks(range(len(order))); axB.set_xticklabels(labels, fontsize=8)
    axB.set_ylabel("与 AUC 的 Spearman r", fontsize=9.5, color=INK)
    for i, r in enumerate(rs):
        axB.text(i, r + (0.03 if r >= 0 else -0.03), f"{r:+.2f}",
                 ha="center", va="bottom" if r >= 0 else "top", fontsize=8.5,
                 color=INK)
    axB.set_title("B · 负=促敏，正=耐药", fontsize=11, fontweight="bold",
                  color=INK, loc="left", pad=14)
    axB.text(0, 1.02, "MCL1 正相关 = venetoclax 经典逃逸通路（真实数据证实）",
             transform=axB.transAxes, fontsize=8, color=MUTE, va="bottom")
    axB.set_ylim(min(rs) - 0.12, max(rs) + 0.15)

    # C: ROC
    for name, col in [("BCL2 alone", SENS),
                      ("BCL2-MCL1 priming ratio", "#0d9488"),
                      ("3-gene (BCL2+MCL1+BCL2L1)", RES)]:
        axC.plot(roc[name]["fpr"], roc[name]["tpr"], lw=2.2, color=col,
                 label=f"{name}  AUC={roc[name]['cv_roc_auc']:.2f}")
    axC.plot([0, 1], [0, 1], ls="--", color="#999", lw=1)
    axC.set_xlabel("假阳性率", fontsize=9.5, color=INK)
    axC.set_ylabel("真阳性率", fontsize=9.5, color=INK)
    axC.set_title("C · 敏感 vs 耐药分类（5 折交叉验证）", fontsize=11,
                  fontweight="bold", color=INK, loc="left", pad=14)
    axC.legend(fontsize=8, loc="lower right", frameon=False)
    axC.text(0, 1.02, f"按 AUC 三分位取两端 n={len(sub)}（敏感 vs 耐药）",
             transform=axC.transAxes, fontsize=8, color=MUTE, va="bottom")

    for ax in (axA, axB, axC):
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.tight_layout()
    out = os.path.join(HERE, "..", "figures", "ratio_demos",
                       "d1_dbp_venetoclax.png")
    fig.savefig(out, bbox_inches="tight", facecolor="white")
    print("wrote", os.path.abspath(out))
    print(json.dumps(res["correlations"], ensure_ascii=False))
    print("CV ROC-AUC:", {k: round(v["cv_roc_auc"], 3) for k, v in roc.items()})


if __name__ == "__main__":
    main()
