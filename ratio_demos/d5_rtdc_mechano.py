#!/usr/bin/env python3
"""Direction 5 (RT-DC mechanical phenotyping) real-data check:
can label-free mechanical features classify cell types?

Real-time deformability cytometry (RT-DC) pushes single cells through a narrow
channel and reads their SIZE and DEFORMATION from a high-speed camera -- a
label-free mechanical fingerprint (no antibody, no stain). We test whether that
fingerprint alone separates cell types.

Open data: DCOR (dcor.mpl.mpg.de), "Real-time deformability cytometry reference
data" (Rosendahl et al. 2018, Nat Methods), three .rtdc (HDF5) measurements:
  calibration_beads.rtdc   rigid polyacrylamide beads (mechanical control)
  leukocytes.rtdc          white blood cells
  reticulocytes.rtdc       immature red blood cells (highly deformable)

Features (common to all files, computed per event):
  area_um  = area_cvx * pixel_size^2     (cell size)
  deform   = 1 - circ                    (deformation; 0 = circle)
  inert_ratio_raw                        (elongation)
  bright_avg                             (brightness / density proxy)
Only scalar features are read (not the images), so this is light.
"""
import os, json, subprocess
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics import accuracy_score, confusion_matrix, roc_auc_score

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "results", "_cache")
os.makedirs(CACHE, exist_ok=True)
PKG = "89bf2177-ffeb-9893-83cc-b619fc2f6663"
BASE = f"https://dcor.mpl.mpg.de/dataset/{PKG}/resource"
RES = {  # class -> (resource_id, filename)
    "beads": ("fb719fb2-bd9f-817a-7d70-f4002af916f0", "calibration_beads.rtdc"),
    "leukocytes": ("f7fa778f-6abd-1b53-ae5f-9ce12601d6f8", "leukocytes.rtdc"),
    "reticulocytes": ("13247dd0-3d8b-711d-a410-468b4de6fb7a", "reticulocytes.rtdc"),
}
LABELS = ["beads", "leukocytes", "reticulocytes"]
NAME_ZH = {"beads": "刚性微球", "leukocytes": "白细胞", "reticulocytes": "网织红细胞"}


def build_features(n_per=6000):
    npz = os.path.join(CACHE, "rtdc_features.npz")
    if os.path.exists(npz):
        d = np.load(npz, allow_pickle=True)
        return d["X"], d["y"], list(d["labels"])
    import h5py
    rng = np.random.default_rng(0)
    Xs, ys = [], []
    for i, name in enumerate(LABELS):
        rid, fn = RES[name]
        path = os.path.join(CACHE, fn)
        if not os.path.exists(path) or os.path.getsize(path) < 1e6:
            subprocess.run(["curl", "-sSL", "-m", "900", "-o", path,
                            f"{BASE}/{rid}/download/{fn.lower()}"], check=True)
        f = h5py.File(path, "r")
        ev = f["events"]
        px = float(f.attrs["imaging:pixel size"])
        area = ev["area_cvx"][:] * px * px
        deform = 1 - ev["circ"][:]
        inert = ev["inert_ratio_raw"][:]
        bright = ev["bright_avg"][:]
        X = np.column_stack([area, deform, inert, bright])
        ok = (np.isfinite(X).all(1) & (area > 1) & (area < 500)
              & (deform >= 0) & (deform < 0.35))
        X = X[ok]
        if len(X) > n_per:
            X = X[rng.choice(len(X), n_per, replace=False)]
        Xs.append(X); ys.append(np.full(len(X), i))
    X = np.vstack(Xs); y = np.concatenate(ys)
    np.savez(npz, X=X, y=y, labels=LABELS)
    return X, y, LABELS


def main():
    X, y, labels = build_features()
    cv = StratifiedKFold(5, shuffle=True, random_state=0)

    def run(cols):
        rf = RandomForestClassifier(200, random_state=0, n_jobs=-1)
        pred = cross_val_predict(rf, X[:, cols], y, cv=cv)
        prob = cross_val_predict(rf, X[:, cols], y, cv=cv, method="predict_proba")
        return (accuracy_score(y, pred),
                roc_auc_score(y, prob, multi_class="ovr"),
                confusion_matrix(y, pred))

    acc2, auc2, _ = run([0, 1])
    acc4, auc4, cm4 = run([0, 1, 2, 3])

    stats = {}
    for i, name in enumerate(labels):
        sel = y == i
        stats[name] = {"n": int(sel.sum()),
                       "area_um_median": float(np.median(X[sel, 0])),
                       "deform_median": float(np.median(X[sel, 1]))}
    res = {
        "direction": 5, "name": "RT-DC label-free mechanical phenotyping",
        "data_source": "DCOR reference data (Rosendahl 2018, Nat Methods): "
                       "calibration_beads / leukocytes / reticulocytes .rtdc",
        "features": ["area_um", "deform=1-circ", "inert_ratio_raw", "bright_avg"],
        "n_total": int(len(X)), "per_class": stats,
        "classifier": "RandomForest, 5-fold CV",
        "area_deform_only": {"accuracy": acc2, "macro_roc_auc": auc2},
        "four_features": {"accuracy": acc4, "macro_roc_auc": auc4,
                          "confusion_matrix": cm4.tolist()},
        "finding": (
            f"Label-free mechanical features (size + deformation; no antibody, "
            f"no stain) separate the three cell types almost perfectly: "
            f"area+deform alone reach {acc2*100:.1f}% 5-fold accuracy "
            f"(macro ROC-AUC {auc2:.3f}), and all four features {acc4*100:.1f}% "
            f"(ROC-AUC {auc4:.3f}). The mechanical fingerprint is biologically "
            f"ordered: rigid beads (deform {stats['beads']['deform_median']:.3f}), "
            f"leukocytes ({stats['leukocytes']['deform_median']:.3f}), highly "
            f"deformable reticulocytes "
            f"({stats['reticulocytes']['deform_median']:.3f}). Real open RT-DC "
            f"data is directly trainable. Honest note: these three reference "
            f"classes are deliberately distinct, so near-perfect is expected; "
            f"a clinically useful task (WBC subtypes, or disease vs healthy) is "
            f"harder, but DCOR hosts 2700+ datasets to train it."),
    }
    with open(os.path.join(HERE, "results", "d5.json"), "w") as fh:
        json.dump(res, fh, indent=2, ensure_ascii=False)

    # ---------------- figure ----------------
    plt.rcParams.update({"font.family": "WenQuanYi Zen Hei",
                         "axes.unicode_minus": False})
    INK, MUTE = "#1a1f2b", "#5b6474"
    COL = {"beads": "#8a94a6", "leukocytes": "#1240e0", "reticulocytes": "#c0392b"}
    fig, (axA, axB, axC) = plt.subplots(1, 3, figsize=(15.8, 5.0), dpi=150)
    fig.patch.set_facecolor("white")

    # A: the canonical RT-DC scatter, area vs deform
    for i, name in enumerate(labels):
        sel = y == i
        axA.scatter(X[sel, 0], X[sel, 1], s=5, c=COL[name], alpha=0.25,
                    edgecolors="none", label=NAME_ZH[name])
    axA.set_xlabel("细胞面积 area (µm²)", fontsize=9.5, color=INK)
    axA.set_ylabel("变形度 deform (1 - 圆度)", fontsize=9.5, color=INK)
    axA.set_xlim(0, 130); axA.set_ylim(-0.01, 0.34)
    axA.set_title("A · 力学表型空间（无标记）", fontsize=11, fontweight="bold",
                  color=INK, loc="left", pad=14)
    axA.text(0, 1.02, "RT-DC 经典图：大小 × 变形度，单细胞一个点（DCOR 参考数据）",
             transform=axA.transAxes, fontsize=8, color=MUTE, va="bottom")
    lg = axA.legend(fontsize=8.5, loc="upper right", frameon=False,
                    markerscale=3)

    # B: deformation distribution per class (rigid -> deformable)
    data = [X[y == i, 1] for i in range(len(labels))]
    parts = axB.violinplot(data, showmedians=True, widths=0.8)
    for pc, name in zip(parts["bodies"], labels):
        pc.set_facecolor(COL[name]); pc.set_alpha(0.6)
    for key in ("cmedians", "cbars", "cmins", "cmaxes"):
        if key in parts:
            parts[key].set_color(MUTE)
    axB.set_xticks(range(1, len(labels) + 1))
    axB.set_xticklabels([NAME_ZH[n] for n in labels], fontsize=9)
    axB.set_ylabel("变形度 deform", fontsize=9.5, color=INK)
    axB.set_title("B · 变形度：刚性 → 高变形", fontsize=11, fontweight="bold",
                  color=INK, loc="left", pad=14)
    axB.text(0, 1.02, "力学指纹有生物学序：微球最硬，网织红最软",
             transform=axB.transAxes, fontsize=8, color=MUTE, va="bottom")

    # C: confusion matrix (normalized) of 4-feature model
    cm = np.array(cm4, float)
    cmn = cm / cm.sum(1, keepdims=True)
    im = axC.imshow(cmn, cmap="Blues", vmin=0, vmax=1)
    axC.set_xticks(range(3)); axC.set_yticks(range(3))
    axC.set_xticklabels([NAME_ZH[n] for n in labels], fontsize=8.5)
    axC.set_yticklabels([NAME_ZH[n] for n in labels], fontsize=8.5)
    axC.set_xlabel("预测", fontsize=9.5, color=INK)
    axC.set_ylabel("真实", fontsize=9.5, color=INK)
    for r in range(3):
        for c in range(3):
            axC.text(c, r, f"{cmn[r, c]*100:.1f}", ha="center", va="center",
                     fontsize=9, color="white" if cmn[r, c] > 0.5 else INK)
    axC.set_title("C · 混淆矩阵（4 特征，5 折 CV）", fontsize=11,
                  fontweight="bold", color=INK, loc="left", pad=26)
    axC.text(0, 1.015, f"仅大小+变形 {acc2*100:.1f}% → 4 特征 {acc4*100:.1f}% · "
             f"macro ROC-AUC {auc4:.3f}",
             transform=axC.transAxes, fontsize=8, color=MUTE, va="bottom")

    for ax in (axA, axB):
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.tight_layout()
    out = os.path.join(HERE, "..", "figures", "ratio_demos", "d5_rtdc_mechano.png")
    fig.savefig(out, bbox_inches="tight", facecolor="white")
    print("wrote", os.path.abspath(out))
    print("area+deform acc", round(acc2, 3), "| 4-feat acc", round(acc4, 3),
          "AUC", round(auc4, 3))
    print("medians:", {k: (round(v["area_um_median"], 1), round(v["deform_median"], 3))
                       for k, v in stats.items()})


if __name__ == "__main__":
    main()
