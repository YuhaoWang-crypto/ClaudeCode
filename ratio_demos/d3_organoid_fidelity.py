#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Direction 3 (measurement platform) - patient-derived organoid (PDO) demo.

The organoid drug-sensitivity platform rests on ONE assumption: the organoid
("Next Generation Cancer Model", NGCM) still measures the SAME cancer biology as
the tumour it came from. The drug-screen tables are not in a single open
repository, but the molecular side is: HCMI (Human Cancer Models Initiative) on
the NCI GDC is fully open-access. So this demo validates the platform's
necessary condition on real public data:

  A. IDENTITY  - do organoid transcriptomes still carry their tumour-of-origin
     identity? -> classify primary site from organoid expression (held-out CV).
  B. FIDELITY  - does each organoid match ITS OWN parent tumour more than other
     patients' tumours? -> paired organoid-vs-tumour expression correlation,
     same-patient vs cross-patient, nearest-neighbour recovery.

Data: GDC HCMI-CMDC, STAR-Counts gene expression (open access), downloaded via
the GDC data API. Each file is parsed for protein-coding TPM then deleted.
Outputs: figures/ratio_demos/d3_organoid_fidelity.png, ratio_demos/results/d3.json
"""
import os, json, subprocess, warnings
warnings.filterwarnings("ignore")
os.environ.setdefault("MPLBACKEND", "Agg")
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import spearmanr, mannwhitneyu
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics import balanced_accuracy_score, confusion_matrix
from sklearn.decomposition import PCA

plt.rcParams.update({"font.family": "WenQuanYi Zen Hei",
                     "axes.unicode_minus": False, "figure.dpi": 130})

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CACHE = "/tmp/claude-0/s/790857769192/scratchpad/data/r3"
DL = os.path.join(CACHE, "dl")
MATNPZ = os.path.join(CACHE, "tpm_matrix.npz")
FIG = os.path.join(ROOT, "figures", "ratio_demos", "d3_organoid_fidelity.png")
RES = os.path.join(HERE, "results", "d3.json")

SITES = ["Colon", "Pancreas", "Esophagus", "Brain", "Skin"]
SITE_ZH = {"Colon": "结肠", "Pancreas": "胰腺", "Esophagus": "食管",
           "Brain": "脑", "Skin": "皮肤(黑色素瘤)"}
MODEL = {"Next Generation Cancer Model", "Expanded Next Generation Cancer Model"}
TUMOR = {"Primary Tumor", "Metastatic", "Recurrent Tumor", "Additional Metastatic"}
CAP_MODEL = 25      # organoids per site for the classifier
CAP_PAIR = 12       # matched pairs per site for the fidelity test


def select_files():
    recs = json.load(open(os.path.join(CACHE, "rnaseq_labeled.json")))
    # recs: [file_id, primary_site, case, barcode, sample_type]
    from collections import defaultdict
    by_case = defaultdict(lambda: {"model": [], "tumor": [], "site": None})
    for fid, site, case, bc, st in recs:
        d = by_case[case]; d["site"] = site
        if st in MODEL:
            d["model"].append(fid)
        elif st in TUMOR:
            d["tumor"].append(fid)

    chosen = {}          # file_id -> (site, case, role)
    pairs = []           # (case, site, model_fid, tumor_fid)
    per_site_pair = {s: 0 for s in SITES}
    per_site_model = {s: 0 for s in SITES}

    # 1) matched pairs first (reused as classifier organoids)
    for case, d in by_case.items():
        s = d["site"]
        if s in SITES and d["model"] and d["tumor"] and per_site_pair[s] < CAP_PAIR:
            mfid, tfid = d["model"][0], d["tumor"][0]
            chosen[mfid] = (s, case, "model"); chosen[tfid] = (s, case, "tumor")
            pairs.append((case, s, mfid, tfid))
            per_site_pair[s] += 1; per_site_model[s] += 1
    # 2) top up organoids per site for a balanced classifier
    for case, d in by_case.items():
        s = d["site"]
        if s in SITES and d["model"] and per_site_model[s] < CAP_MODEL:
            mfid = d["model"][0]
            if mfid not in chosen:
                chosen[mfid] = (s, case, "model"); per_site_model[s] += 1
    return chosen, pairs


def fetch_tpm(fid):
    """Download one STAR-Counts file via GDC API, return {gene_name: tpm} for
    protein-coding genes, then delete the file."""
    os.makedirs(DL, exist_ok=True)
    path = os.path.join(DL, fid + ".tsv")
    url = "https://api.gdc.cancer.gov/data/" + fid
    for attempt in range(4):
        r = subprocess.run(["curl", "-s", "-m", "120", "-o", path, url])
        if r.returncode == 0 and os.path.exists(path) and os.path.getsize(path) > 500000:
            break
    else:
        return None
    g2t = {}
    with open(path) as f:
        for line in f:
            if not line.startswith("ENSG"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 7 or p[2] != "protein_coding":
                continue
            name = p[1]
            try:
                tpm = float(p[6])
            except ValueError:
                continue
            if name not in g2t or tpm > g2t[name]:
                g2t[name] = tpm
    os.remove(path)
    return g2t


def build_matrix():
    if os.path.exists(MATNPZ):
        z = np.load(MATNPZ, allow_pickle=True)
        return (z["expr"], list(z["genes"]), list(z["samples"]),
                list(z["sites"]), list(z["cases"]), list(z["roles"]))
    chosen, pairs = select_files()
    json.dump(pairs, open(os.path.join(CACHE, "pairs.json"), "w"))
    items = list(chosen.items())
    print(f"downloading {len(items)} STAR-Counts files ...")
    per = []
    meta = []
    for i, (fid, (site, case, role)) in enumerate(items):
        g2t = fetch_tpm(fid)
        if g2t is None:
            print("  skip (dl failed)", fid); continue
        per.append(g2t); meta.append((fid, site, case, role))
        if (i + 1) % 25 == 0:
            print(f"  {i+1}/{len(items)}")
    # common gene set (present in >=90% of samples)
    from collections import Counter
    gc = Counter()
    for d in per:
        gc.update(d.keys())
    thr = int(0.9 * len(per))
    genes = sorted([g for g, c in gc.items() if c >= thr])
    gidx = {g: i for i, g in enumerate(genes)}
    expr = np.zeros((len(per), len(genes)), np.float32)
    for r, d in enumerate(per):
        for g, v in d.items():
            j = gidx.get(g)
            if j is not None:
                expr[r, j] = v
    samples = [m[0] for m in meta]; sites = [m[1] for m in meta]
    cases = [m[2] for m in meta]; roles = [m[3] for m in meta]
    np.savez_compressed(MATNPZ, expr=expr, genes=np.array(genes),
                        samples=np.array(samples), sites=np.array(sites),
                        cases=np.array(cases), roles=np.array(roles))
    return expr, genes, samples, sites, cases, roles


def main():
    expr, genes, samples, sites, cases, roles = build_matrix()
    sites = np.array(sites); roles = np.array(roles); cases = np.array(cases)
    print("matrix", expr.shape, "| roles", {r: int((roles == r).sum()) for r in set(roles)})

    # log-normalize (TPM -> log1p) and pick top-2000 high-variance genes
    L = np.log1p(expr)
    v = L.var(0)
    hvg = np.argsort(v)[::-1][:2000]
    X = L[:, hvg]

    is_model = roles == "model"
    Xm, ym = X[is_model], sites[is_model]

    # ---- Validation A: organoid -> primary site classifier (held-out CV) ----
    clf = RandomForestClassifier(n_estimators=400, random_state=0, n_jobs=4)
    cv = StratifiedKFold(5, shuffle=True, random_state=0)
    yp = cross_val_predict(clf, Xm, ym, cv=cv, n_jobs=4)
    bacc = balanced_accuracy_score(ym, yp)
    labels = [s for s in SITES if s in set(ym)]
    cm = confusion_matrix(ym, yp, labels=labels)
    cmn = cm / cm.sum(1, keepdims=True)

    # ---- Validation B: paired organoid vs parent tumour ----
    pairs = json.load(open(os.path.join(CACHE, "pairs.json")))
    fid2row = {s: i for i, s in enumerate(samples)}
    mids, tids, psite = [], [], []
    for case, site, mfid, tfid in pairs:
        if mfid in fid2row and tfid in fid2row:
            mids.append(fid2row[mfid]); tids.append(fid2row[tfid]); psite.append(site)
    mids = np.array(mids); tids = np.array(tids)
    M = X[mids]; T = X[tids]
    nP = len(mids)
    # full corr matrix model_i vs tumour_j (Spearman on HVG)
    C = np.zeros((nP, nP))
    for i in range(nP):
        for j in range(nP):
            C[i, j] = spearmanr(M[i], T[j]).correlation
    same = np.diag(C)
    cross = C[~np.eye(nP, dtype=bool)]
    u, p_mw = mannwhitneyu(same, cross, alternative="greater")
    # nearest-neighbour recovery: for each organoid, is its own tumour the top match?
    nn_top1 = float(np.mean(np.argmax(C, axis=1) == np.arange(nP)))
    rank_self = np.array([1 + int((C[i] > C[i, i]).sum()) for i in range(nP)])
    median_rank = float(np.median(rank_self))

    # ---------------- FIGURE ----------------
    fig = plt.figure(figsize=(16.5, 5.3))
    gs = fig.add_gridspec(1, 3, wspace=0.34, left=0.05, right=0.985,
                          top=0.80, bottom=0.14)

    # Panel A: PCA of organoids by primary site
    axA = fig.add_subplot(gs[0, 0])
    pcs = PCA(n_components=2, random_state=0).fit_transform(Xm - Xm.mean(0))
    cmap = plt.get_cmap("tab10")
    for k, s in enumerate(labels):
        mk = ym == s
        axA.scatter(pcs[mk, 0], pcs[mk, 1], s=24, alpha=0.75, color=cmap(k),
                    label=f"{SITE_ZH.get(s, s)} (n={int(mk.sum())})", linewidths=0)
    axA.set_title("A  类器官转录组 PCA\n按原发部位自然分群",
                  fontsize=11, pad=8, loc="left")
    axA.set_xlabel("PC1", fontsize=9); axA.set_ylabel("PC2", fontsize=9)
    axA.legend(fontsize=7.2, loc="best", framealpha=0.9)

    # Panel B: confusion matrix
    axB = fig.add_subplot(gs[0, 1])
    im = axB.imshow(cmn, cmap="Blues", vmin=0, vmax=1, aspect="auto")
    axB.set_xticks(range(len(labels))); axB.set_yticks(range(len(labels)))
    zh = [SITE_ZH.get(s, s) for s in labels]
    axB.set_xticklabels(zh, fontsize=8, rotation=30, ha="right")
    axB.set_yticklabels(zh, fontsize=8)
    for i in range(len(labels)):
        for j in range(len(labels)):
            axB.text(j, i, f"{cmn[i,j]*100:.0f}", ha="center", va="center",
                     fontsize=8.5, color="white" if cmn[i, j] > 0.5 else "#333")
    axB.set_title(f"B  留出分类混淆矩阵\n平衡准确率 = {bacc*100:.0f}% (5 折 CV, {int(is_model.sum())} 类器官)",
                  fontsize=11, pad=8, loc="left")
    axB.set_xlabel("预测部位", fontsize=9); axB.set_ylabel("真实部位", fontsize=9)
    cb = fig.colorbar(im, ax=axB, fraction=0.045, pad=0.03)
    cb.ax.tick_params(labelsize=7)

    # Panel C: paired fidelity
    axC = fig.add_subplot(gs[0, 2])
    parts = axC.violinplot([same, cross], positions=[0, 1], showmeans=True,
                           widths=0.8)
    for b, c in zip(parts["bodies"], ["#1240e0", "#c0392b"]):
        b.set_facecolor(c); b.set_alpha(0.45)
    for key in ("cbars", "cmins", "cmaxes", "cmeans"):
        parts[key].set_color("#333"); parts[key].set_linewidth(1.0)
    axC.set_xticks([0, 1])
    axC.set_xticklabels(["同一病人\n类器官 vs 自身肿瘤",
                         "不同病人\n类器官 vs 他人肿瘤"], fontsize=8.5)
    axC.set_ylabel("Spearman 相关 (HVG 表达谱)", fontsize=9)
    axC.set_title(f"C  保真度：类器官是否保留本人肿瘤\n最近邻命中 {nn_top1*100:.0f}%  ({nP} 对)",
                  fontsize=11, pad=8, loc="left")
    axC.text(0.03, 0.05,
             f"同一病人 中位 r = {np.median(same):.2f}\n不同病人 中位 r = {np.median(cross):.2f}\n"
             f"Mann-Whitney p = {p_mw:.1e}\n自身肿瘤中位排名 = {median_rank:.0f}/{nP}",
             transform=axC.transAxes, va="bottom", fontsize=8.5,
             bbox=dict(boxstyle="round", fc="#eef2ff", ec="#1240e0", alpha=0.9))

    fig.suptitle(
        "方向 3 · 类器官药敏平台的前提验证：HCMI 类器官是否保留肿瘤身份与本人来源 "
        "(GDC 开放组学, 真实数据)",
        fontsize=12.5, fontweight="bold", x=0.05, ha="left", y=0.965)
    fig.savefig(FIG, dpi=130, bbox_inches="tight")
    print("saved", FIG)

    out = {
        "direction": 3,
        "name": "patient-derived organoid molecular fidelity",
        "dataset": "GDC HCMI-CMDC STAR-Counts RNA-seq (open access)",
        "data_api": "https://api.gdc.cancer.gov/data/<file_id>",
        "n_organoids": int(is_model.sum()),
        "n_pairs": int(nP),
        "sites": labels,
        "n_genes_protein_coding": len(genes),
        "n_hvg": 2000,
        "identity_classifier_balanced_accuracy_cv": float(bacc),
        "fidelity_same_patient_median_r": float(np.median(same)),
        "fidelity_cross_patient_median_r": float(np.median(cross)),
        "fidelity_mannwhitney_p": float(p_mw),
        "fidelity_nn_top1_recovery": nn_top1,
        "fidelity_self_tumour_median_rank": median_rank,
        "per_site_organoid_counts": {s: int((ym == s).sum()) for s in labels},
    }
    os.makedirs(os.path.dirname(RES), exist_ok=True)
    json.dump(out, open(RES, "w"), ensure_ascii=False, indent=2)
    print(json.dumps(out, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
