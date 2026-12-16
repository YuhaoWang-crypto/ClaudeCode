#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Transfer validation T1 - BH3 "death-clock" axis across indications & drug classes.

Turns the direction-1 + ratio-19 CORRELATION into a concrete, honestly-graded
deliverable, using only cached public data (GDSC2 x Cell Model Passports):

  Panel A  Sensitive-subgroup miner (WORKS, deliverable): the death-clock balance
           DC = log2(MCL1) - log2(BCL-xL) predicts antimitotic sensitivity, and
           lineage-stratification shows WHERE it is strongest (PAAD/ESCA/LUAD,
           r = -0.47..-0.50) vs weak (OV/SKCM/BRCA).

  Panel B  Cross-drug biomarker matrix (PARTIAL transfer): BCL2 mRNA predicts
           sensitivity to EVERY BCL2-hitting BH3 mimetic (Venetoclax, Navitoclax,
           ABT737; r = -0.40..-0.48) -> the biomarker transfers across drugs. BUT
           BCL-xL mRNA does NOT predict BCL-xL-selective WEHI-539 (r ~ 0): the
           BCL-xL arm does NOT transfer at the expression level.

  Panel C  Honest combo / senolytic check (FAILS as naive co-sensitivity):
           antimitotic-RESISTANT cells are CROSS-resistant to BH3 mimetics
           (apoptosis-buffered tumours resist broadly), so "add a BH3 mimetic to
           resensitise" is NOT supported by single-agent co-sensitivity -> the
           combo (and the senolytic BCL-xL transfer) needs functional / CRISPR
           data, not expression. DepMap CRISPR BCL2L1/MCL1 dependency is the
           right orthogonal probe (bot-walled from this sandbox).

Data (vendored slices, see ratio_demos/data/*.PROVENANCE.txt):
  cmp_apoptotic_tpm.csv, gdsc2_antimitotic_ic50.csv, gdsc2_bh3_ic50.csv,
  gdsc2_model_lineage.csv.

Outputs: figures/ratio_demos/t1_bh3_transfer.png, ratio_demos/results/t1.json
"""
import os, json, warnings
warnings.filterwarnings("ignore")
os.environ.setdefault("MPLBACKEND", "Agg")
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from scipy.stats import spearmanr

for _p in ("/usr/share/fonts/truetype/wqy/wqy-zenhei.ttc",):
    try:
        fm.fontManager.addfont(_p)
    except Exception:
        pass
plt.rcParams["font.sans-serif"] = ["WenQuanYi Zen Hei", "WenQuanYi Zen Hei Sharp"]
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["figure.dpi"] = 130

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(HERE, "data")
FIG = os.path.join(ROOT, "figures", "ratio_demos", "t1_bh3_transfer.png")
RES = os.path.join(HERE, "results", "t1.json")

MT = ["Paclitaxel", "Docetaxel", "Vinblastine", "Vinorelbine"]
BH3 = ["Venetoclax", "Navitoclax", "ABT737", "WEHI-539", "Obatoclax Mesylate"]
BH3_ZH = {"Venetoclax": "Venetoclax\n(BCL2 选择)", "Navitoclax": "Navitoclax\n(BCL2/xL)",
          "ABT737": "ABT737\n(BCL2/xL)", "WEHI-539": "WEHI-539\n(BCL-xL 选择)",
          "Obatoclax Mesylate": "Obatoclax\n(泛 BH3)"}
BH3_TARGET = {"Venetoclax": "BCL2", "Navitoclax": "BCL2", "ABT737": "BCL2",
              "WEHI-539": "BCL2L1", "Obatoclax Mesylate": "MCL1"}
LIN_ZH = {"PAAD": "PAAD 胰腺", "ESCA": "ESCA 食管", "LUAD": "LUAD 肺腺",
          "MESO": "MESO 间皮瘤", "STAD": "STAD 胃", "COREAD": "COREAD 结直肠",
          "OV": "OV 卵巢", "SKCM": "SKCM 黑色素瘤", "BRCA": "BRCA 乳腺",
          "LUSC": "LUSC 肺鳞", "HNSC": "HNSC 头颈", "UNCLASSIFIED": "未分类"}


def load():
    ex = pd.read_csv(os.path.join(DATA, "cmp_apoptotic_tpm.csv")).set_index("model")
    for g in ("MCL1", "BCL2", "BCL2L1"):
        ex[g] = np.log2(ex[g] + 1)
    ex["dc"] = ex["MCL1"] - ex["BCL2L1"]
    amt = pd.read_csv(os.path.join(DATA, "gdsc2_antimitotic_ic50.csv"))
    bh3 = pd.read_csv(os.path.join(DATA, "gdsc2_bh3_ic50.csv"))
    lin = pd.read_csv(os.path.join(DATA, "gdsc2_model_lineage.csv")).set_index("SANGER_MODEL_ID")["TCGA_DESC"]
    return ex, amt, bh3, lin


def ic50(df, drug):
    s = df[df["DRUG_NAME"] == drug].set_index("SANGER_MODEL_ID")["LN_IC50"]
    return s[~s.index.duplicated()]


def main():
    ex, amt, bh3, lin = load()

    # pooled antimitotic z-sensitivity per model (lower = more sensitive)
    zs = []
    for d in MT:
        s = ic50(amt, d)
        zs.append((s - s.mean()) / s.std())
    mtz = pd.concat(zs, axis=1).mean(axis=1).rename("mt")

    base = ex.join(mtz, how="inner").dropna(subset=["dc", "mt"])
    base = base.join(lin.rename("lin"), how="left")
    pan_r = spearmanr(base["dc"], base["mt"]).statistic

    # ---- Panel A: lineage-stratified
    rows = []
    for t, g in base.groupby("lin"):
        if len(g) >= 20:
            r = spearmanr(g["dc"], g["mt"])
            rows.append((t, len(g), float(r.statistic), float(r.pvalue)))
    rows.sort(key=lambda x: x[2])          # most negative (strongest) first
    top = rows[:9]

    # ---- Panel B: drug x buffer matrix
    drugs_order = ["Venetoclax", "Navitoclax", "ABT737", "WEHI-539", "Obatoclax Mesylate"]
    genes = ["BCL2", "BCL2L1", "MCL1"]
    M = np.full((len(drugs_order), len(genes)), np.nan)
    Ns = {}
    for i, d in enumerate(drugs_order):
        s = ic50(bh3, d)
        m = ex.join(s.rename("ic50"), how="inner").dropna(subset=["ic50"])
        Ns[d] = len(m)
        for j, g in enumerate(genes):
            M[i, j] = spearmanr(m[g], m["ic50"]).statistic
    # add pooled antimitotic row
    amt_row = [spearmanr(base[g], base["mt"]).statistic for g in genes]
    M = np.vstack([M, amt_row])
    drugs_order_full = drugs_order + ["抗微管(合并)"]

    # ---- Panel C: cross-resistance (antimitotic vs navitoclax)
    nav = ic50(bh3, "Navitoclax")
    cc = base.join(nav.rename("nav"), how="inner").dropna(subset=["mt", "nav"])
    navz = (cc["nav"] - cc["nav"].mean()) / cc["nav"].std()
    r_cross = spearmanr(cc["mt"], navz)

    # ======================================================================= figure
    fig, ax = plt.subplots(1, 3, figsize=(17, 5.4))

    # A
    axA = ax[0]
    names = [LIN_ZH.get(t, t) for t, _, _, _ in top][::-1]
    vals = [r for _, _, r, _ in top][::-1]
    ns = [n for _, n, _, _ in top][::-1]
    ps = [p for _, _, _, p in top][::-1]
    cols = ["#b2182b" if p < 0.05 else "#f4a582" for p in ps]
    y = np.arange(len(names))
    axA.barh(y, vals, color=cols, edgecolor="k", lw=0.3)
    axA.axvline(pan_r, ls="--", color="gray", lw=1.2)
    axA.text(pan_r - 0.02, len(names) - 0.4, "泛癌 %.2f" % pan_r, color="gray",
             fontsize=8.5, ha="right")
    for i, (v, n) in enumerate(zip(vals, ns)):
        axA.text(v - 0.015, i, f"n={n}", va="center", ha="right", fontsize=7.6, color="#222")
    axA.set_yticks(y); axA.set_yticklabels(names, fontsize=8.6)
    axA.set_xlabel("死亡时钟平衡 vs 抗微管敏感性  Spearman r\n(越负 = 死亡时钟越快越敏感)")
    axA.set_title("A  敏感亚群挖掘（可交付）\n按癌种分层——胰腺/食管/肺腺最强", fontsize=11)
    axA.set_xlim(min(vals) - 0.12, 0.05)
    axA.grid(axis="x", alpha=0.25)

    # B
    axB = ax[1]
    im = axB.imshow(M, cmap="RdBu_r", vmin=-0.5, vmax=0.5, aspect="auto")
    axB.set_xticks(range(len(genes)))
    axB.set_xticklabels(["BCL2", "BCL-xL\n(BCL2L1)", "MCL1"], fontsize=9)
    axB.set_yticks(range(len(drugs_order_full)))
    axB.set_yticklabels([BH3_ZH.get(d, d) for d in drugs_order], fontsize=8) if False else \
        axB.set_yticklabels([BH3_ZH.get(d, d).replace("\n", " ") for d in drugs_order] + ["抗微管(合并)"], fontsize=7.8)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M[i, j]
            axB.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=8.2,
                     color="white" if abs(v) > 0.3 else "black",
                     fontweight="bold" if (i < len(drugs_order) and genes[j] == BH3_TARGET[drugs_order[i]]) else "normal")
    axB.set_title("B  生物标志物跨药迁移（部分成立）\nBCL2 列通吃 BCL2 类药；BCL-xL 行失效", fontsize=11)
    cb = fig.colorbar(im, ax=axB, fraction=0.046, pad=0.02)
    cb.set_label("敏感性 vs 表达 Spearman r\n(负=高缓冲→敏感)", fontsize=8)

    # C
    axC = ax[2]
    axC.scatter(cc["mt"], navz, s=10, alpha=0.3, color="#555", edgecolor="none")
    b, a = np.polyfit(cc["mt"], navz, 1)
    xs = np.linspace(cc["mt"].min(), cc["mt"].max(), 50)
    axC.plot(xs, a + b * xs, "-", color="#b2182b", lw=2)
    axC.set_xlabel("抗微管敏感性 z（右=耐药）")
    axC.set_ylabel("Navitoclax 敏感性 z（上=耐药）")
    axC.set_title("C  联用假设的诚实检验（朴素版不成立）\n抗微管耐药 ↔ BH3 耐药 交叉耐药  r=%.2f (p=%.0e)"
                  % (r_cross.statistic, r_cross.pvalue), fontsize=11)
    axC.grid(alpha=0.22)
    axC.text(0.03, 0.97, "凋亡高缓冲肿瘤「广谱耐药」：\n单药共敏感不支持联用，\n需功能/CRISPR 数据验证",
             transform=axC.transAxes, fontsize=8.2, va="top",
             bbox=dict(boxstyle="round", fc="#fff3f0", ec="#e0a0a0", alpha=0.9))

    fig.suptitle("迁移验证 T1 · BH3「死亡时钟」轴跨适应症 / 跨药  —— "
                 "敏感亚群可交付；生物标志物部分迁移；联用需功能数据（诚实分级）",
                 fontsize=13, y=1.02)
    fig.tight_layout()
    os.makedirs(os.path.dirname(FIG), exist_ok=True)
    fig.savefig(FIG, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    # ======================================================================= json
    out = {
        "deliverable": "T1 BH3 death-clock axis transfer validation",
        "data": "GDSC2 x Cell Model Passports (cached public), no new download",
        "A_sensitive_subgroup_miner": {
            "axis": "DC = log2(MCL1) - log2(BCL-xL) vs pooled antimitotic sensitivity",
            "pan_cancer_r": float(pan_r),
            "per_lineage_top": [{"lineage": t, "n": n, "r": r, "p": p} for t, n, r, p in top],
            "verdict": "WORKS & deliverable: strongest in PAAD/ESCA/LUAD (r=-0.47..-0.50); weak in OV/SKCM/BRCA. Gives a real sensitive-subgroup list for antimitotic / MMAE-ADC programs.",
        },
        "B_biomarker_cross_drug": {
            "matrix_drugs": drugs_order_full,
            "matrix_genes": genes,
            "spearman_r": [[None if np.isnan(v) else float(v) for v in row] for row in M],
            "n_per_drug": Ns,
            "verdict": "PARTIAL transfer: BCL2 mRNA predicts sensitivity to all BCL2-hitting mimetics (Venetoclax -0.48, Navitoclax -0.40, ABT737 -0.43). BCL-xL mRNA does NOT predict BCL-xL-selective WEHI-539 (r~0): the BCL-xL arm does not transfer at expression level.",
        },
        "C_combo_senolytic_honest": {
            "cross_resistance_r": float(r_cross.statistic),
            "cross_resistance_p": float(r_cross.pvalue),
            "verdict": "Naive combo FAILS: antimitotic-resistant cells are cross-resistant to BH3 mimetics (apoptosis-buffered tumours resist broadly), so single-agent co-sensitivity does NOT support 'add BH3 mimetic to resensitise'. The combo rationale (sequential MCL1 degradation during mitotic arrest) and the senolytic BCL-xL transfer need FUNCTIONAL (BH3 profiling) or genetic (DepMap CRISPR BCL2L1/MCL1 dependency) data, not expression.",
        },
        "overall_verdict": ("迁移是真的、但分级的：①方向1+19 的死亡时钟轴可直接产出抗微管/MMEJ-ADC 敏感亚群列表（胰腺/食管/肺腺最强）；"
                            "②BCL2 表达是跨 3 个 BH3 药通用的生物标志物；③BCL-xL 表达≠BCL-xL 依赖、凋亡高缓冲肿瘤广谱耐药——"
                            "联用与 senolytic（BCL-xL）迁移需功能/CRISPR 数据，不能只靠表达。"),
        "honest_notes": [
            "全部来自已缓存公开数据（GDSC2 + Cell Model Passports），无新下载；效应为中等但高度显著的相关性，非因果或直接 φ 测量。",
            "senolytic 迁移：navitoclax 在癌细胞里主要走 BCL2 轴（r=-0.40），而 senescent 细胞的机制是 BCL-xL 依赖——本癌细胞数据不能直接验证 senolytic 机制；且 BCL-xL 表达在此数据对 BCL-xL 选择性药无预测力，提示 senolytic 生物标志物不能只用 BCL2L1 表达，需功能 priming。",
            "DepMap CRISPR BCL2L1/MCL1 依赖是补上联用证据的正交数据，但其门户在本沙箱被反爬墙挡下；figshare 文件 id 不稳定，故未纳入，列为下一步。",
        ],
    }
    os.makedirs(os.path.dirname(RES), exist_ok=True)
    json.dump(out, open(RES, "w"), ensure_ascii=False, indent=2)
    print(json.dumps({
        "pan_cancer_r": round(float(pan_r), 3),
        "top_lineages": [(t, round(r, 2), n) for t, n, r, p in top[:5]],
        "BCL2_col": {d: round(float(M[i, 0]), 2) for i, d in enumerate(drugs_order_full)},
        "WEHI539_vs_BCLxL": round(float(M[3, 1]), 3),
        "cross_resistance_r": round(float(r_cross.statistic), 3),
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
