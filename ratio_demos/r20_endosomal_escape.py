#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Ratio 20 - endosomal-escape competing number (内体逃逸竞赛数).

Inside the endosome a delivered cargo (LNP/polyplex mRNA, siRNA, ASO) faces two
competing fates:

    phi = k_escape / k_degradation        逃逸速率 ÷ 降解/滞留速率

The PRODUCTIVE escape fraction is

    f_escape = k_escape / (k_escape + k_deg) = phi / (1 + phi) = R / (1 + R)

i.e. the SAME smooth logistic form the 20-ratio table assigns to ratio 20
(平滑 R/(1+R)) and that ratio 15 (gene-edit repair) also obeys. There is NO
sharp within-system threshold here - escape rises smoothly and saturates. This
demo is therefore a SECOND counter-example (after ratio 15) that confirms the
framework's self-consistency: some ratios are thresholds (6-14,16-19), some are
smooth gradients (15, 20).

The escape rate itself is driven by protonation of the ionizable lipid at
endosomal pH (Henderson-Hasselbalch). A productive lipid must be near-NEUTRAL at
blood pH 7.4 (tolerability / long circulation) yet strongly PROTONATED at
endosomal pH (~5.5-6.5) to fuse/disrupt the membrane. That trade-off makes net
potency a smooth BELL in apparent pKa with an optimum near 6.2-6.5 - exactly
where the clinically successful ionizable lipids sit (DLin-MC3-DMA 6.44,
SM-102 ~6.6, ALC-0315 ~6.3; Jayaraman 2012 Angew Chem 51:8529; Sabnis 2018;
Hajj 2019). The table note "脂质 pKa 库零散；转染效率数据不统一" is honoured:
there is no single clean public pKa-vs-potency database (Zenodo LNP-Atlas /
LNPCD are cytotoxicity/formulation, bot-walled here), so this is a mechanistic
model anchored to published apparent-pKa values of real, named lipids.

Outputs: figures/ratio_demos/r20_endosomal_escape.png, ratio_demos/results/r20.json
"""
import os, json, warnings
warnings.filterwarnings("ignore")
os.environ.setdefault("MPLBACKEND", "Agg")
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm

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
FIG = os.path.join(ROOT, "figures", "ratio_demos", "r20_endosomal_escape.png")
RES = os.path.join(HERE, "results", "r20.json")

# Representative REAL ionizable lipids with published apparent pKa (TNS assay).
# Values vary a little by assay/formulation; these are widely-cited figures.
LIPIDS = [
    ("DLinDMA", 5.9, "2nd-gen"),
    ("ALC-0315", 6.3, "BNT162b2 (辉瑞/BioNTech)"),
    ("DLin-MC3-DMA", 6.44, "Onpattro 批准"),
    ("SM-102", 6.6, "mRNA-1273 (Moderna)"),
    ("DODAP", 6.5, "经典"),
    ("DLin-KC2-DMA", 6.7, "KC2"),
]
PH_BLOOD, PH_ENDO = 7.4, 5.5


def f_protonated(pKa, pH):
    """Henderson-Hasselbalch: fraction of ionizable lipid protonated (+charge)."""
    return 1.0 / (1.0 + 10.0 ** (pH - pKa))


def main():
    # ---- escape fraction = R/(1+R) (smooth, no threshold)
    R = np.logspace(-2, 2, 400)
    f_esc = R / (1.0 + R)

    # ---- net potency model vs apparent pKa
    pKa = np.linspace(4.5, 8.5, 400)
    endo_prot = f_protonated(pKa, PH_ENDO)        # want HIGH  -> drives escape
    blood_neutral = 1.0 - f_protonated(pKa, PH_BLOOD)  # want HIGH -> tolerability/circulation
    potency = endo_prot * blood_neutral            # smooth bell
    potency_norm = potency / potency.max()
    pKa_opt = float(pKa[int(np.argmax(potency))])

    # ======================================================================= figure
    fig, ax = plt.subplots(1, 3, figsize=(16.5, 5.2))

    # --- A: Henderson-Hasselbalch protonation windows
    axA = ax[0]
    pk = np.linspace(4.5, 8.5, 400)
    for pH, col, lab in ((PH_BLOOD, "#2166ac", "血液 pH 7.4（要近中性）"),
                         (6.5, "#f4a582", "早期内体 pH 6.5"),
                         (PH_ENDO, "#b2182b", "晚期内体 pH 5.5（要强质子化）")):
        axA.plot(pk, f_protonated(pk, pH), lw=2, color=col, label=lab)
    axA.axvspan(6.0, 6.7, color="green", alpha=0.08)
    axA.text(6.35, 0.08, "最优窗口\n~6.2–6.5", color="green", ha="center", fontsize=9)
    axA.set_xlabel("离子化脂质表观 pKa")
    axA.set_ylabel("质子化（带正电）比例")
    axA.set_title("A  Henderson-Hasselbalch 质子化窗口\n血液要中性、内体要带电——两头夹出最优 pKa", fontsize=11)
    axA.legend(fontsize=8.2, loc="center left")
    axA.grid(alpha=0.25)

    # --- B: escape fraction = R/(1+R) smooth, no threshold
    axB = ax[1]
    axB.plot(R, f_esc, lw=2.4, color="#6a51a3")
    axB.axvline(1.0, ls="--", color="crimson", lw=1.3)
    axB.axhline(0.5, ls=":", color="gray", lw=1)
    axB.text(1.15, 0.12, "比值=1 → 50%\n（只是中点，非拐点）", color="crimson", fontsize=9)
    axB.set_xscale("log")
    axB.set_xticks([0.01, 0.1, 1, 10, 100])
    axB.set_xticklabels(["0.01", "0.1", "1", "10", "100"])
    axB.set_xlabel("逃逸竞赛比值  φ = 逃逸速率 / 降解速率")
    axB.set_ylabel("生产性逃逸比例  f = φ/(1+φ)")
    axB.set_title("B  逃逸比例 = R/(1+R)：平滑、无阈值\n与比值 15 同族——反例对照，证框架自洽", fontsize=11)
    axB.grid(alpha=0.25)
    axB.set_ylim(-0.02, 1.02)

    # --- C: net potency bell vs apparent pKa, real lipids annotated
    axC = ax[2]
    axC.plot(pKa, potency_norm, lw=2.4, color="#238b45")
    axC.axvline(pKa_opt, ls="--", color="green", lw=1.2)
    axC.text(pKa_opt + 0.06, 0.2, "模型最优\npKa≈%.1f" % pKa_opt, color="green", fontsize=9)
    for name, pk_v, _note in LIPIDS:
        yv = float(np.interp(pk_v, pKa, potency_norm))
        axC.scatter([pk_v], [yv], s=42, color="#cb181d", zorder=5, edgecolor="k", lw=0.4)
    # compact list in the lower-left corner (avoids collisions at the peak)
    order = sorted(LIPIDS, key=lambda t: t[1])
    lst = "真实脂质（表观 pKa）:\n" + "\n".join([f"  {n}  {pk:.2f}" for n, pk, _ in order])
    axC.text(0.03, 0.44, lst, transform=axC.transAxes, fontsize=7.6, va="top", ha="left",
             bbox=dict(boxstyle="round", fc="white", ec="#ccc", alpha=0.9))
    axC.set_xlabel("离子化脂质表观 pKa")
    axC.set_ylabel("模型净递送效能（归一化）")
    axC.set_title("C  净效能对 pKa：平滑钟形最优\n临床成功脂质全部落在 6.0–6.7（文献 pKa）", fontsize=11)
    axC.grid(alpha=0.22)
    axC.set_xlim(4.5, 8.5); axC.set_ylim(0, 1.08)

    fig.suptitle("比值 20 · 内体逃逸竞赛数  φ = 逃逸 / 降解   "
                 "——  逃逸比例 R/(1+R) 平滑无阈值；pKa 效能钟形最优（反例对照）",
                 fontsize=13.5, y=1.02)
    fig.tight_layout()
    os.makedirs(os.path.dirname(FIG), exist_ok=True)
    fig.savefig(FIG, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    # ======================================================================= json
    out = {
        "ratio": 20,
        "name": "内体逃逸竞赛数 (endosomal-escape competing number)",
        "ratio_def": "phi = k_escape / k_degradation; f_escape = phi/(1+phi) = R/(1+R)",
        "threshold_type": "平滑（R/(1+R)）",
        "escape_fraction": {
            "at_phi_0.1": 0.1 / 1.1, "at_phi_1": 0.5, "at_phi_10": 10 / 11.0,
            "note": "smooth logistic in log(phi); phi=1 is the 50% midpoint, NOT an inflection/threshold — same family as ratio 15",
        },
        "pKa_optimum": {
            "model_optimal_pKa": pKa_opt,
            "mechanism": "potency = f_protonated(endosome pH 5.5) x (1 - f_protonated(blood pH 7.4)); Henderson-Hasselbalch",
            "real_lipids_apparent_pKa": {name: pk for name, pk, _ in LIPIDS},
            "note": "clinically successful ionizable lipids cluster at apparent pKa 6.0-6.7, matching the smooth model bell optimum ~6.2-6.5",
        },
        "refs": [
            "Jayaraman et al 2012 Angew Chem Int Ed 51:8529 (apparent pKa vs in vivo potency, DLin-MC3-DMA)",
            "Sabnis et al 2018 Mol Ther 26:1509; Hajj et al 2019; Carrasco et al 2021 (apparent pKa calculation)",
        ],
        "verdict": ("反例对照已证实框架自洽：内体逃逸是平滑竞赛——生产性逃逸比例 f=φ/(1+φ)=R/(1+R) 随 φ 平滑上升并饱和，"
                    "φ=1 只是 50% 中点而非拐点（与比值 15 同族，区别于比值 19 的 φ=1 命运翻转）。逃逸速率由离子化脂质"
                    "在内体 pH 的质子化驱动；血液需中性、内体需带电的两头约束把净效能压成以表观 pKa≈6.2–6.5 为峰的平滑钟形，"
                    "临床成功脂质（MC3 6.44、SM-102 ~6.6、ALC-0315 ~6.3）正落在此窗。"),
        "honest_notes": [
            "这是机制模型 + 文献锚定，不是下载的数据集：如汇总表所述「脂质 pKa 库零散、转染效率数据不统一」，没有单一干净的公共 pKa-效能库（Zenodo LNP-Atlas / LNPCD 为毒性/配方数据，且本会话被其反爬墙挡下 403）。",
            "脂质表观 pKa 为文献广泛引用值，随 TNS 测定与配方略有差异（故标注为代表值，非精确常数）；净效能钟形为模型预测，用于展示「平滑、有最优、无锐阈值」。",
            "f=φ/(1+φ) 是定义恒等式（竞争动力学的稳态解），C 图的钟形则来自两个 Henderson-Hasselbalch 项之积——两者都平滑，共同支持汇总表把比值 20 归为「平滑」。",
        ],
    }
    os.makedirs(os.path.dirname(RES), exist_ok=True)
    json.dump(out, open(RES, "w"), ensure_ascii=False, indent=2)
    print(json.dumps({
        "escape_phi0.1": round(0.1 / 1.1, 3), "escape_phi1": 0.5, "escape_phi10": round(10 / 11.0, 3),
        "model_optimal_pKa": round(pKa_opt, 2),
        "real_lipid_pKa": {name: pk for name, pk, _ in LIPIDS},
        "all_clinical_in_6.0_6.7": all(6.0 <= pk <= 6.7 for name, pk, _ in LIPIDS if name in
                                       ("ALC-0315", "DLin-MC3-DMA", "SM-102")),
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
