# Copyright 2026.  Apache-2.0.
"""从三个 demo 的结果生成图表。

先把每条序列的原始分数导出到 results/raw_scores.csv（已存在则复用），再画四张图：

  fig1_detection.png   检测分离度：论文真实设计数据 + 本地 ProteinMPNN
  fig2_tradeoff.png    可检测性 vs 质量代价；g 值过滤的候选代价
  fig3_robustness.png  点突变与截断下的鲁棒性
  fig4_mechanism.png   算法机制解剖（逐层衰减、密钥设计、深度、扭曲代价）
  fig5_zymctrl.png     真实模型 ZymCTRL 上的实测（需先跑 export_zym_scores.py）

用法：
    python make_figures.py --mpnn-work <demo2 的 --work 目录> \
                           --cif-dir <...>/synthidbio_sequence/data/cifs
两个目录都可省略 —— 若 raw_scores.csv 已存在则不需要重新计算。
"""

from __future__ import annotations

import argparse
import csv
import json
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(pathlib.Path(__file__).parent))
from synthid_bio_min import SynthIDBio, encode_protein  # noqa: E402

HERE = pathlib.Path(__file__).parent
RESULTS = HERE / "results"
FIGS = HERE / "figures"

# ---- 调色板（dataviz skill 的参考实例，light 模式，已过验证器全部硬性检查）----
# node validate_palette.js "#257de0,#f47230,#00b894" --mode light --pairs all
#   -> 所有检查 PASS；仅 contrast 对白底有 WARN -> 用可见的直接标签作为补偿
SURFACE = "#ffffff"
INK = "#191919"
INK2 = "#666666"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"
BLUE = "#257de0"      # slot 1：非扭曲水印
ORANGE = "#f47230"    # slot 2：扭曲水印
AQUA = "#00b894"      # slot 3：第三类
NULLC = "#9c9c9c"     # 零分布 / 非水印对照：用灰，不占类别色位

plt.rcParams.update({
    "font.family": ["WenQuanYi Zen Hei", "DejaVu Sans"],
    "font.size": 9,
    "axes.edgecolor": AXIS,
    "axes.labelcolor": INK,
    "axes.titlecolor": INK,
    "text.color": INK,
    "xtick.color": INK2,
    "ytick.color": INK2,
    "xtick.labelcolor": INK2,
    "ytick.labelcolor": INK2,
    "axes.grid": True,
    "grid.color": GRID,
    "grid.linewidth": 0.8,
    "axes.axisbelow": True,
    "figure.facecolor": SURFACE,
    "axes.facecolor": SURFACE,
    "savefig.facecolor": SURFACE,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
})

KEYS_DISTINCT = tuple(range(25))
KEYS_REPEATED = tuple([0] * 25)


# ============================================================================
# 原始分数导出
# ============================================================================
def build_raw(mpnn_work: pathlib.Path | None, cif_dir: pathlib.Path | None) -> list[dict]:
    """把每条序列的检测分数导出成一张长表。"""
    rows: list[dict] = []

    if mpnn_work is not None:
        import demo2_protein as d2
        detectors = {"distinct": SynthIDBio(keys=KEYS_DISTINCT, ngram_len=4),
                     "repeat": SynthIDBio(keys=KEYS_REPEATED, ngram_len=4)}
        cond_keys = {
            "vanilla_T0.1": "distinct", "vanilla_T0.5": "distinct",
            "wm_T0.5_N2_distinct": "distinct", "wm_T0.1_N2_distinct": "distinct",
            "wm_T0.1_N25_repeat": "repeat", "wm_T0.5_N25_repeat": "repeat",
        }
        for cond, dk in cond_keys.items():
            det = detectors[dk]
            for fa in sorted((mpnn_work / cond).glob("*/seqs/*.fa")):
                for d in d2.parse_designs(fa):
                    rows.append({
                        "source": "proteinmpnn", "condition": cond,
                        "target": fa.stem, "detector_keys": dk,
                        "score": det.mean_score(encode_protein(d["seq"])),
                        "length": len(d["seq"]),
                        "seq_recovery": d.get("seq_recovery", ""),
                        "mpnn_score": d.get("score", ""),
                    })
        print(f"  ProteinMPNN: {sum(r['source'] == 'proteinmpnn' for r in rows)} 条")

    if cif_dir is not None:
        import demo3_paper_data as d3
        n0 = len(rows)
        for p in sorted(cif_dir.glob("*.cif")):
            m = d3.CONDITION_RE.match(p.name)
            if not m or m.group("cond").startswith("negative_control"):
                continue
            rec = d3.binder_chain(d3.parse_cif(p))
            rows.append({
                "source": "paper_cif", "condition": m.group("cond"),
                "target": m.group("target"), "detector_keys": "paper_secret",
                "score": d3.mean_score(rec), "length": len(rec["seq"]),
                "seq_recovery": "", "mpnn_score": "",
            })
        print(f"  论文 CIF: {len(rows) - n0} 条")
    return rows


def load_raw(mpnn_work, cif_dir) -> list[dict]:
    csv_path = RESULTS / "raw_scores.csv"
    if csv_path.exists():
        print(f"复用已有的 {csv_path}")
        with csv_path.open() as f:
            rows = list(csv.DictReader(f))
        for r in rows:
            r["score"] = float(r["score"])
            r["length"] = int(r["length"])
        return rows
    print("计算原始分数……")
    rows = build_raw(mpnn_work, cif_dir)
    if not rows:
        sys.exit("没有任何数据：请给出 --mpnn-work 和/或 --cif-dir")
    RESULTS.mkdir(exist_ok=True)
    with csv_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"写入 {csv_path}")
    return rows


def pick(rows, **kw) -> np.ndarray:
    out = [r["score"] for r in rows
           if all(str(r.get(k)) == str(v) for k, v in kw.items())]
    return np.array(out, dtype=float)


# ============================================================================
# 绘图小工具
# ============================================================================
def strip(ax, x, vals, color, width=0.30, rng=None, size=9, alpha=0.5, zorder=3):
    """抖动散点 + 均值横杠。点大小 >= 8px，均值用 2px 线。"""
    rng = rng or np.random.default_rng(0)
    jitter = rng.uniform(-width, width, len(vals))
    ax.scatter(x + jitter, vals, s=size, color=color, alpha=alpha,
               linewidths=0, zorder=zorder)
    ax.plot([x - width * 1.35, x + width * 1.35], [vals.mean()] * 2,
            color=color, lw=2.0, solid_capstyle="round", zorder=zorder + 1)
    return vals.mean()


def tag(ax, x, y, text, color, dy=0, ha="center", va="bottom", weight="normal"):
    ax.annotate(text, (x, y), textcoords="offset points", xytext=(0, dy),
                ha=ha, va=va, fontsize=8, color=color, weight=weight,
                zorder=10)


# ============================================================================
# 图 1：检测分离度
# ============================================================================
def fig1(rows, d3json):
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.6),
                             gridspec_kw={"width_ratios": [1.25, 1]})

    # --- (a) 论文真实设计数据 ------------------------------------------------
    ax = axes[0]
    targets = [("pd_l1", "PD-L1"), ("vegf_a", "VEGF-A"), ("sc2rbd", "SC2RBD")]
    conds = [("non_watermark_0.1", "非水印\nT=0.1", NULLC),
             ("parent_sequence", "parent\n序列", NULLC),
             ("watermark_0.5", "非扭曲\nT=0.5", BLUE),
             ("watermark_0.1", "扭曲\nT=0.1", ORANGE)]
    rng = np.random.default_rng(1)
    xt, xl = [], []
    for ti, (tk, tname) in enumerate(targets):
        base = ti * 5.0
        for ci, (ck, cname, col) in enumerate(conds):
            v = pick(rows, source="paper_cif", condition=ck, target=tk)
            if len(v) == 0:
                continue
            x = base + ci
            strip(ax, x, v, col, rng=rng,
                  alpha=0.75 if ck == "parent_sequence" else 0.45,
                  size=11 if ck == "parent_sequence" else 9)
            xt.append(x)
            xl.append(cname)
        ax.text(base + 1.5, 0.925, tname, ha="center", fontsize=10,
                color=INK, weight="bold")

    thr = 0.545
    ax.axhline(thr, color=ORANGE, lw=1.6, ls=(0, (5, 3)), zorder=2)
    ax.text(14.6, thr + 0.006, "论文阈值 0.545\n(0.1% FPR 校准)", ha="right",
            va="bottom", fontsize=8, color=ORANGE)
    ax.axhline(0.5, color=INK2, lw=1.0, ls=":", zorder=1)
    ax.text(14.6, 0.502, "零假设 0.5", ha="right", va="bottom",
            fontsize=8, color=INK2)

    ax.set_xticks(xt)
    ax.set_xticklabels(xl, fontsize=7.5)
    ax.set_ylabel("检测分数（掩码加权平均 g 值）")
    ax.set_title("a  论文体外验证设计（801 条，三个靶点）", loc="left",
                 fontsize=10.5, weight="bold", pad=12)
    ax.set_ylim(0.46, 0.95)
    ax.set_xlim(-0.9, 14.9)
    ax.grid(axis="x", visible=False)

    # --- (b) 本地 ProteinMPNN -----------------------------------------------
    ax = axes[1]
    local = [("vanilla_T0.1", "非水印\nT=0.1", NULLC),
             ("vanilla_T0.5", "非水印\nT=0.5", NULLC),
             ("wm_T0.1_N2_distinct", "非扭曲\nT=0.1", BLUE),
             ("wm_T0.5_N2_distinct", "非扭曲\nT=0.5", BLUE),
             ("wm_T0.1_N25_repeat", "扭曲\nT=0.1", ORANGE),
             ("wm_T0.5_N25_repeat", "扭曲\nT=0.5", ORANGE)]
    d2det = {r["condition"]: r for r in json.loads(
        (RESULTS / "demo2_protein.json").read_text())["blocks"]["detection"]}
    rng = np.random.default_rng(2)
    for i, (ck, cname, col) in enumerate(local):
        v = pick(rows, source="proteinmpnn", condition=ck)
        strip(ax, i, v, col, rng=rng, alpha=0.4)
        row = d2det.get(ck, {})
        if "auc" in row:
            tag(ax, i, v.max(), f"AUC\n{row['auc']:.3f}", col, dy=4,
                weight="bold" if row["auc"] < 0.9 else "normal")
    ax.axhline(0.5, color=INK2, lw=1.0, ls=":", zorder=1)
    ax.set_xticks(range(len(local)))
    ax.set_xticklabels([c[1] for c in local], fontsize=8)
    ax.set_ylabel("检测分数")
    ax.set_title("b  本地 ProteinMPNN（720 条，5L33 + 6MRR）", loc="left",
                 fontsize=10.5, weight="bold", pad=12)
    ax.set_ylim(0.45, 1.09)
    ax.grid(axis="x", visible=False)
    ax.annotate("低温 + 非扭曲：\n落在零分布里，测不出",
                xy=(2.0, 0.535), xytext=(1.55, 0.695), fontsize=8, color=INK,
                ha="left", arrowprops=dict(arrowstyle="->", color=INK, lw=1.2))

    # 图例：灰 = 对照，蓝 = 非扭曲，橙 = 扭曲
    handles = [plt.Line2D([], [], marker="o", ls="", color=c, ms=5, label=l)
               for c, l in [(NULLC, "非水印 / parent 对照"),
                            (BLUE, "非扭曲水印 num_leaves=2"),
                            (ORANGE, "扭曲水印 num_leaves=25（重复密钥）")]]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=8.5,
               bbox_to_anchor=(0.5, -0.015), labelcolor=INK2)
    fig.suptitle("SynthIDBio-sequence 水印检测分离度", x=0.005, ha="left",
                 fontsize=12.5, weight="bold", y=1.0)
    fig.tight_layout(rect=(0, 0.045, 1, 0.955))
    fig.savefig(FIGS / "fig1_detection.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


# ============================================================================
# 图 2：可检测性 vs 质量代价 / 过滤代价
# ============================================================================
def fig2(d2json):
    det = {r["condition"]: r for r in d2json["blocks"]["detection"]}
    qual = {r["condition"]: r for r in d2json["blocks"]["quality"]}
    filt = d2json["blocks"]["gvalue_filtering"]

    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.5))

    # --- (a) 检测力 vs 质量代价 ---------------------------------------------
    ax = axes[0]
    pts = [("wm_T0.1_N2_distinct", "非扭曲 T=0.1", BLUE, (12, -2)),
           ("wm_T0.5_N2_distinct", "非扭曲 T=0.5", BLUE, (12, 4)),
           ("wm_T0.1_N25_repeat", "扭曲 T=0.1", ORANGE, (12, 4)),
           ("wm_T0.5_N25_repeat", "扭曲 T=0.5", ORANGE, (12, 4))]
    xy = {}
    for ck, name, col, off in pts:
        x = qual[ck]["d_recovery"]
        y = det[ck]["tpr_at_fpr1pct"]
        xy[ck] = (x, y)
        ax.scatter([x], [y], s=120, color=col, zorder=5,
                   edgecolors=SURFACE, linewidths=2)
        ax.annotate(name, (x, y), textcoords="offset points", xytext=off,
                    fontsize=8.5, color=INK, ha="left", va="center")
    ax.axvline(0.0, color=AXIS, lw=1.0, zorder=1)
    # 把"同样的 TPR、代价差两个数量级"直接画出来
    xa = xy["wm_T0.5_N25_repeat"][0]
    xb = xy["wm_T0.5_N2_distinct"][0]
    ax.annotate("", xy=(xa, 1.055), xytext=(xb, 1.055),
                arrowprops=dict(arrowstyle="<->", color=INK2, lw=1.2))
    ax.text((xa + xb) / 2, 1.068,
            "TPR 同为 1.00 / 0.97，质量代价却差两个数量级\n(−0.156  vs  −0.0006)",
            ha="center", va="bottom", fontsize=8.5, color=INK, weight="bold",
            linespacing=1.4)
    ax.set_xlabel("序列回复率变化 Δseq_recovery（相对同温度非水印对照）")
    ax.set_ylabel("TPR @ 1% FPR")
    ax.set_title("a  可检测性与质量代价：越靠右上越好", loc="left",
                 fontsize=10.5, weight="bold", pad=10)
    ax.set_xlim(-0.185, 0.045)
    ax.set_ylim(0.0, 1.30)
    ax.text(0.001, 0.03, "零质量代价", ha="left", va="bottom",
            fontsize=8, color=INK2)
    ax.annotate("非扭曲 T=0.5：\n代价 −0.0006（噪声量级）\n而 TPR 0.967",
                xy=(-0.0006, 0.955), xytext=(-0.105, 0.74), fontsize=8,
                color=INK, ha="left",
                arrowprops=dict(arrowstyle="->", color=INK, lw=1.2))

    # --- (b) 过滤代价 --------------------------------------------------------
    ax = axes[1]
    order = [("wm_T0.5_N2_distinct", "非扭曲\nT=0.5", BLUE),
             ("wm_T0.1_N2_distinct", "非扭曲\nT=0.1", BLUE),
             ("wm_T0.1_N25_repeat", "扭曲\nT=0.1", ORANGE),
             ("wm_T0.5_N25_repeat", "扭曲\nT=0.5", ORANGE)]
    fpr_styles = [(0.10, 0.55), (0.01, 1.0)]  # (目标 FPR, 不透明度)
    w = 0.34
    for bi, (ck, name, col) in enumerate(order):
        for si, (fpr, a) in enumerate(fpr_styles):
            row = next(r for r in filt
                       if r["condition"] == ck and abs(r["target_fpr"] - fpr) < 1e-9)
            mult = row["candidate_multiplier"]
            x = bi + (si - 0.5) * (w + 0.02)
            ax.bar(x, mult, width=w, color=col, alpha=a, zorder=3,
                   edgecolor=SURFACE, linewidth=2)
            ax.text(x, mult + 0.12, f"{mult:.2f}×", ha="center", va="bottom",
                    fontsize=8, color=INK,
                    weight="bold" if mult > 2 else "normal")
    ax.axhline(1.0, color=AXIS, lw=1.2, zorder=2)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([o[1] for o in order], fontsize=8.5)
    ax.set_ylabel("需多生成的候选倍数（= 1 / 通过率）")
    ax.set_title("b  g 值过滤的代价：换来 100% TPR", loc="left",
                 fontsize=10.5, weight="bold", pad=10)
    ax.set_ylim(0, 7.8)
    ax.grid(axis="x", visible=False)
    ax.text(2.55, 4.7, "低温 + 非扭曲\n要多生成近 7 倍候选",
            ha="center", fontsize=8.5, color=INK, weight="bold", linespacing=1.4)
    handles = [plt.Rectangle((0, 0), 1, 1, color=INK2, alpha=a,
                             label=f"目标 FPR {fpr:.0%}")
               for fpr, a in fpr_styles]
    ax.legend(handles=handles, loc="upper right", fontsize=8,
              labelcolor=INK2)

    fig.suptitle("可检测性、质量代价与算力代价的三方权衡", x=0.005, ha="left",
                 fontsize=12.5, weight="bold", y=1.0)
    fig.tight_layout(rect=(0, 0, 1, 0.945))
    fig.savefig(FIGS / "fig2_tradeoff.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


# ============================================================================
# 图 3：鲁棒性
# ============================================================================
def fig3(d2json):
    mut = d2json["blocks"]["robustness_mutation"]
    tru = d2json["blocks"]["robustness_truncation"]
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.2))

    ax = axes[0]
    x = np.array([r["mutation_rate"] for r in mut]) * 100
    for key, col, name in [("tpr", ORANGE, "TPR @ 1% FPR"),
                           ("auc", BLUE, "AUC")]:
        y = np.array([r[key] for r in mut])
        ax.plot(x, y, color=col, lw=2.0, marker="o", ms=5,
                markeredgecolor=SURFACE, markeredgewidth=1.5, zorder=4)
        ax.annotate(name, (x[-1], y[-1]), textcoords="offset points",
                    xytext=(6, 0), fontsize=8.5, color=col, va="center")
    ax.axhline(0.5, color=GRID, lw=1.0)
    ax.set_xlabel("随机点突变比例 (%)")
    ax.set_ylabel("检测性能")
    ax.set_title("a  点突变：30% 以上显著失效", loc="left",
                 fontsize=10.5, weight="bold", pad=10)
    ax.set_xlim(-2, 62)
    ax.set_ylim(0, 1.08)
    ax.annotate("TPR 0.392", xy=(30, 0.392), textcoords="offset points",
                xytext=(-8, -14), fontsize=8, color=INK, ha="right")

    # 截断：TPR 一直是 1.00，看不出变化；真正被削弱的是标准化间距（方差变大）
    ax = axes[1]
    x = np.array([r["keep_frac"] for r in tru]) * 100
    sig = np.array([r["sigma"] for r in tru])
    mg = np.array([r["mean_g"] for r in tru])
    ax.bar(x, sig, width=9, color=ORANGE, zorder=3,
           edgecolor=SURFACE, linewidth=2)
    for xi, si, mi, r in zip(x, sig, mg, tru):
        ax.text(xi, si + 0.12, f"{si:.1f}σ", ha="center", va="bottom",
                fontsize=8.5, color=INK, weight="bold")
        ax.text(xi, 0.15, f"g={mi:.3f}\nTPR {r['tpr']:.2f}", ha="center",
                va="bottom", fontsize=7.5, color="#ffffff")
    ax.set_xlabel("保留的序列长度 (%)")
    ax.set_ylabel("标准化间距（σ）")
    ax.set_title("b  截断：均值不动，被削弱的是统计把握度", loc="left",
                 fontsize=10.5, weight="bold", pad=10)
    ax.set_xlim(15, 110)
    ax.set_xticks(x)
    ax.set_ylim(0, 8.2)
    ax.grid(axis="x", visible=False)
    ax.text(62.5, 7.5, "分数是逐位置均值：截短不移动均值 g，只让它更不稳",
            ha="center", fontsize=8.5, color=INK)

    fig.suptitle("扭曲型水印（T=0.1, num_leaves=25）的鲁棒性",
                 x=0.005, ha="left", fontsize=12.5, weight="bold", y=1.0)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(FIGS / "fig3_robustness.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


# ============================================================================
# 图 4：机制解剖
# ============================================================================
def fig4(d1json):
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.0))

    # --- (a) 逐层 g 值衰减 ---------------------------------------------------
    ax = axes[0, 0]
    pd = np.array(d1json["A_theory"]["per_depth"])
    theory = d1json["A_theory"]["theory"]
    ax.plot(np.arange(1, len(pd) + 1), pd, color=BLUE, lw=2.0, marker="o",
            ms=5, markeredgecolor=SURFACE, markeredgewidth=1.2, zorder=4)
    ax.axhline(theory, color=ORANGE, lw=1.6, ls=(0, (5, 3)), zorder=3)
    ax.text(25, theory + 0.004, f"理论值 0.5+0.25(1−1/21) = {theory:.4f}",
            ha="right", va="bottom", fontsize=8, color=ORANGE)
    ax.axhline(0.5, color=INK2, lw=1.0, ls=":")
    ax.text(1, 0.503, "零假设 0.5", fontsize=8, color=INK2, va="bottom")
    ax.annotate(f"全层均值 {pd.mean():.4f}", xy=(21.5, pd.mean()),
                xytext=(15.5, 0.558), fontsize=8.5, color=INK,
                arrowprops=dict(arrowstyle="->", color=INK, lw=1.2))
    ax.axhline(pd.mean(), color=INK, lw=1.0, ls="--", alpha=0.5, zorder=2)
    ax.set_xlabel("竞赛层 l")
    ax.set_ylabel("该层的平均 g 值")
    ax.set_title("a  理论值只对第 1 层成立，之后逐层衰减", loc="left",
                 fontsize=10.5, weight="bold", pad=10)
    ax.set_ylim(0.49, 0.76)
    ax.set_xlim(0, 26)

    # --- (b) 密钥设计：零分布宽度 --------------------------------------------
    ax = axes[0, 1]
    kd = d1json["D_key_design"]
    rng = np.random.default_rng(5)
    xs = np.linspace(0.40, 1.05, 500)
    for i, (row, col) in enumerate(zip(kd, [BLUE, ORANGE])):
        mu, sd = row["null_mean"], row["null_std"]
        dens = np.exp(-0.5 * ((xs - mu) / sd) ** 2)
        ax.fill_between(xs, 0, dens, color=col, alpha=0.18, zorder=2 + i)
        ax.plot(xs, dens, color=col, lw=2.0, zorder=4 + i)
        ax.plot([row["mean_g"]] * 2, [0, 1.0], color=col, lw=2.0,
                ls=(0, (4, 2)), zorder=6)
        label = "不同密钥 0..24" if i == 0 else "重复密钥 [0]×25"
        ax.annotate(f"{label}\n零分布 {mu:.4f}±{sd:.4f}\n"
                    f"方差膨胀 {row['var_inflation']:.1f}×",
                    xy=(mu, 1.0), xytext=(mu, 1.12 + i * 0.30),
                    fontsize=8, color=col, ha="center", va="bottom")
        ax.annotate(f"水印分数 {row['mean_g']:.3f}\n→ {row['sigma_separation']:.1f}σ",
                    xy=(row["mean_g"], 0.5),
                    xytext=(row["mean_g"] + 0.012, 0.52),
                    fontsize=8, color=col, ha="left", va="bottom",
                    weight="bold", linespacing=1.4)
    ax.set_xlabel("检测分数（虚线 = 水印序列的平均分数）")
    ax.set_ylabel("零分布密度（已归一化）")
    ax.set_title("b  重复密钥让分数更高，零分布也同步变宽", loc="left",
                 fontsize=10.5, weight="bold", pad=10)
    ax.set_ylim(0, 1.95)
    ax.set_yticks([])
    ax.grid(axis="y", visible=False)

    # --- (c) 深度 D 扫描 -----------------------------------------------------
    ax = axes[1, 0]
    cd = d1json["C_depth"]
    d = np.array([r["depth"] for r in cd])
    sig = np.array([r["sigma_separation"] for r in cd])
    mg = np.array([r["mean_g"] for r in cd])
    ax.plot(d, sig, color=BLUE, lw=2.0, marker="o", ms=6,
            markeredgecolor=SURFACE, markeredgewidth=1.5, zorder=4)
    for xi, yi in zip(d, sig):
        ax.annotate(f"{yi:.1f}σ", (xi, yi), textcoords="offset points",
                    xytext=(0, 7), fontsize=7.5, color=BLUE, ha="center")
    ax.set_xlabel("水印深度 D（密钥层数）")
    ax.set_ylabel("标准化间距（σ）")
    ax.set_title("c  深度越大每层越弱，但观测数 ×D，净检测力上升后饱和",
                 loc="left", fontsize=10.5, weight="bold", pad=10)
    ax.set_xscale("log", base=2)
    ax.set_xticks(d)
    ax.set_xticklabels([str(v) for v in d])
    ax.set_ylim(0, 19)
    ax.minorticks_off()
    for xi, yi in zip(d, mg):
        ax.annotate(f"g={yi:.3f}", (xi, 1.0), fontsize=7, color=INK2,
                    ha="center", rotation=90, va="bottom")

    # --- (d) 扭曲代价 --------------------------------------------------------
    ax = axes[1, 1]
    bd = d1json["B_distortion"]
    n = [r["num_leaves"] for r in bd]
    tvd = [r["tvd"] for r in bd]
    sig = [r["sigma_separation"] for r in bd]
    xs = np.arange(len(n))
    ax.bar(xs, tvd, width=0.5, color=ORANGE, zorder=3,
           edgecolor=SURFACE, linewidth=2)
    for xi, t, s in zip(xs, tvd, sig):
        ax.text(xi, t + 0.003, f"TVD {t:.3f}", ha="center", va="bottom",
                fontsize=8, color=INK)
        ax.text(xi, 0.004, f"{s:.1f}σ", ha="center", va="bottom",
                fontsize=8.5, color="#ffffff", weight="bold")
    ax.set_xticks(xs)
    ax.set_xticklabels([f"N={v}" for v in n], fontsize=9)
    ax.set_xlabel("num_leaves（竞赛分叉数）  ·  柱内白字为标准化间距")
    ax.set_ylabel("token 边缘分布的总变差距离 TVD")
    ax.set_title("d  高熵下增大 N 只增扭曲、不增检测力", loc="left",
                 fontsize=10.5, weight="bold", pad=10)
    ax.set_ylim(0, 0.112)
    ax.grid(axis="x", visible=False)

    fig.suptitle("竞赛采样水印的机制解剖（玩具自回归模型，V=21）",
                 x=0.005, ha="left", fontsize=12.5, weight="bold", y=1.0)
    fig.tight_layout(rect=(0, 0, 1, 0.955))
    fig.savefig(FIGS / "fig4_mechanism.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mpnn-work", type=pathlib.Path, default=None)
    ap.add_argument("--cif-dir", type=pathlib.Path, default=None)
    args = ap.parse_args()

    FIGS.mkdir(exist_ok=True)
    rows = load_raw(args.mpnn_work, args.cif_dir)
    d1 = json.loads((RESULTS / "demo1_toy.json").read_text())
    d2 = json.loads((RESULTS / "demo2_protein.json").read_text())
    d3 = json.loads((RESULTS / "demo3_paper_data.json").read_text())

    fig1(rows, d3); print("  figures/fig1_detection.png")
    fig2(d2); print("  figures/fig2_tradeoff.png")
    fig3(d2); print("  figures/fig3_robustness.png")
    fig4(d1); print("  figures/fig4_mechanism.png")
    if (RESULTS / "zym_scores.csv").exists():
        d4 = json.loads((RESULTS / "demo4_zymctrl.json").read_text())
        fig5(d4); print("  figures/fig5_zymctrl.png")



# ============================================================================
# 图 5：真实模型 ZymCTRL
# ============================================================================
# 这张图里颜色按"条件身份"分配，不按扭曲/非扭曲分组，因为 (d) 要把两档
# top_k 单独对上：蓝 = 非扭曲 top_k=0，青 = 非扭曲 top_k=9，橙 = 扭曲。
ZC = {"wm_full_N2": BLUE, "wm_topk9_N2": AQUA, "wm_topk9_N25": ORANGE}
ZNAME = {"wm_full_N2": "非扭曲\ntop_k=0",
         "wm_topk9_N2": "非扭曲\ntop_k=9",
         "wm_topk9_N25": "扭曲 N=25\ntop_k=9"}


def fig5(d4json):
    import csv as _csv

    with (RESULTS / "zym_scores.csv").open() as f:
        rows = list(_csv.DictReader(f))
    for r in rows:
        r["score"] = float(r["score"])
    ent = json.loads((RESULTS / "zym_entropy.json").read_text())
    # demo4 的 JSON 用 full_N2 这类短名，CSV 用 wm_ 前缀，这里统一
    J = {"wm_full_N2": "full_N2", "wm_topk9_N2": "topk9_N2",
         "wm_topk9_N25": "topk9_N25"}
    det = {k: r for r in d4json["detection"]
           for k, v in J.items() if v == r["condition"]}
    qual = {k: r for r in d4json["quality"]
            for k, v in J.items() if v == r["condition"]}

    def grp(g):
        return np.array([r["score"] for r in rows if r["group"] == g])

    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.2))

    # --- (a) 检测分数分布 ---------------------------------------------------
    ax = axes[0, 0]
    pairs = [("null_topk0", "wm_full_N2"),
             ("null_topk9", "wm_topk9_N2"),
             ("null_topk9_repeatkey", "wm_topk9_N25")]
    rng = np.random.default_rng(3)
    xt, xl = [], []
    for i, (nk, wk) in enumerate(pairs):
        base = i * 2.6
        strip(ax, base, grp(nk), NULLC, rng=rng, alpha=0.4, size=8)
        strip(ax, base + 1, grp(wk), ZC[wk], rng=rng, alpha=0.5, size=9)
        thr = det[wk]["thr_1pct"]
        ax.plot([base - 0.5, base + 1.5], [thr] * 2, color=ZC[wk], lw=1.4,
                ls=(0, (5, 3)), zorder=2)
        tag(ax, base + 1, grp(wk).max(), f"{det[wk]['sigma']:.1f}σ",
            ZC[wk], dy=5, weight="bold")
        xt += [base, base + 1]
        xl += ["非水印\n对照", ZNAME[wk]]
    ax.axhline(0.5, color=INK2, lw=1.0, ls=":", zorder=1)
    ax.set_xticks(xt)
    ax.set_xticklabels(xl, fontsize=7.5)
    ax.set_ylabel("检测分数（只用氨基酸序列算）")
    ax.set_title("a  ZymCTRL 上的检测分离度（虚线为各自 1% FPR 阈值）",
                 loc="left", fontsize=10.5, weight="bold", pad=10)
    ax.set_ylim(0.40, 1.10)
    ax.grid(axis="x", visible=False)
    ax.text(3.6, 0.42, "重复密钥把零分布也撑宽了（±0.040 vs ±0.008）",
            ha="center", fontsize=8, color=INK2)

    # --- (b) 可检测性 vs 分布代价 -------------------------------------------
    ax = axes[0, 1]
    for ck in ZC:
        x = qual[ck]["aa_composition_tvd"]
        y = det[ck]["tpr_at_fpr1pct"]
        ax.scatter([x], [y], s=150, color=ZC[ck], zorder=5,
                   edgecolors=SURFACE, linewidths=2)
        ax.annotate(ZNAME[ck].replace("\n", " "), (x, y),
                    textcoords="offset points", xytext=(0, 14),
                    ha="center", fontsize=8.5, color=INK)
    ax.set_xlabel("氨基酸组成 TVD（相对非水印对照）")
    ax.set_ylabel("TPR @ 1% FPR")
    ax.set_title("b  拉满检测力的代价是分布被改变", loc="left",
                 fontsize=10.5, weight="bold", pad=10)
    ax.set_xlim(0.012, 0.094)
    ax.set_ylim(0.70, 1.10)
    ax.annotate("官方推荐的 top_k=9\n把 TPR 从 0.86 压到 0.80",
                xy=(qual["wm_topk9_N2"]["aa_composition_tvd"], 0.797),
                xytext=(0.050, 0.845), fontsize=8, color=INK, ha="left",
                arrowprops=dict(arrowstyle="->", color=INK, lw=1.2))
    ax.annotate("换扭曲型可以拉满\n但 TVD 翻一倍以上",
                xy=(qual["wm_topk9_N25"]["aa_composition_tvd"], 1.0),
                xytext=(0.040, 1.055), fontsize=8, color=INK, ha="left",
                arrowprops=dict(arrowstyle="->", color=INK, lw=1.2))

    # --- (c) 点突变鲁棒性 ---------------------------------------------------
    ax = axes[1, 0]
    rb = d4json["robustness_mutation"]
    x = np.array([r["mutation_rate"] for r in rb]) * 100
    g = np.array([r["mean_g"] for r in rb])
    thr = det["wm_topk9_N25"]["thr_1pct"]
    ax.plot(x, g, color=ORANGE, lw=2.0, marker="o", ms=6,
            markeredgecolor=SURFACE, markeredgewidth=1.5, zorder=4)
    ax.axhline(thr, color=INK2, lw=1.4, ls=(0, (5, 3)), zorder=3)
    ax.text(54, thr + 0.008, f"1% FPR 阈值 {thr:.3f}", ha="right", va="bottom",
            fontsize=8, color=INK2)
    ax.axhline(0.5, color=GRID, lw=1.0, zorder=1)
    # TPR 标在点上：分数跌破阈值之前它一直是 1.00，之后断崖
    for xi, gi, r in zip(x, g, rb):
        last = xi >= x[-1]
        ax.annotate(f"TPR {r['tpr']:.2f}", (xi, gi),
                    textcoords="offset points",
                    xytext=(-10 if last else 10, 9),
                    fontsize=7.5, ha="right" if last else "left",
                    color=INK if r["tpr"] > 0.9 else ORANGE,
                    weight="normal" if r["tpr"] > 0.9 else "bold")
    ax.set_xlabel("随机点突变比例 (%)")
    ax.set_ylabel("检测分数 g")
    ax.set_title("c  点突变鲁棒性：分数线性衰减，跌破阈值前 TPR 一直是 1.00",
                 loc="left", fontsize=10.5, weight="bold", pad=10)
    ax.set_xlim(-3, 55)
    ax.set_ylim(0.47, 1.06)

    # --- (d) 为什么 top_k=9 会削弱水印 --------------------------------------
    # 熵的分布在 0 处有个大尖峰，画密度会被压爆；用累积分布更好读，
    # 而且"低于 0.1 bit 的位置占多少"可以直接从左端读出来。
    ax = axes[1, 1]
    for gk, col, name in [("null_topk0", BLUE, "top_k=0"),
                          ("null_topk9", AQUA, "top_k=9（官方推荐）")]:
        e = np.sort(np.array(ent[gk]["entropy_bits"]))
        y = np.arange(1, len(e) + 1) / len(e)
        ax.plot(e, y, color=col, lw=2.2, zorder=4)
        f0 = ent[gk]["frac_below_0.1bit"]
        ax.scatter([0.1], [f0], s=60, color=col, zorder=6,
                   edgecolors=SURFACE, linewidths=1.8)
        ax.annotate(f"{name}\n平均 {e.mean():.2f} bit\n"
                    f"{f0:.0%} 的位置 < 0.1 bit",
                    xy=(0.1, f0), textcoords="offset points",
                    xytext=(58, -34 if col is BLUE else 30),
                    fontsize=8.5, color=col, ha="left", va="center")
    ax.axvline(0.1, color=AXIS, lw=1.0, ls=":", zorder=2)
    ax.text(0.16, 0.97, "熵 < 0.1 bit\n几乎没有可操作空间", fontsize=7.5,
            color=INK2, ha="left", va="top")
    ax.set_xlabel("单个位置上模型分布的熵 (bit)")
    ax.set_ylabel("累积比例（真实生成序列的全部位置）")
    ax.set_title("d  机制：top_k=9 砍掉了可供水印操作的熵", loc="left",
                 fontsize=10.5, weight="bold", pad=10)
    ax.set_ylim(-0.11, 1.03)
    ax.set_xlim(-0.05, 3.6)

    fig.suptitle("接到真实蛋白语言模型 ZymCTRL (710M) 上的实测",
                 x=0.005, ha="left", fontsize=12.5, weight="bold", y=1.0)
    fig.tight_layout(rect=(0, 0, 1, 0.955))
    fig.savefig(FIGS / "fig5_zymctrl.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

if __name__ == "__main__":
    main()
