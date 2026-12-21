"""出图。配色用 dataviz 参考调色板的已验证槽位（浅色面 #ffffff）。

槽位：1 蓝 #257de0、2 橙 #f47230、3 青 #00b894；序列蓝 100→700；
状态色 critical #dc3c3d、good #0aac23；墨色 #191919 / #666666；
网格 #e7e7e7、基线 #c2c2c2。静态图只做浅色一种模式。
"""

from __future__ import annotations

import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import colors as mcolors
from matplotlib import font_manager  # noqa: F401
from matplotlib.ticker import FuncFormatter

PLAIN = FuncFormatter(lambda v, _: f"{v:g}")

ROOT = pathlib.Path(__file__).resolve().parent.parent
FIGDIR = ROOT / "figures" / "mismatch"
RESULTS = ROOT / "results"

S1, S2, S3 = "#257de0", "#f47230", "#00b894"
INK, INK2 = "#191919", "#666666"
GRID, BASE = "#e7e7e7", "#c2c2c2"
CRIT, GOOD = "#dc3c3d", "#0aac23"
SEQ = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]

plt.rcParams.update({
    "font.family": ["WenQuanYi Zen Hei", "DejaVu Sans"],
    "font.size": 10,
    "axes.edgecolor": BASE, "axes.labelcolor": INK2, "axes.titlecolor": INK,
    "axes.titlesize": 12, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "xtick.color": INK2, "ytick.color": INK2,
    "figure.facecolor": "#ffffff", "axes.facecolor": "#ffffff",
    "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "legend.labelcolor": INK2,
    "axes.unicode_minus": False,
})


def _save(fig, name):
    FIGDIR.mkdir(parents=True, exist_ok=True)
    p = FIGDIR / name
    fig.savefig(p, dpi=170, bbox_inches="tight")
    plt.close(fig)
    print("  wrote", p)
    return p


# ---------------------------------------------------------------- D1 --------


def fig_d1_gap(d1):
    p = d1["probability"]
    h = p["gap_hist"]
    edges, counts = np.array(h["edges"]), np.array(h["counts"])
    centers = 0.5 * (edges[:-1] + edges[1:])
    w = edges[1] - edges[0]
    dstar = p["delta_star_pp"]
    fig, ax = plt.subplots(figsize=(7.2, 3.9))
    col = np.where(centers > dstar, S1, "#b9d5f3")
    ax.bar(centers, counts / counts.sum(), width=w * 0.92, color=col, linewidth=0)
    ax.axvline(dstar, color=CRIT, lw=2, zorder=5)
    ax.annotate(f"判据 Δ* = {dstar:.0f} pp →  判为失配",
                (dstar, ax.get_ylim()[1] * 0.97),
                xytext=(8, 0), textcoords="offset points", color=CRIT,
                fontsize=10, va="top")
    q = p["gap_pp_quantiles"]
    ax.annotate(
        f"P(失配) = {p['p_mismatch']:.3f}\n中位落差 {q[2]:.0f} pp"
        f"\n5–95%  {q[0]:.0f} … {q[4]:.0f} pp",
        (0.015, 0.97), xycoords="axes fraction", ha="left", va="top",
        color=INK, fontsize=11)
    ax.set_xlabel("情境落差  E(细胞系) - E(组织背景)   [百分点]")
    ax.set_ylabel("先验样本占比")
    ax.set_title("D1 失配概率：加入组织来源 HGF 后，吉非替尼的相对抑制率下降多少")
    ax.grid(axis="x", visible=False)
    return _save(fig, "d1_gap_distribution.png")


def fig_d1_ranking(d1):
    rows = sorted(d1["ranking"]["rows"], key=lambda r: r["ST_decision"])
    loo = {r["key"]: r["drop"] for r in d1["consequence"]["backtest"]["leave_one_out"]}
    labels = [r["label"] for r in rows]
    y = np.arange(len(rows))
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.6), sharey=True,
                             gridspec_kw=dict(wspace=0.08))

    ax = axes[0]
    ax.barh(y + 0.19, [r["ST_decision"] for r in rows], height=0.36,
            color=S2, linewidth=0, label="ST 总效应（含交互）")
    ax.barh(y - 0.19, [max(r["S1_decision"], 0) for r in rows], height=0.36,
            color=S1, linewidth=0, label="S1 主效应")
    ax.set_yticks(y, labels)
    ax.set_xlabel("对「是否失配」这个决策的方差归因")
    ax.set_title("谁让决策摇摆")
    ax.legend(loc="lower right", fontsize=9)
    ax.grid(axis="y", visible=False)

    ax = axes[1]
    vals = [loo.get(r["key"], 0.0) for r in rows]
    cols = [S3 if r["provenance"] == "measure" else
            ("#6a4ce2" if r["provenance"] == "calibrate" else INK2) for r in rows]
    ax.barh(y, vals, height=0.62, color=cols, linewidth=0)
    for yy, v in zip(y, vals):
        if v > 0.004:
            ax.annotate(f"{v:.3f}", (v, yy), xytext=(4, 0),
                        textcoords="offset points", va="center",
                        fontsize=9, color=INK)
    ax.set_xlabel("留一边际价值：不知道它，同预算召回率下降")
    ax.set_title("谁最值得去测")
    ax.grid(axis="y", visible=False)
    hs = [plt.Rectangle((0, 0), 1, 1, color=c) for c in (S3, "#6a4ce2", INK2)]
    ax.legend(hs, ["可直接实测", "需标定实验", "文献取值"],
              loc="lower right", fontsize=9)
    fig.suptitle("D1 因素排序：两套排序回答两个不同的问题", x=0.075, y=1.055,
                 ha="left", fontsize=13.5, fontweight="bold", color=INK)
    return _save(fig, "d1_factor_ranking.png")


def fig_d1_boundary(d1):
    b = d1["tipping"]["boundary"]
    X, Y = np.array(b["hgf"]), np.array(b["r_met"])
    Z = np.array(b["gap_pp"])
    dstar = d1["tipping"]["target_pp"]
    nom = d1["tipping"]["nominal"]
    tp = d1["tipping"]["points"]

    fig, ax = plt.subplots(figsize=(6.8, 5.2))
    cmap = mcolors.LinearSegmentedColormap.from_list("seqblue", SEQ)
    im = ax.pcolormesh(X, Y, Z, cmap=cmap, shading="auto",
                       vmin=-10, vmax=90, rasterized=True)
    cs = ax.contour(X, Y, Z, levels=[0, 40, 60, 80],
                    colors="#ffffff", linewidths=0.9, alpha=0.75)
    ax.clabel(cs, fmt="%d pp", fontsize=8, colors="#ffffff")
    cb = ax.contour(X, Y, Z, levels=[dstar], colors=[CRIT], linewidths=2.4)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.xaxis.set_major_formatter(PLAIN); ax.yaxis.set_major_formatter(PLAIN)
    ax.yaxis.set_minor_formatter(FuncFormatter(lambda v, _: ""))

    # 名义本底状态 + 先验 90% 区间
    ax.plot(nom["HGF"], nom["R_met"], "o", ms=9, color="#ffffff",
            mec=INK, mew=2, zorder=6)
    ax.annotate("名义本底状态", (nom["HGF"], nom["R_met"]), xytext=(10, 8),
                textcoords="offset points", color=INK, fontsize=10, zorder=7)
    hl, hh = 12 / 2.6 ** 1.645, 12 * 2.6 ** 1.645
    ml, mh = 1.0 / 1.8 ** 1.645, 1.0 * 1.8 ** 1.645
    ax.add_patch(plt.Rectangle((hl, ml), hh - hl, mh - ml, fill=False,
                               ec=INK, ls=(0, (4, 3)), lw=1.2, alpha=0.65, zorder=5))
    ax.annotate("先验 90% 区间", (hh, mh), xytext=(-4, 6),
                textcoords="offset points", ha="right", color=INK2, fontsize=9)

    ax.annotate(f"失配边界 Δ* = {dstar:.0f} pp  ↓右上方为失配区", (0.97, 0.965),
                xycoords="axes fraction", color=CRIT, fontsize=10,
                va="top", ha="right")
    ax.annotate(
        f"临界点（其余取名义值）\n  HGF* = {tp['HGF']['x_star']:.1f} ng/mL"
        f"（名义 12，已越过 {12 / tp['HGF']['x_star']:.1f}×）\n"
        f"  MET* = {tp['R_met']['x_star']:.2f}×（名义 1.0）",
        (0.03, 0.03), xycoords="axes fraction", color=INK, fontsize=9.5, va="bottom")
    ax.set_xlabel("靶区 HGF 浓度  [ng/mL]（可实测：共培养上清 ELISA）")
    ax.set_ylabel("MET 受体密度  [相对 HCC827 基线]（可实测：流式）")
    ax.set_title("D1 临界点：本底状态落在失配边界的哪一侧")
    ax.grid(visible=False)
    fig.colorbar(im, ax=ax, label="情境落差 [百分点]", pad=0.02)
    return _save(fig, "d1_tipping_boundary.png")


def fig_d1_time(d1):
    cur = d1["consequence"]["time_curve"]
    t = [c["t"] for c in cur]
    ec = [c["E_cellline"] for c in cur]
    et = [c["E_tissue"] for c in cur]
    ev = d1["consequence"]["early_vs_late"]
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    ax.fill_between(t, et, ec, color="#cce3fd", alpha=0.75, linewidth=0)
    ax.plot(t, ec, "-o", color=S1, lw=2, ms=5, label="细胞系单培养")
    ax.plot(t, et, "-o", color=S2, lw=2, ms=5, label="组织背景（有 HGF）")
    ax.annotate("细胞系单培养", (t[-1], ec[-1]), xytext=(-6, 8),
                textcoords="offset points", ha="right", color=S1, fontsize=10)
    ax.annotate("组织背景（有 HGF）", (t[-1], et[-1]), xytext=(-6, -24),
                textcoords="offset points", ha="right", color=S2, fontsize=10)
    for tt, lab in [(24, f"24 h 落差 {ev['gap_24h']:.0f} pp"),
                    (72, f"72 h 落差 {ev['gap_72h']:.0f} pp")]:
        ax.axvline(tt, color=BASE, lw=1, ls=(0, (3, 3)))
        ax.annotate(lab, (tt, 0.03), xytext=(5, 0), textcoords="offset points",
                    color=INK2, fontsize=9)
    ax.annotate(f"只看 24 h 会把落差低估 {ev['understated_pp']:.0f} 个百分点",
                (0.03, 0.95), xycoords="axes fraction", va="top",
                color=CRIT, fontsize=10.5)
    ax.set_xlabel("处理时长 [h]")
    ax.set_ylabel("相对抑制率 E = 1 - N_药 / N_溶剂")
    ax.set_ylim(0, 1)
    ax.set_title("D1 早期读数陷阱：落差随时间长出来")
    return _save(fig, "d1_time_window.png")


def fig_d1_backtest(d1):
    b = d1["consequence"]["backtest"]
    order = ["random", "rule_met", "rule_met_hgf", "model_measured",
             "model_calibrated", "oracle"]
    labs = [b["methods"][k]["label"] for k in order]
    rec = [b["methods"][k]["recall"] for k in order]
    ci = np.array([b["methods"][k]["recall_ci95"] for k in order]).T
    err = np.abs(ci - np.array(rec))
    cols = [INK2, "#9dc8f7", "#6aabf1", S1, GOOD, "#c2c2c2"]
    y = np.arange(len(order))[::-1]
    fig, ax = plt.subplots(figsize=(8.4, 4.2))
    ax.barh(y, rec, height=0.6, color=cols, linewidth=0)
    ax.errorbar(rec, y, xerr=err, fmt="none", ecolor=INK, elinewidth=1.3,
                capsize=3, zorder=5)
    for yy, r, k in zip(y, rec, order):
        ax.annotate(f"{r:.3f}", (b["methods"][k]["recall_ci95"][1], yy),
                    xytext=(8, 0), textcoords="offset points",
                    va="center", fontsize=9.5, color=INK)
    ax.axvline(b["recall_ceiling"], color=CRIT, lw=1.6, ls=(0, (4, 3)))
    ax.annotate(f"召回天花板 {b['recall_ceiling']:.3f}\n(正例 {b['n_positive']} > 预算 {b['K']})",
                (b["recall_ceiling"], -0.42), xytext=(-8, 0),
                textcoords="offset points", ha="right", va="bottom",
                color=CRIT, fontsize=9)
    ax.axvline(b["random_recall"], color=INK2, lw=1.2, ls=(0, (2, 3)))
    ax.set_yticks(y, labs)
    ax.set_xlim(0, b["recall_ceiling"] * 1.32)
    ax.set_xlabel(f"同预算召回率（池 {b['n_pool']} 个背景，选 {b['K']} 个；误差线为自助 95% CI）")
    ax.set_title("D1 同预算回测：预筛比简单规则强在哪里")
    ax.grid(axis="y", visible=False)
    return _save(fig, "d1_backtest.png")


# ---------------------------------------------------------------- D2 --------


def fig_d2_rho(d2):
    p = d2["probability"]
    fig, ax = plt.subplots(figsize=(7.4, 4.0))
    for key, col, lab in [("log10_rho_naive_hist", S2, "朴素口径：组织总浓度 / 培养液 IC50"),
                          ("log10_rho_hist", S1, "同口径：靶区线粒体 / 体外等效线粒体")]:
        h = p[key]
        e, c = np.array(h["edges"]), np.array(h["counts"])
        ctr = 0.5 * (e[:-1] + e[1:])
        ax.step(ctr, c / c.sum(), where="mid", color=col, lw=2, label=lab)
        ax.fill_between(ctr, c / c.sum(), step="mid", color=col, alpha=0.14, linewidth=0)
    ax.axvline(0, color=CRIT, lw=2)
    ax.annotate("ρ = 1  暴露刚好达到体外有效窗", (0, ax.get_ylim()[1] * 0.95),
                xytext=(8, 0), textcoords="offset points", color=CRIT, fontsize=10)
    q = p["rho_peak_quantiles"]
    ax.annotate(
        f"P(暴露不支持) = {p['p_mismatch']:.3f}\n"
        f"ρ 中位 {q[2]:.2e}（差 {1 / q[2]:.0f} 倍）\n"
        f"同口径修正让 ρ 再低 {abs(p['caliber_shift_log10']):.2f} 个 log10",
        (0.02, 0.95), xycoords="axes fraction", va="top", color=INK, fontsize=10.5)
    ax.set_xlabel("log10 ρ   (ρ = 靶区暴露 / 体外有效窗)")
    ax.set_ylabel("先验样本占比")
    ax.set_title("D2 暴露门控：二甲双胍的体外有效浓度在肺组织里够不够得着")
    ax.legend(loc="center right", fontsize=9)
    ax.grid(axis="x", visible=False)
    return _save(fig, "d2_rho_distribution.png")


def fig_d2_cascade(d2):
    wv = d2["consequence"]["waterfall_vivo"]
    wt = d2["consequence"]["waterfall_vitro"]
    fig, ax = plt.subplots(figsize=(8.6, 4.4))
    # 横轴 = 区室，不是"乘了什么"：体外级联从"细胞外"这一格起步
    xv = np.arange(len(wv))                      # 血浆 间质 细胞外 胞质 线粒体
    xt = np.arange(len(wt)) + 2                  # 培养液(细胞外) 胞质 线粒体
    ax.plot(xv, [w["value"] for w in wv], "-o", ms=8, lw=2.4, color=S1,
            mec="#ffffff", mew=2, zorder=5)
    ax.plot(xt, [w["value"] for w in wt], "-o", ms=8, lw=2.4, color=S2,
            mec="#ffffff", mew=2, zorder=5)
    for i, (x, w) in enumerate(zip(xv, wv)):
        last = i == len(xv) - 1
        ax.annotate(f"{w['value']:.4g}", (x, w["value"]),
                    xytext=(-10, 6) if last else (0, 10),
                    textcoords="offset points",
                    ha="right" if last else "center", fontsize=9, color=S1)
    for i, (x, w) in enumerate(zip(xt, wt)):
        last = i == len(xt) - 1
        ax.annotate(f"{w['value']:.4g}", (x, w["value"]),
                    xytext=(-10, -4) if last else (0, -18),
                    textcoords="offset points",
                    ha="right" if last else "center", fontsize=9, color=S2)
    ax.annotate("体内级联：血浆 Cmax 起步", (xv[0], wv[0]["value"]), xytext=(6, 22),
                textcoords="offset points", ha="left", color=S1, fontsize=10.5)
    ax.annotate("体外级联：培养液 IC50 起步", (xt[0], wt[0]["value"]),
                xytext=(0, -36), textcoords="offset points", ha="center",
                color=S2, fontsize=10.5)
    ax.set_yscale("log")
    ax.yaxis.set_major_formatter(PLAIN)
    ax.set_xticks(np.arange(len(wv)),
                  ["血浆", "间质\n(× 游离分数)", "细胞外\n(组织 ×Kp / 培养液)",
                   "胞质\n(× 摄取比)", "线粒体基质\n(× Δψm 富集)"])
    ax.set_ylabel("浓度 [µM]（对数轴）")
    ax.set_title("D2 同口径比较：两条级联要走到同一个位置才能相除")
    jr = d2["tipping"]["joint_requirement"]
    ax.annotate("", xy=(xv[-1], wv[-1]["value"]), xytext=(xv[-1], wt[-1]["value"]),
                arrowprops=dict(arrowstyle="<->", color=CRIT, lw=1.6))
    ax.annotate(f"终点相差 {jr['fold_needed']:.0f} 倍\n= 靶区暴露的缺口",
                (xv[-1], (wv[-1]["value"] * wt[-1]["value"]) ** 0.5),
                xytext=(-12, 0), textcoords="offset points", ha="right",
                va="center", color=CRIT, fontsize=11)
    ax.grid(axis="x", visible=False)
    return _save(fig, "d2_exposure_cascade.png")


def fig_d2_gate(d2):
    sw = d2["gate_sweep"]["sweep"]
    x = [r["ic50_medium_uM"] for r in sw]
    y = [r["p_mismatch"] for r in sw]
    star = d2["gate_sweep"]["ic50_half_mismatch_uM"]
    nom = d2["gate_sweep"]["nominal_ic50_uM"]
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    ax.plot(x, y, "-o", color=S1, lw=2, ms=6)
    ax.set_xscale("log")
    ax.xaxis.set_major_formatter(PLAIN)
    ax.axhline(0.5, color=BASE, lw=1, ls=(0, (3, 3)))
    ax.axvline(star, color=GOOD, lw=2)
    ax.annotate(f"IC50* ≈ {star:.1f} µM\n门控在此打开一半", (star, 0.46),
                xytext=(10, 0), textcoords="offset points", color=GOOD, fontsize=10)
    ax.axvline(nom, color=CRIT, lw=2)
    ax.annotate(f"常用体外有效浓度\n≈ {nom:.0f} µM", (nom, 0.18), xytext=(-10, 0),
                textcoords="offset points", ha="right", color=CRIT, fontsize=10)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel("体外有效浓度锚点 IC50（培养液口径）[µM]")
    ax.set_ylabel("P(靶区暴露不支持)")
    ax.set_title(f"D2 门控扫描：体外终点要选到多低的浓度，结论才可能迁移"
                 f"（差 {nom / star:.0f} 倍）")
    return _save(fig, "d2_gate_sweep.png")


def fig_d2_ranking(d2):
    rows = sorted(d2["ranking"]["rows"], key=lambda r: r["S1_logrho"])
    y = np.arange(len(rows))
    fig, ax = plt.subplots(figsize=(8.0, 4.2))
    ax.barh(y + 0.19, [r["var_share_analytic"] for r in rows], height=0.36,
            color="#9dc8f7", linewidth=0, label="解析方差份额（乘性级联的闭式解）")
    ax.barh(y - 0.19, [r["S1_logrho"] for r in rows], height=0.36,
            color=S1, linewidth=0, label="Sobol S1（Saltelli 估计量）")
    ax.set_yticks(y, [r["label"] for r in rows])
    ax.set_xlabel("对 log10 ρ 的方差贡献")
    ax.set_title("D2 因素排序 + 估计量自检：两者应当重合")
    ax.legend(loc="lower right", fontsize=9)
    ax.grid(axis="y", visible=False)
    mx = max(abs(r["S1_logrho"] - r["var_share_analytic"]) for r in rows)
    ax.annotate(f"最大偏差 {mx:.3f}（n = {d2['ranking']['n_saltelli']:,}）",
                (0.98, 0.06), xycoords="axes fraction", ha="right",
                color=INK2, fontsize=9.5)
    return _save(fig, "d2_factor_ranking.png")


def main():
    d1 = json.loads((RESULTS / "d1.json").read_text())
    d2 = json.loads((RESULTS / "d2.json").read_text())
    print("figures:")
    fig_d1_gap(d1); fig_d1_ranking(d1); fig_d1_boundary(d1)
    fig_d1_time(d1); fig_d1_backtest(d1)
    fig_d2_rho(d2); fig_d2_cascade(d2); fig_d2_gate(d2); fig_d2_ranking(d2)


if __name__ == "__main__":
    main()
