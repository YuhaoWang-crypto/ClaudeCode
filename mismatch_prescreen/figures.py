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
from matplotlib.ticker import FuncFormatter, NullFormatter

PLAIN = FuncFormatter(lambda v, _: f"{v:g}")


def _plain_log(ax, axis="x", ticks=None):
    """log 轴写成普通数字（默认会变成 2×10⁰ 这种）。

    给了 ticks 就只标这些刻度，并把次刻度标签关掉 —— 否则 log 轴会把
    0.8、0.9、2、3…全标出来，和主刻度挤成一团。
    """
    a = ax.xaxis if axis == "x" else ax.yaxis
    a.set_major_formatter(PLAIN)
    if ticks is None:
        a.set_minor_formatter(PLAIN)
    else:
        (ax.set_xticks if axis == "x" else ax.set_yticks)(list(ticks))
        a.set_minor_formatter(NullFormatter())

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


# ---------------------------------------------------------------- D3 --------


def fig_d3_perk(d3):
    """反馈解除的直接证据：pERK 先被压下去，再爬回来。"""
    c = d3["consequence"]["perk"]
    t = c["times_h"]
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(10.4, 3.9),
                                  gridspec_kw=dict(width_ratios=[1, 1]))
    for key, col, lab in (("cellline", S1, "细胞系单培养"),
                          ("tissue", S2, "组织背景（EGFR 供给充足）")):
        ax.plot(t, c[key], "o-", color=col, lw=2, ms=5, label=lab)
    ax.axhline(1.0, color=BASE, lw=1, ls=":")
    ax.set_xscale("log"); ax.xaxis.set_major_formatter(PLAIN)
    ax.set_xlabel("维莫非尼给药后时间 (h)")
    ax.set_ylabel("pERK / 未处理基线"); ax.set_ylim(0, 1.14)
    ax.set_title("反馈解除：ERK 爬回来多少")
    ax.legend(fontsize=9, loc="upper left")
    ax.annotate(f"平台 {c['tissue'][-1]:.2f}\n(基线的一半)", (72, c["tissue"][-1]),
                xytext=(-6, 14), textcoords="offset points", ha="right",
                color=S2, fontsize=9)
    ax.annotate(f"平台 {c['cellline'][-1]:.2f}", (72, c["cellline"][-1]),
                xytext=(-6, 10), textcoords="offset points", ha="right",
                color=S1, fontsize=9)

    cur = d3["consequence"]["time_curve"]
    tt = [x["t"] for x in cur]
    ax2.plot(tt, [x["gap_pp"] for x in cur], "o-", color=S1, lw=2, ms=4)
    ax2.axhline(d3["tipping"]["target_pp"], color=CRIT, lw=1.4, ls="--")
    ts = d3["consequence"]["t_star_h"]
    ax2.axvline(ts, color=CRIT, lw=1, ls=":")
    ax2.annotate(f"判据线 {d3['tipping']['target_pp']:.0f} pp", (tt[-1], 20),
                 xytext=(-4, 5), textcoords="offset points", ha="right",
                 color=CRIT, fontsize=9)
    ax2.annotate(f"t* = {ts:.0f} h\n早于此时读数 → 结论翻转", (ts, 2),
                 xytext=(8, 0), textcoords="offset points", color=CRIT, fontsize=9)
    ax2.set_xlabel("读出时间 (h)"); ax2.set_ylabel("相对抑制率落差 (百分点)")
    ax2.set_title("读出时间决定结论")
    fig.suptitle("D3 RKO / 维莫非尼：负反馈解除（机制 01 + 18）",
                 x=0.005, ha="left", fontsize=13, fontweight="bold", y=1.04)
    return _save(fig, "d3_perk_rebound.png")


def fig_d3_ranking(d3):
    rows = sorted(d3["ranking"]["rows"], key=lambda r: r["ST_decision"])
    y = np.arange(len(rows))
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.6),
                                  gridspec_kw=dict(width_ratios=[1.25, 1]))
    ax.barh(y + 0.2, [r["ST_gap"] for r in rows], height=0.38,
            color="#9dc8f7", linewidth=0, label="ST（对连续落差）")
    ax.barh(y - 0.2, [r["ST_decision"] for r in rows], height=0.38,
            color=S1, linewidth=0, label="ST（对二值决策）")
    ax.set_yticks(y, [r["label"] for r in rows])
    ax.set_xlabel("总效应指数 ST")
    ax.set_title("排序一：谁驱动方差")
    ax.legend(loc="lower right", fontsize=9)
    ax.grid(axis="y", visible=False)

    cols = [S3 if r["net_groups"] > 0 else (S2 if r["evppi_groups"] > 0.05 else BASE)
            for r in rows]
    ax2.barh(y, [r["evppi_groups"] for r in rows], height=0.6, color=cols,
             linewidth=0)
    ax2.set_yticks(y, [])
    ax2.set_xlabel("EVPPI（实验组数当量）")
    ax2.set_title("排序二：先测它值多少组")
    ax2.grid(axis="y", visible=False)
    ax2.annotate(f"先验 P(失配) = {d3['ranking']['decision']['p_prior']:.3f}\n"
                 f"已远高于翻转阈值 "
                 f"{d3['ranking']['decision']['L_prior'] / 12:.2f}\n"
                 "→ 决策不会翻转，信息价值接近 0",
                 (0.97, 0.06), xycoords="axes fraction", ha="right",
                 color=INK2, fontsize=9)
    fig.suptitle("D3 因素排序：方差排序 ≠ 价值排序",
                 x=0.005, ha="left", fontsize=13, fontweight="bold", y=1.035)
    return _save(fig, "d3_factor_ranking.png")


def fig_d3_tipping(d3):
    """双侧临界点：失配是一个窗口，不是一个方向。"""
    pts = [(k, v) for k, v in d3["tipping"]["points"].items() if v.get("found")]
    pts.sort(key=lambda kv: abs(kv[1]["margin_log2"]))
    fig, ax = plt.subplots(figsize=(8.6, 4.0))
    for i, (k, v) in enumerate(pts):
        xs = v.get("crossings") or [v["x_star"]]
        nom = v["nominal"]
        rel = [np.log2(x / nom) for x in xs]
        if len(rel) == 2:
            ax.plot(sorted(rel), [i, i], color="#cce3fd", lw=7,
                    solid_capstyle="butt", zorder=1)
        ax.scatter(rel, [i] * len(rel), s=46, color=CRIT, zorder=3)
        ax.scatter([0], [i], s=60, marker="D", color=S1, zorder=4)
    ax.axvline(0, color=INK2, lw=1)
    ax.set_yticks(range(len(pts)), [v["label"] for _, v in pts])
    ax.set_xlabel("相对名义值的距离 (log2 倍数)")
    ax.set_title("D3 临界点：蓝菱形 = 名义本底，红点 = 判据翻转处")
    ax.grid(axis="y", visible=False)
    ax.set_ylim(-0.8, len(pts) - 0.2)
    fig.text(0.0, -0.09,
             "浅蓝段 = 失配窗口。两侧都有临界点：调太低两个情境都没药效，"
             "调太高两个情境都失效，只有中间那一段才拉得开差距。",
             color=INK2, fontsize=9, ha="left")
    return _save(fig, "d3_tipping.png")


def fig_d3_arms(d3):
    """四臂设计的预测结果 —— 这是可以直接去证伪的那张图。"""
    a = d3["consequence"]["arms"]
    labels = ["细胞系单培养", "组织背景"]
    rafi = [a["cellline"]["rafi"], a["tissue"]["rafi"]]
    comb = [a["cellline"]["rafi_plus_egfri"], a["tissue"]["rafi_plus_egfri"]]
    x = np.arange(2)
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    ax.bar(x - 0.19, rafi, width=0.36, color=S1, linewidth=0, label="RAF 抑制单用")
    ax.bar(x + 0.19, comb, width=0.36, color=S3, linewidth=0,
           label="RAF 抑制 + EGFR 抑制")
    for i in range(2):
        ax.annotate(f"{rafi[i]:.2f}", (x[i] - 0.19, rafi[i]), xytext=(0, 4),
                    textcoords="offset points", ha="center", fontsize=9.5, color=INK)
        ax.annotate(f"{comb[i]:.2f}", (x[i] + 0.19, comb[i]), xytext=(0, 4),
                    textcoords="offset points", ha="center", fontsize=9.5, color=INK)
        d = a[["cellline", "tissue"][i]]["rescue_pp"]
        ax.annotate(f"+{d:.0f} pp", (x[i], max(rafi[i], comb[i])),
                    xytext=(0, 20), textcoords="offset points", ha="center",
                    fontsize=10, color=S3 if d > 5 else INK2, fontweight="bold")
    ax.set_xticks(x, labels)
    ax.set_ylim(0, 1.08)
    ax.set_ylabel("相对抑制率 E（72 h）")
    ax.set_title("D3 可证伪的预测：EGFR 抑制在细胞系里什么都不做，在组织背景里是关键")
    ax.legend(fontsize=9, loc="lower left")
    ax.grid(axis="x", visible=False)
    return _save(fig, "d3_arms.png")


# ---------------------------------------------------------------- D4 --------


def fig_d4_criterion(d4):
    """原判据为什么在这条机制上结构性失灵。"""
    a = d4["criterion_a"]
    p = d4["probability"]
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(10.6, 3.9))
    qs = a["gap_pp_quantiles"]
    ax.plot([qs[0], qs[3]], [0, 0], color=BASE, lw=1.6, zorder=1)
    ax.barh([0], [qs[2] - qs[0]], left=[qs[0]], height=0.14, color="#9dc8f7",
            linewidth=0, zorder=2)
    ax.scatter([qs[1]], [0], s=70, color=S1, zorder=3)
    ax.scatter([qs[3]], [0], s=28, marker="|", color=INK2, zorder=3)
    ax.annotate(f"99.9% 分位 {qs[3]:.1f} pp", (qs[3], 0),
                xytext=(-4, 16), textcoords="offset points", ha="right",
                color=INK2, fontsize=9)
    ax.axvline(a["delta_star_pp"], color=CRIT, lw=1.6, ls="--")
    ax.annotate(f"判据 A 要 {a['delta_star_pp']:.0f} pp", (a["delta_star_pp"], 0.36),
                xytext=(-6, 0), textcoords="offset points", ha="right",
                color=CRIT, fontsize=9.5)
    ax.annotate(f"落差中位 {qs[1]:.2f} pp\n(5-95% {qs[0]:.2f} - {qs[2]:.2f})",
                (qs[1], -0.08), xytext=(0, -6), textcoords="offset points",
                ha="center", va="top", color=S1, fontsize=9.5)
    ax.set_ylim(-0.5, 0.5); ax.set_yticks([])
    ax.set_xlim(-2, 25)
    ax.set_xlabel("相对抑制率落差 (百分点)")
    ax.set_title(f"判据 A：P(失配) = {a['p_mismatch']:.4f}")
    ax.grid(axis="y", visible=False)

    h = p["log10_ratio_hist"]
    e = np.array(h["edges"]); cts = np.array(h["counts"], dtype=float)
    ctr = 0.5 * (e[:-1] + e[1:])
    cols = [S2 if c >= np.log10(p["rho_star"]) else "#9dc8f7" for c in ctr]
    ax2.bar(ctr, cts / cts.sum(), width=e[1] - e[0], color=cols, linewidth=0)
    ax2.axvline(np.log10(p["rho_star"]), color=CRIT, lw=1.6, ls="--")
    ax2.set_xticks([0, np.log10(2), np.log10(5), 1, np.log10(30)],
                   ["1x", "2x", "5x", "10x", "30x"])
    ax2.set_xlabel("组织 / 细胞系 残存细胞倍数（72 h）")
    ax2.set_ylabel("概率密度")
    ax2.set_title(f"判据 B：P(残存 >= {p['rho_star']:.0f}x) = {p['p_mismatch']:.3f}")
    fig.suptitle("D4 HeLa / TRAIL：同一个机制，换个判据就从看不见变成过半概率",
                 x=0.005, ha="left", fontsize=13, fontweight="bold", y=1.04)
    return _save(fig, "d4_criterion.png")


def fig_d4_window(d4):
    """观察窗：什么时候才能说一个活着的细胞是真耐受。"""
    c = d4["window"]["curve"]
    t = [x["t"] for x in c]
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(10.6, 3.9))
    ax.plot(t, [x["S_cellline"] for x in c], "o-", color=S1, lw=2, ms=4,
            label="细胞系")
    ax.plot(t, [x["S_tissue"] for x in c], "o-", color=S2, lw=2, ms=4,
            label="组织背景")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.xaxis.set_major_formatter(PLAIN); ax.yaxis.set_major_formatter(PLAIN)
    ax.set_xlabel("TRAIL 暴露时间 (h)"); ax.set_ylabel("存活比例")
    ax.set_title("两条存活曲线：均值几乎一样，尾部越分越开")
    ax.legend(fontsize=9)
    ax.axvline(72, color=BASE, lw=1, ls=":")
    ax.annotate("常规终点 72 h", (72, ax.get_ylim()[1] * 0.85), rotation=90,
                color=INK2, fontsize=8.5, ha="right", va="top")

    ax2.plot(t, [x["post_cellline"] for x in c], "o-", color=S1, lw=2, ms=4,
             label="细胞系")
    ax2.plot(t, [x["post_tissue"] for x in c], "o-", color=S2, lw=2, ms=4,
             label="组织背景")
    ax2.axhline(0.90, color=CRIT, lw=1.4, ls="--")
    tr = d4["window"]["T_required_90"]
    ax2.axvline(tr["tissue"], color=S2, lw=1, ls=":")
    ax2.axvline(72, color=BASE, lw=1, ls=":")
    ax2.set_xscale("log"); ax2.xaxis.set_major_formatter(PLAIN)
    ax2.set_ylim(0, 1.05)
    ax2.set_xlabel("观察窗 T (h)")
    ax2.set_ylabel("P(真耐受 | 到 T 仍存活)")
    ax2.set_title("活着 ≠ 耐受")
    st = d4["window"]["at_standard_readout"]
    ax2.set_ylim(0, 1.24)
    ax2.annotate(f"72 h 只有 {st['post_tissue']:.0%} 是真耐受\n"
                 f"→ {st['misread_fraction']:.0%} 是误判",
                 (72, st["post_tissue"]), xytext=(-14, -46),
                 textcoords="offset points", ha="right", color=CRIT, fontsize=9,
                 arrowprops=dict(arrowstyle="-", color=CRIT, lw=0.9))
    ax2.annotate(f"要 90% 把握\n需 {tr['tissue']:.0f} h", (tr["tissue"], 1.0),
                 xytext=(6, 6), textcoords="offset points", color=S2, fontsize=9,
                 va="bottom")
    ax2.legend(fontsize=9, loc="lower right")
    fig.suptitle("D4 后果分析：按 72 h 残存判耐药，错判将近一半",
                 x=0.005, ha="left", fontsize=13, fontweight="bold", y=1.04)
    return _save(fig, "d4_window.png")


def fig_d4_power(d4):
    """样本量：原表写的"另估"，估出来是这个数。"""
    ss = d4["sample_size"]
    rows = ss["tables"]["T72"]
    q = [r["q_alt"] for r in rows]
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(10.6, 3.9))
    ax.plot(q, [r["n_cells_per_arm"] for r in rows], "o-", color=S1, lw=2, ms=5,
            label="理想（细胞彼此独立）")
    ax.plot(q, [r["n_cells_per_arm_clustered"] for r in rows], "o-", color=S2,
            lw=2, ms=5, label="实际（供体聚集，ICC = %.2f）" % ss["icc_donor"])
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.0%}"))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax.set_xlabel("要分辨出来的组织耐受亚群占比 q")
    ax.set_ylabel("每组所需细胞数")
    ax.set_title("bulk 活力路线的样本量")
    ax.legend(fontsize=9)
    i = 2
    ax.annotate(f"q = {q[i]:.0%} 时需 {rows[i]['n_cells_per_arm_clustered']:,.0f} 个细胞\n"
                f"= {rows[i]['n_donors_per_arm']:.0f} 个供体/组",
                (q[i], rows[i]["n_cells_per_arm_clustered"]), xytext=(-8, -40),
                textcoords="offset points", ha="right", color=S2, fontsize=9)

    m = [r["m_per_donor"] for r in ss["m_sweep"]]
    ax2.plot(m, [r["n_donors"] for r in ss["m_sweep"]], "o-", color=S2, lw=2, ms=5)
    ax2.axhline(ss["donor_floor_at_nominal"], color=CRIT, lw=1.4, ls="--")
    ax2.set_xscale("log"); ax2.xaxis.set_major_formatter(PLAIN)
    ax2.set_ylim(0, max(r["n_donors"] for r in ss["m_sweep"]) * 1.15)
    ax2.set_xlabel("每个供体测多少细胞")
    ax2.set_ylabel("所需供体数 / 组")
    ax2.set_title("多测细胞压不下供体数")
    ax2.annotate(f"下界 = n x ICC = {ss['donor_floor_at_nominal']:.0f} 个供体\n"
                 "聚集的方差来自供体之间，不是供体之内",
                 (m[-1], ss["donor_floor_at_nominal"]), xytext=(-6, 18),
                 textcoords="offset points", ha="right", va="bottom",
                 color=CRIT, fontsize=9)
    ax2.set_ylim(0, max(r["n_donors"] for r in ss["m_sweep"]) * 1.25)
    rc = ss["route_comparison"]
    ax2.annotate(f"换读法：长时程单细胞成像到 168 h，\n"
                 f"只要 {rc['tail_cells']:,.0f} 个细胞 —— 省 {rc['fold_cheaper']:.0f} 倍",
                 (0.03, 0.08), xycoords="axes fraction", color=S3, fontsize=9.5)
    fig.suptitle("D4 样本量：原表《失配大表》第 23 行写的\"另估\"，估出来是这个数",
                 x=0.005, ha="left", fontsize=13, fontweight="bold", y=1.04)
    return _save(fig, "d4_power.png")


def fig_d4_backtest(d4):
    bt = d4["backtest"]
    order = ["random", "bulk_72h", "rule_q", "model_measured",
             "model_calibrated", "oracle"]
    rows = [bt["methods"][k] for k in order]
    y = np.arange(len(rows))
    cols = [CRIT if r["norm_recall"] < 0 else (BASE if k == "random" else
            (S3 if k == "oracle" else S1)) for k, r in zip(order, rows)]
    fig, ax = plt.subplots(figsize=(8.8, 4.0))
    ax.barh(y, [r["norm_recall"] for r in rows], height=0.6, color=cols,
            linewidth=0)
    ax.axvline(0, color=INK2, lw=1)
    ax.set_yticks(y, [r["label"] for r in rows])
    for i, r in enumerate(rows):
        neg = r["norm_recall"] < 0
        ax.annotate(f"{r['norm_recall']:+.3f}", (r["norm_recall"], i),
                    xytext=(6 if not neg else 8, 0), textcoords="offset points",
                    ha="left", va="center", fontsize=9.5,
                    color="#ffffff" if neg else INK)
    ax.set_xlim(min(r["norm_recall"] for r in rows) - 0.06, 1.12)
    ax.set_xlabel("归一化召回（0 = 随机，1 = 全知上界）")
    ax.set_title("D4 同预算回测：常规 72 h 活力读数比随机还差")
    ax.grid(axis="y", visible=False)
    ax.annotate("高离散度的背景在 72 h 看起来「更没被杀死」，\n"
                "但它们的组织/细胞系残存倍数恰恰接近 1 ——\n"
                "按常规读数分流，会系统性地丢掉真正会复长的背景。",
                (0.46, 0.06), xycoords="axes fraction", color=INK2, fontsize=9)
    return _save(fig, "d4_backtest.png")


# ---------------------------------------------------------------- D5 --------


def fig_d5_cystine(d5):
    sw = d5["tipping"]["cystine_sweep"]
    cy = np.array([r["cystine"] for r in sw])
    E = np.array([r["E"] if r["E"] is not None else np.nan for r in sw], float) * 100
    mu = np.array([r["mu_vehicle"] for r in sw])
    ef = np.array([r["glu_efflux"] for r in sw])
    dead = mu <= 1e-9
    nom = d5["tipping"]["nominal"]
    cl, ti = nom["cystine_medium"], nom["cystine_tissue"]
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(10.6, 3.9))

    ax.plot(cy, E, color=S1, lw=2.2)
    if dead.any():
        ax.axvspan(cy[0], cy[dead].max(), color=INK2, alpha=0.10)
        ax.annotate("溶剂对照自己\n也长不起来\n（E 无定义）",
                    (cy[0] * 1.08, 62), color=INK2, fontsize=8.5)
    for x, lab, col in ((ti, "组织间质 45", S3), (cl, "培养液 200", S2)):
        ax.axvline(x, color=col, lw=1.4, ls="--")
        ax.annotate(lab, (x, 3), xytext=(3, 0), textcoords="offset points",
                    color=col, fontsize=9, rotation=90, va="bottom")
    good = ~np.isnan(E)
    e_ti = np.interp(ti, cy[good], E[good])
    ax.axhline(e_ti, color=BASE, lw=1, ls=":")
    ax.axhspan(e_ti, e_ti + d5["tipping"]["target_pp"], color=CRIT, alpha=0.07)
    ax.annotate(f"判据带 +{d5['tipping']['target_pp']:.0f} pp", (cl * 0.30, e_ti + 7),
                color=CRIT, fontsize=9)
    ax.set_xscale("log"); ax.xaxis.set_major_formatter(PLAIN)
    ax.set_xlabel("胱氨酸浓度（µM）"); ax.set_ylabel("相对抑制率 E（%）")
    ax.set_title("GLS 抑制的表观药效，在可行区内随胱氨酸单调上升")
    ax.set_ylim(0, 100)

    ax2.plot(cy, ef, color=S3, lw=2.2)
    if dead.any():
        ax2.axvspan(cy[0], cy[dead].max(), color=INK2, alpha=0.10)
    for x, col in ((ti, S3), (cl, S2)):
        ax2.axvline(x, color=col, lw=1.4, ls="--")
    g = d5["consequence"]["glu_efflux"]
    ax2.annotate(f"{g['ratio']:.1f}× 差异\n（可直接测）",
                 (cl, g["cellline"]), xytext=(-78, -34), textcoords="offset points",
                 color=INK2, fontsize=9,
                 arrowprops=dict(arrowstyle="->", color=BASE, lw=1))
    ax2.set_xscale("log"); ax2.xaxis.set_major_formatter(PLAIN)
    ax2.set_xlabel("胱氨酸浓度（µM）"); ax2.set_ylabel("强制谷氨酸外排（相对通量）")
    ax2.set_title("机制全部走这一条通道")
    fig.text(0.0, -0.06,
             "解析恒等式：μ(组织) − μ(培养液) = ∫ λ d(强制谷氨酸外排)，"
             "λ 为谷氨酸的边际价值（线性规划对偶变量）。两个因子都可实测。",
             color=INK2, fontsize=9)
    fig.tight_layout()
    return _save(fig, "d5_cystine.png")


def fig_d5_shadow(d5):
    sp = d5["shadow_prices"]
    order = ["gln_up", "glu_ext", "pc", "gls", "xct_obligate", "gsh_use",
             "glc_up", "atpm"]
    names = {"gln_up": "谷氨酰胺摄取", "glu_ext": "胞外谷氨酸", "pc": "PC 回补",
             "gls": "GLS 容量", "xct_obligate": "强制胱氨酸交换",
             "gsh_use": "氧化负荷", "glc_up": "葡萄糖摄取", "atpm": "维持能耗"}
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(11.0, 3.9),
                                  gridspec_kw=dict(width_ratios=[1.25, 1]))
    y = np.arange(len(order))
    a = [sp["cellline"]["drug"]["shadow"].get(k, 0.0) for k in order]
    b = [sp["tissue"]["drug"]["shadow"].get(k, 0.0) for k in order]
    ax.barh(y + 0.19, a, height=0.36, color=S2, label="培养液 200 µM")
    ax.barh(y - 0.19, b, height=0.36, color=S3, label="组织 45 µM")
    ax.axvline(0, color=BASE, lw=1)
    ax.set_yticks(y); ax.set_yticklabels([names[k] for k in order], fontsize=9)
    ax.invert_yaxis()
    ax.set_xlabel("影子价格（每单位约束的生长变化）")
    ax.set_title("影子价格 = 自带量纲的因素排序（GLS 抑制条件下）")
    ax.legend(loc="lower right", fontsize=9)
    zero = [names[k] for k, va, vb in zip(order, a, b)
            if abs(va) < 1e-9 and abs(vb) < 1e-9]
    ax.set_axisbelow(True)
    ax.annotate("影子价格为 0 ⇒ 此刻不限制生长 ⇒ 测它对决策零信息：\n" + "、".join(zero),
                (0.02, 0.04), xycoords="axes fraction", color=INK2, fontsize=8.5)

    ch = {c["case"]: c for c in sp["decomposition"]["checks"]}["drug"]
    labels = ["实际 Δμ", "路径积分\n∫λ d(外排)", "单项近似\nλ·Δ外排"]
    vals = [ch["dmu_actual"], ch["dmu_path_integral"], ch["dmu_single_term"]]
    cols = [INK2, S1, CRIT]
    ax2.bar(labels, vals, color=cols, width=0.56)
    for i, v in enumerate(vals):
        ax2.annotate(f"{v:.3f}", (i, v), xytext=(0, 4), textcoords="offset points",
                     ha="center", color=INK2, fontsize=9)
    ax2.set_ylabel("μ(组织) − μ(培养液)")
    ax2.set_title("恒等式自检")
    ax2.set_ylim(0, max(vals) * 1.42)
    ax2.set_axisbelow(True)
    sw = ch["regime_switch_cystine_uM"]
    if sw:
        ax2.annotate(f"单项式少了 {abs(ch['residual_single']):.2f}：\n"
                     f"途中瓶颈换了挡（胱氨酸 ≈ {sw[0]:.0f} µM），\n"
                     f"一个常数乘积不再够用",
                     (0.98, 0.985), xycoords="axes fraction", color=CRIT,
                     fontsize=8.5, ha="right", va="top")
    fig.tight_layout()
    return _save(fig, "d5_shadow.png")


def fig_d5_fva(d5):
    f = d5["fva"]
    key = "cellline_drug"
    rows = f[key]["ranges"]
    order = ["gls", "gdh", "pc", "xct", "glu_up", "pdh", "ldh"]
    names = {"gls": "GLS", "gdh": "GDH", "pc": "PC", "xct": "xCT",
             "glu_up": "谷氨酸摄取", "pdh": "PDH", "ldh": "LDH（乳酸）"}
    fig, ax = plt.subplots(figsize=(7.6, 3.7))
    for i, k in enumerate(order):
        r = rows[k]
        det = r["determined"]
        col = S1 if det else S2
        if det:
            ax.plot([r["lo"]], [i], "o", color=col, ms=8)
        else:
            ax.plot([r["lo"], r["hi"]], [i, i], color=col, lw=7, alpha=0.55,
                    solid_capstyle="butt")
            ax.plot([r["lo"], r["hi"]], [i, i], "|", color=col, ms=11)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([names[k] for k in order], fontsize=9)
    ax.invert_yaxis()
    ax.set_axisbelow(True)
    ax.set_xlabel("通量可行区间（固定在最优生长速率下）")
    ax.set_title("通量变异性分析：哪一支示踪才有意义")
    ax.annotate("● 单点 = 通量唯一 ⇒ 示踪能证伪模型", (0.33, 0.80),
                xycoords="axes fraction", color=S1, fontsize=9)
    ax.annotate("▬ 区间 = 同样的生长可由不同分布实现\n  ⇒ 示踪分不出来，别花钱",
                (0.33, 0.58), xycoords="axes fraction", color=S2, fontsize=9)
    fig.tight_layout()
    return _save(fig, "d5_fva.png")


# ---------------------------------------------------------------- D6 --------


def fig_d6_tau(d6):
    h = d6["probability"]["tau_hist"]
    e = np.array(h["edges"]); c = 0.5 * (e[1:] + e[:-1])
    j = np.array(h["jurkat"], float); pr = np.array(h["primary"], float)
    j /= j.sum(); pr /= pr.sum()
    p = d6["probability"]
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(10.8, 3.9),
                                  gridspec_kw=dict(width_ratios=[1.35, 1]))
    w = e[1] - e[0]
    ax.bar(c, j, width=w, color=S2, alpha=0.8, label="Jurkat 报告读数")
    ax.bar(c, pr, width=w, color=S3, alpha=0.65, label="原代（%d 供体均值）"
           % int(round(p["n_donors_nominal"])))
    ax.axvline(p["tau_jurkat_mean"], color=S2, lw=1.6, ls="--")
    ax.axvline(p["tau_primary_mean"], color=S3, lw=1.6, ls="--")
    top = max(j.max(), pr.max())
    ax.set_ylim(0, top * 1.18)
    ax.annotate(f"τ̄ = {p['tau_jurkat_mean']:.2f}", (p["tau_jurkat_mean"], top * 1.05),
                xytext=(-48, 0), textcoords="offset points", color=S2, fontsize=9)
    ax.annotate(f"τ̄ = {p['tau_primary_mean']:.2f}", (p["tau_primary_mean"], top * 1.05),
                xytext=(5, 0), textcoords="offset points", color=S3, fontsize=9)
    ax.axvline(0, color=BASE, lw=1)
    neg = float(j[c < 0].sum())
    ax.annotate(f"τ < 0 的概率 {neg:.2f}：\n报告排序与真值**反向**".replace("**", ""),
                (-0.97, top * 0.72), color=S2, fontsize=8.5)
    ax.set_xlabel("与真值排序的 Kendall τ"); ax.set_ylabel("概率")
    ax.set_title("报告读数的排序几乎不跟真值走")
    ax.legend(loc="upper left", fontsize=9)

    bars = [("选错冠军\nP(不在前三)", p["p_mismatch"], CRIT),
            ("结构性盲区\nP(读成最弱却最强)", p["p_false_inert"], S2)]
    ax2.bar([b[0] for b in bars], [b[1] for b in bars],
            color=[b[2] for b in bars], width=0.52)
    for i, b in enumerate(bars):
        ax2.annotate(f"{b[1]:.3f}", (i, b[1]), xytext=(0, 4),
                     textcoords="offset points", ha="center",
                     color=INK2, fontsize=10, fontweight="bold")
    ax2.set_ylim(0, max(b[1] for b in bars) * 1.45)
    ax2.set_ylabel("概率"); ax2.set_title("两个判据，两件不同的事")
    ax2.tick_params(axis="x", labelsize=9)
    fig.tight_layout()
    return _save(fig, "d6_tau.png")


def fig_d6_ablation(d6):
    cells = d6["ablation"]["cells"]
    rows = ["PTEN 缺陷", "PTEN 完好"]
    cols = ["有超激动类", "无超激动类"]
    M = np.array([[cells[f"{r} / {c}"]["p_mismatch"] for c in cols] for r in rows])
    B = np.array([[cells[f"{r} / {c}"]["p_false_inert"] for c in cols] for r in rows])
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 3.6))
    for ax, M_, title in ((axes[0], M, "P(选错冠军)"),
                          (axes[1], B, "P(结构性盲区)")):
        cmap = mcolors.LinearSegmentedColormap.from_list("b", ["#ffffff", SEQ[5]])
        im = ax.imshow(M_, cmap=cmap, vmin=0, vmax=max(M.max(), B.max()))
        ax.set_xticks([0, 1]); ax.set_xticklabels(cols, fontsize=9)
        ax.set_yticks([0, 1]); ax.set_yticklabels(rows, fontsize=9)
        ax.grid(False)
        for i in range(2):
            for j in range(2):
                v = M_[i, j]
                ax.annotate(f"{v:.3f}", (j, i), ha="center", va="center",
                            fontsize=13, fontweight="bold",
                            color="#ffffff" if v > 0.6 * max(M.max(), B.max()) else INK)
        ax.set_title(title)
    fig.text(0.0, -0.08,
             "结构归因，不是方差归因：关掉哪条机制，问题就没了。"
             "换一株 PTEN 完好的亚株，选错冠军的概率掉 %.1f 倍 —— 而这不花一组实验。"
             % (M[0, 0] / max(M[1, 0], 1e-9)), color=INK2, fontsize=9)
    fig.tight_layout()
    return _save(fig, "d6_ablation.png")


def fig_d6_basal(d6):
    sw = d6["tipping"]["basal_sweep"]
    b = np.array([r["basal_jurkat"] for r in sw])
    pm = np.array([r["p_mismatch"] for r in sw])
    tau = np.array([r["tau_jurkat"] for r in sw])
    t = d6["tipping"]
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(10.6, 3.9))
    ax.plot(b, pm, color=S1, lw=2.2, label="P(选错冠军)")
    ax.plot(b, tau, color=S3, lw=1.8, ls="--", label="Kendall τ")
    ax.axhline(t["flip_threshold"], color=CRIT, lw=1.2, ls=":")
    ax.annotate(f"决策翻转阈值 {t['flip_threshold']:.2f}", (b[0] * 1.1, t["flip_threshold"] + 0.03),
                color=CRIT, fontsize=9)
    if t.get("basal_star"):
        ax.axvline(t["basal_star"], color=CRIT, lw=1.4)
        ax.annotate(f"临界点 {t['basal_star']:.2f}", (t["basal_star"], 0.9),
                    xytext=(5, 0), textcoords="offset points", color=CRIT, fontsize=9)
    ax.axvline(t["nominal_basal"], color=INK2, lw=1.2, ls="--")
    ax.annotate(f"PTEN 缺陷名义值 {t['nominal_basal']:.1f}", (t["nominal_basal"], 0.08),
                xytext=(-10, 0), textcoords="offset points", color=INK2, fontsize=9,
                ha="right")
    ax.set_xscale("log"); ax.xaxis.set_major_formatter(PLAIN)
    ax.set_xlabel("Jurkat 基础 PI3K 张力（相对单位）"); ax.set_ylabel("概率 / τ")
    ax.set_title("基础张力越高，排序越不可信")
    ax.legend(loc="center left", fontsize=9)
    ax.set_ylim(-0.05, 1.0)

    cu = d6["donors"]["curve"]
    n = [r["n_donors"] for r in cu]
    tm = [r["tau_mean"] for r in cu]
    tp = [r["tau_p05"] for r in cu]
    ax2.plot(n, tm, color=S1, lw=2.2, marker="o", ms=4, label="τ 均值")
    ax2.plot(n, tp, color=SEQ[2], lw=1.6, ls="--", label="τ 第 5 百分位")
    dn = d6["donors"]
    ax2.axhline(dn["tau_ceiling"], color=BASE, lw=1.2, ls="-")
    ax2.annotate(f"可达上限 {dn['tau_ceiling']:.2f}\n（由读数噪声定，不是供体数）",
                 (n[0] * 1.05, dn["tau_ceiling"] - 0.015), color=INK2, fontsize=8.5,
                 va="top")
    need = dn["n_donors_for_target"]
    i8 = n.index(8)
    ax2.plot([8], [tm[i8]], "o", color=GOOD, ms=9, zorder=5)
    ax2.annotate(f"8 人 → 上限的 {100 * dn['frac_at_8']:.0f}%", (8, tm[i8]),
                 xytext=(-8, -26), textcoords="offset points", color=GOOD,
                 fontsize=9, ha="right")
    if need:
        ax2.plot([need], [tm[n.index(need)]], "o", color=CRIT, ms=9, zorder=5)
        ax2.annotate(f"{need} 人 → 95%\n多 {need - 8} 人只买到 "
                     f"{tm[n.index(need)] - tm[i8]:+.03f}",
                     (need, tm[n.index(need)]), xytext=(-4, -42),
                     textcoords="offset points", color=CRIT, fontsize=9, ha="right")
    ax2.set_xscale("log"); ax2.xaxis.set_major_formatter(PLAIN)
    ax2.set_xlabel("独立原代供体数"); ax2.set_ylabel("原代排序与真值的 τ")
    ax2.set_title("原代排序：收益递减得很快")
    ax2.legend(loc="lower right", fontsize=9)
    fig.tight_layout()
    fig.text(0.0, -0.05,
             "对比 D4：测一个 1.3 pp 的比例差要 97 个供体，且 93 个是硬下界。"
             "差别不在样本量算法，在问的问题 —— 秩比量便宜。",
             color=INK2, fontsize=9)
    return _save(fig, "d6_basal.png")


# ---------------------------------------------------------------- 标定 ----


def fig_cal_afm(cal: dict) -> None:
    """一次 AFM 读数把决策推到哪一边。整个标定环节最直接可用的一张图。"""
    rows = cal["afm_scan"]
    E = np.array([r["E"] for r in rows], float)
    pm = np.array([r["p"] for r in rows], float)
    gp = np.array([r["gap"] for r in rows], float)
    thr, pstar = cal["afm_threshold_kPa"], cal["p_star"]

    fig, ax = plt.subplots(1, 2, figsize=(11.6, 4.3))

    a = ax[0]
    a.axhspan(pstar, 1.0, color="#fdf0e8", zorder=0)
    a.axhline(pstar, color=S2, lw=1.4, ls="--", zorder=3)
    a.axvline(thr, color=CRIT, lw=1.6, zorder=3)
    a.plot(E, pm, "-o", color=S1, lw=2.2, ms=5, zorder=4)
    a.set_xscale("log")
    _plain_log(a, "x", [0.5, 2, 8, 34, 120, 300])
    a.set_xlabel("AFM 测得的组织基质刚度（kPa）")
    a.set_ylabel("后验 P(失配)")
    a.set_ylim(0, 0.80)
    a.set_xlim(0.38, 820)
    a.set_title("读数决定动作：门槛 %.1f kPa" % thr, loc="left", fontweight="bold")
    a.text(0.62, pstar - 0.028, "阈值 P* = %.2f　以上 → 保留该组" % pstar,
           color=S2, fontsize=8.6, va="top")
    a.text(thr * 1.15, 0.73, "读数在此线右侧\n决策就被数据改变",
           color=CRIT, fontsize=8.6, va="top")
    a.axhline(cal["p_prior"], color=BASE, lw=1.0, ls=":", zorder=2)
    a.text(330, cal["p_prior"], "先验 %.3f\n（不测时）" % cal["p_prior"],
           color=INK2, fontsize=8.2, va="center", ha="left")

    b = ax[1]
    b.axhline(0, color=BASE, lw=1.0, zorder=2)
    b.axhspan(-20, 20, color="#eef4fc", zorder=0)
    b.plot(E, gp, "-o", color=S3, lw=2.2, ms=5, zorder=4)
    b.axvline(thr, color=CRIT, lw=1.6, zorder=3)
    b.set_xscale("log")
    _plain_log(b, "x", [0.5, 2, 8, 34, 120, 300])
    b.set_xlim(0.38, 420)
    b.set_xlabel("AFM 测得的组织基质刚度（kPa）")
    b.set_ylabel("后验落差中位数（百分点）")
    b.set_title("软基质才是风险所在，不是硬基质", loc="left", fontweight="bold")
    b.set_ylim(-46, 26)
    b.text(300, 17, "判据带 ±20 pp", color=S1, fontsize=8.4, ha="right")
    b.text(0.62, -24, "软 → 细胞黏附不上\n抑制率看着比塑料好得多",
           color=INK2, fontsize=8.4, va="top")

    for a_ in ax:
        a_.grid(axis="y", color=GRID, lw=0.8)
        a_.set_axisbelow(True)
    fig.suptitle("D13：十四条里唯一净值为正的那次测量，买到的是什么",
                 x=0.006, ha="left", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(FIGDIR / "cal_afm.png", dpi=170)
    plt.close(fig)


def fig_cal_recovery(cal: dict) -> None:
    """恢复检验：已知真值时，后验收窄多少、真值落不落在里面。"""
    rec = cal["recovery"]["D13"]
    pq, sq = rec["prior_q"], rec["posterior_q"]
    tg = rec["truth_gap_pp"]

    fig, ax = plt.subplots(1, 2, figsize=(11.6, 4.1))

    a = ax[0]
    for y, q, c, lab in ((1.0, pq, BASE, "先验"), (0.55, sq, S1, "后验")):
        a.plot([q[0], q[4]], [y, y], color=c, lw=9, solid_capstyle="butt",
               zorder=3)
        a.plot([q[1], q[3]], [y, y], color=c, lw=16, solid_capstyle="butt",
               alpha=0.55, zorder=4)
        a.plot([q[2]], [y], "o", color="#ffffff", mec=c, mew=2, ms=9, zorder=5)
        a.text(q[0] - 3, y, lab, ha="right", va="center", fontsize=10,
               color=INK, fontweight="bold")
    a.axvline(tg, color=CRIT, lw=1.8, zorder=6)
    a.text(tg, 1.33, "真值 %.1f pp" % tg, color=CRIT, fontsize=9,
           ha="center", fontweight="bold")
    a.axvspan(-20, 20, color="#eef4fc", zorder=0)
    a.set_ylim(0.2, 1.45)
    a.set_yticks([])
    a.set_xlabel("相对抑制率落差（百分点）")
    a.set_title("后验区间收窄 %.0f%%，真值在里面" % (100 * rec["shrink"]),
                loc="left", fontweight="bold")
    a.grid(axis="x", color=GRID, lw=0.8)
    a.set_axisbelow(True)

    b = ax[1]
    ks = rec["top_shrink_keys"][:7]
    y = np.arange(len(ks))[::-1]
    sh = [100 * rec["shrink_by_param"][k] for k in ks]
    cols = [S1 if rec["covered"][k] else S2 for k in ks]
    b.barh(y, sh, color=cols, height=0.62, zorder=3)
    for yy, v, k in zip(y, sh, ks):
        b.text(v + 1.2, yy, "%.0f%%" % v, va="center", fontsize=8.8, color=INK2)
    b.set_yticks(y)
    b.set_yticklabels([rec["labels"].get(k, k) for k in ks], fontsize=9)
    b.set_xlabel("后验区间相对先验收窄（%）")
    b.set_xlim(0, max(sh) * 1.22)
    b.set_title("橙色 = 真值落在后验 90% 区间外", loc="left",
                fontweight="bold")
    b.grid(axis="x", color=GRID, lw=0.8)
    b.set_axisbelow(True)

    fig.suptitle("标定管线自检：模型自造真值 → 加真实量级噪声 → 能不能找回来",
                 x=0.006, ha="left", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(FIGDIR / "cal_recovery.png", dpi=170)
    plt.close(fig)


def fig_cal_ess(cal: dict) -> None:
    """为什么必须用 SMC：朴素重加权在高维下的 ESS 塌缩。"""
    e = cal["ess_demo"]
    fig, ax = plt.subplots(1, 2, figsize=(11.6, 4.1))

    a = ax[0]
    k = np.array(e["n_obs"], float)
    a.semilogy(k, e["ess_is"], "-o", color=S2, lw=2.2, ms=6, zorder=4,
               label="朴素重要性重加权")
    a.semilogy(k, e["ess_smc"], "-o", color=S1, lw=2.2, ms=6, zorder=4,
               label="退火 SMC")
    a.axhline(30, color=CRIT, lw=1.3, ls="--", zorder=3)
    a.text(k[-1], 40, "ESS < 30：后验不可用，应当改模型而不是报告后验",
           color=CRIT, fontsize=8.6, ha="right")
    a.set_xlabel("同时使用的观测条数")
    a.set_ylabel("有效样本量 ESS")
    a.set_xticks(k)
    a.legend(frameon=False, fontsize=9, loc="lower left")
    a.set_title("观测越多，朴素重加权塌得越快", loc="left", fontweight="bold")
    a.grid(axis="y", color=GRID, lw=0.8)
    a.set_axisbelow(True)

    b = ax[1]
    st = cal["recovery"]["D13"]["stages"]
    phi = [0.0] + [s["phi"] for s in st]
    ess = [cal["recovery"]["D13"]["n_particles"]] + [s["ess"] for s in st]
    b.plot(phi, ess, "-o", color=S1, lw=2.2, ms=6, zorder=4)
    b.axhline(0.5 * cal["recovery"]["D13"]["n_particles"], color=S3, lw=1.3,
              ls="--", zorder=3)
    b.text(0.02, 0.5 * cal["recovery"]["D13"]["n_particles"] * 1.04,
           "ESS 目标线（步长就是为了守住它）", color=S3, fontsize=8.6)
    b.set_xlabel("退火进度 φ（0 = 先验，1 = 完整似然）")
    b.set_ylabel("该阶段的 ESS")
    b.set_xlim(-0.02, 1.02)
    b.set_title("SMC 每一步自适应选步长，ESS 不塌", loc="left",
                fontweight="bold")
    b.grid(axis="y", color=GRID, lw=0.8)
    b.set_axisbelow(True)

    fig.suptitle("ESS 是标定里最重要的那个数：它小，就说明先验和数据不相容",
                 x=0.006, ha="left", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(FIGDIR / "cal_ess.png", dpi=170)
    plt.close(fig)


def main():
    load = lambda n: json.loads((RESULTS / f"{n}.json").read_text())
    d1, d2, d3, d4 = load("d1"), load("d2"), load("d3"), load("d4")
    d5, d6 = load("d5"), load("d6")
    d7, d8 = load("d7"), load("d8")
    d9, d10 = load("d9"), load("d10")
    d11, d12 = load("d11"), load("d12")
    d13, d14 = load("d13"), load("d14")
    calf = RESULTS / "calibration.json"
    cal = json.loads(calf.read_text()) if calf.exists() else None
    print("figures:")
    fig_d1_gap(d1); fig_d1_ranking(d1); fig_d1_boundary(d1)
    fig_d1_time(d1); fig_d1_backtest(d1)
    fig_d2_rho(d2); fig_d2_cascade(d2); fig_d2_gate(d2); fig_d2_ranking(d2)
    fig_d3_perk(d3); fig_d3_ranking(d3); fig_d3_tipping(d3); fig_d3_arms(d3)
    fig_d4_criterion(d4); fig_d4_window(d4); fig_d4_power(d4)
    fig_d4_backtest(d4)
    fig_d5_cystine(d5); fig_d5_shadow(d5); fig_d5_fva(d5)
    fig_d6_tau(d6); fig_d6_ablation(d6); fig_d6_basal(d6)
    fig_d7_averaging(d7); fig_d7_profiles(d7); fig_d7_backtest(d7)
    fig_d8_nonident(d8); fig_d8_rules(d8); fig_d8_schedule(d8)
    fig_d9_hysteresis(d9); fig_d9_spike(d9); fig_d9_decision(d9)
    fig_d10_matched(d10); fig_d10_sampling(d10); fig_d10_population(d10)
    fig_d11_direction(d11); fig_d11_arms(d11)
    fig_d12_decompose(d12); fig_d12_arms(d12)
    fig_d13_sign(d13); fig_d13_memory(d13)
    fig_d14_null(d14); fig_d14_power(d14)
    if cal:
        fig_cal_afm(cal); fig_cal_recovery(cal); fig_cal_ess(cal)
    else:
        print("  （无 results/calibration.json，跳过三张标定图）")


# ---------------------------------------------------------------- D7 --------


def fig_d7_averaging(d7):
    """这一条的头条：同一个实验，整球读数与核心读数给出相反的结论。"""
    p, t = d7["probability"], d7["tipping"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.5))

    qs = p["quantile_levels"]
    ax1.plot(qs, p["gap_bulk_quantiles"], "o-", color=S1, lw=2.4, ms=7,
             label="整球平均读数")
    ax1.plot(qs, p["gap_core_quantiles"], "s--", color=S2, lw=2.4, ms=7,
             label="核心（内层 30% 半径）")
    ax1.axhline(p["delta_star"], color=CRIT, ls=":", lw=1.6)
    ax1.annotate(f"判据 {p['delta_star']:.0f} pp", (qs[0], p["delta_star"]),
                 xytext=(2, 6), textcoords="offset points", color=CRIT, fontsize=9)
    ax1.set_xlabel("先验分位数 (%)"); ax1.set_ylabel("相对抑制率落差 (pp)")
    ax1.set_title("整球平均把失配藏了起来")
    ax1.legend(loc="upper left", fontsize=9)
    ax1.annotate(f"P(整球判失配) = {p['p_mismatch_bulk']:.3f}\n"
                 f"P(核心判失配) = {p['p_mismatch_core']:.3f}\n"
                 f"P(整球说没事 / 核心说失配) = {p['p_bulk_says_fine_core_says_mismatch']:.3f}",
                 (0.04, 0.72), xycoords="axes fraction", ha="left", va="top",
                 color=INK2, fontsize=9.5)

    c = t["R_curve"]
    R = [x["R_um"] for x in c]
    ax2.plot(R, [x["gap_bulk_pp"] for x in c], color=S1, lw=2.4, label="整球平均")
    ax2.plot(R, [x["gap_core_pp"] for x in c], color=S2, lw=2.4, ls="--", label="核心")
    ax2.axhline(p["delta_star"], color=CRIT, ls=":", lw=1.4)
    for key, col, lab in ((t["R_star_core"], S2, "核心"),
                          (t["R_star_bulk"], S1, "整球")):
        if key:
            ax2.axvline(key, color=col, ls="-", lw=1.2, alpha=0.6)
            ax2.annotate(f"R*({lab})\n{key:.0f} µm", (key, 99),
                         xytext=(4, 0), textcoords="offset points",
                         color=col, fontsize=8.5, va="top")
    ax2.axvline(t["R_nominal"], color=INK2, ls="--", lw=1.2)
    ax2.annotate(f"名义 {t['R_nominal']:.0f} µm", (t["R_nominal"], 2),
                 xytext=(-4, 0), textcoords="offset points", color=INK2,
                 fontsize=8.5, ha="right", va="bottom")
    ax2.set_xlabel("肿瘤球半径 (µm)"); ax2.set_ylabel("落差 (pp)")
    ax2.set_ylim(0, 100)
    ax2.set_title("球多大才看得见失配 —— 而球多大是你定的")
    ax2.legend(loc="upper left", fontsize=9)
    fig.tight_layout()
    fig.text(0.0, -0.045,
             f"球小于 R*(整球) = {t['R_star_bulk']:.0f} µm 时，整球活力读数在原理上就"
             f"看不见这条失配：不是重复次数不够，是读数本身被体积权重稀释了。",
             color=INK2, fontsize=9)
    return _save(fig, "d7_averaging.png")


def fig_d7_profiles(d7):
    """球内剖面 + 失配来源拆分。"""
    import numpy as _np
    from . import model_spatial as _MS
    nom = d7["nominal"]
    R = nom["R_spheroid"]
    pr = _MS.profile(nom, R, d7["decision"]["T_readout_h"], 241)
    dc = d7["decomposition"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.5),
                                   gridspec_kw={"width_ratios": [1.25, 1]})
    r = pr["r"]
    ax1.plot(r, pr["O2"] / nom["O2_surface"], color=S3, lw=2.4, label="氧")
    ax1.plot(r, pr["drug"] / nom["drug_surface"], color=S1, lw=2.4, label="药物（总）")
    ax1.plot(r, pr["free"] / (nom["drug_surface"] * pr["free"][-1]
                              / max(pr["drug"][-1], 1e-12)),
             color=S1, lw=2.0, ls="--", label="可进入细胞的游离药")
    ax1.plot(r, pr["cyc"], color=S2, lw=2.4, label="增殖分数（S 期可杀性）")
    ax1.axvspan(0, 0.3 * R, color=S2, alpha=0.07)
    ax1.annotate("核心", (0.15 * R, 1.03), color=S2, fontsize=9, ha="center")
    ax1.set_xlabel("离球心距离 (µm)"); ax1.set_ylabel("相对表面值")
    ax1.set_ylim(0, 1.08)
    ax1.set_title(f"球内剖面（R = {R:.0f} µm）")
    ax1.legend(loc="lower right", fontsize=8.5)

    q = dc["nominal"]
    labs = ["药进不去\n（渗透）", "细胞不分裂\n（低氧静息）", "两者的交互"]
    vals = [q["gap_penetration_pp"], q["gap_quiescence_pp"], q["interaction_pp"]]
    cols = [S1, S2, BASE]
    b = ax2.bar(labs, vals, color=cols, width=0.62)
    ax2.bar_label(b, fmt="%.1f pp", padding=3, color=INK, fontsize=10)
    ax2.set_ylabel("对落差的贡献 (pp)")
    ax2.set_ylim(0, max(vals) * 1.52)
    ax2.set_axisbelow(True)
    ax2.set_title("两个原因，相反的补救")
    ax2.annotate(f"先验均值份额：渗透 {100 * dc['mean_share_penetration']:.0f}% / "
                 f"静息 {100 * dc['mean_share_quiescence']:.0f}%\n"
                 f"真失配样本里渗透占优的比例 "
                 f"{dc['frac_penetration_dominant_given_mismatch']:.2f}\n\n"
                 f"渗透占优 → 改递送\n静息占优 → 换药物类别，改递送没用",
                 (0.5, 0.97), xycoords="axes fraction", ha="center", va="top",
                 color=INK2, fontsize=9)
    fig.tight_layout()
    return _save(fig, "d7_profiles.png")


def fig_d7_backtest(d7):
    b, rk = d7["backtest"], d7["ranking"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 4.6),
                                   gridspec_kw={"width_ratios": [1.15, 1]})
    ms = b["methods"]
    order = ["random", "bulk_viability", "model_design", "rule_R",
             "model_measured", "rule_thiele", "model_calibrated", "oracle"]
    order = [k for k in order if k in ms]
    labs = [ms[k]["label"] for k in order]
    vals = [ms[k]["norm_recall"] for k in order]
    cols = []
    for k in order:
        cols.append(GOOD if k == "rule_thiele" else
                    BASE if k in ("random", "oracle") else
                    S2 if k == "bulk_viability" else S1)
    bars = ax1.barh(range(len(order)), vals, color=cols, height=0.66)
    ax1.set_yticks(range(len(order)))
    ax1.set_yticklabels(labs, fontsize=9)
    ax1.invert_yaxis()
    ax1.bar_label(bars, fmt="%+.3f", padding=3, color=INK, fontsize=9)
    ax1.set_xlabel("归一化召回（0 = 随机，1 = 全知）")
    ax1.set_xlim(-0.05, 1.18)
    ax1.set_axisbelow(True)
    ax1.set_title("同预算回测：一个无量纲数就够了")
    ax1.annotate("只用可实测量时，Thiele 模数 φ = R·√(k/D)\n"
                 "比整套模型还准 —— 把三个数捏成一个群",
                 (0.98, 0.97), xycoords="axes fraction", ha="right", va="top",
                 color=GOOD, fontsize=9)

    rows = [r for r in rk["rows"]][:8]
    y = range(len(rows))
    ax2.barh(y, [r["ST_decision"] for r in rows], color=SEQ[3], height=0.42,
             label="ST（判定）")
    ax2.barh([v + 0.44 for v in y], [r["S1_decision"] for r in rows],
             color=SEQ[1], height=0.42, label="S1（判定）")
    ax2.set_yticks([v + 0.22 for v in y])
    ax2.set_yticklabels([r["label"] for r in rows], fontsize=9)
    ax2.invert_yaxis()
    ax2.set_xlabel("Sobol 指数（对二值判定）")
    ax2.set_axisbelow(True)
    ax2.set_title("因素排序")
    ax2.legend(loc="lower right", fontsize=9)
    pos = [r for r in rk["rows"] if r["net_groups"] > 0]
    ax2.annotate("留一净价值为正的只有："
                 + ("、".join(r["label"] for r in pos) if pos else "无")
                 + "\n—— 而它是设计量，你不用测，你定",
                 (0.98, 0.03), xycoords="axes fraction", ha="right", va="bottom",
                 color=GOOD, fontsize=9)
    fig.tight_layout()
    return _save(fig, "d7_backtest.png")


# ---------------------------------------------------------------- D8 --------


def fig_d8_nonident(d8):
    """均值相同、方差差五个数量级。"""
    import numpy as _np
    from . import model_clonal as _MC
    ni = d8["nonidentifiability"]
    rng = _np.random.default_rng(7)
    g, n0 = d8["fluctuation_design"]["generations"], d8["fluctuation_design"]["n0"]
    f = d8["nominal"]["f_star_tissue"]
    a = _MC.resistant_counts("pre", f, g, n0, 4000, rng)
    b = _MC.resistant_counts("ind", f, g, n0, 4000, rng)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.5))
    lo = max(min(a[a > 0].min(), b.min()) * 0.5, 1.0)
    bins = _np.geomspace(lo, max(a.max(), b.max()) * 1.2, 46)
    ax1.hist(b, bins=bins, color=S1, alpha=0.75, label="诱导 / 可逆（二项）")
    ax1.hist(a, bins=bins, color=S2, alpha=0.65, label="预存且可遗传（LD）")
    ax1.axvline(ni["target_mean"], color=CRIT, lw=1.8)
    ax1.annotate(f"两者均值相同 = {ni['target_mean']:.0f}\n（数值上只差 "
                 f"{100 * ni['mean_relative_difference']:.1f}%）",
                 (ni["target_mean"], ax1.get_ylim()[1] * 0.92),
                 xytext=(8, 0), textcoords="offset points",
                 color=CRIT, fontsize=9.5, va="top")
    ax1.set_xscale("log"); ax1.xaxis.set_major_formatter(PLAIN)
    ax1.set_xlabel("单个培养皿里的耐受细胞数"); ax1.set_ylabel("培养皿数")
    ax1.set_title("同一个均值，两种完全不同的分布")
    ax1.legend(loc="upper left", fontsize=9)

    fl = d8["fluctuation"]
    n = [r["n_cultures"] for r in fl["curve"]]
    ax2.plot(n, [r["power"] for r in fl["curve"]], "o-", color=S3, lw=2.6, ms=7,
             label="方差检验（VMR）")
    ax2.plot(n, [r["power_mean_test"] for r in fl["curve"]], "s--", color=S2,
             lw=2.2, ms=6, label="均值检验（同样预算）")
    ax2.axhline(0.8, color=CRIT, ls=":", lw=1.4)
    ax2.annotate("功效 0.8", (n[-1], 0.8), xytext=(-2, 5),
                 textcoords="offset points", color=CRIT, fontsize=9, ha="right")
    need = fl["n_cultures_for_power_80"]
    if need:
        ax2.plot([need], [next(r["power"] for r in fl["curve"]
                               if r["n_cultures"] == need)],
                 "o", color=GOOD, ms=11, zorder=5)
        ax2.annotate(f"{need} 个平行培养就够", (need, 0.85),
                     xytext=(14, 12), textcoords="offset points",
                     color=GOOD, fontsize=10)
    ax2.set_xscale("log"); _plain_log(ax2, ticks=n)
    ax2.set_xlabel("平行独立培养的个数"); ax2.set_ylabel("区分两个假说的功效")
    ax2.set_ylim(0, 1.05)
    ax2.set_title("方差能分开，均值永远分不开")
    ax2.legend(loc="center right", fontsize=9)
    fig.tight_layout()
    lo = min(r["power_mean_test"] for r in fl["curve"])
    hi = max(r["power_mean_test"] for r in fl["curve"])
    fig.text(0.0, -0.05,
             f"均值检验的功效始终在 {lo:.2f}–{hi:.2f} 之间爬行，从不接近 0.8："
             f"两个假说的均值按构造相同，它那点微弱上升只来自 LD 分布的右偏，"
             f"不是真的在分辨机制。加平行培养救不了这个统计量 —— 要换统计量。",
             color=INK2, fontsize=9)
    return _save(fig, "d8_nonident.png")


def fig_d8_rules(d8):
    """传代丢失的标度规则 + 撤药弛豫。"""
    L, w = d8["loss_rule"], d8["washout"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.5))

    x = [c["carried_per_passage"] for c in L["collapse"]]
    for i, (bn, col) in enumerate(zip(("1e4", "1e5", "1e6"), (SEQ[1], SEQ[3], SEQ[5]))):
        ax1.plot(x, [100 * c["loss_by_bottleneck"][bn] for c in L["collapse"]],
                 "o-", color=col, lw=2.2, ms=7, label=f"瓶颈 {bn} 细胞")
    ax1.set_xscale("log"); _plain_log(ax1, ticks=x)
    ax1.set_xlabel("每次分种带过去的耐受细胞数 = 瓶颈 × f*")
    ax1.set_ylabel("传 30 代后整个丢掉的概率 (%)")
    ax1.set_title("三条曲线重合 —— 只有乘积要紧")
    ax1.legend(loc="upper right", fontsize=9)
    safe = L["carried_for_1pct_loss_30_passages"]
    if safe:
        ax1.axvline(safe, color=GOOD, lw=1.6)
        ax1.annotate(f"带 {safe:.0f} 个 → 丢失 <1%", (safe, 95),
                     xytext=(-8, 0), textcoords="offset points", color=GOOD,
                     fontsize=9.5, ha="right", va="top")
    ax1.annotate(f"瓶颈跨 100 倍，三条曲线最大只差 "
                 f"{100 * L['max_spread_across_bottlenecks']:.1f} 个百分点",
                 (0.03, 0.10), xycoords="axes fraction", color=INK2, fontsize=9)

    t = [r["t_h"] for r in w["curve"]]
    ax2.plot(t, [r["rev_rel"] for r in w["curve"]], "o-", color=S1, lw=2.4, ms=6,
             label="可逆耐受（会退回去）")
    ax2.plot(t, [r["pre_rel"] for r in w["curve"]], "s--", color=S2, lw=2.4, ms=6,
             label="可遗传耐受（不退）")
    t2 = w["time_for_fold"]["2.0"]
    ax2.axvline(t2, color=CRIT, ls=":", lw=1.5)
    ax2.annotate(f"差 2 倍需撤药 {t2:.0f} h", (t2, 0.95),
                 xytext=(6, 0), textcoords="offset points", color=CRIT, fontsize=9)
    ax2.set_xlabel("撤药时长 (h)"); ax2.set_ylabel("耐受比例（相对给药前）")
    ax2.set_ylim(0, 1.08)
    ax2.set_title("撤药再攻击：分开「可逆」与「可遗传」")
    ax2.legend(loc="upper right", fontsize=9)
    q = w["washout_h_for_2x_quantiles"]
    ax2.annotate(f"但 k_off 先验跨三个数量级：\n所需撤药时长 5–95% 为 "
                 f"{q[0]:.0f}–{q[-1]:.0f} h\n⇒ 先做一条弛豫曲线再定正式时长",
                 (0.97, 0.40), xycoords="axes fraction", ha="right", va="top",
                 color=INK2, fontsize=9)
    fig.tight_layout()
    fig.text(0.0, -0.05, L["bench_translation"], color=INK2, fontsize=9)
    return _save(fig, "d8_rules.png")


def fig_d8_schedule(d8):
    """w 什么时候才值得测。"""
    s, p = d8["schedule"], d8["probability"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.5))

    hf = [r["holiday_frac"] for r in s["by_holiday"]]
    ax1.plot(hf, [r["ttp_w0"] for r in s["by_holiday"]], "o-", color=S1, lw=2.4,
             ms=6, label="w = 0（全是可逆耐受）")
    ax1.plot(hf, [r["ttp_w1"] for r in s["by_holiday"]], "s--", color=S2, lw=2.4,
             ms=6, label="w = 1（全是可遗传耐受）")
    ax1.set_xlabel("药物假期占周期的比例（0 = 连续给药）")
    ax1.set_ylabel("复长时间 TTP (h)")
    ax1.set_title("假期越长，两种耐受才越分得开")
    ax1.legend(loc="center left", fontsize=9)
    ax1.margins(y=0.14)
    ax1.annotate(f"连续给药处（x = 0）两条线重合，倍差恰好 "
                 f"{s['continuous_fold']:.3f}：\n可逆态没机会回复 ⇒ 与可遗传态"
                 f"动力学上等价 ⇒ 这时测 w 是浪费。\n"
                 f"但纵轴只跨 {min(r['ttp_w1'] for r in s['by_holiday']):.0f}–"
                 f"{max(r['ttp_w0'] for r in s['by_holiday']):.0f} h —— "
                 f"名义参数下这是个 {100 * (s['max_fold'] - 1):.0f}% 的效应。",
                 (0.03, 0.97), xycoords="axes fraction", va="top",
                 color=INK2, fontsize=8.5)

    k = [r["k_off"] for r in s["by_k_off"]]
    f0 = [r["ttp_w0"] if _finite(r["ttp_w0"]) else _np_nan() for r in s["by_k_off"]]
    ax2.plot(k, f0, "o-", color=S1, lw=2.4, ms=6, label="w = 0（可逆）")
    ax2.plot(k, [r["ttp_w1"] for r in s["by_k_off"]], "s--", color=S2, lw=2.4,
             ms=6, label="w = 1（可遗传）")
    ax2.set_xscale("log")
    _plain_log(ax2, ticks=[0.0005, 0.001, 0.005, 0.01, 0.05, 0.1, 0.2])
    ax2.set_xlim(min(k) * 0.85, max(k) * 1.2)
    ax2.set_xlabel("可逆耐受的回复速率 k_off (1/h)")
    ax2.set_ylabel("复长时间 TTP (h)")
    ax2.set_title("留了假期之后，w 才开始决定结果")
    ax2.legend(loc="upper left", fontsize=9)
    kno = s.get("k_off_no_progression")
    if kno:
        ax2.axvline(kno, color=GOOD, lw=1.6)
        ax2.annotate(f"k_off > {kno:.2f}/h（半衰期 < "
                     f"{s['half_life_no_progression_h']:.0f} h）：\n"
                     "可逆耐受 + 假期 ⇒ 根本不复长\n同样方案对可遗传耐受毫无用处",
                     (kno, ax2.get_ylim()[0] * 1.04), xytext=(-10, 0),
                     textcoords="offset points", color=GOOD, fontsize=9,
                     ha="right", va="bottom")
    fig.tight_layout()
    fig.text(0.0, -0.05,
             f"所以「该不该花钱测 w」取决于你打算用哪种给药方案。"
             f"消融也印证了这一点：把 w 的不确定性关掉，失配概率从 "
             f"{p['p_mismatch']:.3f} 变成 {p['p_with_w_off']:.3f}（纹丝不动）；"
             f"把传代漂移关掉，它直接归零。",
             color=INK2, fontsize=9)
    return _save(fig, "d8_schedule.png")


def _finite(v):
    return v is not None and np.isfinite(v)


def _np_nan():
    return float("nan")


if __name__ == "__main__":
    main()


# ---------------------------------------------------------------- D9 --------


def fig_d9_hysteresis(d9):
    """这一条的头条：同样的血清浓度，两种历史给出两个答案。"""
    s = d9["serum_scan"]
    S = np.array(s["S"])
    up, dn = np.array(s["frac_up"]) * 100, np.array(s["frac_down"]) * 100
    gap = np.array(s["gap_pp"])
    dstar = d9["probability"]["delta_star_pp"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.5))

    ax1.fill_between([s["S_off"], s["S_on"]], 0, 100, color=SEQ[0], alpha=0.55,
                     linewidth=0, zorder=0)
    ax1.plot(S, up, "-", color=S1, lw=2.6, label="历史：血清由低往高加")
    ax1.plot(S, dn, "--", color=S2, lw=2.6, label="历史：血清由高往低撤")
    ax1.set_xscale("log")
    _plain_log(ax1, "x", [0.003, 0.03, 0.3, 3, 30])
    ax1.set_xlabel("终点血清浓度  [%]")
    ax1.set_ylabel("E2F 阳性细胞比例  [%]")
    ax1.set_title("同一个血清浓度，两种历史")
    ax1.set_ylim(-3, 103)
    ax1.annotate(f"名义细胞的双稳窗口\n{s['S_off']:.2f} – {s['S_on']:.2f}%",
                 (float(np.sqrt(s["S_off"] * s["S_on"])), 64),
                 ha="center", va="center", color=INK2, fontsize=8.5)
    z = s.get("frac_positive_at_zero_serum")
    if z:
        ax1.annotate(f"撤到几乎无血清，仍有 {100 * z:.0f}% 阳性 ——\n"
                     "反馈够强的细胞关不掉了",
                     (0.0035, 100 * z), xytext=(4, 16),
                     textcoords="offset points", color=S2, fontsize=8.5)
    ax1.legend(loc="upper left", fontsize=9)

    ax2.plot(S, gap, "-", color=S1, lw=2.6)
    ax2.axhline(dstar, color=CRIT, lw=1.8, ls=":")
    ax2.annotate(f"判据 {dstar:.0f} pp", (S[0], dstar), xytext=(4, 5),
                 textcoords="offset points", color=CRIT, fontsize=9)
    if s.get("window_lo") and np.isfinite(s["window_lo"]):
        ax2.axvspan(s["window_lo"], s["window_hi"], color="#ffe3d2",
                    linewidth=0, zorder=0)
        if s.get("window_left_censored"):
            ax2.annotate(f"信息区是单侧的：\nS < {s['window_hi']:.2f}% 全在判据之上",
                         (0.03, 0.72), xycoords="axes fraction", ha="left",
                         color=S2, fontsize=9)
    for x in s["uniform_S"]:
        ax2.plot([x], [-3.5], marker="v", color=BASE, ms=7, clip_on=False)
    for x in s["focused_S"]:
        ax2.plot([x], [-9], marker="v", color=S3, ms=7, clip_on=False)
    ax2.annotate(f"均匀布 8 点 → {s['uniform_n_informative']} 点有信息",
                 (0.99, 0.34), xycoords="axes fraction", ha="right",
                 color=INK2, fontsize=9)
    ax2.annotate(f"集中布 8 点 → {s['focused_n_informative']} 点有信息",
                 (0.99, 0.26), xycoords="axes fraction", ha="right",
                 color=S3, fontsize=9)
    ax2.set_xscale("log")
    _plain_log(ax2, "x", [0.003, 0.03, 0.3, 3, 30])
    ax2.set_xlabel("终点血清浓度  [%]")
    ax2.set_ylabel("两种历史的 E2F 阳性比例差  [百分点]")
    ax2.set_title("采样点该放哪")
    ax2.set_ylim(-10, max(gap) * 1.12)
    fig.text(0.0, -0.10,
             "参数完全相同、当前刺激完全相同，结果仍然不同 —— 差别只在走过来的路。\n"
             "原表写「采样集中在预测跳变区」。在这套先验下要修正一句：多数细胞的开关是\n"
             "不可逆的（撤到零血清也关不掉），所以信息区不是一条窄带，而是单侧的 ——\n"
             "规则是「别把血清加到 S_on 以上」，不是「挤在某个窄带附近」。",
             color=INK2, fontsize=9)
    fig.tight_layout()
    return _save(fig, "d9_hysteresis.png")


def fig_d9_spike(d9):
    """血清尖峰的不可逆性，以及它为什么由时长而非浓度决定。"""
    sp = d9["spike"]
    rows = [r for r in sp["rows"] if r["duration_h"] is not None]
    x = np.array([r["spike_pct"] for r in rows])
    y = np.array([r["duration_h"] for r in rows])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.3))

    ax1.plot(x, y, "o-", color=S2, lw=2.6, ms=8)
    ax1.axvline(sp["S_on"], color=CRIT, lw=1.6, ls=":")
    ax1.annotate(f"开关阈值 S_on = {sp['S_on']:.2f}%", (sp["S_on"], max(y) * 0.95),
                 xytext=(6, 0), textcoords="offset points", color=CRIT,
                 fontsize=9)
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    _plain_log(ax1, "x", [2.5, 5, 10, 20])
    _plain_log(ax1, "y", [5, 10, 20, 40])
    ax1.set_xlabel("尖峰血清浓度  [%]")
    ax1.set_ylabel("永久翻上去所需的暴露时长  [h]")
    ax1.set_title("一次换液就够：短暂越过阈值即不可逆")
    if sp.get("saturation"):
        ss = sp["saturation"]
        ax1.annotate(f"血清加 {ss['serum_fold']:.0f} 倍，\n所需时长只缩短 "
                     f"{ss['duration_fold']:.1f} 倍\n⇒ 风险由暴露时长决定，不由浓度决定",
                     (0.97, 0.80), xycoords="axes fraction", ha="right",
                     va="top", color=INK, fontsize=9.5)

    rr = d9["selfcheck"]["ramp_rate_irrelevant"]["rows"]
    ramps = [r["ramp_h"] for r in rr]
    keep = [1 if r["history_preserved"] else 0 for r in rr]
    ax2.bar(range(len(ramps)), keep, color=GOOD, width=0.62, linewidth=0)
    ax2.set_xticks(range(len(ramps)))
    ax2.set_xticklabels([("阶跃" if r == 0 else f"{r:g} h") for r in ramps])
    ax2.set_ylim(0, 1.42)
    ax2.set_yticks([0, 1])
    ax2.set_yticklabels(["历史被抹掉", "历史有效"])
    ax2.set_xlabel("把血清调进窗口所用的时间（坡度）")
    ax2.set_title("反直觉：调得多快都没关系")
    ax2.annotate("单调地调进窗口 —— 无论阶跃还是 600 h 慢坡 ——\n"
                 "低态细胞都老实待在低态。\n"
                 "危险的不是「调得快」，是「中途冲出去过」。",
                 (0.5, 1.33), xycoords="axes fraction", ha="center", va="top",
                 color=INK2, fontsize=9)
    ax2.grid(axis="x", visible=False)
    fig.tight_layout()
    return _save(fig, "d9_spike.png")


def fig_d9_decision(d9):
    """这一条的决策结论：留一组对照，别去测。"""
    R = d9["ranking"]
    rows = R["rows"][:8]
    lab = [r["label"] for r in rows][::-1]
    ev = [r["evppi_groups"] for r in rows][::-1]
    cost = [r["cost_groups"] for r in rows][::-1]
    y = np.arange(len(lab))

    fig, ax = plt.subplots(figsize=(8.8, 4.8))
    ax.barh(y + 0.2, ev, height=0.38, color=S1, linewidth=0, label="留一价值 EVPPI")
    ax.barh(y - 0.2, cost, height=0.38, color=BASE, linewidth=0, label="测量代价")
    ax.set_yticks(y)
    ax.set_yticklabels(lab, fontsize=9)
    ax.axvline(R["evpi_groups"], color=CRIT, lw=2)
    ax.annotate(f"EVPI 天花板 = {R['evpi_groups']:.2f} 组\n（任何测量的价值上限）",
                (R["evpi_groups"], len(lab) - 0.5), xytext=(6, 0),
                textcoords="offset points", color=CRIT, fontsize=9, va="top")
    ax.set_xlabel("组数")
    ax.set_title("每一项测量的代价都高于它的价值")
    ax.legend(loc="lower right", fontsize=9)
    ax.grid(axis="y", visible=False)
    fig.text(0.0, -0.07,
             f"先验失配概率 {R['p_prior']:.2f} 高于翻转阈值 {R['p_star']:.2f}，所以先验下最优动作\n"
             f"已经是把两种历史各做一组（{d9['decision']['cost_keep_arm']:.0f} 组）。失配不源于参数未知，\n"
             "而源于历史未记录 —— 只能靠设计消除，测量买不到。",
             color=INK2, fontsize=9)
    fig.tight_layout()
    return _save(fig, "d9_decision.png")


# ---------------------------------------------------------------- D10 -------


def fig_d10_matched(d10):
    """同 AUC、不同波形：常规读数在构造上就分不开。"""
    dec = d10["decoder"]
    sc = d10["selfcheck"]["matched_auc"]
    sn = dec["scenarios"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.5),
                                   gridspec_kw={"width_ratios": [1.3, 1]})
    names = ["脉冲（组织）", "持续（细胞系）"]
    keys = ["pulsatile", "sustained"]
    xs = np.arange(2)
    ax1.bar(xs - 0.21, [sn[k]["P_mean"] for k in keys], width=0.4,
            color=SEQ[2], linewidth=0, label="p53 时间均值（= AUC / 时长）")
    ax1.bar(xs + 0.21, [sn[k]["hill_mean"] for k in keys], width=0.4,
            color=S2, linewidth=0, label="解码器输出的时间均值")
    for i, k in enumerate(keys):
        ax1.annotate(f"{sn[k]['P_mean']:.3f}", (i - 0.21, sn[k]["P_mean"]),
                     ha="center", va="bottom", fontsize=9, color=INK)
        ax1.annotate(f"{sn[k]['hill_mean']:.3f}", (i + 0.21, sn[k]["hill_mean"]),
                     ha="center", va="bottom", fontsize=9, color=S2)
    ax1.set_xticks(xs)
    ax1.set_xticklabels(names)
    ax1.set_ylim(0, 0.88)
    ax1.set_title("p53 的量一模一样，下游收到的却不一样")
    ax1.legend(loc="upper left", fontsize=9)
    ax1.annotate(f"两条轨迹的 p53 累积量相对差 {sc['rel_diff']:.0e}\n"
                 "按构造相同，不是拟合出来的",
                 (0.5, 0.56), xycoords="axes fraction", ha="center",
                 color=INK2, fontsize=9)

    pp = np.linspace(0, 1.4, 300)
    K, n = dec["K_q"], dec["n"]
    ax2.plot(pp, pp ** n / (K ** n + pp ** n), color=S1, lw=2.6)
    Pm = sn["pulsatile"]["P_mean"]
    ax2.plot([Pm], [dec["f_of_mean"]], "o", color=S2, ms=9, zorder=5)
    ax2.plot([Pm], [dec["mean_of_f_pulsatile"]], "s", color=S3, ms=9, zorder=5)
    ax2.annotate(f"f(均值) = {dec['f_of_mean']:.3f}", (Pm, dec["f_of_mean"]),
                 xytext=(10, 8), textcoords="offset points", color=S2, fontsize=9)
    ax2.annotate(f"均值(f) = {dec['mean_of_f_pulsatile']:.3f}",
                 (Pm, dec["mean_of_f_pulsatile"]), xytext=(10, -16),
                 textcoords="offset points", color=S3, fontsize=9)
    ax2.axvline(K, color=BASE, lw=1.2, ls=":")
    ax2.annotate("K_q", (K, 0.04), xytext=(4, 0), textcoords="offset points",
                 color=INK2, fontsize=9)
    ax2.set_xlabel("p53 水平")
    ax2.set_ylabel("p21 瞬时合成速率（归一化）")
    ax2.set_title("为什么会差：Jensen 不等式")
    fig.text(0.0, -0.055,
             "解码器在工作区间是凹的，所以脉冲的峰被浪费、谷里不产 p21，"
             f"同样面积下吃亏 {dec['p21_ratio']:.2f} 倍。\n"
             "换一个在同区间凸的解码器，结论会整个翻过来 —— 这正是 K_q 必须标定的原因。",
             color=INK2, fontsize=9)
    fig.tight_layout()
    return _save(fig, "d10_matched.png")


def fig_d10_sampling(d10):
    """两个问题两个答案：看出在动不需要密采样，认出周期需要。"""
    sm = d10["sampling"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.3))

    for g, c in zip(sm["grid"], [SEQ[1], SEQ[3], SEQ[5], INK]):
        xs = [x["dt_sample_h"] for x in g["points"]]
        ax1.plot(xs, [x["power_detect_variability"] for x in g["points"]],
                 "o-", color=c, lw=2.2, ms=6, label=f"噪声 cv={g['noise_cv']:.2f}")
        ax2.plot(xs, [x["power_recover_period"] for x in g["points"]],
                 "o-", color=c, lw=2.2, ms=6, label=f"噪声 cv={g['noise_cv']:.2f}")
    nyq = sm["period_h"] / 2
    for ax, title in [(ax1, "问题一：这条轨迹在动吗"),
                      (ax2, "问题二：周期是多少")]:
        ax.axhline(0.8, color=BASE, lw=1.2, ls=":")
        ax.axvline(nyq, color=CRIT, lw=1.8, ls="--")
        ax.set_xscale("log")
        _plain_log(ax, "x", [0.25, 0.5, 1, 2, 4, 6])
        ax.set_xlabel("采样间隔  [h]")
        ax.set_ylabel("功效")
        ax.set_ylim(-0.05, 1.18)
        ax.set_title(title)
    ax1.annotate("功效 1.00，一路到每周期不足 1 点 ——\n"
                 "按任何间隔采样周期信号都不改变边缘分布。\n"
                 "但它要单细胞：群体平均会把方差抹掉。",
                 (0.03, 0.40), xycoords="axes fraction", color=INK2, fontsize=9)
    ax2.annotate(f"奈奎斯特 {nyq:.2f} h", (nyq, 0.40), xytext=(-8, 0),
                 textcoords="offset points", ha="right", color=CRIT, fontsize=9)
    ax2.annotate("在奈奎斯特边界上直接掉到 0", (0.97, 0.58),
                 xycoords="axes fraction", ha="right", color=INK, fontsize=9)
    ax2.legend(loc="center left", fontsize=8.5)
    fig.text(0.0, -0.055,
             "四个噪声水平（cv 0.05→0.60，跨 12 倍）给出同一个阈值 —— "
             "卡住这个实验的是采样率，不是测量噪声。",
             color=INK2, fontsize=9)
    fig.tight_layout()
    return _save(fig, "d10_sampling.png")


def fig_d10_population(d10):
    """群体平均把脉冲抹掉多少倍。"""
    pop = d10["population"]
    rows = pop["rows"]
    n = np.array([r["n_cells"] for r in rows], float)
    f = np.array([r["damping_fold"] for r in rows], float)
    lo = np.array([r["damping_fold_q"][0] for r in rows], float)
    hi = np.array([r["damping_fold_q"][2] for r in rows], float)

    fig, ax = plt.subplots(figsize=(7.8, 4.4))
    ax.fill_between(n, lo, hi, color=SEQ[0], alpha=0.65, linewidth=0,
                    label="5–95% 区间")
    ax.plot(n, f, "o-", color=S1, lw=2.6, ms=8, label="振幅衰减倍数（中位）")
    ax.plot(n, np.sqrt(n), "--", color=INK2, lw=1.8, label="√n")
    ax.set_xscale("log")
    ax.set_yscale("log")
    _plain_log(ax, "x", [1, 2, 4, 8, 16, 32, 64])
    _plain_log(ax, "y", [1, 2, 4, 8])
    ax.set_xlabel("平均了多少个细胞")
    ax.set_ylabel("平均曲线相对单细胞的振幅衰减倍数")
    ax.set_title("「群体平滑曲线不能证明没有脉冲」的定量版")
    ax.legend(loc="upper left", fontsize=9)
    ax.annotate(f"拟合指数 {pop['fitted_exponent']:.3f}（期望 0.5）\n"
                "每个细胞都在振荡，只是相位不同步。\n"
                "平滑恰恰是脉冲存在时的预期结果。",
                (0.97, 0.06), xycoords="axes fraction", ha="right", va="bottom",
                color=INK, fontsize=10)
    fig.tight_layout()
    return _save(fig, "d10_population.png")


# ---------------------------------------------------------------- D11 -------


def fig_d11_direction(d11):
    """这一条的头条：方向是稳的，原表那句话要修正。"""
    D = d11["direction"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.5))

    cs = D["pH_c_scan"]
    x = [r["pH_c"] for r in cs]
    y = [r["gap_pp"] for r in cs]
    ax1.axhspan(-200, 0, color="#ffe3d2", linewidth=0, zorder=0)
    ax1.plot(x, y, "-", color=S1, lw=2.8)
    ax1.axhline(0, color=INK2, lw=1.2)
    ax1.axhline(d11["probability"]["delta_star_pp"], color=CRIT, lw=1.6, ls=":")
    nom = d11["nominal"]["pH_c_tissue"]
    ax1.axvline(nom, color=S2, lw=1.8)
    ax1.annotate(f"名义组织胞质 pH {nom:.2f}", (nom, max(y) * 0.92),
                 xytext=(-6, 0), textcoords="offset points", ha="right",
                 color=S2, fontsize=9)
    fl = D["pH_c_flip"]
    if fl.get("pH_c_star"):
        ax1.annotate(f"要翻转得掉到 pH {fl['pH_c_star']:.2f} —— 在图外左侧，\n"
                     "而那早就不是活细胞了",
                     (0.03, 0.08), xycoords="axes fraction", color=CRIT,
                     fontsize=9.5)
    ax1.set_xlabel("组织胞质 pH")
    ax1.set_ylabel("相对抑制率落差  [百分点]")
    ax1.set_title("胞质 pH 在整个可活范围内都翻不了方向")
    ax1.set_ylim(min(-8, min(y) - 4), max(y) * 1.1)

    names = list(D["charge"].keys())
    vals = [D["charge"][k]["gap_pp"] for k in names]
    cols = [CRIT if v > 0 else GOOD for v in vals]
    ax2.bar(range(len(names)), vals, color=cols, width=0.5, linewidth=0)
    ax2.axhline(0, color=INK2, lw=1.2)
    for i, v in enumerate(vals):
        ax2.annotate(f"{v:+.1f} pp", (i, v), ha="center",
                     va="bottom" if v > 0 else "top", fontsize=11, color=INK)
    ax2.set_xticks(range(len(names)))
    ax2.set_xticklabels(names)
    ax2.set_ylabel("相对抑制率落差  [百分点]")
    ax2.set_title("真正决定方向的是电荷类型")
    ax2.set_ylim(min(vals) * 2.2 - 4, max(vals) * 1.25)
    ax2.grid(axis="x", visible=False)
    ax2.annotate("同一套 pH、同一个 pKa。\n组织「外酸内碱」\n对弱碱处处不利，\n对弱酸反而略有利。",
                 (0.5, 0.60), xycoords="axes fraction", ha="center",
                 va="top", color=INK2, fontsize=9.5)
    st = D["sign_theorem"]
    fig.text(0.0, -0.055,
             f"符号定理：弱碱 + 组织外酸内碱 ⇒ 落差恒正。"
             f"{st['n_grid']} 点网格上没有一个负值（范围 {st['min_gap_pp']:+.1f} … "
             f"{st['max_gap_pp']:+.1f} pp），蒙特卡洛 {d11['probability']['n_mc']} 个样本里"
             f"组织更敏感的比例是 {d11['probability']['p_tissue_better']:.3f}。\n"
             "原表写「若胞内 pH 未知，方向可能不稳定」—— 要改成：胞内 pH 不确定影响的是幅度，不是符号。",
             color=INK2, fontsize=9)
    fig.tight_layout()
    return _save(fig, "d11_direction.png")


def fig_d11_arms(d11):
    """只酸化培养液的那个常规对照，能复现多少。"""
    t = d11["three_arms"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.3),
                                   gridspec_kw={"width_ratios": [1, 1.2]})
    labs = ["A 标准培养\n外 7.4 / 内 7.2", "B 只酸化培养液\n外 6.7 / 内 7.2",
            "C 真·组织\n外 6.7 / 内 7.4"]
    vals = [t["E_standard"], t["E_acidified_medium_only"], t["E_true_tissue"]]
    ax1.bar(range(3), vals, color=[SEQ[4], SEQ[2], S2], width=0.56, linewidth=0)
    for i, v in enumerate(vals):
        ax1.annotate(f"{v:.3f}", (i, v), ha="center", va="bottom", fontsize=10)
    ax1.set_xticks(range(3))
    ax1.set_xticklabels(labs, fontsize=9)
    ax1.set_ylabel("相对抑制率")
    ax1.set_ylim(0, max(vals) * 1.25)
    ax1.set_title("三个臂")
    ax1.grid(axis="x", visible=False)
    ax1.annotate(f"B 复现了 {100 * t['frac_reproduced']:.0f}%，\n"
                 f"漏掉 {t['missed_pp']:.1f} pp",
                 (1.5, max(vals) * 0.72), ha="center", color=CRIT, fontsize=9.5)

    ds = d11["dose"]
    x = [r["dose"] for r in ds["rows"]]
    ax2.plot(x, [r["gap_pp"] for r in ds["rows"]], "-", color=S1, lw=2.6)
    ax2.axhline(d11["probability"]["delta_star_pp"], color=CRIT, lw=1.6, ls=":")
    if ds.get("window_lo"):
        ax2.axvspan(ds["window_lo"], ds["window_hi"], color="#ffe3d2",
                    linewidth=0, zorder=0)
        ax2.annotate(f"判据窗 {ds['window_lo']:.2f}–{ds['window_hi']:.1f} µM\n"
                     f"（{ds['window_fold']:.0f} 倍宽）",
                     (float(np.sqrt(ds["window_lo"] * ds["window_hi"])),
                      ds["best_gap_pp"] * 0.42), ha="center", color=S2,
                     fontsize=9)
    ax2.set_xscale("log")
    _plain_log(ax2, "x", [0.05, 0.5, 5, 50])
    ax2.set_xlabel("培养液药物浓度  [µM]")
    ax2.set_ylabel("落差  [百分点]")
    ax2.set_title("落差不是剂量无关的（P-gp 会饱和）")
    fig.text(0.0, -0.05,
             "只把培养液酸化是最常做的那个对照，它已经抓到大部分 —— "
             "但剩下那一截只有测了胞内 pH 才看得见，而胞内 pH 常规不测。",
             color=INK2, fontsize=9)
    fig.tight_layout()
    return _save(fig, "d11_arms.png")


# ---------------------------------------------------------------- D12 -------


def fig_d12_decompose(d12):
    """原表点了一个机制，算出来另一个更大。"""
    D = d12["decomposition"]
    nom = D["nominal"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.5))

    labs = ["复制稀释\n（原表没点）", "旁系同源酶\n（原表点的）", "交互（负）"]
    vals = [nom["dilution_pp"], nom["paralog_pp"], nom["interaction_pp"]]
    cols = [S2, S1, BASE]
    ax1.bar(range(3), vals, color=cols, width=0.55, linewidth=0)
    ax1.axhline(nom["total_pp"], color=CRIT, lw=2)
    ax1.annotate(f"总落差 {nom['total_pp']:.1f} pp", (2.4, nom["total_pp"]),
                 ha="right", va="bottom", color=CRIT, fontsize=9.5)
    ax1.axhline(0, color=INK2, lw=1.0)
    for i, v in enumerate(vals):
        ax1.annotate(f"{v:+.1f}", (i, v), ha="center",
                     va="bottom" if v > 0 else "top", fontsize=10.5)
    ax1.set_xticks(range(3))
    ax1.set_xticklabels(labs, fontsize=9)
    ax1.set_ylabel("对落差的贡献  [百分点]")
    ax1.set_title("名义分解")
    ax1.grid(axis="x", visible=False)

    dv = d12["division"]
    x = [r["T_div"] for r in dv["rows"]]
    ax2.plot(x, [r["gap_pp"] for r in dv["rows"]], "-", color=S1, lw=2.8)
    ax2.axhline(d12["probability"]["delta_star_pp"], color=CRIT, lw=1.6, ls=":")
    tl = d12["nominal"]["T_div_line"]
    ax2.axvline(tl, color=S3, lw=1.8)
    ax2.annotate(f"细胞系 {tl:.0f} h", (tl, max(r["gap_pp"] for r in dv["rows"]) * 0.5),
                 xytext=(6, 0), textcoords="offset points", color=S3, fontsize=9)
    ax2.plot([tl], [dv["gap_if_division_matched_pp"]], "o", color=CRIT, ms=9,
             zorder=5)
    ax2.annotate(f"就算把分裂速度调成一样，\n还剩 {dv['gap_if_division_matched_pp']:.1f} pp "
                 f"（原来的 {100 * dv['gap_if_division_matched_pp'] / dv['gap_nominal_pp']:.0f}%）",
                 (tl, dv["gap_if_division_matched_pp"]), xytext=(12, -34),
                 textcoords="offset points", color=CRIT, fontsize=9.5)
    ax2.set_xscale("log")
    _plain_log(ax2, "x", [18, 36, 72, 150, 300])
    ax2.set_xlabel("组织倍增时间  [h]")
    ax2.set_ylabel("落差  [百分点]")
    ax2.set_title("只修一个修不好")
    fig.text(0.0, -0.055,
             f"两份是用「把组织那一面换回细胞系」算的，会重复计数 —— "
             f"任一个单独就几乎吃掉整条落差，所以交互项为负。\n"
             f"这不是算错，是两条机制互相冗余的真实表现。"
             f"先验上稀释份额中位 {D['dilution_share_quantiles'][1]:.2f}，"
             f"旁系 {D['paralog_share_quantiles'][1]:.2f}；"
             f"稀释占优的样本有 {100 * D['dilution_dominates']:.0f}%。",
             color=INK2, fontsize=9)
    fig.tight_layout()
    return _save(fig, "d12_decompose.png")


def fig_d12_arms(d12):
    """原表要的四臂，在两个情境里的样子。"""
    fa = d12["four_arms"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.3))

    keys = ["vehicle", "ezh2_only", "ezh1_only", "both"]
    labs = ["对照", "单 EZH2i", "单 EZH1 敲低", "联合"]
    w = 0.36
    xs = np.arange(4)
    a, b = fa["cellline"], fa["tissue"]
    ax1.bar(xs - w / 2, [a[k] for k in keys], width=w, color=S1,
            linewidth=0, label="细胞系 Z-138")
    ax1.bar(xs + w / 2, [b[k] for k in keys], width=w, color=S2,
            linewidth=0, label="目标组织")
    for i, k in enumerate(keys):
        ax1.annotate(f"{a[k]:.3f}", (i - w / 2, a[k]), ha="center",
                     va="bottom", fontsize=8.5, color=INK2)
        ax1.annotate(f"{b[k]:.3f}", (i + w / 2, b[k]), ha="center",
                     va="bottom", fontsize=8.5, color=INK2)
    ax1.set_xticks(xs)
    ax1.set_xticklabels(labs, fontsize=9)
    ax1.set_ylabel("相对抑制率")
    ax1.set_ylim(0, 0.95)
    ax1.set_title("原表第 8 列要的四臂")
    ax1.legend(loc="upper left", fontsize=9)
    ax1.grid(axis="x", visible=False)

    rw = d12["readout_window"]["rows"]
    t = [r["T_h"] for r in rw]
    ax2.plot(t, [100 * r["E_cellline"] for r in rw], "o-", color=S1, lw=2.4,
             ms=6, label="细胞系")
    ax2.plot(t, [100 * r["E_tissue"] for r in rw], "s-", color=S2, lw=2.4,
             ms=6, label="组织")
    ax2.fill_between(t, [100 * r["E_tissue"] for r in rw],
                     [100 * r["E_cellline"] for r in rw], color=SEQ[0],
                     alpha=0.5, linewidth=0)
    ax2.axvline(72, color=BASE, lw=1.4, ls=":")
    ax2.annotate("常规 72 h", (72, 72), xytext=(6, 0),
                 textcoords="offset points", color=INK2, fontsize=9)
    ax2.set_xscale("log")
    _plain_log(ax2, "x", [72, 168, 336, 720])
    ax2.set_xlabel("读数窗口  [h]")
    ax2.set_ylabel("相对抑制率  [%]")
    ax2.set_title("什么时候收板")
    ax2.legend(loc="upper left", fontsize=9)
    ax2.annotate(f"72 h 时细胞系自己也只走到 "
                 f"{100 * rw[0]['E_cellline']:.0f}%，\n"
                 f"两周才到 {100 * rw[4]['E_cellline']:.0f}% —— "
                 "表观遗传读数本来就慢。",
                 (0.97, 0.18), xycoords="axes fraction", ha="right",
                 color=INK, fontsize=9.5)
    fig.text(0.0, -0.05,
             f"联合臂在细胞系里加 {a['combo_benefit_pp']:.1f} 个百分点，"
             f"在组织里只加 {b['combo_benefit_pp']:.1f} —— "
             f"超出 Bliss 独立性期望 {a['excess_over_bliss_pp']:+.1f} pp vs "
             f"{b['excess_over_bliss_pp']:+.1f} pp —— 连「联合有效」这个结论本身都会失配。",
             color=INK2, fontsize=9)
    fig.tight_layout()
    return _save(fig, "d12_arms.png")


# ---------------------------------------------------------------- D13 -------


def fig_d13_sign(d13):
    """D11 证明符号翻不了；这一条的符号由一个可测量的量决定。"""
    S = d13["sign"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.6))

    x = [r["E"] for r in S["rows"]]
    y = [r["gap_pp"] for r in S["rows"]]
    ylo, yhi = min(y) * 1.15 - 4, max(max(y) * 1.9 + 8, 26)
    ax1.axhspan(0, yhi, color="#ffe3d2", linewidth=0, zorder=0)
    ax1.axhspan(ylo, 0, color="#d6f0e4", linewidth=0, zorder=0)
    ax1.set_ylim(ylo, yhi)
    ax1.plot(x, y, "-", color=S1, lw=2.8, zorder=3)
    ax1.axhline(0, color=INK, lw=1.4, zorder=2)
    for t in (d13["probability"]["delta_star_pp"],
              -d13["probability"]["delta_star_pp"]):
        ax1.axhline(t, color=CRIT, lw=1.4, ls=":", zorder=2)
    for f in S["sign_flips"]:
        ax1.plot([f], [0], "o", color=CRIT, ms=9, zorder=5)
        ax1.annotate(f"变号 {f:.0f} kPa", (f, 0), xytext=(2, -16),
                     textcoords="offset points", color=CRIT, fontsize=9)
    nom = d13["nominal"]["E_tissue"]
    ax1.axvline(nom, color=S3, lw=1.8, zorder=4)
    ax1.annotate(f"名义 {nom:.0f} kPa", (nom, min(y) * 0.72), xytext=(5, 0),
                 textcoords="offset points", color=S3, fontsize=9)
    ax1.set_xscale("log")
    _plain_log(ax1, "x", [0.1, 1, 10, 100, 1000, 100000])
    ax1.set_xlabel("组织基质刚度  [kPa]")
    ax1.set_ylabel("相对抑制率落差  [百分点]")
    ax1.set_title("落差的符号由刚度决定")
    ax1.annotate("组织更耐药（原表担心的那一侧）", (0.97, 0.955),
                 xycoords="axes fraction", ha="right", va="top",
                 color=CRIT, fontsize=9.5)
    ax1.annotate("组织更敏感（算出来更常见的那一侧）", (0.97, 0.10),
                 xycoords="axes fraction", ha="right", va="bottom",
                 color="#0a7a1c", fontsize=9.5)

    # 牵引力的双相曲线，标出塑料落在哪
    E = np.geomspace(0.05, 1e6, 300)
    import importlib
    MC = importlib.import_module("mismatch_prescreen.model_clutch")
    p = dict(d13["nominal"])
    T = np.asarray(MC.traction(p, E, p["ligand_tissue"]))
    ax2.plot(E, T, "-", color=S2, lw=2.8)
    ax2.plot([S["E_optimal_traction"]], [T.max()], "o", color=S2, ms=9)
    ax2.annotate(f"最优 {S['E_optimal_traction']:.0f} kPa", 
                 (S["E_optimal_traction"], T.max()), xytext=(6, -14),
                 textcoords="offset points", color=S2, fontsize=9)
    ax2.axhline(S["T_plastic"], color=BASE, lw=1.5, ls="--")
    ax2.annotate(f"硬塑料 {S['T_plastic']:.0f}\n"
                 f"（只有最优的 {100 * S['T_plastic_vs_optimum']:.0f}%）",
                 (0.09, S["T_plastic"]), xytext=(0, 6),
                 textcoords="offset points", color=INK2, fontsize=9)
    for v, lab, col in ((1.0, "未重塑\n~1 kPa", GOOD),
                        (50.0, "重塑基质\n~50 kPa", CRIT)):
        ax2.axvline(v, color=col, lw=1.5, ls=":")
        ax2.annotate(lab, (v, T.max() * (0.62 if v < 10 else 0.30)),
                     xytext=(4, 0), textcoords="offset points", color=col,
                     fontsize=8.5, va="top")
    ax2.set_xscale("log")
    _plain_log(ax2, "x", [0.1, 1, 10, 100, 1000, 100000])
    ax2.set_xlabel("基质刚度  [kPa]")
    ax2.set_ylabel("牵引力  [相对单位]")
    ax2.set_title("分子离合器：力的传递对刚度是双相的")
    fig.text(0.0, -0.055,
             f"双相来自两个极限：很软则加载速率趋零、键活得久却不受力；"
             f"很硬则加载快、键寿命按 1/r 掉而断裂力只按对数涨。\n"
             f"所以塑料不是「更硬所以信号更强」—— 它掉到了下降支上，"
             f"牵引力反而和 {S['T_tissue']:.0f} 量级的组织差不多。"
             f"先验下组织更敏感 {d13['probability']['p_tissue_sensitive']:.3f}，"
             f"更耐药只有 {d13['probability']['p_tissue_resistant']:.3f}。",
             color=INK2, fontsize=9)
    fig.tight_layout()
    return _save(fig, "d13_sign.png")


def fig_d13_memory(d13):
    """机制 21：同终末基底、不同历史。"""
    M = d13["memory"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.3))

    t = [r["T_read_h"] for r in M["rows"]]
    a = [r["history_artifact_pp"] for r in M["rows"]]
    ax1.plot(t, a, "o-", color=S1, lw=2.6, ms=7)
    ax1.axhline(0, color=INK2, lw=1.0)
    std = M["T_adapt_h"]
    ax1.axvline(std, color=CRIT, lw=1.6)
    ax1.annotate(f"常规 {std:.0f} h 读数\n还剩 {M['artifact_at_standard_pp']:.1f} pp 假差异",
                 (std, M["artifact_at_standard_pp"]), xytext=(10, 20),
                 textcoords="offset points", color=CRIT, fontsize=9.5)
    w = M["washout"]
    ax1.axvline(w["t_90_h"], color=S2, lw=1.5, ls=":")
    ax1.annotate(f"洗掉 90% 要 {w['t_90_h']:.0f} h\n= {w['passages']:.1f} 代",
                 (w["t_90_h"], max(a) * 0.55), xytext=(8, 0),
                 textcoords="offset points", color=S2, fontsize=9)
    ax1.set_xscale("log")
    _plain_log(ax1, "x", [6, 24, 72, 336])
    ax1.set_xlabel("铺板到读数的时间  [h]")
    ax1.set_ylabel("两组相对抑制率之差  [百分点]")
    ax1.set_title("两组当下环境完全一样，差异只来自历史")

    labs = ["平衡态\n（历史洗净）", "常规方案\n（塑料扩增后铺板）"]
    vals = [M["gap_equilibrated_pp"], M["gap_with_memory_pp"]]
    cols = [GOOD if v < 0 else CRIT for v in vals]
    ax2.bar(range(2), vals, color=cols, width=0.5, linewidth=0)
    ax2.axhline(0, color=INK, lw=1.2)
    for i, v in enumerate(vals):
        ax2.annotate(f"{v:+.1f} pp", (i, v), ha="center",
                     va="top" if v < 0 else "bottom", fontsize=11)
    ax2.set_xticks(range(2))
    ax2.set_xticklabels(labs, fontsize=9.5)
    ax2.set_ylabel("相对抑制率落差  [百分点]")
    ax2.set_title("记忆把落差改了多少")
    ax2.grid(axis="x", visible=False)
    ax2.annotate(f"记忆贡献 {M['memory_contribution_pp']:+.1f} pp", (0.5, 0.12),
                 xycoords="axes fraction", ha="center", color=INK, fontsize=10)
    fig.text(0.0, -0.05,
             "原表第 21 行第 8 列要的就是这两组：终末基底相同、既往硬度不同。"
             "量化之后它变成一句排期：铺板后至少等 "
             f"{w['t_90_h']:.0f} h 再读，否则读到的是塑料。",
             color=INK2, fontsize=9)
    fig.tight_layout()
    return _save(fig, "d13_memory.png")


# ---------------------------------------------------------------- D14 -------


def fig_d14_null(d14):
    """真实效应恰好为零时会发生什么。"""
    N = d14["null_slice"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.4))

    labs = ["合并分析\n（忽略中心）", "按中心分层\n(Mantel–Haenszel)"]
    med = [N["pooled_or_median"], N["strat_or_median"]]
    lo = [N["pooled_or_q"][0], N["strat_or_q"][0]]
    hi = [N["pooled_or_q"][2], N["strat_or_q"][2]]
    xs = np.arange(2)
    ax1.errorbar(xs, med, yerr=[np.array(med) - np.array(lo),
                                np.array(hi) - np.array(med)],
                 fmt="o", color=S1, ms=11, lw=2.4, capsize=7)
    ax1.axhline(1.0, color=GOOD, lw=2)
    ax1.annotate("真值 OR = 1（没有任何效应）", (-0.42, 1.0), xytext=(0, 7),
                 textcoords="offset points", ha="left", color="#0a7a1c",
                 fontsize=9.5)
    ax1.axhline(d14["decision"]["OR_POSITIVE"], color=CRIT, lw=1.5, ls=":")
    ax1.annotate(f"判阳线 OR={d14['decision']['OR_POSITIVE']:g}",
                 (1.45, d14["decision"]["OR_POSITIVE"]), xytext=(0, 5),
                 textcoords="offset points", ha="right", color=CRIT,
                 fontsize=9.5)
    for i, v in enumerate(med):
        ax1.annotate(f"{v:.2f}", (i, v), xytext=(11, -4),
                     textcoords="offset points", fontsize=10.5)
    ax1.set_xticks(xs)
    ax1.set_xticklabels(labs, fontsize=9.5)
    ax1.set_yscale("log")
    _plain_log(ax1, "y", [0.5, 1, 2, 4])
    ax1.set_ylabel("估出来的 OR（中位与 5–95%）")
    ax1.set_title("数据里没有效应，分析却造出一个")
    ax1.set_xlim(-0.6, 1.6)
    ax1.grid(axis="x", visible=False)

    fp = [100 * N["p_pooled_calls_positive"], 100 * N["p_strat_calls_positive"]]
    ax2.bar(xs, fp, color=[CRIT, SEQ[3]], width=0.5, linewidth=0)
    ax2.axhline(5.0, color=GOOD, lw=1.8, ls="--")
    ax2.annotate("名义 5%", (1.45, 5.0), xytext=(0, 5), ha="right",
                 textcoords="offset points", color=GOOD, fontsize=9.5)
    for i, v in enumerate(fp):
        ax2.annotate(f"{v:.1f}%", (i, v), ha="center", va="bottom",
                     fontsize=11)
    ax2.set_xticks(xs)
    ax2.set_xticklabels(labs, fontsize=9.5)
    ax2.set_ylabel("把「没有效应」判成阳性的比例  [%]")
    ax2.set_title("假阳性率")
    ax2.grid(axis="x", visible=False)
    ax2.annotate(f"留一中心方向一致率 {N['agreement_mean']:.3f} = 抛硬币\n"
                 f"{N['mean_centers_reversed']:.1f}/{N['K']} 个中心反向",
                 (0.97, 0.80), xycoords="axes fraction", ha="right",
                 va="top", color=INK, fontsize=10)
    C = d14["consequence"]
    fig.text(0.0, -0.05,
             f"中心本身的强度是 {C['center_strength']:.2f}（按中心间应答离散算）；"
             f"而这个虚假关联的 E 值只有 {C['e_value_of_spurious']:.2f}。\n"
             f"强度大于 E 值 ⇒ 中心一个因素就足以把关联完全解释掉，"
             f"不需要任何菌群作用。",
             color=INK2, fontsize=9)
    fig.tight_layout()
    return _save(fig, "d14_null.png")


def fig_d14_power(d14):
    """真实效应要多大才站得住，以及 E 值。"""
    E = d14["evalue"]
    S = d14["effect_scan"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.4))

    x = [r["or_true"] for r in S["rows"]]
    ax1.plot(x, [r["agreement"] for r in S["rows"]], "o-", color=S1,
             lw=2.6, ms=7, label="留一中心方向一致率")
    ax1.plot(x, [r["p_transferable"] for r in S["rows"]], "s--", color=S2,
             lw=2.2, ms=6, label="判为可迁移的比例")
    ax1.axhline(0.5, color=BASE, lw=1.4, ls=":")
    ax1.annotate("抛硬币", (x[-1], 0.5), xytext=(-4, 5), ha="right",
                 textcoords="offset points", color=INK2, fontsize=9)
    ax1.axhline(d14["decision"]["AGREE_STAR"], color=CRIT, lw=1.5, ls=":")
    ax1.set_xscale("log")
    _plain_log(ax1, "x", [1, 2, 3, 5, 10])
    ax1.set_xlabel("真实 OR")
    ax1.set_ylabel("比例")
    ax1.set_ylim(0, 1.05)
    ax1.set_title(f"{d14['nominal']['n_centers']:.0f} 个中心、每中心 "
                  f"{d14['nominal']['n_per_center']:.0f} 例时的可迁移性")
    ax1.legend(loc="lower right", fontsize=9)

    xo = [r["or_obs"] for r in E["rows"]]
    ev = [r["e_value"] for r in E["rows"]]
    ax2.plot(xo, ev, "o-", color=S1, lw=2.6, ms=7)
    ax2.axhline(E["center_or_strength"], color=CRIT, lw=2)
    ax2.annotate(f"中心自己的强度 {E['center_or_strength']:.2f}",
                 (xo[-1], E["center_or_strength"]), xytext=(-4, 6),
                 ha="right", textcoords="offset points", color=CRIT,
                 fontsize=9.5)
    thr = E["or_fully_explicable_by_center"]
    ax2.axvline(thr, color=S2, lw=1.8, ls="--")
    ax2.annotate(f"OR < {thr:.2f} 的关联\n单靠中心就能解释光",
                 (thr, max(ev) * 0.72), xytext=(8, 0),
                 textcoords="offset points", color=S2, fontsize=9.5)
    ax2.fill_betweenx([0, max(ev) * 1.1], xo[0], thr, color="#ffe3d2",
                      linewidth=0, zorder=0)
    ax2.set_xlabel("观察到的合并 OR")
    ax2.set_ylabel("E 值（未测混杂需要的最小强度）")
    ax2.set_title("要推翻这个关联，混杂得多强")
    ax2.set_ylim(0, max(ev) * 1.1)
    fig.text(0.0, -0.05,
             "原表第 11 列写「代表证据来自动物，不可据此为患者判定疗效或推导菌群干预」——"
             "这两张图是那句话的定量版本。",
             color=INK2, fontsize=9)
    fig.tight_layout()
    return _save(fig, "d14_power.png")
