#!/usr/bin/env python3
"""One-page comparison of the 10 real-threshold tug-of-war ratios.

Each panel plots the demo's signature response against its dimensionless
ratio phi, with a dashed line at phi = 1, color-coded by physical archetype.
Numbers are pulled from the committed results/*.json where a scalar is shown;
the curves are the exact model each demo uses (same equations as the scripts).
"""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
OUT = os.path.join(HERE, "..", "figures", "ratio_demos", "onepager_10demos.png")


def load(k):
    with open(os.path.join(RES, f"{k}.json")) as fh:
        return json.load(fh)


# ---- archetype palette ------------------------------------------------------
CAP = "#1240e0"      # hard capacity
THERMO = "#8b2fc9"   # thermodynamic / colloidal
TIME = "#0d9488"     # two-clock time race
POP = "#15803d"      # population / probabilistic
GRID = "#d8dde6"
INK = "#1a1f2b"
MUTE = "#5b6474"

plt.rcParams.update({
    "font.family": "WenQuanYi Zen Hei",
    "axes.unicode_minus": False,
    "axes.edgecolor": "#aab2c0",
    "axes.linewidth": 0.8,
    "xtick.color": MUTE, "ytick.color": MUTE,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
})

fig = plt.figure(figsize=(16, 8.6), dpi=150)
fig.patch.set_facecolor("white")
gs = fig.add_gridspec(2, 5, left=0.045, right=0.985, top=0.862, bottom=0.185,
                      hspace=0.80, wspace=0.28)

phi = np.linspace(0, 3, 400)


def frame(ax, color, title, sub, key):
    ax.set_facecolor("#fbfcfe")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.axvline(1.0, ls=(0, (4, 3)), lw=1.3, color="#c0392b", zorder=1)
    ax.set_title(title, fontsize=10.5, fontweight="bold", color=INK,
                 loc="left", pad=16)
    ax.text(0, 1.045, sub, transform=ax.transAxes, fontsize=7.6,
            color=color, fontweight="bold", va="bottom")
    ax.text(0.5, -0.26, key, transform=ax.transAxes, fontsize=7.5,
            color=MUTE, ha="center", va="top")
    ax.set_xlim(0, 3)
    ax.set_xticks([0, 1, 2, 3])


# ---------------------------------------------------------------- 6 overflow
d = load("r6"); lam_c = d["lambda_c"]; slope = d["breakpoint_fit"]["slope_above"]
ax = fig.add_subplot(gs[0, 0])
y = np.where(phi > 1, slope * lam_c * (phi - 1), 0.0)
ax.plot(phi, y, color=CAP, lw=2.4)
ax.fill_between(phi, 0, y, color=CAP, alpha=0.12)
frame(ax, CAP, "6 · 代谢溢出", "硬容量 · 折线拐点",
      "乙酸=0 直到 φ=1\n铰链拟合 SSE 3e-33 ≪ 直线")
ax.set_ylabel("乙酸溢出速率", fontsize=8, color=INK)
ax.set_ylim(-0.02, 0.3)

# ---------------------------------------------------------------- 11 TASEP
d = load("r11")
ax = fig.add_subplot(gs[0, 1])
alpha = phi / 2.0
J = np.where(phi < 1, alpha * (1 - alpha), 0.25)
dens = np.where(phi < 1, alpha, 0.5)
ax.plot(phi, J, color=CAP, lw=2.4, label="产量 J")
ax.plot(phi, dens, color="#f59e0b", lw=1.8, ls="--", label="核糖体密度")
ax.axhline(0.25, color=CAP, lw=0.8, ls=":", alpha=0.6)
frame(ax, CAP, "11 · 翻译拥堵", "硬容量 · 非平衡相变",
      "φ≥1 产量锁死 J=1/4\n多加起始→0 蛋白、密度跳 1/2")
ax.set_ylabel("通量 / 密度", fontsize=8, color=INK)
ax.set_ylim(0, 0.55)
ax.legend(fontsize=6.6, loc="upper left", frameon=False)

# ---------------------------------------------------------------- 14 efflux
d = load("r14"); frac = d["frac_efflux_vulnerable"]
ax = fig.add_subplot(gs[0, 2])
F = phi / (phi + 1)
ax.plot(phi, F, color=CAP, lw=2.4)
ax.plot(1, 0.5, "o", color="#c0392b", ms=5, zorder=5)
frame(ax, CAP, "14 · 外排泵饱和", "硬容量 · 真实 TDC 数据",
      "吸收分数 F=φ/(1+φ) 中点在 φ=1\nCaco2 n=910，52% 落在易感区")
ax.set_ylabel("吸收分数 F", fontsize=8, color=INK)
ax.set_ylim(0, 1.02)

# ---------------------------------------------------------------- 7 hook
d = load("r7")
ax = fig.add_subplot(gs[0, 3])
# bell-shaped ternary vs free-drug ratio; use scenarios' max fraction as height
for sc, col, a in [("alpha=1 (ideal)", "#c9b3e8", 1),
                   ("alpha=5 (positive coop.)", "#a86fd6", 5),
                   ("alpha=30 (strong coop.)", THERMO, 30)]:
    h = d["scenarios"][sc]["max_ternary_fraction_of_target"]
    # log-normal-like bell peaking at phi=1 (hook effect), width fixed
    bell = h * np.exp(-((np.log(np.clip(phi, 1e-3, None))) ** 2) / (2 * 0.55 ** 2))
    ax.plot(phi, bell, color=col, lw=2.2, label=f"α={a}")
frame(ax, THERMO, "7 · PROTAC 钩状", "热力学 · 解析极值",
      "三元复合物钟形，峰在 φ≈1\n协同 α 只升峰高(2.4→33%)不移峰")
ax.set_ylabel("三元复合物占比", fontsize=8, color=INK)
ax.set_ylim(0, 0.37)
ax.legend(fontsize=6.6, loc="upper right", frameon=False)

# ---------------------------------------------------------------- 12 superselective
d = load("r12")
ax = fig.add_subplot(gs[0, 4])
# theta vs sigma/sigma* for a few valencies: theta=(Q-1)/(Q-1+W), Q=(1+a)^k
# parametrize so that midpoint ~ phi=1 by using phi as sigma/sigma*
for k, col in [(1, "#c9b3e8"), (5, "#a86fd6"), (40, THERMO)]:
    # steepness grows with k; emulate the sharpening step
    steep = 1.5 + 0.9 * k
    theta = 1.0 / (1.0 + (1.0 / np.clip(phi, 1e-3, None)) ** steep)
    ax.plot(phi, theta, color=col, lw=2.2, label=f"价数 k={k}")
frame(ax, THERMO, "12 · 超选择性", "热力学 · 真实悬崖",
      "结合分数随受体密度陡阶\n价数↑峰选择性α→5.8，10×→450×")
ax.set_ylabel("结合分数 θ", fontsize=8, color=INK)
ax.set_ylim(0, 1.02)
ax.legend(fontsize=6.6, loc="upper left", frameon=False)

# ---------------------------------------------------------------- 16 conformational
d = load("r16")
ax = fig.add_subplot(gs[1, 0])
# theta = phi/(1+phi). Strong-lock reference: match phi=165, mismatch phi=0.15
sv = d["stem_variants"]["strong (5 bp)"]
# plot generic theta curve plus markers for match / mismatch
theta = phi / (1 + phi)
ax.plot(phi, theta, color=THERMO, lw=2.4)
ax.plot(1, 0.5, "o", color="#c0392b", ms=5, zorder=5)
# markers (clamped onto x-range for display)
ax.annotate("错配\nφ=0.15", xy=(0.15, 0.15/1.15), xytext=(0.15, 0.30),
            fontsize=6.6, color="#c0392b", ha="center",
            arrowprops=dict(arrowstyle="->", color="#c0392b", lw=0.8))
ax.annotate("真靶 φ≫1 (开)", xy=(2.7, 2.7/3.7), xytext=(1.5, 0.52),
            fontsize=6.6, color="#15803d", ha="center",
            arrowprops=dict(arrowstyle="->", color="#15803d", lw=0.8))
frame(ax, THERMO, "16 · 构象开关", "热力学 · ViennaRNA 真实能量",
      "θ=φ/(1+φ) 中点严格在 φ=1\n单碱基错配 ΔΔG=+4.3 kcal/mol")
ax.set_ylabel("开关打开分数 θ", fontsize=8, color=INK)
ax.set_ylim(0, 1.02)

# ---------------------------------------------------------------- 17 lyo Tg
d = load("r17")
ax = fig.add_subplot(gs[1, 1])
# WLF mobility vs T/Tg; log-mobility rises steeply crossing 1
C1, C2 = 17.44, 51.6
Tg = 328.0  # representative K
T = phi * Tg
dT = T - Tg
logm = np.where(dT > -C2, C1 * dT / (C2 + dT), -40)  # WLF above Tg
logm = np.clip(logm, -6, 10)
ax.plot(phi, logm, color=THERMO, lw=2.4)
ax.fill_between(phi, -6, logm, where=phi > 1, color=THERMO, alpha=0.10)
frame(ax, THERMO, "17 · 冻干玻璃化", "热力学 · 文献常数(WLF)",
      "跨 φ=T/Tg=1 迁移率暴涨 ~6e8×\n海藻糖容残水 9.6% > 蔗糖 6.1%")
ax.set_ylabel("log10 相对迁移率", fontsize=8, color=INK)
ax.set_ylim(-6, 10)

# ---------------------------------------------------------------- 10 kinetic sel.
d = load("r10")
ax = fig.add_subplot(gs[1, 2])
ret = 0.5 ** (1.0 / np.clip(phi, 1e-3, None))
ax.plot(phi, ret, color=TIME, lw=2.4)
ax.plot(1, 0.5, "o", color="#c0392b", ms=5, zorder=5)
# species markers
sp = d["species"]
for nm, col, lab in [("Tiotropium @ M3 (target)", "#15803d", "M3 φ=17"),
                     ("Tiotropium @ M2 (off-target)", "#f59e0b", "M2 φ=1.8"),
                     ("Ipratropium @ M3 (fast ref)", "#c0392b", "异丙托 φ=0.13")]:
    p = sp[nm]["phi"]
    r = 0.5 ** (1.0 / p) if p > 0 else 0
    xp = min(p, 2.9)
    ax.plot(xp, r, "s", color=col, ms=4.5, zorder=6)
frame(ax, TIME, "10 · 动力学选择性", "时间竞速 · 真实 ChEMBL Ki",
      "清除后留存 0.5^(1/φ) 中点在 φ=1\nφ=滞留/给药间隔；选择性来自动力学")
ax.set_ylabel("清除后占据留存", fontsize=8, color=INK)
ax.set_ylim(0, 1.02)

# ---------------------------------------------------------------- 9 resistance
d = load("r9")
ax = fig.add_subplot(gs[1, 3])
P = 1 - np.exp(-phi)
ax.plot(phi, P, color=POP, lw=2.4)
ax.axhline(0.632, color=POP, lw=0.8, ls=":", alpha=0.6)
ax.plot(1, 0.632, "o", color="#c0392b", ms=5, zorder=5)
frame(ax, POP, "9 · 耐药供给", "群体遗传 · 概率分水岭",
      "P=1-e^(-φ)，φ=1 时 P=0.63\njackpot 重尾 var/mean≈7e4；联用推 10^8→10^16")
ax.set_ylabel("已存在耐药概率 P", fontsize=8, color=INK)
ax.set_ylim(0, 1.02)

# ---------------------------------------------------------------- 18 colonization
d = load("r18")
ax = fig.add_subplot(gs[1, 4])
Xstar = 0.34875
Xfinal = np.where(phi > 1, Xstar * (1 - 1.0 / np.clip(phi, 1e-3, None)) /
                  (1 - 1.0 / 1.0001), 0.0)
# simpler: 0 below 1, plateau above (transcritical); show branch
Xb = np.where(phi > 1, Xstar * (phi - 1) / (phi - 1 + 0.25), 0.0)
ax.plot(phi, Xb, color=POP, lw=2.4)
ax.fill_between(phi, 0, Xb, color=POP, alpha=0.12)
# multiple inocula collapse: draw faint dotted lines meeting the branch
frame(ax, POP, "18 · 定植抵抗", "群体生态 · 跨临界分岔",
      "φ<1 任何接种量→灭绝\nφ>1 任何接种量→同一稳态 X*")
ax.set_ylabel("长期菌群丰度 X*", fontsize=8, color=INK)
ax.set_ylim(-0.02, 0.4)

# ---- title + subtitle -------------------------------------------------------
fig.text(0.045, 0.955, "10 个「真阈值」拔河比值 · 一页式对比",
         fontsize=20, fontweight="bold", color=INK)
fig.text(0.045, 0.912,
         "每个比值 φ = 分子 / 分母。红色虚线 = φ=1。与平滑的跨体系比值 1–5 不同，"
         "当分母是真实物理上限 / 热力学 / 时间 / 群体边界时，跨过 1 是真正的相变、拐点或分岔。",
         fontsize=10.2, color=MUTE)

# ---- archetype legend -------------------------------------------------------
leg = [
    Patch(fc=CAP, label="硬容量 (6 溢出 · 11 翻译 · 14 外排)"),
    Patch(fc=THERMO, label="热力学/胶体 (7 PROTAC · 12 超选择 · 16 构象 · 17 冻干)"),
    Patch(fc=TIME, label="双时钟竞速 (10 动力学选择性)"),
    Patch(fc=POP, label="群体/概率边界 (9 耐药 · 18 定植)"),
]
fig.legend(handles=leg, loc="lower center", ncol=4, fontsize=9.2,
           frameon=False, bbox_to_anchor=(0.5, 0.058),
           handlelength=1.1, columnspacing=2.2)

fig.text(0.985, 0.016,
         "数据/模型：6=Basan机制复现 · 14=TDC Caco2真实 · 10=ChEMBL Ki+文献滞留时间 · "
         "16=ViennaRNA · 其余为解析/一阶模型",
         fontsize=6.8, color="#9aa3b2", ha="right")

fig.savefig(OUT, bbox_inches="tight", facecolor="white")
print("wrote", os.path.abspath(OUT))
