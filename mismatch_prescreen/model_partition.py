"""D11 — 弱碱药物的 pH 依赖分配（机制 12 酸碱度和离子分布）。

原表第 12 行：HCT116 结直肠癌、多柔比星、胞内外 pH。
「弱碱药物的跨膜分配和核内结合均受 pH 影响。**只看培养液 pH 可能判断错方向。**」

这一条和前十条的数学都不一样：它不是 ODE 也不是分岔，是**通量平衡下的非平衡稳态**，
而且有一个前十条没有的性质 —— **效应会变号**。

为什么必须写成通量平衡而不是热力学平衡
-------------------------------------
如果只写平衡态（中性分子在各室浓度相等），那么在培养液浓度被钳住的前提下，
核内浓度只由 pH 决定，**溶酶体放多少个都不影响核内** —— 平衡态下溶酶体只是个旁支水库。
可现实里溶酶体捕获确实造成耐药。差别在于真实稳态不是平衡态：

    跨膜内流（只有中性分子透膜） = P-gp 外排 + 溶酶体胞吐带走的量

有了这两条**不可逆**的损失通路，溶酶体才真正和细胞核抢药。

模型
----
弱碱，质子化态不透膜（Henderson–Hasselbalch）。记中性态浓度为 N，
某室 pH 为 p，则该室总浓度 D = N·(1 + 10^(pKa−p))。令

    f(p) ≝ 1 + 10^(pKa − p)          （该室的"捕获因子"）

四个室：培养液 e、胞质 c、细胞核 n、溶酶体 l。胞质与核之间交换快（核膜有孔），
按平衡处理；核内另有 DNA 结合（多柔比星嵌入），只有游离药能交换。

未知量只有一个：胞质中性态浓度 N_c。稳态方程

    P_m·A_m·(N_e − N_c) = V_pgp·D_c/(K_pgp + D_c) + k_exo·V_l·D_l

左边是内流，右边是两条损失。D_c = N_c·f(pH_c)，D_l = N_c·f(pH_l)
（溶酶体内中性态与胞质相等 —— 溶酶体膜也是只透中性态，且溶酶体体积小、
不构成扩散瓶颈；这一步是近似，见 README 的局限）。

右边对 N_c 单调增、左边单调减，所以根唯一，二分即可。

读数
----
核内结合药量 B_n 驱动 DNA 损伤：

    E = B_n^g / (EC50^g + B_n^g)      （相对抑制率）

情境
----
细胞系：培养液 pH 7.4，胞质 pH 7.2 —— **内低外高**，弱碱略微往里走。
组织：  培养液（间质）pH 6.7，胞质 pH 7.4 —— **梯度反转**，弱碱被挡在外面。

这就是原表说的「可能判断错方向」。本模块把"方向"这件事做成可以求根的量。
"""

from __future__ import annotations

import numpy as np

# ---------------------------------------------------------------------------
# 基本量
# ---------------------------------------------------------------------------


def trap_factor(pKa, pH, charge: float = 1.0):
    """捕获因子 f = 1 + 10^(z·(pKa−pH))：总浓度 / 中性态浓度。

    z = +1 弱碱（质子化带正电，pH 越低 f 越大，被"质子化锁"困住）。
    z = −1 弱酸（去质子化带负电，pH 越**高** f 越大）。
    这一个符号决定了整条机制的方向 —— 见 `charge_flip`。

    指数直接取 10**x 会在差值很大时溢出；截到 12 个 pH 单位，远超生理范围。
    """
    x = np.minimum(charge * (np.asarray(pKa, float) - np.asarray(pH, float)), 12.0)
    return 1.0 + np.power(10.0, x)


def bound_nuclear(free, Bmax, Kd):
    """核内 DNA 结合量（单位点 Langmuir）。free 是核内**游离总浓度**。"""
    free = np.asarray(free, float)
    return Bmax * free / (Kd + free)


# ---------------------------------------------------------------------------
# 稳态
# ---------------------------------------------------------------------------


def _loss(p: dict, N_c):
    """给定胞质中性态浓度，两条不可逆损失通路的总速率。"""
    D_c = N_c * trap_factor(p["pKa"], p["pH_c"], p.get("charge", 1.0))
    D_l = N_c * trap_factor(p["pKa"], p["pH_l"], p.get("charge", 1.0))
    pgp = p["V_pgp"] * D_c / (p["K_pgp"] + D_c)
    exo = p["k_exo"] * p["V_lyso"] * D_l
    return pgp + exo


def _influx(p: dict, N_c, N_e):
    return p["P_m"] * p["A_m"] * (N_e - N_c)


def steady_state(p: dict, dose: float) -> dict:
    """解通量平衡稳态。dose 是培养液中的**总**药物浓度（µM）。

    返回各室浓度、核内结合量，以及一个诊断量 `accum`（胞质总 / 培养液总）。
    """
    N_e = dose / trap_factor(p["pKa"], p["pH_e"], p.get("charge", 1.0))
    if N_e <= 0:
        return dict(N_c=0.0, D_c=0.0, D_n_free=0.0, D_l=0.0, B_n=0.0,
                    accum=0.0, N_e=0.0)

    # 根在 (0, N_e) 内：N_c=0 时净流入 > 0，N_c=N_e 时净流入 = 0 而损失 > 0。
    g = lambda x: _influx(p, x, N_e) - _loss(p, x)
    lo, hi = 0.0, N_e
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0:
            lo = mid
        else:
            hi = mid
    N_c = 0.5 * (lo + hi)

    D_c = N_c * trap_factor(p["pKa"], p["pH_c"], p.get("charge", 1.0))
    D_n_free = N_c * trap_factor(p["pKa"], p["pH_n"], p.get("charge", 1.0))
    D_l = N_c * trap_factor(p["pKa"], p["pH_l"], p.get("charge", 1.0))
    B_n = float(bound_nuclear(D_n_free, p["Bmax"], p["Kd"]))
    # 可测量的那个量：整细胞药量 / 培养液药量（流式或 HPLC 读到的就是它）。
    # 胞质 + 核（游离 + 结合）+ 溶酶体，各按体积份额加权。
    cell = (p["V_cyt"] * D_c + p["V_nuc"] * (D_n_free + B_n)
            + p["V_lyso"] * D_l)
    return dict(N_c=float(N_c), D_c=float(D_c), D_n_free=float(D_n_free),
                D_l=float(D_l), B_n=B_n,
                accum=float(D_c / dose) if dose > 0 else 0.0,
                cell_accum=float(cell / dose) if dose > 0 else 0.0,
                N_e=float(N_e))


def inhibition(p: dict, dose: float) -> float:
    """相对抑制率：核内结合药量经 Hill 转成药效。"""
    B = steady_state(p, dose)["B_n"]
    g = p["g_hill"]
    return float(B ** g / (p["EC50_B"] ** g + B ** g)) if B > 0 else 0.0


# ---------------------------------------------------------------------------
# 两个情境
# ---------------------------------------------------------------------------


def scenario(p: dict, which: str) -> dict:
    """把 pH 三元组换成某个情境的值。其余参数共享。

    溶酶体 pH 不是常数：细胞花 ATP 维持它，而胞外酸化会挤占质子梯度的维持能力。
    这里写成线性耦合 pH_l = pH_l0 + beta·(7.4 − pH_e)，beta=0 表示完全不耦合。
    **beta 是这一条里唯一能让效应变号的参数** —— 见 `beta_flip`。
    """
    q = dict(p)
    if which == "cellline":
        q["pH_e"] = p["pH_e_line"]
        q["pH_c"] = p["pH_c_line"]
    elif which == "tissue":
        q["pH_e"] = p["pH_e_tissue"]
        q["pH_c"] = p["pH_c_tissue"]
    else:
        raise ValueError(which)
    q["pH_n"] = q["pH_c"] + p["dpH_nuc"]
    q["pH_l"] = p["pH_l"] + p.get("beta_lyso", 0.0) * (7.4 - q["pH_e"])
    return q


def gap(p: dict, dose: float) -> dict:
    """两个情境的相对抑制率落差（百分点）。正 = 细胞系高估。"""
    pl, pt = scenario(p, "cellline"), scenario(p, "tissue")
    sl, st = steady_state(pl, dose), steady_state(pt, dose)
    El = inhibition(pl, dose)
    Et = inhibition(pt, dose)
    return dict(E_cellline=El, E_tissue=Et, gap_pp=100.0 * (El - Et),
                B_cellline=sl["B_n"], B_tissue=st["B_n"],
                accum_cellline=sl["accum"], accum_tissue=st["accum"],
                cell_accum_cellline=sl["cell_accum"],
                cell_accum_tissue=st["cell_accum"],
                lyso_cellline=sl["D_l"], lyso_tissue=st["D_l"],
                pH_l_cellline=pl["pH_l"], pH_l_tissue=pt["pH_l"])


def gap_only(theta: dict, dose: float = None) -> float:
    """给敏感性分析用的标量接口。"""
    p = dict(theta)
    d = dose if dose is not None else p.get("dose", 1.0)
    return gap(p, d)["gap_pp"]


# ---------------------------------------------------------------------------
# 这一条的特产：方向翻转
# ---------------------------------------------------------------------------


def delta_pH_scan(p: dict, dose: float, dpH_range=(-1.5, 1.5), n: int = 121):
    """扫 ΔpH = pH_c − pH_e（保持 pH_c 固定，移动 pH_e），看落差何时变号。

    纯弱碱、无损失通路时，胞质/培养液的总浓度比恰好是 f(pH_c)/f(pH_e)，
    所以 ΔpH = 0 处比值为 1 —— 变号点应当就在 0。
    加上 P-gp 与溶酶体之后变号点会**偏离** 0，偏多少是这个函数要回答的问题。
    """
    out = []
    for d in np.linspace(dpH_range[0], dpH_range[1], n):
        q = dict(p)
        q["pH_c"] = p["pH_c"]
        q["pH_e"] = p["pH_c"] - d
        q["pH_n"] = q["pH_c"] + p["dpH_nuc"]
        s = steady_state(q, dose)
        out.append(dict(dpH=float(d), accum=s["accum"], B_n=s["B_n"],
                        E=inhibition(q, dose)))
    return out


def flip_point(p: dict, dose: float, lo: float = -2.0, hi: float = 2.0):
    """求 accum = 1 的那个 ΔpH（胞质总浓度既不富集也不排除的临界点）。"""
    def h(d):
        q = dict(p)
        q["pH_e"] = p["pH_c"] - d
        q["pH_n"] = q["pH_c"] + p["dpH_nuc"]
        return steady_state(q, dose)["accum"] - 1.0

    a, b = lo, hi
    fa, fb = h(a), h(b)
    if fa * fb > 0:
        return None
    for _ in range(70):
        m = 0.5 * (a + b)
        if h(m) * fa > 0:
            a = m
        else:
            b = m
    return float(0.5 * (a + b))


def equilibrium_check(p: dict, dose: float) -> dict:
    """自检：把两条损失通路关掉，稳态必须退回热力学平衡的闭式解。

    平衡时 N_c = N_e，于是 accum = f(pH_c)/f(pH_e)，与溶酶体无关。
    """
    q = dict(p, V_pgp=0.0, k_exo=0.0)
    s = steady_state(q, dose)
    analytic = float(trap_factor(p["pKa"], p["pH_c"], p.get("charge", 1.0))
                     / trap_factor(p["pKa"], p["pH_e"], p.get("charge", 1.0)))
    return dict(numeric=s["accum"], analytic=analytic,
                rel_err=abs(s["accum"] - analytic) / max(analytic, 1e-12),
                note=("关掉 P-gp 与溶酶体胞吐后，通量平衡必须退化为 "
                      "Henderson–Hasselbalch 平衡：accum = f(pH_c)/f(pH_e)。"
                      "这一步同时验证了求根区间与二分收敛。"))


def lysosome_matters_check(p: dict, dose: float) -> dict:
    """自检：溶酶体只在**有不可逆损失**时才影响核内药量。

    平衡态下（无 P-gp、无胞吐）把溶酶体体积放大 100 倍，核内游离浓度应当不变；
    打开胞吐后，同样的放大必须把核内药量显著压低。这条检查用来确认
    "为什么非写成通量平衡不可"这个论断在代码里是真的成立的。
    """
    big = dict(p)
    big["V_lyso"] = p["V_lyso"] * 100.0

    eq0 = steady_state(dict(p, V_pgp=0.0, k_exo=0.0), dose)["D_n_free"]
    eq1 = steady_state(dict(big, V_pgp=0.0, k_exo=0.0), dose)["D_n_free"]
    ne0 = steady_state(p, dose)["D_n_free"]
    ne1 = steady_state(big, dose)["D_n_free"]
    return dict(
        equilibrium_fold=float(eq1 / max(eq0, 1e-30)),
        nonequilibrium_fold=float(ne1 / max(ne0, 1e-30)),
        note=("平衡态下溶酶体体积 ×100 不改变核内游离浓度（倍数应为 1）；"
              "加上胞吐这条不可逆损失后，同样的放大把核内药量压低。"),
    )


def beta_flip(p: dict, dose: float, lo: float = 0.0, hi: float = 3.0):
    """求使**落差变号**的溶酶体耦合强度 beta*。

    为什么需要它：纯弱碱的 pH 效应是**单调**的 —— 胞外越酸，中性态越少，
    进得越少；胞质越碱，捕获越弱，留得越少。组织的"外酸内碱"在两个方向上
    都对弱碱不利，所以**光靠 pH 本身造不出方向翻转**。
    原表说「可能判断错方向」，在这个模型里只有一条路能做到：
    胞外酸化同时抬高溶酶体 pH，把药从溶酶体里放出来还给细胞核。
    beta* 就是这条路需要多强才够。返回 None 表示在 [lo,hi] 内根本翻不过来。
    """
    f = lambda b: gap(dict(p, beta_lyso=b), dose)["gap_pp"]
    fa, fb = f(lo), f(hi)
    if fa * fb > 0:
        return dict(found=False, gap_at_lo=float(fa), gap_at_hi=float(fb),
                    beta_star=None)
    a, b = lo, hi
    for _ in range(60):
        m = 0.5 * (a + b)
        if f(m) * fa > 0:
            a = m
        else:
            b = m
    return dict(found=True, beta_star=float(0.5 * (a + b)),
                gap_at_lo=float(fa), gap_at_hi=float(fb))


def monotone_check(p: dict, dose: float, n: int = 25) -> dict:
    """自检：beta=0 时，落差对胞外 pH 必须是**单调**的（没有翻转）。

    这是上面那段论证的数值版本 —— 如果扫出来不单调，说明我的推理错了。
    """
    q = dict(p, beta_lyso=0.0)
    gaps = []
    for pe in np.linspace(6.2, 7.6, n):
        r = dict(q, pH_e_tissue=float(pe))
        gaps.append(gap(r, dose)["gap_pp"])
    g = np.asarray(gaps)
    d = np.diff(g)
    return dict(pH_e=list(np.linspace(6.2, 7.6, n)), gap_pp=[float(x) for x in g],
                monotone=bool(np.all(d <= 1e-9) or np.all(d >= -1e-9)),
                sign_changes=int(np.sum(np.sign(g[:-1]) * np.sign(g[1:]) < 0)),
                note="beta=0 时胞外 pH 对落差的影响应当单调且不变号。")


def pH_c_flip(p: dict, dose: float, lo: float = 5.5, hi: float = 8.0):
    """求使落差变号的**组织胞质 pH**。

    闭式参照（忽略 P-gp 与溶酶体的平衡近似）：落差为零要求两情境的捕获比相等，

        f(pH_c,组织) / f(pH_e,组织) = f(pH_c,细胞系) / f(pH_e,细胞系)

    对弱碱可直接解出 pH_c*。数值解会与它差一点（因为有不可逆损失），
    差多少本身就是"损失通路有多重要"的度量。
    """
    f = lambda x: gap(dict(p, pH_c_tissue=x), dose)["gap_pp"]
    fa, fb = f(lo), f(hi)
    z = p.get("charge", 1.0)
    ratio = (trap_factor(p["pKa"], p["pH_c_line"], z)
             / trap_factor(p["pKa"], p["pH_e_line"], z))
    target = ratio * trap_factor(p["pKa"], p["pH_e_tissue"], z)
    analytic = (float(p["pKa"] - z * np.log10(max(target - 1.0, 1e-12)))
                if target > 1.0 else None)
    if fa * fb > 0:
        return dict(found=False, pH_c_star=None, analytic=analytic,
                    gap_at_lo=float(fa), gap_at_hi=float(fb))
    a, b = lo, hi
    for _ in range(60):
        m = 0.5 * (a + b)
        if f(m) * fa > 0:
            a = m
        else:
            b = m
    num = float(0.5 * (a + b))
    return dict(found=True, pH_c_star=num, analytic=analytic,
                abs_diff=(abs(num - analytic) if analytic else None),
                gap_at_lo=float(fa), gap_at_hi=float(fb))


def charge_flip(p: dict, dose: float) -> dict:
    """同一套 pH、同一个 pKa，把药从弱碱换成弱酸，方向就反过来。

    这才是这一条真正的"方向"问题：**不是 pH 不确定造成方向不稳，
    而是电荷类型决定方向**。组织的"外酸内碱"对弱碱处处不利，对弱酸处处有利。
    """
    out = {}
    for name, z in (("弱碱 (z=+1)", 1.0), ("弱酸 (z=−1)", -1.0)):
        g = gap(dict(p, charge=z), dose)
        out[name] = dict(gap_pp=g["gap_pp"], E_cellline=g["E_cellline"],
                         E_tissue=g["E_tissue"],
                         cell_accum_cellline=g["cell_accum_cellline"],
                         cell_accum_tissue=g["cell_accum_tissue"])
    return out


def base_sign_theorem(p: dict, dose: float, n: int = 15) -> dict:
    """自检：对弱碱，只要组织"外更酸、内更碱"，落差**恒正**。

    论证：N_e = dose/f(pH_e)，pH_e 降低 ⇒ f 增大 ⇒ 可透膜的中性态变少；
    同时 pH_c 升高 ⇒ f(pH_c) 变小 ⇒ 胞内捕获变弱。两件事都减少核内药量，
    方向一致、不互相抵消，所以不存在翻转。
    这里在 pH_e ∈ [6.2,7.4]×pH_c ∈ [7.2,7.8] 的网格上穷举验证。
    """
    neg = 0
    vals = []
    for pe in np.linspace(6.2, 7.4, n):
        for pc in np.linspace(7.2, 7.8, n):
            g = gap(dict(p, charge=1.0, pH_e_tissue=float(pe),
                         pH_c_tissue=float(pc)), dose)["gap_pp"]
            vals.append(g)
            if g < -1e-9:
                neg += 1
    return dict(n_grid=len(vals), n_negative=neg, min_gap_pp=float(min(vals)),
                max_gap_pp=float(max(vals)), holds=bool(neg == 0),
                note=("弱碱 + 组织外酸内碱 ⇒ 落差恒正。"
                      "原表写「若胞内 pH 未知，方向可能不稳定」—— "
                      "在这个模型里方向是**稳**的，不稳的是幅度。"))
