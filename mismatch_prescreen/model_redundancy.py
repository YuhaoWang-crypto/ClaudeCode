"""D12 — 同源蛋白功能冗余（机制 04）。

原表第 04 行：Z-138 套细胞淋巴瘤、EZH2 抑制与 EZH1 补偿。
「靶点受抑后，同源酶仍能维持部分功能。**单靶点读数可能高估增殖抑制。**」
失效信号：「EZH2 降低后 EZH1 上调或仍活跃，H3K27me3 部分保留，细胞继续增殖。」

这一条有两个**互相独立**的失配来源，而原表只点了第一个：

1. **旁系同源酶缓冲**（原表说的）：EZH1 顶上，H3K27me3 部分保留。
2. **复制稀释速率**（原表没说）：H3K27me3 主要靠细胞分裂稀释掉 ——
   新合成的组蛋白是空白的。细胞系一天一倍，组织可能五天一倍。
   **同样抑制 EZH2，慢分裂的组织里这个标记几乎掉不下来。**

第二条是这个模型算出来才看见的，而且它往往比第一条更大。模块里专门做了分解。

模型
----
共享底物池上的两酶竞争 + 一阶清除：

    dM/dt = (k2·a2 + k1·a1_eff)·(1 − M/M_max) − (d_kdm + ln2/T_div)·M

- a2 = 1/(1 + C/IC50_2)                  药对 EZH2 的抑制
- a1 = r10/(1 + C/IC50_1)                药对 EZH1 的抑制（选择性抑制剂 IC50_1 ≫ IC50_2）
- a1_eff = a1·(1 + α·max(0, 1 − M/M0)^q) **补偿**：标记掉下去，EZH1 被转录上调

增殖需要标记（在 EZH2 依赖的淋巴瘤里标记丢失 ⇒ 分化/停滞）：

    g(M) = g_max · M^h / (M*^h + M^h)

读数用"群体倍增数的相对下降"，和前面几条的相对抑制率同口径。
"""

from __future__ import annotations

import numpy as np

LN2 = float(np.log(2.0))


# ---------------------------------------------------------------------------
# 核心
# ---------------------------------------------------------------------------


def activities(p: dict, C: float, M, M0: float):
    """当前药物浓度与标记水平下，两个酶的有效活性。"""
    a2 = p["k2"] / (1.0 + C / p["IC50_2"])
    a1 = p["k1"] / (1.0 + C / p["IC50_1"])
    if p["alpha"] > 0 and M0 > 0:
        deficit = np.maximum(0.0, 1.0 - np.asarray(M, float) / M0)
        a1 = a1 * (1.0 + p["alpha"] * deficit ** p["q"])
    return a2, a1


def clearance(p: dict) -> float:
    """标记的总清除速率：去甲基化酶 + 复制稀释。

    复制稀释是 ln2/T_div —— 每分裂一次，新组蛋白把标记摊薄一半。
    **这一项在慢分裂组织里几乎消失**，是本条第二个失配来源。
    """
    return p["d_kdm"] + LN2 / p["T_div"]


def steady_mark(p: dict, C: float = 0.0, iters: int = 200) -> float:
    """给定药物浓度下 H3K27me3 的稳态。

    有补偿时方程对 M 是非线性的（a1_eff 依赖 M），而且补偿项让右端**非单调**，
    所以不能用定点迭代（会在陡补偿下进 2-周期，这个坑在 D3 踩过）。
    改用二分：定义 h(M) = 生成(M) − 清除(M)，h 在 [0, M_max] 上由正变负。
    """
    M0 = _steady_no_comp(p, 0.0)
    d = clearance(p)

    def h(M):
        a2, a1 = activities(p, C, M, M0)
        return (a2 + a1) * (1.0 - M / p["M_max"]) - d * M

    lo, hi = 0.0, p["M_max"]
    if h(hi) > 0:
        return float(hi)
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if h(mid) > 0:
            lo = mid
        else:
            hi = mid
    return float(0.5 * (lo + hi))


def _steady_no_comp(p: dict, C: float) -> float:
    """关掉补偿时的稳态 —— 线性，有闭式解。也用来定义"未处理基线" M0。

        (a2+a1)(1 − M/M_max) = d·M  ⇒  M = (a2+a1)·M_max / (d·M_max + a2+a1)
    """
    a2 = p["k2"] / (1.0 + C / p["IC50_2"])
    a1 = p["k1"] / (1.0 + C / p["IC50_1"])
    s = a2 + a1
    d = clearance(p)
    return float(s * p["M_max"] / (d * p["M_max"] + s))


def mark_trajectory(p: dict, C: float, T: float, dt: float = 0.25) -> dict:
    """从未处理稳态出发，加药后标记随时间的轨迹。

    为什么要轨迹而不是稳态：标记的弛豫时间是 1/d，慢分裂时可达上百小时。
    不过在本条的名义参数下（组织弛豫 ~102 h，读数窗 336 h）标记其实**来得及**
    走到新稳态 —— 所以稀释这一份不是靠"没来得及掉"，而是靠**新稳态本身更高**。
    这一点是算出来才确认的，和我最初的猜测相反；轨迹仍然保留，因为短窗口
    （72 h）下滞后确实开始起作用，而且读数窗口是可以拖的滑块。
    """
    M0 = _steady_no_comp(p, 0.0)
    n = int(round(T / dt))
    M = np.empty(n + 1)
    M[0] = M0
    d = clearance(p)
    for i in range(n):
        a2, a1 = activities(p, C, M[i], M0)
        dM = (a2 + a1) * (1.0 - M[i] / p["M_max"]) - d * M[i]
        M[i + 1] = max(M[i] + dM * dt, 0.0)
    return dict(t=np.arange(n + 1) * dt, M=M, M0=M0, dt=dt)


def growth_rate(p: dict, M):
    """标记水平 → 净增长速率。标记丢失则停滞。"""
    M = np.asarray(M, float)
    h = p["h_growth"]
    return p["g_max"] * M ** h / (p["M_star"] ** h + M ** h)


def doublings(p: dict, C: float, T: float, dt: float = 0.25) -> float:
    """T 小时内的群体倍增数（∫g dt / ln2）。"""
    tr = mark_trajectory(p, C, T, dt)
    g = growth_rate(p, tr["M"])
    return float(np.trapezoid(g, dx=dt) / LN2)


def inhibition(p: dict, C: float, T: float, dt: float = 0.25) -> float:
    """相对抑制率：倍增数相对溶剂对照下降了几成。"""
    d_veh = doublings(p, 0.0, T, dt)
    if d_veh <= 1e-9:
        return 0.0
    return float(max(0.0, 1.0 - doublings(p, C, T, dt) / d_veh))


# ---------------------------------------------------------------------------
# 两个情境与分解
# ---------------------------------------------------------------------------


def scenario(p: dict, which: str) -> dict:
    """细胞系 vs 组织。只有三件事不同：分裂速度、EZH1 丰度、补偿强度。"""
    q = dict(p)
    if which == "cellline":
        q["T_div"] = p["T_div_line"]
        q["k1"] = p["k1_line"]
        q["alpha"] = p["alpha_line"]
    elif which == "tissue":
        q["T_div"] = p["T_div_tissue"]
        q["k1"] = p["k1_tissue"]
        q["alpha"] = p["alpha_tissue"]
    else:
        raise ValueError(which)
    return q


def gap(p: dict, C: float = None, T: float = None, dt: float = 0.25) -> dict:
    C = p["dose"] if C is None else C
    T = p["T_readout"] if T is None else T
    pl, pt = scenario(p, "cellline"), scenario(p, "tissue")
    El, Et = inhibition(pl, C, T, dt), inhibition(pt, C, T, dt)
    trl = mark_trajectory(pl, C, T, dt)
    trt = mark_trajectory(pt, C, T, dt)
    return dict(E_cellline=El, E_tissue=Et, gap_pp=100.0 * (El - Et),
                mark_rel_cellline=float(trl["M"][-1] / trl["M0"]),
                mark_rel_tissue=float(trt["M"][-1] / trt["M0"]),
                M0_cellline=trl["M0"], M0_tissue=trt["M0"])


def gap_only(theta: dict, C: float = None, T: float = None) -> float:
    return gap(dict(theta), C, T)["gap_pp"]


def decompose(p: dict, C: float = None, T: float = None,
              dt: float = 0.25) -> dict:
    """把落差拆成"旁系同源酶"和"复制稀释"两份，外加交互项。

    做法同 D7：逐个把组织的那一面换成细胞系的值，看落差掉多少。
    两个单独效应之和与总落差的差额就是交互项 —— 这一条交互常常不小，
    因为慢分裂同时放大了 EZH1 的相对贡献。
    """
    C = p["dose"] if C is None else C
    T = p["T_readout"] if T is None else T
    El = inhibition(scenario(p, "cellline"), C, T, dt)

    def E_t(**over):
        q = scenario(p, "tissue")
        q.update(over)
        return inhibition(q, C, T, dt)

    full = El - E_t()
    only_div = El - E_t(k1=p["k1_line"], alpha=p["alpha_line"])   # 只剩分裂慢
    only_par = El - E_t(T_div=p["T_div_line"])                    # 只剩旁系同源
    inter = full - only_div - only_par
    return dict(total_pp=100.0 * full, dilution_pp=100.0 * only_div,
                paralog_pp=100.0 * only_par, interaction_pp=100.0 * inter,
                dilution_share=float(only_div / full) if abs(full) > 1e-12 else 0.0,
                paralog_share=float(only_par / full) if abs(full) > 1e-12 else 0.0)


# ---------------------------------------------------------------------------
# 原表要的那四组：对照 / 各单独 / 联合
# ---------------------------------------------------------------------------


def four_arms(p: dict, which: str, T: float = None, dt: float = 0.25) -> dict:
    """「对照、各单独干预和联合干预，确认两靶点均受到影响。」

    联合干预建模成额外压低 EZH1 活性（EZH1 抑制剂或敲低），
    用 `combo_knockdown` 表示残余份额。

    四个臂都相对**同一个**对照（未加药、未敲低）归一化。这一点不能省：
    早先的写法让每个臂除自己的溶剂对照，于是单敲低臂恒等于 0 —— 那是定义
    造出来的，不是算出来的 —— 而联合臂和单药臂的分母也不是同一个，
    `combo_benefit_pp` 相减没有意义。
    """
    T = p["T_readout"] if T is None else T
    q = scenario(p, which)
    kd = p["combo_knockdown"]
    # 四个臂必须除同一个分母 —— 未处理、未敲低的那个对照。
    # 如果每个臂各除各的溶剂对照，单敲低臂会按构造恒等于 0，
    # 而联合臂与单药臂用的是两个不同的分母，相减没有意义。
    ref = doublings(q, 0.0, T, dt)
    if ref <= 1e-9:
        rel = lambda _p, _C: 0.0
    else:
        rel = lambda _p, _C: float(max(0.0, 1.0 - doublings(_p, _C, T, dt) / ref))
    q_kd = dict(q, k1=q["k1"] * kd)
    veh = rel(q, 0.0)
    ezh2 = rel(q, p["dose"])
    ezh1 = rel(q_kd, 0.0)
    both = rel(q_kd, p["dose"])
    return dict(vehicle=veh, ezh2_only=ezh2, ezh1_only=ezh1, both=both,
                combo_benefit_pp=100.0 * (both - ezh2),
                bliss_expected=float(ezh2 + ezh1 - ezh2 * ezh1),
                excess_over_bliss_pp=100.0 * (both - (ezh2 + ezh1
                                                      - ezh2 * ezh1)))


def combo_value(p: dict, T: float = None, dt: float = 0.25) -> dict:
    """联合干预在两个情境里各值多少 —— 这是"要不要加这组"的直接依据。"""
    a = four_arms(p, "cellline", T, dt)
    b = four_arms(p, "tissue", T, dt)
    return dict(cellline=a, tissue=b,
                benefit_gap_pp=b["combo_benefit_pp"] - a["combo_benefit_pp"])


# ---------------------------------------------------------------------------
# 自检
# ---------------------------------------------------------------------------


def steady_check(p: dict) -> dict:
    """自检：关掉补偿时，二分解必须等于闭式解。

    p 可以是原始参数（含 *_line / *_tissue）或已经 scenario 过的；
    前者先解析到细胞系情境。
    """
    q = dict(scenario(p, "cellline") if "k1" not in p else p, alpha=0.0)
    out = []
    for C in (0.0, p["IC50_2"], 10.0 * p["IC50_2"]):
        num = steady_mark(q, C)
        ana = _steady_no_comp(q, C)
        out.append(dict(C=float(C), numeric=num, analytic=ana,
                        rel_err=abs(num - ana) / max(ana, 1e-12)))
    return dict(rows=out, max_rel_err=max(r["rel_err"] for r in out),
                note="补偿关掉后方程对 M 线性，有闭式解；二分必须复现它。")


def relaxation_check(p: dict) -> dict:
    """自检：轨迹跑够长必须收敛到稳态；弛豫时标约为 1/清除率。

    同时报出**弛豫时间与实验窗口之比** —— 这个比值才是本条的要害：
    比值远大于 1 时，组织里的标记在整个实验窗口内几乎没动。
    """
    rows = []
    for which in ("cellline", "tissue"):
        q = scenario(p, which)
        d = clearance(q)
        tau = 1.0 / d
        long = mark_trajectory(q, p["dose"], 40.0 * tau, dt=max(tau / 40, 0.05))
        ss = steady_mark(q, p["dose"])
        rows.append(dict(scenario=which, tau_h=float(tau),
                         readout_h=float(p["T_readout"]),
                         ratio=float(tau / p["T_readout"]),
                         traj_end=float(long["M"][-1]), steady=ss,
                         rel_err=abs(long["M"][-1] - ss) / max(ss, 1e-12),
                         dilution_share_of_clearance=float(
                             (LN2 / q["T_div"]) / d)))
    return dict(rows=rows, max_rel_err=max(r["rel_err"] for r in rows),
                note=("长时间积分必须收敛到二分求得的稳态。"
                      "ratio = 弛豫时标 / 读数窗口，远大于 1 意味着"
                      "组织里的标记在整个实验窗口内几乎没动。"))


def no_paralog_check(p: dict, T: float = None) -> dict:
    """自检：把 EZH1 彻底拿掉（k1=0、α=0），两个情境的差别只剩分裂速度。

    用来确认 `decompose` 的分解不是在重复计数。
    """
    T = p["T_readout"] if T is None else T
    q = dict(p, k1_line=0.0, k1_tissue=0.0, alpha_line=0.0, alpha_tissue=0.0)
    g = gap(q, p["dose"], T)
    d = decompose(q, p["dose"], T)
    return dict(gap_pp=g["gap_pp"], paralog_pp=d["paralog_pp"],
                dilution_pp=d["dilution_pp"],
                note=("拿掉 EZH1 之后，paralog 那一份必须塌到 0，"
                      "整条落差应当全部记到复制稀释头上。"))
