"""D13：基质硬度 → 分子离合器 → FAK/ERK 旁路 → RAF 抑制剂失效（机制 13 + 21 + 14）。

原表第 13 行（BRAF 突变黑色素瘤 / RAF 抑制剂 / 整合素 β1、FAK、Src）：
「成纤维细胞重塑基质后，黏附信号可能恢复 ERK。**硬塑料培养难以代表组织。**」
第 21 行（人间充质干细胞 / YAP-TAZ）：
「终末基底相同，但**既往硬度和暴露时长不同**，可能长期偏移分化状态。」
第 14 行：「不同三维体系的变化方向**可相反**。」

这一条带两样前十二条都没有的数学：

**一、非单调。** 分子离合器（Chan–Odde / Elosegui-Artola）里，力的传递对刚度
是**双相**的：太软则肌动蛋白逆流带不动黏附斑（载荷建立不起来），太硬则
黏附键在载荷达到阈值前就断（寿命随力指数下降）。中间存在一个**最优刚度**。

这正好和 D11 相反。D11 证明了落差**恒正**（符号定理）；这里落差的**符号
依赖于两个情境各自落在峰的哪一侧**，所以同一条机制既能让组织更耐药、
也能让组织更敏感 —— 「不同三维体系的变化方向可相反」在数学上就是这件事。

**二、非马尔可夫。** 机械记忆把当前状态变成**历史的泛函**：

    dM/dt = (Y(t) − M) / tau_mem

M 是记忆变量（核 YAP 的慢积分），tau_mem 是衰减时标。换基底之后 M 不会
立刻跟上，于是**同一个终末基底上的两群细胞可以有不同的通路状态**。

实验含义很直接：所有「软基底实验」都是在塑料上扩增之后做的，
而塑料的记忆要若干天才洗得掉 —— 读数窗口短于洗脱时间时，
你以为在测软基底，其实在测塑料。
"""

from __future__ import annotations

import numpy as np

# ---------------------------------------------------------------- 离合器 ----


def clutch_force(p: dict, E: float | np.ndarray):
    """分子离合器稳态：给定基质刚度 E（kPa），返回单键平均载荷与接合率。

    平均场近似。刚度**必须**从加载速率进来，这是整个双相的来源：

      k_eff = k_c·k_sub / (n_eng·k_c + k_sub)       离合器弹簧与基质串联
      r     = k_eff · v                             单键加载速率
      F_b   = F_b0 · ln(1 + r·tau_0/F_b0)           恒速加载下滑移键的平均断裂力
      tau_b = F_b / r                               键的平均在位时长
      frac  = tau_b / (tau_b + 1/k_on)              接合比例
      v     = v_max / (1 + T/F_stall)               载荷拖慢逆流
      T     = n_eng · F_b                           牵引力

    两个极限决定了峰在中间：

      **很软** k_sub→0 ⇒ k_eff→k_sub/n_eng → 0 ⇒ r→0 ⇒ F_b ≈ r·tau_0 → 0。
               键活得久，却几乎不受力 ⇒ T→0。
      **很硬** k_sub→∞ ⇒ k_eff→k_c ⇒ r = k_c·v 很大。F_b 只随 r **对数**增长，
               而 tau_b = F_b/r 按 1/r 下降 ⇒ frac → k_on·F_b/r。
               于是 T ≈ N·k_on·F_b²/r，分母线性、分子对数平方 ⇒ **下降**。

    所以 T(E) 在中间取最大值 —— 不是硬就一定拉得动。
    """
    E = np.asarray(E, dtype=float)
    k_sub = p["k_sub_coef"] * E                      # pN/nm，与刚度成正比
    N = p["n_clutch"]

    n_eng = np.full_like(E, max(N * 0.5, p["n_eng_min"]))
    T = np.zeros_like(E)
    for _ in range(300):
        v = p["v_max"] / (1.0 + T / p["F_stall"])
        k_eff = p["k_c"] * k_sub / (n_eng * p["k_c"] + k_sub)
        r = np.maximum(k_eff * v, 1e-12)
        F_b = p["F_b0"] * np.log1p(r * p["tau_0"] / p["F_b0"])
        tau_b = F_b / r
        frac = tau_b / (tau_b + 1.0 / p["k_on"])
        n_new = np.maximum(N * frac, p["n_eng_min"])
        T_new = n_new * F_b
        n_eng = 0.6 * n_eng + 0.4 * n_new
        T = 0.6 * T + 0.4 * T_new
    return dict(F_total=T, F_bond=F_b, engaged_frac=frac,
                n_engaged=n_eng, k_eff=k_eff, load_rate=r,
                bond_lifetime=tau_b, retrograde_v=v)


def traction(p: dict, E, ligand: float | np.ndarray = 1.0):
    """牵引力 = 单键载荷 × 接合键数 × 配体密度修正。这是双相的那个量。"""
    c = clutch_force(p, E)
    lig = np.asarray(ligand, dtype=float)
    avail = lig / (p["K_lig"] + lig)
    return c["F_total"] * avail


def pFAK(p: dict, E, ligand=1.0):
    """pFAK：牵引力经一个 Hill 读出（原表第 10 列点名要测的量）。"""
    T = traction(p, E, ligand)
    h = p["h_fak"]
    return T ** h / (p["T_fak"] ** h + T ** h)


# ------------------------------------------------------- 通路与机械记忆 ----


def yap_nuclear(p: dict, E, ligand=1.0):
    """核 YAP：牵引力的另一个读出，阈值更高（需要更大的力才入核）。"""
    T = traction(p, E, ligand)
    h = p["h_yap"]
    return T ** h / (p["T_yap"] ** h + T ** h)


def memory_trajectory(p: dict, history: list, dt: float = 0.5):
    """按基底历史积分记忆变量 M。

    history = [(E, ligand, duration_h), ...]，依次施加。
    M 的初值取第一段的稳态（细胞在那个基底上已经待够久了）。
    返回每段结束时的 M，以及整条轨迹。
    """
    E0, L0, _ = history[0]
    M = float(yap_nuclear(p, E0, L0))
    tau = p["tau_mem"]
    out, traj = [], [M]
    for (E, lig, dur) in history:
        target = float(yap_nuclear(p, E, lig))
        n = max(int(round(dur / dt)), 1)
        for _ in range(n):
            M += (target - M) / tau * dt
            traj.append(M)
        out.append(M)
    return dict(M_end=out, trajectory=np.array(traj), M_final=M)


def erk_rescue(p: dict, E, ligand=1.0, M=None):
    """黏附对 ERK 的回补。

    原表第 7 列：「高黏附情景下 RAF 仍受抑，FAK 与 ERK 恢复且残存细胞增多。」
    建模成两条并行输入：**当前**的 pFAK，和**记忆**变量 M（既往硬度留下的偏移）。
    """
    f = pFAK(p, E, ligand)
    m = f if M is None else np.asarray(M, dtype=float)
    return p["w_fak"] * f + p["w_mem"] * m


def erk_activity(p: dict, E, ligand=1.0, drug=0.0, M=None):
    """ERK 活性 = RAF 通路（被药压住）+ 黏附回补，再过一个饱和。"""
    raf = 1.0 / (1.0 + drug / p["IC50_raf"])
    raw = raf + erk_rescue(p, E, ligand, M)
    return raw / (1.0 + raw / p["E_max_erk"])


def growth(p: dict, E, ligand=1.0, drug=0.0, M=None):
    """净增长率：ERK 超过阈值才增殖。"""
    a = erk_activity(p, E, ligand, drug, M)
    h = p["h_growth"]
    return p["g_max"] * a ** h / (p["A_star"] ** h + a ** h)


def inhibition(p: dict, E, ligand=1.0, M=None, M_veh=None):
    """相对抑制率：加药 vs 同背景溶剂对照。

    溶剂对照必须用**同一个记忆状态**（M_veh 默认等于 M）——
    否则就把记忆效应算进药效里了。
    """
    g0 = growth(p, E, ligand, 0.0, M if M_veh is None else M_veh)
    g1 = growth(p, E, ligand, p["dose"], M)
    g0 = np.asarray(g0, dtype=float)
    return np.where(g0 <= 1e-9, 0.0,
                    np.maximum(0.0, 1.0 - np.asarray(g1, dtype=float) / g0))


# ------------------------------------------------------------- 两个情境 ----


def scenario(p: dict, which: str) -> dict:
    """细胞系＝硬塑料（GPa 量级）；组织＝重塑后的基质（kPa 量级）。"""
    q = dict(p)
    if which == "cellline":
        q["E"] = p["E_plastic"]
        q["ligand"] = p["ligand_plastic"]
    else:
        q["E"] = p["E_tissue"]
        q["ligand"] = p["ligand_tissue"]
    return q


def gap(p: dict, use_memory: bool = True) -> dict:
    """两个情境的相对抑制率落差。"""
    a, b = scenario(p, "cellline"), scenario(p, "tissue")
    if use_memory:
        # 组织实验的真实做法：先在塑料上扩增，再铺到软基底，等 T_adapt 小时
        hist = [(p["E_plastic"], p["ligand_plastic"], p["T_expand"]),
                (b["E"], b["ligand"], p["T_adapt"])]
        Mb = memory_trajectory(p, hist)["M_final"]
        Ma = float(yap_nuclear(p, a["E"], a["ligand"]))   # 一直在塑料上
    else:
        Ma = None
        Mb = None
    Ea = inhibition(a, a["E"], a["ligand"], Ma)
    Eb = inhibition(b, b["E"], b["ligand"], Mb)
    Ea, Eb = float(np.asarray(Ea).ravel()[0]), float(np.asarray(Eb).ravel()[0])
    return dict(E_cellline=Ea, E_tissue=Eb, gap_pp=100.0 * (Ea - Eb),
                M_cellline=Ma, M_tissue=Mb)


def gap_only(theta: dict, use_memory: bool = True) -> np.ndarray:
    """向量化：供蒙特卡洛与 Sobol 用。"""
    keys = list(theta.keys())
    n = len(np.atleast_1d(theta[keys[0]]))
    out = np.empty(n)
    for i in range(n):
        p = {k: (float(np.atleast_1d(theta[k])[i])
                 if np.ndim(theta[k]) else float(theta[k])) for k in keys}
        try:
            out[i] = gap(p, use_memory)["gap_pp"]
        except Exception:
            out[i] = np.nan
    return out


# ----------------------------------------------------------------- 自检 ----


def biphasic_check(p: dict, n: int = 400) -> dict:
    """确认牵引力对刚度确实是双相的 —— 这是整条机制的前提。

    如果单调，那就退化成 D11 那种「符号恒定」的情形，本 demo 没有意义。
    """
    E = np.geomspace(p["E_scan_lo"], p["E_scan_hi"], n)
    T = traction(p, E, p["ligand_tissue"])
    i = int(np.argmax(T))
    interior = 0 < i < n - 1
    return dict(E_optimal=float(E[i]), T_max=float(T[i]),
                T_at_lo=float(T[0]), T_at_hi=float(T[-1]),
                is_biphasic=bool(interior and T[i] > 1.02 * max(T[0], T[-1])),
                peak_is_interior=bool(interior),
                fold_over_soft=float(T[i] / max(T[0], 1e-12)),
                fold_over_stiff=float(T[i] / max(T[-1], 1e-12)))


def memory_check(p: dict) -> dict:
    """自检：记忆变量在足够长的单一基底上必须收敛到该基底的稳态。"""
    for E in (p["E_plastic"], p["E_tissue"]):
        ss = float(yap_nuclear(p, E, p["ligand_tissue"]))
        got = memory_trajectory(
            p, [(E, p["ligand_tissue"], 40.0 * p["tau_mem"])])["M_final"]
        if abs(got - ss) > 1e-6 * max(abs(ss), 1.0):
            return dict(ok=False, E=float(E), steady=ss, got=float(got))
    # 洗脱：从塑料换到软基底，M 必须单调趋向软基底的稳态
    ss_soft = float(yap_nuclear(p, p["E_tissue"], p["ligand_tissue"]))
    tr = memory_trajectory(
        p, [(p["E_plastic"], p["ligand_plastic"], 200.0),
            (p["E_tissue"], p["ligand_tissue"], 10.0 * p["tau_mem"])]
    )["trajectory"]
    d = np.diff(tr[int(200.0 / 0.5):])
    monotone = bool(np.all(d <= 1e-12) or np.all(d >= -1e-12))
    return dict(ok=True, monotone_washout=monotone,
                steady_soft=ss_soft, reached=float(tr[-1]))


def washout_time(p: dict, frac: float = 0.9) -> dict:
    """塑料记忆洗到软基底稳态的 frac 需要多久 —— 直接给实验排期用。"""
    tau = p["tau_mem"]
    # 一阶线性：M(t) = ss + (M0 − ss)·exp(−t/tau)
    t = -tau * np.log(1.0 - frac)
    return dict(tau_mem_h=float(tau), t_frac_h=float(t), frac=frac,
                t_90_h=float(-tau * np.log(0.1)),
                passages=float(t / p["T_passage"]))


def history_pair(p: dict, T_read: float = None) -> dict:
    """原表第 21 行第 8 列要的那两组：**终末基底相同，既往硬度不同**。

    甲组：塑料上扩增 → 铺到软基底，读数在 T_read 小时后
    乙组：软基底上扩增 → 同一块软基底，同一时刻读数

    两组的当下环境一模一样。任何差异都只能来自记忆。
    """
    T = p["T_adapt"] if T_read is None else T_read
    Ef, Lf = p["E_tissue"], p["ligand_tissue"]
    m_plastic = memory_trajectory(
        p, [(p["E_plastic"], p["ligand_plastic"], p["T_expand"]),
            (Ef, Lf, T)])["M_final"]
    m_soft = memory_trajectory(p, [(Ef, Lf, p["T_expand"] + T)])["M_final"]
    E_plastic_hist = float(np.asarray(inhibition(p, Ef, Lf, m_plastic)).ravel()[0])
    E_soft_hist = float(np.asarray(inhibition(p, Ef, Lf, m_soft)).ravel()[0])
    return dict(T_read_h=float(T),
                M_from_plastic=float(m_plastic), M_from_soft=float(m_soft),
                E_from_plastic=E_plastic_hist, E_from_soft=E_soft_hist,
                history_artifact_pp=100.0 * (E_soft_hist - E_plastic_hist))


def sign_flip_stiffness(p: dict, lo: float = None, hi: float = None,
                        n: int = 600) -> dict:
    """落差变号的那个刚度 —— 这一条的核心临界点。

    与 D11 正相反：那里证明了符号不可能翻；这里符号**由一个可测量的量决定**。
    """
    lo = p["E_scan_lo"] if lo is None else lo
    hi = p["E_scan_hi"] if hi is None else hi
    E = np.geomspace(lo, hi, n)
    g = np.array([gap(dict(p, E_tissue=float(e)))["gap_pp"] for e in E])
    s = np.sign(g)
    idx = np.where(s[:-1] * s[1:] < 0)[0]
    roots = []
    for i in idx:
        a, b = float(E[i]), float(E[i + 1])
        ga, gb = float(g[i]), float(g[i + 1])
        # 对数刻度上线性插值
        w = ga / (ga - gb)
        roots.append(float(np.exp(np.log(a) + w * (np.log(b) - np.log(a)))))
    return dict(E_scan=E, gap_scan=g, sign_flips=roots,
                n_flips=len(roots),
                gap_at_soft=float(g[0]), gap_at_stiff=float(g[-1]),
                gap_min=float(g.min()), gap_max=float(g.max()),
                E_at_min=float(E[int(np.argmin(g))]),
                E_at_max=float(E[int(np.argmax(g))]))


def control_growth_penalty(p: dict) -> dict:
    """软基底上溶剂对照长得慢多少 —— 直接决定那一组要做多久、做几个平行。

    相对抑制率的精度随对照的倍增数下降。对照只长 d 个倍增时，
    同样的相对误差需要的细胞数按 1/d^2 放大（倍增数进入分母两次：
    一次在信号，一次在计数噪声）。
    """
    T = p["T_readout_h"]
    g_plastic = float(np.asarray(growth(p, p["E_plastic"],
                                        p["ligand_plastic"], 0.0)).ravel()[0])
    g_tissue = float(np.asarray(growth(p, p["E_tissue"],
                                       p["ligand_tissue"], 0.0)).ravel()[0])
    d_p = g_plastic * T / np.log(2.0)
    d_t = g_tissue * T / np.log(2.0)
    return dict(doublings_plastic=d_p, doublings_tissue=d_t,
                ratio=d_t / max(d_p, 1e-12),
                n_fold_for_equal_precision=float((d_p / max(d_t, 1e-12)) ** 2),
                T_needed_h=float(T * d_p / max(d_t, 1e-12)))
