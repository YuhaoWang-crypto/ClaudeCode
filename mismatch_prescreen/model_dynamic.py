"""Demo 10：MCF7 / DNA 损伤 / p53 脉冲还是持续（机制 18 + 05）。

原表第 18 行：

  何时失配："**单个时间点或相近累积信号**可对应脉冲与持续激活两种轨迹，后续命运不同。"
  预筛方法："用 p53、MDM2 和 p21 时间序列拟合 ODE。**比较同等积分信号下的持续时长与脉冲次数**。"
  失效信号："**某一采样点 p53 相同，但两条轨迹预测恢复增殖与持续停滞的比例不同**。"
  首轮保留："保留可区分两类波形的动态观测和恢复期终点，设未处理对照。"
  可以暂缓："波形已知后可减少平台期密集采样。**初次识别波形时保留足够时间分辨率**。"
  功能验证："跟踪单细胞信号、衰老及恢复增殖。**群体平滑曲线不能证明没有脉冲**。"

第 05 行（突变引发转录适应）接在同一个数学里：

  "某些突变转录本降解会诱发补偿。**长期敲除与急性抑制可能给出相反的靶点判断**。"

------------------------------------------------------------------------------
两条机制，同一个数学
------------------------------------------------------------------------------

它们说的是同一件事：**系统对输入的"时间形状"有反应，而不只是对终点值**。

  机制 18：同样的 p53 累积量（AUC 相同），脉冲和持续给出不同命运。
  机制 05：同样的靶点终点抑制程度，急性给和慢慢给给出不同表型。

共同的数学是**带适应的下游解码器**。p21 这类解码器不是简单积分器：
它既有积分（累积效应），又有适应（对持续信号脱敏）。于是

    同 AUC ≠ 同结果，   同终点 ≠ 同结果。

这就把"测一个时间点"和"测曲线下面积"两种常规读数**同时**判了死刑。
D8 说的是"均值分不出来，要测方差"；这一条说的是"AUC 分不出来，要测波形"。

------------------------------------------------------------------------------
模型
------------------------------------------------------------------------------

p53–MDM2 振荡器（**显式延迟**负反馈）：

    dP/dt = k_p·D − d_p·P·M − b_p·P                        P = p53
    dM/dt = k_m·P(t−τ)^h/(K_p^h+P(t−τ)^h) − d_mp·M         M = MDM2 蛋白

为什么必须写**显式延迟**而不是多加几个中间变量：三个一阶环节串起来的负反馈，
要起振需要直流环路增益 > 8，而这里增益的唯一来源是希尔项的对数敏感度 h/2，
那就要求 h > 16 —— 单个希尔函数取这种指数是不合理的。
真实的 p53–MDM2 环路本来就是**延迟**驱动的（转录 + 剪接 + 出核 + 翻译，约 1–2 h），
延迟能自由提供相位滞后，所以 h = 4 这种常规数值就足以越过 Hopf 分岔。

把延迟写出来还多了一个**可测、可做临界点**的参数 τ：
延迟短于某个值时系统根本不振荡（Hopf 分岔），而 τ 是能实测的
（加损伤后看 MDM2 蛋白相对 p53 的滞后）。

D 是 DNA 损伤信号（输入）。损伤持续 ⇒ p53 振荡（脉冲）；
协同性或延迟不足 ⇒ p53 单峰后回落（持续但衰减）。

下游解码器（p21 → 命运），带适应：

    dQ/dt = k_q·P^n/(K_q^n+P^n)·(1/(1+A/K_a)) − d_q·Q     Q = p21
    dA/dt = k_a·P − d_a·A                                 A = 适应变量（脱敏）

命运：Q 的时间积分越过阈值 ⇒ 持续停滞 / 衰老；否则恢复增殖。
"""

from __future__ import annotations

import numpy as np


# ---------------------------------------------------------------------------
# p53–MDM2 振荡器
# ---------------------------------------------------------------------------


def p53_trajectory(p: dict, D_of_t, T: float, dt: float = 0.02) -> dict:
    """积分 p53–MDM2–p21 系统，返回全部时间序列。

    延迟用环形缓冲实现：P(t−τ) 直接读 lag = round(τ/dt) 步之前的值，
    t < τ 时读初值。显式欧拉，步长默认 0.02 h（72 s），周期约 5–7 h，
    一个周期约 300 步。步长收敛性在 d10_run 里查。
    """
    n = int(round(T / dt))
    t = np.arange(n + 1) * dt
    P = np.empty(n + 1)
    M = np.empty(n + 1)
    Q = np.empty(n + 1)
    A = np.empty(n + 1)
    P[0] = p.get("P0", 0.1)
    M[0] = p.get("M0", 0.5)
    Q[0] = 0.0
    A[0] = 0.0
    # 下界取 0 而不是 1：构造"持续型"情境时 τ=0，若强制 lag≥1 就残留了
    # 一个时间步的延迟，和向量化内核（lag=0）对不上。lag=0 时 P[i-0]=P[i]。
    lag = max(int(round(p["tau"] / dt)), 0)
    hh, Kph = p["h"], p["K_p"] ** p["h"]
    for i in range(n):
        D = float(D_of_t(t[i]))
        Pi, Mi, Qi, Ai = P[i], M[i], Q[i], A[i]
        Pd = P[i - lag] if i >= lag else P[0]      # P(t − τ)
        # MDM2 介导的降解用质量作用而非米氏式：米氏式对 M 的对数敏感度是
        # K_m/(K_m+M)，M 一大就封顶，环路增益上不去，只会衰减到不动点。
        dP = p["k_p"] * D - p["d_p"] * Pi * Mi - p["b_p"] * Pi
        dM = p["k_m"] * Pd ** hh / (Kph + Pd ** hh) - p["d_mp"] * Mi
        dQ = (p["k_q"] * Pi ** p["n"] / (p["K_q"] ** p["n"] + Pi ** p["n"])
              / (1.0 + Ai / p["K_a"]) - p["d_q"] * Qi)
        dA = p["k_a"] * Pi - p["d_a"] * Ai
        P[i + 1] = max(Pi + dP * dt, 0.0)
        M[i + 1] = max(Mi + dM * dt, 0.0)
        Q[i + 1] = max(Qi + dQ * dt, 0.0)
        A[i + 1] = max(Ai + dA * dt, 0.0)
    return dict(t=t, P=P, M=M, Q=Q, A=A, dt=dt)


def count_pulses(t: np.ndarray, P: np.ndarray, rel_prominence: float = 0.25
                 ) -> dict:
    """数 p53 的脉冲个数，并给出周期。

    判据：局部极大，且与随后的局部极小之差超过整条轨迹幅度的 rel_prominence。
    """
    if P.size < 3:
        return dict(n_pulses=0, period_h=None, peaks=[])
    amp = float(P.max() - P.min())
    if amp <= 0:
        return dict(n_pulses=0, period_h=None, peaks=[])
    peaks = []
    for i in range(1, P.size - 1):
        if P[i] >= P[i - 1] and P[i] > P[i + 1]:
            j = i
            while j < P.size - 1 and P[j + 1] <= P[j]:
                j += 1
            if (P[i] - P[j]) > rel_prominence * amp:
                peaks.append(i)
    per = (float(np.mean(np.diff(t[peaks]))) if len(peaks) >= 2 else None)
    return dict(n_pulses=len(peaks), period_h=per,
                peaks=[float(t[i]) for i in peaks])


# ---------------------------------------------------------------------------
# 构造"同 AUC"的两条轨迹 —— 这一条的核心操作
# ---------------------------------------------------------------------------


def sustained_amplitude_for_auc(p: dict, target_auc: float, T: float,
                                dt: float = 0.02, lo: float = 1e-3,
                                hi: float = 50.0) -> float:
    """求一个**恒定**损伤强度，使 p53 的时间积分正好等于 target_auc。

    这样"脉冲"和"持续"两条轨迹的累积信号完全相同，
    常规的 AUC 读数**在构造上**分不开它们 —— 这正是原表说的
    "相近累积信号可对应脉冲与持续激活两种轨迹"。
    """
    def auc_of(amp):
        r = p53_trajectory(p, lambda _t: amp, T, dt)
        return float(np.trapezoid(r["P"], r["t"]))

    a, b = lo, hi
    fa = auc_of(a) - target_auc
    for _ in range(60):
        m = 0.5 * (a + b)
        fm = auc_of(m) - target_auc
        if (fm > 0) == (fa > 0):
            a, fa = m, fm
        else:
            b = m
    return float(0.5 * (a + b))


def matched_pair(p: dict, T: float = 48.0, dt: float = 0.02,
                 D_pulsatile: float = 1.0) -> dict:
    """造一对"同 AUC、不同波形"的轨迹。

    脉冲型：损伤持续存在 ⇒ 延迟负反馈产生振荡。
    持续型：把延迟去掉（τ → 0），振荡消失，再把损伤强度调到 AUC 相同。

    这里**不是**换两组随意的参数：持续型就是同一个模型在 τ → 0 的极限。
    改的是一个有物理含义、而且可实测的量（MDM2 相对 p53 的滞后），
    不是"另找一组参数拟合出一条平的曲线"。
    """
    pulse = p53_trajectory(p, lambda _t: D_pulsatile, T, dt)
    auc = float(np.trapezoid(pulse["P"], pulse["t"]))

    p_sus = dict(p)
    p_sus["tau"] = 0.0                  # 延迟没了 ⇒ 越不过 Hopf ⇒ 振荡消失
    amp = sustained_amplitude_for_auc(p_sus, auc, T, dt)
    sus = p53_trajectory(p_sus, lambda _t: amp, T, dt)
    auc_s = float(np.trapezoid(sus["P"], sus["t"]))

    cp = count_pulses(pulse["t"], pulse["P"])
    cs = count_pulses(sus["t"], sus["P"])
    return dict(
        pulsatile=pulse, sustained=sus,
        auc_pulsatile=auc, auc_sustained=auc_s,
        auc_rel_diff=float(abs(auc_s - auc) / max(auc, 1e-12)),
        D_sustained=amp, D_pulsatile=D_pulsatile,
        n_pulses_pulsatile=cp["n_pulses"], period_h=cp["period_h"],
        n_pulses_sustained=cs["n_pulses"],
        p21_auc_pulsatile=float(np.trapezoid(pulse["Q"], pulse["t"])),
        p21_auc_sustained=float(np.trapezoid(sus["Q"], sus["t"])),
    )


def fate(p: dict, traj: dict) -> float:
    """命运：p21 的时间积分越过阈值 ⇒ 持续停滞。返回"停滞"的指标值。"""
    return float(np.trapezoid(traj["Q"], traj["t"]))


def arrest_fraction(p: dict, traj: dict, cv: float) -> float:
    """一群细胞里"持续停滞"的比例。

    细胞间差异放在命运阈值上（对数正态）。于是停滞比例 = 阈值分布的尾概率。
    """
    from math import erfc, sqrt
    s = fate(p, traj)
    if s <= 0:
        return 0.0
    sig = np.log(max(1.0 + cv, 1.000001))
    z = (np.log(p["Q_star"]) - np.log(s)) / sig
    return float(0.5 * erfc(z / sqrt(2.0)))


# ---------------------------------------------------------------------------
# 群体平均：时间上的"平均化谬误"
# ---------------------------------------------------------------------------


def population_average(p: dict, n_cells: int, T: float, dt: float,
                       rng, D: float = 1.0, n_rep: int = 40,
                       period_hint: float | None = None) -> dict:
    """许多细胞各自振荡但**相位不同步**时，群体平均曲线的振幅衰减多少倍。

    原表第 18 行最后一句："群体平滑曲线不能证明没有脉冲。"这里把它量化。

    做法：所有细胞参数相同、只是受损时刻不同，所以过了瞬态之后它们走的是
    **同一个极限环**，只差一个相位。于是不必逐个细胞积分 —— 取出一个周期的波形，
    按随机相位叠加即可。这是精确的（瞬态之外），而且便宜到可以做很多次重复，
    避免单次抽样把标度关系搞得忽上忽下。

    n_rep 次独立的相位抽样，取振幅衰减倍数的中位数。
    """
    r = p53_trajectory(p, lambda _t: D, T, dt)
    c = count_pulses(r["t"], r["P"])
    per = period_hint or c["period_h"] or 5.5
    # 取最后一个完整周期作为极限环波形
    k = int(round(per / dt))
    if k < 4 or r["P"].size < 2 * k:
        return dict(n_cells=n_cells, amp_single=0.0, amp_population=0.0,
                    damping_fold=1.0)
    cyc = r["P"][-k:]
    amp_single = float(cyc.max() - cyc.min())
    folds = []
    for _ in range(n_rep):
        sh = rng.integers(0, k, n_cells)
        mean = np.mean([np.roll(cyc, int(s)) for s in sh], axis=0)
        a = float(mean.max() - mean.min())
        folds.append(amp_single / max(a, 1e-12))
    return dict(n_cells=n_cells, amp_single=amp_single,
                amp_population=float(amp_single / np.median(folds)),
                damping_fold=float(np.median(folds)),
                damping_fold_q=[float(np.quantile(folds, q))
                                for q in (0.05, 0.5, 0.95)],
                period_h=float(per))


# ---------------------------------------------------------------------------
# 采样定理：要多密才认得出脉冲
# ---------------------------------------------------------------------------


def detect_variability_sampled(P_pulse: np.ndarray, P_sus: np.ndarray,
                               t: np.ndarray, dt_sample: float,
                               noise_cv: float, rng, n_rep: int = 300,
                               alpha: float = 0.05) -> float:
    """问题一：能不能看出"这条轨迹在动"（而不是平的）。

    统计量用采样序列的变异系数。要点在于：**按任何间隔采样一条周期信号，
    边缘分布都不变**（混叠只是把相位打乱），所以这个检验的功效几乎不随采样间隔下降。
    换句话说，"看出有起伏"根本不需要密采样 —— 但它需要**单细胞**，
    因为群体平均会把起伏按 ~1/√n 抹平。
    """
    k = max(int(np.floor(float(t[-1]) / dt_sample)) + 1, 3)
    step = max(int(round(dt_sample / (t[1] - t[0]))), 1)
    idx = np.clip(np.arange(k) * step, 0, P_pulse.size - 1)
    sg = np.log(1.0 + noise_cv)
    hit = 0
    for _ in range(n_rep):
        a = P_pulse[idx] * np.exp(rng.normal(0.0, sg, idx.size))
        b = P_sus[idx] * np.exp(rng.normal(0.0, sg, idx.size))
        va = np.var(np.log(np.maximum(a, 1e-12)), ddof=1)
        vb = np.var(np.log(np.maximum(b, 1e-12)), ddof=1)
        # 单侧 F 检验：脉冲组的对数方差显著大于持续组
        from scipy.stats import f as fdist
        if vb > 0 and fdist.sf(va / vb, idx.size - 1, idx.size - 1) < alpha:
            hit += 1
    return float(hit / n_rep)


def recover_period_sampled(P: np.ndarray, t: np.ndarray, true_period: float,
                           dt_sample: float, noise_cv: float, rng,
                           n_rep: int = 300, tol: float = 0.10) -> float:
    """问题二：能不能把**波形**认出来 —— 即把周期估对。

    这才是原表"初次识别波形时保留足够时间分辨率"要的那个要求，
    而它和问题一的答案完全不同：周期估计会随采样变粗而迅速失败。

    估计方法：对采样序列做离散傅里叶，取非零频里功率最大的那个。
    判对的标准：相对误差在 tol 以内。
    """
    k = max(int(np.floor(float(t[-1]) / dt_sample)) + 1, 4)
    step = max(int(round(dt_sample / (t[1] - t[0]))), 1)
    idx = np.clip(np.arange(k) * step, 0, P.size - 1)
    base = P[idx]
    sg = np.log(1.0 + noise_cv)
    freqs = np.fft.rfftfreq(idx.size, d=dt_sample)
    hit = 0
    for _ in range(n_rep):
        y = base * np.exp(rng.normal(0.0, sg, idx.size))
        sp = np.abs(np.fft.rfft(y - y.mean())) ** 2
        if sp.size < 2:
            continue
        f_hat = freqs[1:][int(np.argmax(sp[1:]))]
        if f_hat <= 0:
            continue
        # 真频率高于奈奎斯特时会被混叠，这时"估对"只是碰巧落进容差 ——
        # 不算数。显式剔除：真周期必须短于 2·采样间隔才谈得上恢复。
        if true_period < 2.0 * dt_sample:
            continue
        if abs(1.0 / f_hat - true_period) / true_period < tol:
            hit += 1
    return float(hit / n_rep)


# ---------------------------------------------------------------------------
# 机制 05：同样的终点抑制，急性 vs 慢性
# ---------------------------------------------------------------------------


def ramp_vs_step(p: dict, target_knockdown: float, ramp_h: float,
                 assay_h: float = 72.0, dt: float = 0.02) -> dict:
    """把同一个靶点压到**同样的终点程度**，一个是阶跃（急性抑制），
    一个是缓坡（长期敲除里补偿逐步建立），然后在**同样长的窗口**里读表型。

    公平的比法：两边都在"达到目标抑制水平"之后才开始读，读同样长的时间。
      急性：t=0 就到位，读 0 → assay_h
      慢性：ramp_h 才到位，读 ramp_h → ramp_h + assay_h
    这样比较的是"刚到位"和"早就到位（已充分适应）"两种状态，
    正是原表第 05 行"急性干预 vs 长期敲除"的对照。

    "终点相同"必须用窗口内的**时间平均**来核，不能用瞬时值 ——
    p53 在振荡，瞬时值比的是相位不是水平。
    """
    T = ramp_h + assay_h

    def D_step(_t):
        return 1.0 - target_knockdown

    def D_ramp(t):
        return 1.0 - target_knockdown * min(t / max(ramp_h, 1e-12), 1.0)

    a = p53_trajectory(p, D_step, assay_h, dt)
    b = p53_trajectory(p, D_ramp, T, dt)

    i0 = int(round(ramp_h / dt))
    Qa = float(np.trapezoid(a["Q"], a["t"]))
    Qb = float(np.trapezoid(b["Q"][i0:], b["t"][i0:]) )
    # 窗口内时间平均的 p53（核对"终点抑制程度确实对齐了"）
    Pa = float(a["P"].mean())
    Pb = float(b["P"][i0:].mean())
    return dict(
        acute=a, chronic=b, assay_start_index=i0,
        fate_acute=Qa, fate_chronic=Qb,
        fate_ratio=float(Qa / max(Qb, 1e-12)),
        mean_P_acute=Pa, mean_P_chronic=Pb,
        endpoint_rel_diff=float(abs(Pa - Pb) / max(Pa, 1e-12)),
        ramp_h=ramp_h, target_knockdown=target_knockdown, assay_h=assay_h,
    )


# ---------------------------------------------------------------------------
# 失配：细胞系与组织的波形不同 ⇒ 命运预测差多少
# ---------------------------------------------------------------------------


def waveform_gap(theta: dict, T: float = 48.0, dt: float = 0.04) -> dict:
    """批量：细胞系（持续）与组织（脉冲）的停滞比例差（百分点）。

    两个情境的 **p53 累积量按构造相同**，差的只有波形。
    所以任何只读 AUC 或单个时间点的预筛，在这一条上都是零信息。
    """
    m = max(int(np.size(v)) for v in theta.values())
    gap = np.full(m, np.nan)
    f_pulse = np.full(m, np.nan)
    f_sus = np.full(m, np.nan)
    npul = np.zeros(m)
    aucd = np.full(m, np.nan)
    for j in range(m):
        p = {k: float(np.atleast_1d(v)[j if np.size(v) > 1 else 0])
             for k, v in theta.items()}
        try:
            mp = matched_pair(p, T=T, dt=dt)
        except Exception:                               # noqa: BLE001
            continue
        cv = p.get("cv_Qstar", 0.4)
        a_p = arrest_fraction(p, mp["pulsatile"], cv)
        a_s = arrest_fraction(p, mp["sustained"], cv)
        f_pulse[j], f_sus[j] = a_p, a_s
        # 符号约定：落差 = 细胞系（持续）− 组织（脉冲）。
        # 正值表示细胞系**高估**了持续停滞的比例。向量化内核用同一约定。
        gap[j] = (a_s - a_p) * 100.0
        npul[j] = mp["n_pulses_pulsatile"]
        aucd[j] = mp["auc_rel_diff"]
    return dict(gap_pp=gap, frac_arrest_pulsatile=f_pulse,
                frac_arrest_sustained=f_sus, n_pulses=npul,
                auc_rel_diff=aucd)


def gap_only(theta: dict, T: float = 48.0, dt: float = 0.04) -> np.ndarray:
    return np.nan_to_num(waveform_gap(theta, T, dt)["gap_pp"], nan=0.0)


# ---------------------------------------------------------------------------
# 向量化内核：把整个蒙特卡洛的 ODE 一起积分
# ---------------------------------------------------------------------------
#
# 逐个参数组调 matched_pair 要做 ~60 步二分、每步积一遍全程，
# 1200 个样本就是上亿次 Python 循环，跑不完。
# 下面把 m 个参数组放进同一组 numpy 数组一起推进：内层循环仍是时间步，
# 但每步对 m 个系统同时做向量运算。时间步数不变，Python 层的循环次数降了 m 倍。
#
# 每个样本的延迟 τ 不同 ⇒ lag 不同 ⇒ 用 Phist[arange(m), i-lag] 取各自的历史值。


def _as_vec(theta: dict, keys, m: int) -> dict:
    out = {}
    for k in keys:
        v = np.atleast_1d(np.asarray(theta[k], float))
        out[k] = np.full(m, v[0]) if v.size == 1 else v
    return out


_KEYS = ("k_p", "d_p", "b_p", "k_m", "K_p", "h", "tau", "d_mp",
         "k_q", "K_q", "n", "d_q", "k_a", "d_a", "K_a", "P0", "M0")


def trajectory_vec(theta: dict, D, T: float, dt: float,
                   tau_zero: bool = False) -> dict:
    """同时积分 m 个 p53–MDM2–p21 系统。

    D 可以是标量或长度 m 的数组（每个系统各自的损伤强度）。
    tau_zero=True 把所有延迟设成 0（构造"持续型"情境）。
    返回 P、Q 的完整历史，形状 (m, n+1)。
    """
    m = max(int(np.size(v)) for v in theta.values())
    p = _as_vec(theta, _KEYS, m)
    n = int(round(T / dt))
    Dv = np.full(m, float(D)) if np.isscalar(D) else np.asarray(D, float)

    lag = (np.zeros(m, int) if tau_zero
           else np.maximum(np.round(p["tau"] / dt).astype(int), 1))
    Kph = p["K_p"] ** p["h"]
    Kqn = p["K_q"] ** p["n"]

    P = np.empty((m, n + 1))
    Q = np.empty((m, n + 1))
    P[:, 0] = p["P0"]
    Q[:, 0] = 0.0
    M = p["M0"].copy()
    A = np.zeros(m)
    rows = np.arange(m)

    for i in range(n):
        Pi, Qi = P[:, i], Q[:, i]
        idx = np.maximum(i - lag, 0)
        Pd = P[rows, idx]
        Ph = Pd ** p["h"]
        Pn = Pi ** p["n"]
        dP = p["k_p"] * Dv - p["d_p"] * Pi * M - p["b_p"] * Pi
        dM = p["k_m"] * Ph / (Kph + Ph) - p["d_mp"] * M
        dQ = p["k_q"] * Pn / (Kqn + Pn) / (1.0 + A / p["K_a"]) - p["d_q"] * Qi
        dA = p["k_a"] * Pi - p["d_a"] * A
        P[:, i + 1] = np.maximum(Pi + dP * dt, 0.0)
        Q[:, i + 1] = np.maximum(Qi + dQ * dt, 0.0)
        M = np.maximum(M + dM * dt, 0.0)
        A = np.maximum(A + dA * dt, 0.0)
    return dict(P=P, Q=Q, t=np.arange(n + 1) * dt, dt=dt)


def _auc(Y, dt):
    return np.trapezoid(Y, dx=dt, axis=1)


def count_pulses_vec(P: np.ndarray, rel_prominence: float = 0.25) -> np.ndarray:
    """向量化地数每一行的脉冲个数（判据与 count_pulses 一致）。"""
    m, n = P.shape
    amp = P.max(axis=1) - P.min(axis=1)
    out = np.zeros(m, int)
    for j in range(m):
        if amp[j] <= 0:
            continue
        y = P[j]
        k = 0
        i = 1
        while i < n - 1:
            if y[i] >= y[i - 1] and y[i] > y[i + 1]:
                q = i
                while q < n - 1 and y[q + 1] <= y[q]:
                    q += 1
                if (y[i] - y[q]) > rel_prominence * amp[j]:
                    k += 1
                i = q
            i += 1
        out[j] = k
    return out


def matched_pair_vec(theta: dict, T: float = 48.0, dt: float = 0.04,
                     D_pulsatile: float = 1.0, n_bisect: int = 32) -> dict:
    """向量化版 matched_pair：所有样本同时二分，找各自的"持续型"损伤强度。

    二分的单调性：持续型（τ=0）的 ∫p53 随损伤强度单调上升，所以对每个样本
    都能用同一组迭代次数收敛，不必逐个判停。
    """
    m = max(int(np.size(v)) for v in theta.values())
    pul = trajectory_vec(theta, D_pulsatile, T, dt)
    target = _auc(pul["P"], dt)

    lo = np.full(m, 1e-3)
    hi = np.full(m, 50.0)
    for _ in range(n_bisect):
        mid = 0.5 * (lo + hi)
        a = _auc(trajectory_vec(theta, mid, T, dt, tau_zero=True)["P"], dt)
        too_low = a < target
        lo = np.where(too_low, mid, lo)
        hi = np.where(too_low, hi, mid)
    D_sus = 0.5 * (lo + hi)
    sus = trajectory_vec(theta, D_sus, T, dt, tau_zero=True)
    auc_s = _auc(sus["P"], dt)
    return dict(
        P_pulsatile=pul["P"], P_sustained=sus["P"],
        q21_pulsatile=_auc(pul["Q"], dt), q21_sustained=_auc(sus["Q"], dt),
        auc_pulsatile=target, auc_sustained=auc_s,
        auc_rel_diff=np.abs(auc_s - target) / np.maximum(target, 1e-12),
        D_sustained=D_sus, dt=dt, t=pul["t"],
    )


def _tail(z):
    """标准正态的上尾概率，向量化。"""
    from scipy.special import erfc
    return 0.5 * erfc(z / np.sqrt(2.0))


def waveform_gap_vec(theta: dict, T: float = 48.0, dt: float = 0.04) -> dict:
    """向量化的失配量：细胞系（持续）与组织（脉冲）的停滞比例差（百分点）。

    与逐样本的 waveform_gap 数值一致（在 d10_run 的自检里核对）。
    """
    m = max(int(np.size(v)) for v in theta.values())
    mp = matched_pair_vec(theta, T, dt)
    Qs = _as_vec(theta, ("Q_star", "cv_Qstar"), m)
    sig = np.log(np.maximum(1.0 + Qs["cv_Qstar"], 1.000001))
    a_p = _tail((np.log(Qs["Q_star"]) - np.log(np.maximum(mp["q21_pulsatile"], 1e-12))) / sig)
    a_s = _tail((np.log(Qs["Q_star"]) - np.log(np.maximum(mp["q21_sustained"], 1e-12))) / sig)
    return dict(gap_pp=(a_s - a_p) * 100.0,
                frac_arrest_pulsatile=a_p, frac_arrest_sustained=a_s,
                n_pulses=count_pulses_vec(mp["P_pulsatile"]),
                auc_rel_diff=mp["auc_rel_diff"],
                q21_pulsatile=mp["q21_pulsatile"],
                q21_sustained=mp["q21_sustained"])


def gap_only_vec(theta: dict, T: float = 48.0, dt: float = 0.04) -> np.ndarray:
    return np.nan_to_num(waveform_gap_vec(theta, T, dt)["gap_pp"], nan=0.0)
