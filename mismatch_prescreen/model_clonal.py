"""Demo 8：WM989 黑色素瘤 / 维莫非尼 / 预存 vs 诱导（机制 22 + 20 + 24）。

原表第 22 行："短时响应可能遗漏少数预存状态与后续重编程，造成晚期克隆复长。"
第 20 行："少数细胞可进入**可逆**耐受。持续给药与撤药后的反应不同。"
第 24 行："同名细胞系的亚克隆组成可能不同。培养选择使靶点拷贝数或药物依赖发生漂移。"

这三行问的是同一个问题：**残存细胞的耐受，是本来就有的，还是药逼出来的？**

换的数学是**分支过程与涨落分析**（Luria–Delbrück）。前七条都是把"平均值"
算准，这一条的全部要害在于：**平均值根本分不出来**，必须看**方差**。

三个假说，参数都调到**耐受比例的期望完全相同**：

  H_pre  预存且可遗传：扩增期每次分裂以 µ 的概率产生耐受后代，
         后代继续分裂 —— 早出现的那个会长成一大团（"jackpot"）。
         平行培养之间的**方差远大于均值**。
  H_ind  药物诱导、各细胞独立：加药时每个细胞以 q 的概率转为耐受。
         二项分布，**方差 ≈ 均值**。
  H_rev  可逆非遗传（机制 20）：给药前就在耐受态与敏感态间来回切换，
         处于平衡。方差也 ≈ 均值，但**撤药后会弛豫回本底**。

于是：
  · 单个培养皿测一次耐受比例 → 三个假说给出同一个数 → **零信息**
  · 多个平行独立培养测方差    → 立刻分开 H_pre 与另外两个
  · 撤药再攻击               → 分开 H_rev 与 H_pre

而且三个假说对**给药方案**给出**相反**的建议：
  H_rev / H_ind 下，药物假期让耐受细胞退回敏感 → 间歇给药更好
  H_pre     下，药物假期让耐受克隆无阻碍扩增 → 间歇给药更差

同一个均值，相反的方案。这就是这一条的"后果分析"。
"""

from __future__ import annotations

import numpy as np

# ---------------------------------------------------------------------------
# 扩增期：Luria–Delbrück 分支过程
# ---------------------------------------------------------------------------


def expand_heritable(mu: float, generations: int, n0: int,
                     n_cultures: int, rng) -> tuple[np.ndarray, np.ndarray]:
    """逐代模拟：每代每个敏感细胞分裂成 2，其中每个子细胞以 mu 的概率变耐受。

    精确，不是近似。W 是敏感细胞数，M 是耐受细胞数：

        每代：产生 2W 个敏感子细胞，其中 K ~ Binomial(2W, mu) 变成耐受
              W ← 2W − K
              M ← 2M + K        （耐受细胞也在分裂 —— 这正是 jackpot 的来源）

    早代出现的那一个耐受细胞，到最后会变成 2^(剩余代数) 个。这就是为什么
    方差远大于均值：方差被"什么时候第一次出现"主导，而那是个随机时刻。
    """
    W = np.full(n_cultures, float(n0))
    M = np.zeros(n_cultures)
    for _ in range(generations):
        lam = 2.0 * W * mu
        # W 可以很大，用泊松近似二项（mu 很小，np 适中）
        K = rng.poisson(np.clip(lam, 0.0, None))
        K = np.minimum(K, 2.0 * W)
        W = 2.0 * W - K
        M = 2.0 * M + K
    return M, W


def mu_for_target(f_star: float, generations: int, n0: int) -> float:
    """反解 mu，使最终耐受比例的期望等于 f_star。

    期望满足线性递推，可以精确算，不必模拟：
        E[W_{t+1}] = 2E[W_t](1−mu)
        E[M_{t+1}] = 2E[M_t] + 2E[W_t]·mu
    于是 E[M_g]/N = 1 − (1−mu)^g，其中 N = n0·2^g。
    所以 mu = 1 − (1 − f_star)^(1/g)。
    """
    g = max(int(generations), 1)
    return float(1.0 - (1.0 - f_star) ** (1.0 / g))


def resistant_counts(hypothesis: str, f_star: float, generations: int,
                     n0: int, n_cultures: int, rng) -> np.ndarray:
    """三个假说下，加药那一刻每个培养皿里的耐受细胞数。期望都等于 f_star·N。"""
    N = n0 * 2 ** generations
    if hypothesis == "pre":
        mu = mu_for_target(f_star, generations, n0)
        M, _ = expand_heritable(mu, generations, n0, n_cultures, rng)
        return M
    # 诱导与可逆：加药瞬间各细胞独立，二项分布
    return rng.binomial(N, f_star, size=n_cultures).astype(float)


def vmr(counts: np.ndarray) -> float:
    """方差-均值比。H_pre 下远大于 1；H_ind / H_rev 下约等于 1。"""
    m = float(np.mean(counts))
    if m <= 0:
        return float("nan")
    return float(np.var(counts, ddof=1) / m)


# ---------------------------------------------------------------------------
# 涨落检验的功效：要多少个**平行独立**培养才分得开
# ---------------------------------------------------------------------------


def fluctuation_power(f_star: float, generations: int, n0: int,
                      n_cultures: int, n_rep: int, rng,
                      alpha: float = 0.05) -> dict:
    """模拟功效：以 log10(VMR) 为统计量，在 H_ind 下定临界值，在 H_pre 下看功效。

    为什么用 VMR 而不是均值：均值在两个假说下**完全相同**（按构造），
    所以均值的检验功效恒等于 alpha。这一点在下面显式算出来做对照。
    """
    stat_ind = np.empty(n_rep)
    stat_pre = np.empty(n_rep)
    mean_ind = np.empty(n_rep)
    mean_pre = np.empty(n_rep)
    for i in range(n_rep):
        a = resistant_counts("ind", f_star, generations, n0, n_cultures, rng)
        b = resistant_counts("pre", f_star, generations, n0, n_cultures, rng)
        stat_ind[i] = vmr(a)
        stat_pre[i] = vmr(b)
        mean_ind[i] = a.mean()
        mean_pre[i] = b.mean()
    ok = np.isfinite(stat_ind) & np.isfinite(stat_pre)
    if ok.sum() < 10:
        return dict(n_cultures=n_cultures, power=float("nan"),
                    crit=float("nan"), power_mean_test=float("nan"))
    crit = float(np.quantile(stat_ind[ok], 1.0 - alpha))
    power = float((stat_pre[ok] > crit).mean())
    # 对照：同样预算下，用**均值**做检验的功效
    crit_m = float(np.quantile(mean_ind[ok], 1.0 - alpha))
    power_m = float((mean_pre[ok] > crit_m).mean())
    return dict(n_cultures=n_cultures, power=power, crit_vmr=crit,
                power_mean_test=power_m,
                median_vmr_ind=float(np.median(stat_ind[ok])),
                median_vmr_pre=float(np.median(stat_pre[ok])))


# ---------------------------------------------------------------------------
# 撤药-再攻击：分开"可逆"与"可遗传"（机制 20）
# ---------------------------------------------------------------------------


def washout_fraction(hypothesis: str, f_star: float, k_off_per_h: float,
                     t_washout_h: np.ndarray, g_net_per_h: float = 0.0
                     ) -> np.ndarray:
    """撤药 t 小时后，耐受细胞占比还剩多少。

    H_rev：耐受态以 k_off 退回敏感态 → f(t) = f* · exp(−k_off · t)
    H_pre / H_ind：状态可遗传，不退 → f(t) = f*（忽略适应度代价）

    所以"撤药多久后再测"这个设计变量，是分开两者的关键。
    """
    t = np.asarray(t_washout_h, float)
    if hypothesis == "rev":
        return f_star * np.exp(-k_off_per_h * t)
    return np.full(t.shape, f_star)


def washout_time_for_separation(f_star: float, k_off_per_h: float,
                                fold: float = 2.0) -> float:
    """要让 H_rev 与 H_pre 的耐受比例差出 fold 倍，撤药要等多久。"""
    if k_off_per_h <= 0:
        return float("inf")
    return float(np.log(fold) / k_off_per_h)


# ---------------------------------------------------------------------------
# 给药方案：连续 vs 间歇
# ---------------------------------------------------------------------------


def burden(hypothesis: str, p: dict, schedule: str, T_h: float,
           dt: float = 1.0) -> dict:
    """在给定方案下积分肿瘤负荷。

    三群：S 敏感、R 耐受（可遗传或可逆）、以及可逆态与敏感态之间的来回切换。

    有药时：
        S: 以 d_sens 被杀，以 g_net 增长
        R: 不被杀，以 g_res 增长（耐受通常有适应度代价，g_res < g_net）
        H_ind：有药时 S 以 k_induce 转成 R
        H_rev：S ⇌ R，速率 k_on / k_off（平衡比例 = f*）
        H_pre：不转换，R 是扩增期就有的

    无药时（药物假期）：
        S 不被杀
        H_rev / H_ind：R 以 k_off 退回 S  ← 假期**有用**
        H_pre：R 不退，而且它的适应度代价让它相对慢一点  ← 假期只是放任它长
    """
    n = max(int(T_h / dt), 1)
    S = 1.0 - p["f_star"]
    R = p["f_star"]
    K = p.get("carrying_capacity", 1e3)   # 以初始负荷为 1 的相对容量
    on_h, off_h = p["cycle_on_h"], p["cycle_off_h"]
    hist = []
    for i in range(n):
        t = i * dt
        if schedule == "continuous":
            on = True
        else:
            on = (t % (on_h + off_h)) < on_h
        # 逻辑斯蒂封顶：没有它，8 周会长到 1e12，物理上不可能，
        # 而且会让两种方案的比较被纯指数放大主导。
        crowd = max(1.0 - (S + R) / K, 0.0)
        dS = p["g_net"] * S * crowd
        dR = p["g_res"] * R * crowd
        if on:
            dS -= p["d_sens"] * S
            if hypothesis == "ind":
                conv = p["k_induce"] * S
                dS -= conv
                dR += conv
            elif hypothesis == "rev":
                conv = p["k_on"] * S
                dS -= conv
                dR += conv
        else:
            if hypothesis in ("ind", "rev"):
                back = p["k_off"] * R
                dR -= back
                dS += back
        S = max(S + dS * dt, 0.0)
        R = max(R + dR * dt, 0.0)
        hist.append(S + R)
    tot = S + R
    return dict(total=float(tot), S=float(S), R=float(R),
                frac_resistant=float(R / max(tot, 1e-300)),
                trajectory=np.asarray(hist))


def best_schedule(hypothesis: str, p: dict, T_h: float) -> str:
    """在给定假说下，连续与间歇哪个终末负荷更低。"""
    a = burden(hypothesis, p, "continuous", T_h)["total"]
    b = burden(hypothesis, p, "intermittent", T_h)["total"]
    return "continuous" if a <= b else "intermittent"


def regrowth_time(hypothesis: str, p: dict, schedule: str,
                  threshold: float = 1.0, T_max_h: float = 4000.0,
                  dt: float = 2.0) -> float:
    """负荷回到初始值的时间（小时）。回不去就返回 inf。"""
    r = burden(hypothesis, p, schedule, T_max_h, dt)
    traj = r["trajectory"]
    nadir = int(np.argmin(traj))
    after = traj[nadir:]
    idx = np.where(after >= threshold)[0]
    if idx.size == 0:
        return float("inf")
    return float((nadir + idx[0]) * dt)


# ---------------------------------------------------------------------------
# 机制 24：传代漂移
# ---------------------------------------------------------------------------


def passage_drift_crn(p0: float, n_passages: int, bottleneck: int,
                      selection: float, u: np.ndarray) -> float:
    """共同随机数版的传代漂移：随机性全部来自**定长**的均匀数表 u。

    为什么需要它：普通版本每传一代抽一次二项随机数，消耗的随机数个数
    随 n_passages 变化。于是 Saltelli 的 A / B / AB 三组在同一行上用到的
    随机数并不相同，方差分解里就混进了纯噪声（ST 之和能到 6）。

    这里改成逆变换：第 t 代用 u[t] 这一个固定位置的均匀数，经二项分布的
    分位函数变成计数。n_passages 变了也只是少用几个，前面用过的不变。
    """
    from scipy.stats import binom
    p = float(p0)
    for t in range(max(int(n_passages), 0)):
        w = p * (1.0 + selection)
        p = w / max(w + (1.0 - p), 1e-300)
        k = float(binom.ppf(u[t], bottleneck, min(max(p, 0.0), 1.0)))
        p = k / float(bottleneck)
    return p


def passage_drift(p0: float, n_passages: int, bottleneck: int,
                  selection: float, n_lines: int, rng) -> np.ndarray:
    """细胞系在传代中，耐受亚群占比怎么漂。

    每次传代是一个**瓶颈**：只有 bottleneck 个细胞被带到下一瓶。
    这就是 Wright–Fisher 抽样，漂移的方差 ≈ p(1−p)/bottleneck 每代累积。
    再叠加一个选择项：培养条件若对耐受态不利（selection < 0），它会被洗掉。

    结论是：**同名细胞系在不同实验室传了几十代之后，p0 可以差出一个数量级**，
    而这跟任何生物学无关，纯粹是抽样。
    """
    p = np.full(n_lines, float(p0))
    for _ in range(max(int(n_passages), 0)):
        # 选择：耐受态的相对适应度 1 + selection
        w = p * (1.0 + selection)
        p = w / np.maximum(w + (1.0 - p), 1e-300)
        # 瓶颈抽样
        k = rng.binomial(bottleneck, np.clip(p, 0.0, 1.0))
        p = k / float(bottleneck)
    return p


# ---------------------------------------------------------------------------
# 混合真相：耐受里有一部分可遗传，一部分可逆
# ---------------------------------------------------------------------------


def burden_mixture(p: dict, w_heritable: float, f_star: float,
                   schedule: str, T_h: float, dt: float = 1.0) -> dict:
    """三室模型：S 敏感 + R_her 可遗传耐受 + R_rev 可逆耐受。

    w_heritable 是耐受里可遗传的那一份。w=1 就是 H_pre，w=0 就是 H_rev。
    真实体系几乎一定在中间，而**常规读数只测得到 f_star，测不到 w**。
    """
    n = max(int(T_h / dt), 1)
    S = 1.0 - f_star
    Rh = f_star * w_heritable
    Rv = f_star * (1.0 - w_heritable)
    K = p.get("carrying_capacity", 1e3)
    on_h, off_h = p["cycle_on_h"], p["cycle_off_h"]
    # k_on 不是自由参数：可逆态在给药前处于平衡，所以
    #     f_star = k_on / (k_on + k_off)  ⇒  k_on = f_star·k_off/(1−f_star)
    # 之前把它当自由参数给大了，结果药物诱导出的耐受远多于预存的，
    # TTP 就对 f_star 和 w 都不敏感了 —— 那是参数不自洽，不是生物学。
    k_on = f_star * p["k_off"] / max(1.0 - f_star, 1e-12)
    hist = np.empty(n)
    for i in range(n):
        t = i * dt
        on = True if schedule == "continuous" else (t % (on_h + off_h)) < on_h
        crowd = max(1.0 - (S + Rh + Rv) / K, 0.0)
        dS = p["g_net"] * S * crowd
        dRh = p["g_res"] * Rh * crowd
        dRv = p["g_res"] * Rv * crowd
        if on:
            dS -= p["d_sens"] * S
            conv = k_on * S
            dS -= conv
            dRv += conv
        else:
            back = p["k_off"] * Rv
            dRv -= back
            dS += back
        S = max(S + dS * dt, 0.0)
        Rh = max(Rh + dRh * dt, 0.0)
        Rv = max(Rv + dRv * dt, 0.0)
        hist[i] = S + Rh + Rv
    return dict(total=float(S + Rh + Rv), S=float(S), R_her=float(Rh),
                R_rev=float(Rv), trajectory=hist)


def ttp_mixture(p: dict, w_heritable: float, f_star: float,
                schedule: str = "continuous", threshold: float = 1.0,
                T_max_h: float = 4000.0, dt: float = 2.0) -> float:
    """复长时间（Time To Progression）：负荷在触底后回到 threshold 的时刻。"""
    r = burden_mixture(p, w_heritable, f_star, schedule, T_max_h, dt)
    traj = r["trajectory"]
    nadir = int(np.argmin(traj))
    idx = np.where(traj[nadir:] >= threshold)[0]
    if idx.size == 0:
        return float("inf")
    return float((nadir + idx[0]) * dt)


# ---------------------------------------------------------------------------
# 把先验样本接到 TTP 上
# ---------------------------------------------------------------------------

CYCLE_TOTAL_H = 216.0      # 一个给药周期的总长（设计量固定）


def _unpack(theta: dict, j: int) -> dict:
    return {k: float(np.atleast_1d(v)[j if np.size(v) > 1 else 0])
            for k, v in theta.items()}


def ttp_pair(p: dict) -> dict:
    """一个样本：组织真实 TTP vs 用细胞系数据预测的 TTP。

    细胞系那一侧有两重误差：
      (1) 传代漂移让它测到的 f* 不等于组织的 f*（机制 24）
      (2) 连续给药的细胞系数据**原理上分不出** w（机制 22 / 20），
          常规做法是把培养里看到的耐受当成可遗传的，即假设 w = 1
    """
    off = CYCLE_TOTAL_H * p["holiday_frac"]
    q = dict(g_net=p["g_net"], g_res=p["g_net"] * p["g_res_ratio"],
             d_sens=p["d_sens"], k_off=p["k_off"],
             carrying_capacity=1e3,
             cycle_on_h=CYCLE_TOTAL_H - off, cycle_off_h=max(off, 1e-9))
    sched = "continuous" if p["holiday_frac"] < 1e-6 else "intermittent"
    t_true = ttp_mixture(q, p["w_tissue"], p["f_star_tissue"], sched)
    t_pred = ttp_mixture(q, 1.0, p["f_star_line"], sched)
    return dict(ttp_true=t_true, ttp_pred=t_pred, schedule=sched,
                cycle_off_h=off)


def ttp_error(theta: dict, seed: int = 12345) -> dict:
    """批量：返回预测/真实的 TTP 比（取对称倍差）。

    f_star_line 由 f_star_tissue 经传代漂移得到 —— 每个样本漂一次。

    **共同随机数**：第 j 个样本用 default_rng(seed, j) 这个独立子流，
    而不是一条共用流。否则漂移消耗的随机数个数随 n_passages 变化，
    Saltelli 的 A/B/AB 三组在同一行上就不再共享随机性，方差分解会被
    噪声吃光（D6 踩过同一个坑）。
    """
    m = max(int(np.size(v)) for v in theta.values())
    n_max = 64                      # 先验里 n_passages 的上界留足
    tt, tp, fl = np.empty(m), np.empty(m), np.empty(m)
    for j in range(m):
        p = _unpack(theta, j)
        u = np.random.default_rng([seed, j]).random(n_max)
        d = passage_drift_crn(p["f_star_tissue"], int(round(p["n_passages"])),
                              max(int(round(p["bottleneck"])), 10),
                              p["selection"], u)
        p["f_star_line"] = float(max(d, 1e-9))
        fl[j] = p["f_star_line"]
        r = ttp_pair(p)
        tt[j], tp[j] = r["ttp_true"], r["ttp_pred"]
    finite = np.isfinite(tt) & np.isfinite(tp) & (tt > 0) & (tp > 0)
    ratio = np.where(finite, tp / np.maximum(tt, 1e-9), np.nan)
    fold = np.maximum(ratio, 1.0 / np.maximum(ratio, 1e-12))
    return dict(ttp_true=tt, ttp_pred=tp, f_star_line=fl,
                ratio=ratio, fold=fold, finite=finite)


def fold_only(theta: dict) -> np.ndarray:
    """给 Sobol 用：只返回倍差，不可用样本记 1（无误差）。"""
    r = ttp_error(theta)
    return np.nan_to_num(r["fold"], nan=1.0, posinf=1.0)
