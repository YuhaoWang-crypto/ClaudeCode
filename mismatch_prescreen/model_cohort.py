"""D14：菌群–抗 PD-L1 关联的可迁移性（机制 27）。

原表第 27 行（小鼠黑色素瘤抗 PD-L1 / 宿主共生菌与抗肿瘤免疫）：
  第 4 列：「不同宿主背景可伴随不同免疫基线。单一肿瘤细胞体系缺少这种系统效应。」
  第 5 列：**C 实验优先**（不是 B 机制模拟）
  第 6 列：「用既有配对队列按**中心、饮食、合并用药和免疫状态分层**，进行**独立队列留出评估**。」
  第 7 列：「**换中心后关联消失或反向**，或只有特定宿主背景保留药物应答。」
  第 11 列：「代表证据来自动物。**不可据此为患者判定疗效或推导菌群干预。**」

原表自己把这一条判成了设计/统计问题，不是机制问题。所以这一条的数学
和前十三条全都不同：**没有 ODE，没有稳态，只有因果推断**。

三件事要量化：

**一、中心混杂。** 中心同时决定菌群构成和应答率（测序平台、饮食、抗生素
使用、入组标准）。这是一个标准的混杂结构：

      中心 ──→ 菌群特征 ──?──→ 应答
        └──────────────────────→

合并分析会把中心效应算进菌群的账上。极端情形就是辛普森悖论：
每个中心**内部**关联为零甚至为负，合并起来却显著为正。

**二、E 值。** 一个未测混杂因素要多强，才能把观察到的关联完全解释掉？
VanderWeele–Ding：风险比 RR 的 E 值 = RR + sqrt(RR·(RR−1))。
这给出一句可以直接写进讨论的话：「要推翻这个关联，需要一个与菌群特征
和应答的关联都至少达到 X 倍的未测因素」。

**三、留一中心交叉验证的功效。** 原表要的「独立队列留出评估」，
它的有效样本量不是病人数，而是**中心数**。中心内相关（ICC）把
n 个病人折算成 n/(1+(n−1)·ICC) 个有效观测 —— 这就是设计效应，
和 D4 里供体那一条同一个恒等式。

这一条的诚实结论多半是否定的：在常见的中心数与中心间异质度下，
**「换中心后关联反向」与「真实效应为零」在数据上分不开**。
这正是原表第 11 列那句警告的定量版本。
"""

from __future__ import annotations

import numpy as np
from scipy.stats import norm


# ------------------------------------------------------- 生成一个多中心队列 ----


def simulate_cohort(p: dict, rng: np.random.Generator) -> dict:
    """按「中心 → (菌群, 应答)」的混杂结构生成一个多中心队列。

    每个中心有：
      - 自己的菌群特征流行度 pi_k ~ logit-正态(logit(pi_0), sd=center_sd_exposure)
      - 自己的基线应答率   r_k  ~ logit-正态(logit(r_0), sd=center_sd_outcome)
      - 两者的相关 rho_center ——这就是混杂的强度

    个体层面：应答 ~ Bernoulli(expit(logit(r_k) + beta_true · x_i))
    beta_true 是**真实**的菌群效应（log odds），可以是 0。
    """
    K, n = int(p["n_centers"]), int(p["n_per_center"])
    rho = p["rho_center"]
    z1 = rng.normal(size=K)
    z2 = rho * z1 + np.sqrt(max(1.0 - rho ** 2, 0.0)) * rng.normal(size=K)
    logit = lambda q: np.log(q / (1.0 - q))
    expit = lambda a: 1.0 / (1.0 + np.exp(-a))

    pi_k = expit(logit(p["prevalence"]) + p["center_sd_exposure"] * z1)
    base_k = logit(p["response_base"]) + p["center_sd_outcome"] * z2

    x = (rng.random((K, n)) < pi_k[:, None]).astype(float)
    eta = base_k[:, None] + p["beta_true"] * x
    y = (rng.random((K, n)) < expit(eta)).astype(float)
    center = np.repeat(np.arange(K), n)
    return dict(x=x.ravel(), y=y.ravel(), center=center,
                pi_k=pi_k, base_k=base_k, K=K, n=n)


# --------------------------------------------------------------- 三种分析 ----


def _or(x1y1: float, x1y0: float, x0y1: float, x0y0: float,
        eps: float = 0.5) -> float:
    """带 Haldane 修正的优势比 OR = (x1y1·x0y0)/(x1y0·x0y1)。

    参数顺序就是 2×2 表按行读：暴露-事件、暴露-无事件、未暴露-事件、未暴露-无事件。
    早先这个函数被用错了参数顺序，`null_check` 当场抓到：
    零效应零混杂下合并 OR 本该是 1，却给出 0.21。自检存在的意义就在这里。
    """
    return ((x1y1 + eps) * (x0y0 + eps)) / ((x1y0 + eps) * (x0y1 + eps))


def pooled_or(co: dict) -> float:
    """合并分析：忽略中心。这是最常见、也最容易出事的那一种。"""
    x, y = co["x"], co["y"]
    a = float(((x == 1) & (y == 1)).sum())
    b = float(((x == 1) & (y == 0)).sum())
    c = float(((x == 0) & (y == 1)).sum())
    d = float(((x == 0) & (y == 0)).sum())
    return _or(a, b, c, d)


def stratified_or(co: dict) -> float:
    """Mantel–Haenszel 按中心分层 —— 原表第 6 列要的那个「按中心分层」。"""
    x, y, ce = co["x"], co["y"], co["center"]
    num = den = 0.0
    for k in np.unique(ce):
        m = ce == k
        xa, ya = x[m], y[m]
        a = float(((xa == 1) & (ya == 1)).sum())
        b = float(((xa == 1) & (ya == 0)).sum())
        c = float(((xa == 0) & (ya == 1)).sum())
        d = float(((xa == 0) & (ya == 0)).sum())
        t = a + b + c + d
        if t <= 0:
            continue
        num += a * d / t
        den += b * c / t
    return float((num + 1e-9) / (den + 1e-9))


def per_center_or(co: dict) -> np.ndarray:
    """每个中心各自的 OR —— 用来看「换中心后关联消失或反向」。"""
    x, y, ce = co["x"], co["y"], co["center"]
    out = []
    for k in np.unique(ce):
        m = ce == k
        xa, ya = x[m], y[m]
        out.append(_or(float(((xa == 1) & (ya == 1)).sum()),
                       float(((xa == 1) & (ya == 0)).sum()),
                       float(((xa == 0) & (ya == 1)).sum()),
                       float(((xa == 0) & (ya == 0)).sum())))
    return np.array(out)


# ------------------------------------------------------------- 留一中心 ----


def leave_one_center_out(co: dict) -> dict:
    """原表第 6 列的「独立队列留出评估」：在 K−1 个中心上学，在留出的那个上验。

    规则极简（关联的方向）：在训练集上估 OR，若 > 1 就预测「有该特征者应答更好」。
    在留出中心上检验这个方向是否成立。
    """
    x, y, ce = co["x"], co["y"], co["center"]
    ks = np.unique(ce)
    agree, held_or, train_or = [], [], []
    for k in ks:
        tr, te = ce != k, ce == k
        sub_tr = dict(x=x[tr], y=y[tr], center=ce[tr])
        o_tr = stratified_or(sub_tr)
        xa, ya = x[te], y[te]
        o_te = _or(float(((xa == 1) & (ya == 1)).sum()),
                   float(((xa == 1) & (ya == 0)).sum()),
                   float(((xa == 0) & (ya == 1)).sum()),
                   float(((xa == 0) & (ya == 0)).sum()))
        train_or.append(o_tr)
        held_or.append(o_te)
        agree.append(float((o_tr > 1.0) == (o_te > 1.0)))
    return dict(agreement=float(np.mean(agree)),
                held_or=np.array(held_or), train_or=np.array(train_or),
                n_reversed=int(sum(1 for a in agree if a < 0.5)),
                K=len(ks))


# ------------------------------------------------------------------ E 值 ----


def e_value(rr: float) -> float:
    """VanderWeele–Ding E 值：未测混杂要多强才能解释掉这个 RR。

    E = RR + sqrt(RR·(RR−1))，RR<1 时先取倒数。
    """
    rr = float(rr)
    if rr <= 0:
        return float("nan")
    if rr < 1.0:
        rr = 1.0 / rr
    return float(rr + np.sqrt(rr * (rr - 1.0)))


def or_to_rr(or_val: float, p0: float) -> float:
    """把 OR 换成 RR（E 值定义在 RR 上）。p0 是未暴露组的事件率。"""
    return float(or_val / (1.0 - p0 + p0 * or_val))


# --------------------------------------------------- 设计效应与所需中心数 ----


def design_effect(n_per_center: float, icc: float) -> float:
    """聚集抽样的设计效应 DEFF = 1 + (n−1)·ICC。与 D4 供体那一条同一个恒等式。"""
    return float(1.0 + (n_per_center - 1.0) * icc)


def effective_n(p: dict, icc: float = None) -> dict:
    """有效样本量，以及「再多收病人也到不了」的那个上界。

    icc 不传时用模拟出来的实测值（见 deff_check）——它是 center_sd_outcome
    的**后果**，不是一个可以独立设定的旋钮。
    """
    K, n = p["n_centers"], p["n_per_center"]
    icc = p["icc"] if icc is None else icc
    deff = design_effect(n, icc)
    n_eff_total = K * n / deff
    # n→∞ 时每个中心贡献 1/icc 个有效观测，总上界 K/icc
    ceiling = K / icc if icc > 0 else np.inf
    return dict(n_total=float(K * n), deff=deff,
                n_effective=float(n_eff_total),
                ceiling_from_K=float(ceiling),
                frac_of_ceiling=float(n_eff_total / ceiling) if icc > 0 else 0.0)


def centers_needed(p: dict, beta: float, power: float = 0.8,
                   alpha: float = 0.05) -> dict:
    """要多少个中心，才有 `power` 的把握检出 log-odds = beta 的真实效应。

    把中心当随机效应，中心间 log-OR 的标准差为 tau。
    中心 k 的 log-OR 估计方差 ≈ 4/(n·pi·(1−pi)·r·(1−r)) 的量级；
    合并方差 = (tau² + sigma_within²)/K。
    """
    n, pi, r = p["n_per_center"], p["prevalence"], p["response_base"]
    tau = p["tau_between_centers"]
    var_within = 4.0 / max(n * pi * (1 - pi) * r * (1 - r), 1e-9)
    z_a, z_b = norm.ppf(1 - alpha / 2), norm.ppf(power)
    if abs(beta) < 1e-12:
        return dict(K_needed=float("inf"), var_within=var_within,
                    tau2=tau ** 2, reason="真实效应为 0，无论多少中心都检不出")
    K = (z_a + z_b) ** 2 * (tau ** 2 + var_within) / beta ** 2
    # tau 本身不随 K 下降，所以哪怕每个中心无限大也有下界
    K_floor = (z_a + z_b) ** 2 * tau ** 2 / beta ** 2
    return dict(K_needed=float(np.ceil(K)), K_floor_infinite_n=float(np.ceil(K_floor)),
                var_within=float(var_within), tau2=float(tau ** 2),
                beta=float(beta), or_target=float(np.exp(beta)))


# ------------------------------------------------------------------ 自检 ----


def null_check(p: dict, n_rep: int = 400, seed: int = 0) -> dict:
    """自检一：真实效应为 0 且中心不混杂（rho=0）时，合并 OR 必须围着 1。"""
    q = dict(p, beta_true=0.0, rho_center=0.0)
    rng = np.random.default_rng(seed)
    o = np.array([np.log(pooled_or(simulate_cohort(q, rng))) for _ in range(n_rep)])
    se = o.std(ddof=1) / np.sqrt(n_rep)
    return dict(mean_log_or=float(o.mean()), se=float(se),
                within_2se=bool(abs(o.mean()) < 2 * se),
                median_or=float(np.exp(np.median(o))))


def confounding_check(p: dict, n_rep: int = 400, seed: int = 1) -> dict:
    """自检二：真实效应为 0 但 rho>0 时，合并 OR 必须偏离 1 而分层 OR 不偏。

    这是辛普森悖论的可检验版本：若分层也偏了，说明分层的实现有问题。
    """
    q = dict(p, beta_true=0.0)
    rng = np.random.default_rng(seed)
    po, so = [], []
    for _ in range(n_rep):
        co = simulate_cohort(q, rng)
        po.append(np.log(pooled_or(co)))
        so.append(np.log(stratified_or(co)))
    po, so = np.array(po), np.array(so)
    return dict(pooled_log_or=float(po.mean()), strat_log_or=float(so.mean()),
                pooled_or=float(np.exp(po.mean())),
                strat_or=float(np.exp(so.mean())),
                pooled_se=float(po.std(ddof=1) / np.sqrt(n_rep)),
                strat_se=float(so.std(ddof=1) / np.sqrt(n_rep)),
                bias_removed=float(1.0 - abs(so.mean()) / max(abs(po.mean()), 1e-12)))


def deff_check(p: dict, n_rep: int = 300, seed: int = 2) -> dict:
    """自检三：模拟出的中心内相关必须和设定的 ICC 对得上。

    用方差分解估 ICC：ICC = var_between/(var_between + var_within)。
    """
    rng = np.random.default_rng(seed)
    icc_hat = []
    for _ in range(n_rep):
        co = simulate_cohort(p, rng)
        y = co["y"].reshape(co["K"], co["n"])
        mk = y.mean(axis=1)
        vb = mk.var(ddof=1)
        vw = np.mean([yy.var(ddof=1) for yy in y])
        # 中心均值的方差里含 vw/n，扣掉
        vb_corr = max(vb - vw / co["n"], 0.0)
        icc_hat.append(vb_corr / max(vb_corr + vw, 1e-12))
    return dict(icc_simulated=float(np.mean(icc_hat)),
                icc_sd=float(np.std(icc_hat, ddof=1)))
