"""Demo 6：Jurkat → 人原代 T 细胞（机制 J1 + 26 + 28）。

原表《首轮设计》最后一行问的是："CD3 报告信号能否迁移到人原代 T 细胞功能？"
第 J1 行给出机制："部分 Jurkat 亚株 PTEN 缺陷，基础信号与原代 T 细胞不同，
可能放大刺激反应"，而且它关心的东西和前五条都不一样 ——
**"预测响应阈值或候选排序随 PTEN 背景改变"**。

排序，不是数值。所以判据也得换：

    失配 ≝ Jurkat 排第一的候选，在原代功能终点上**不在前三**

这是直接对应决策的：你会推进排第一的那个。前五条问"落差有多大"，
这一条问"**冠军会不会选错**"。数学类别因此也换成**秩统计**
（Kendall τ、top-k 重合率、选错冠军的概率），不是方差分解。

三条机制各进一个结构项：

  J1  PTEN 缺陷抬高基础 PI3K 张力 ⇒ 报告细胞被推向饱和 ⇒ **天花板效应压缩差异**。
      候选之间本来拉得开的差距，在报告读数上被压扁，排序随噪声翻转。
  26  原代的功能终点是**杀伤**，还要过黏附/共刺激（CD58-CD2）和效靶比这一关。
      报告信号强不等于杀得动 —— 这一项在 Jurkat 里根本不存在。
  28  **结构性零**：CD28 超激动类候选（TGN1412 那一类）作用在报告细胞缺失的
      亚群/通路上，在 Jurkat 里信号为零，在原代里却可能是最强的。
      这不是标定能修的 —— 再多 Jurkat 数据也看不见它。

模型（对每个候选 i、每个供体 d）：

    报告读数   J_i = sat( b_J + g_prox·θ_i ,  K_J )          + 噪声
    原代功能   P_id = sat( b_P + g_prox·θ_i , K_P ) · adh_d
                     + w_cd28·φ_i · frac_EM_d                + 噪声

    sat(x,K) = x/(K+x)   —— PTEN 缺陷把 b_J 抬高，于是 J 落在曲线的平坦段
"""

from __future__ import annotations

import numpy as np

from .params import D6_DECISION


def _lsd(gsd):
    """几何标准差的对数。GSD < 1 没有意义（先验尾部会抽到），在这里兜住。"""
    return np.log(np.maximum(np.asarray(gsd, dtype=float), 1.0 + 1e-12))


def _sat(x, K):
    x = np.maximum(x, 0.0)
    return x / (K + x)


def candidate_panel(rng: np.random.Generator, n_cand: int, p: dict) -> dict:
    """抽一组候选：每个有近端 TCR 效力 θ，少数几个另有 CD28 超激动分量 φ。"""
    theta = np.exp(rng.normal(np.log(p["theta_median"]),
                              _lsd(p["theta_gsd"]), n_cand))
    phi = np.zeros(n_cand)
    n_sa = max(1, int(round(p["frac_superagonist"] * n_cand)))
    idx = rng.choice(n_cand, size=n_sa, replace=False)
    phi[idx] = np.exp(rng.normal(np.log(p["phi_median"]),
                                 _lsd(p["phi_gsd"]), n_sa))
    return dict(theta=theta, phi=phi, superagonist=idx)


def readout_jurkat(theta_cand, phi_cand, p, rng) -> np.ndarray:
    """Jurkat 报告读数。PTEN 缺陷 ⇒ 基础张力高 ⇒ 被天花板压缩。

    注意 phi 完全不进这个式子 —— 这就是机制 28 的结构性零。
    """
    x = p["basal_jurkat"] + p["g_prox"] * theta_cand
    y = _sat(x, p["K_reporter"])
    return y * np.exp(rng.normal(0.0, _lsd(p["noise_jurkat_gsd"]), y.shape))


def readout_primary(theta_cand, phi_cand, p, rng, n_donor: int) -> np.ndarray:
    """原代功能终点（特异性杀伤），按供体分层。返回 (n_donor, n_cand)。"""
    nc = theta_cand.size
    # 供体层：黏附/共刺激强度（CD58-CD2，机制 26）与效应记忆亚群占比（机制 28）
    adh = np.exp(rng.normal(np.log(p["adhesion_median"]),
                            _lsd(p["adhesion_gsd"]), (n_donor, 1)))
    frac_em = np.clip(np.exp(rng.normal(np.log(p["frac_em_median"]),
                                        _lsd(p["frac_em_gsd"]),
                                        (n_donor, 1))), 0.0, 1.0)
    x = p["basal_primary"] + p["g_prox"] * theta_cand[None, :]
    core = _sat(x, p["K_primary"]) * adh
    sa = p["w_cd28"] * phi_cand[None, :] * frac_em
    y = core + sa
    return y * np.exp(rng.normal(0.0, _lsd(p["noise_primary_gsd"]),
                                 (n_donor, nc)))


def kendall_tau(a: np.ndarray, b: np.ndarray) -> float:
    """Kendall τ-b，自己实现（n 很小，O(n²) 足够，省一个依赖）。"""
    n = a.size
    i, j = np.triu_indices(n, 1)
    da, db = a[i] - a[j], b[i] - b[j]
    con = np.sum(np.sign(da) * np.sign(db))
    ta = np.sum(da != 0)
    tb = np.sum(db != 0)
    d = np.sqrt(ta * tb)
    return float(con / d) if d > 0 else np.nan


def one_experiment(p: dict, rng: np.random.Generator) -> dict:
    """跑一次完整的"用 Jurkat 排序、拿原代验证"。"""
    nc = int(D6_DECISION["n_candidates"])
    nd = max(1, int(round(p["n_donors"])))
    cand = candidate_panel(rng, nc, p)
    th, ph = cand["theta"], cand["phi"]

    J = readout_jurkat(th, ph, p, rng)
    P = readout_primary(th, ph, p, rng, nd).mean(axis=0)      # 供体平均
    # "真值" = 无噪声、无限供体的原代期望
    P_true = (_sat(p["basal_primary"] + p["g_prox"] * th, p["K_primary"])
              * p["adhesion_median"]
              + p["w_cd28"] * ph * p["frac_em_median"])

    rk_J = np.argsort(-J)
    rk_P = np.argsort(-P_true)
    top_k = int(D6_DECISION["top_k"])
    jurkat_pick = rk_J[0]
    in_top_k = bool(jurkat_pick in rk_P[:top_k])

    # 机制 28 的**安全性**读数，和上面的排序问题分开算：
    # 有没有这样一个候选 —— 报告细胞把它读成"最不活跃的那一档"，
    # 而它在人原代里反应最强。TGN1412 就是这一类。
    # 这不是"排序没迁移"，是"报告体系对这一类**结构性失明**"。
    n_low = max(1, nc // 3)
    low_in_jurkat = set(rk_J[-n_low:].tolist())
    false_inert = bool(rk_P[0] in low_in_jurkat)

    return dict(
        tau_jurkat_vs_truth=kendall_tau(J, P_true),
        tau_primary_vs_truth=kendall_tau(P, P_true),
        jurkat_pick=int(jurkat_pick),
        truth_best=int(rk_P[0]),
        jurkat_pick_in_top_k=in_top_k,
        mismatch=not in_top_k,
        jurkat_pick_is_superagonist=bool(jurkat_pick in cand["superagonist"]),
        false_inert=false_inert,
        truth_best_is_superagonist=bool(rk_P[0] in cand["superagonist"]),
        # 机制 28 的要害：原代里最好的那个，Jurkat 看得见吗
        missed_superagonist=bool(rk_P[0] in cand["superagonist"]
                                 and jurkat_pick not in cand["superagonist"]),
        jurkat_spread=float(J.max() / max(J.min(), 1e-12)),
        primary_spread=float(P_true.max() / max(P_true.min(), 1e-12)),
    )


def noise_book(rng: np.random.Generator, n_cand: int, n_donor_max: int) -> dict:
    """抽一本"随机数账本"：全部是标准正态/均匀，与参数无关。

    用途：**公共随机数**（common random numbers）。
    Sobol 这类方差分解碰上随机模拟器会失效 —— 每个采样点自带一份与参数无关的
    内在随机性，方差分解会把它全算成交互项，于是所有 ST 都贴近 1、S1 贴近 0，
    排序完全读不出来。
    把随机数固定下来、只让参数变，分解的才是**参数**引起的那部分方差。
    """
    return dict(
        z_theta=rng.standard_normal(n_cand),
        z_phi=rng.standard_normal(n_cand),
        u_sa=rng.random(n_cand),
        z_nj=rng.standard_normal(n_cand),
        z_adh=rng.standard_normal((n_donor_max, 1)),
        z_em=rng.standard_normal((n_donor_max, 1)),
        z_np=rng.standard_normal((n_donor_max, n_cand)),
    )


def one_experiment_crn(p: dict, book: dict) -> dict:
    """和 one_experiment 同一个模型，但随机数从账本里取（见 noise_book）。"""
    nc = int(D6_DECISION["n_candidates"])
    nd = max(1, int(round(p["n_donors"])))

    theta = np.exp(np.log(p["theta_median"]) + _lsd(p["theta_gsd"]) * book["z_theta"])
    n_sa = max(1, int(round(p["frac_superagonist"] * nc)))
    idx = np.argsort(book["u_sa"])[:n_sa]          # 同一本账本选出同一批位置
    phi = np.zeros(nc)
    phi[idx] = np.exp(np.log(p["phi_median"]) + _lsd(p["phi_gsd"]) * book["z_phi"][idx])

    J = _sat(p["basal_jurkat"] + p["g_prox"] * theta, p["K_reporter"])
    J = J * np.exp(_lsd(p["noise_jurkat_gsd"]) * book["z_nj"])

    adh = np.exp(np.log(p["adhesion_median"])
                 + _lsd(p["adhesion_gsd"]) * book["z_adh"][:nd])
    frac_em = np.clip(np.exp(np.log(p["frac_em_median"])
                             + _lsd(p["frac_em_gsd"]) * book["z_em"][:nd]), 0.0, 1.0)
    core = _sat(p["basal_primary"] + p["g_prox"] * theta[None, :], p["K_primary"]) * adh
    P = (core + p["w_cd28"] * phi[None, :] * frac_em)
    P = P * np.exp(_lsd(p["noise_primary_gsd"]) * book["z_np"][:nd])
    P = P.mean(axis=0)

    P_true = (_sat(p["basal_primary"] + p["g_prox"] * theta, p["K_primary"])
              * p["adhesion_median"]
              + p["w_cd28"] * phi * p["frac_em_median"])
    rk_J, rk_P = np.argsort(-J), np.argsort(-P_true)
    k = int(D6_DECISION["top_k"])
    n_low = max(1, nc // 3)
    return dict(
        mismatch=bool(rk_J[0] not in rk_P[:k]),
        false_inert=bool(rk_P[0] in set(rk_J[-n_low:].tolist())),
        tau_jurkat_vs_truth=kendall_tau(J, P_true),
        tau_primary_vs_truth=kendall_tau(P, P_true),
    )


def p_mismatch_crn(theta: dict, n_rep: int = 8, seed: int = 0) -> np.ndarray:
    """每个参数样本的失配概率，用公共随机数估计。"""
    n = max(int(np.size(v)) for v in theta.values())
    nc = int(D6_DECISION["n_candidates"])
    nd_max = 64
    rng = np.random.default_rng(seed)
    books = [noise_book(rng, nc, nd_max) for _ in range(n_rep)]
    out = np.empty(n)
    for i in range(n):
        p = {k: float(np.atleast_1d(v)[i if np.size(v) > 1 else 0])
             for k, v in theta.items()}
        out[i] = np.mean([one_experiment_crn(p, b)["mismatch"] for b in books])
    return out


def run_many(theta: dict, n_rep: int, seed: int = 0) -> dict:
    """对先验样本逐个跑一次实验。theta 的每个键是长度 n 的数组或标量。"""
    n = max(int(np.size(v)) for v in theta.values())
    rng = np.random.default_rng(seed)
    keys = ["mismatch", "jurkat_pick_in_top_k", "missed_superagonist", "false_inert",
            "truth_best_is_superagonist", "jurkat_pick_is_superagonist",
            "tau_jurkat_vs_truth", "tau_primary_vs_truth",
            "jurkat_spread", "primary_spread"]
    out = {k: [] for k in keys}
    for i in range(n):
        p = {k: float(np.atleast_1d(v)[i if np.size(v) > 1 else 0])
             for k, v in theta.items()}
        for _ in range(n_rep):
            r = one_experiment(p, rng)
            for k in keys:
                out[k].append(r[k])
    return {k: np.asarray(v, dtype=float) for k, v in out.items()}


def p_mismatch(theta: dict, n_rep: int = 1, seed: int = 0) -> np.ndarray:
    """每个先验样本的失配指示（n_rep=1 时就是一次实验的 0/1）。"""
    return run_many(theta, n_rep, seed)["mismatch"]


def donor_curve(p: dict, donors, n_rep: int = 400, seed: int = 0) -> list[dict]:
    """供体数怎么影响"原代自己的排序稳不稳"。

    这跟 D4 的 ICC 不是一回事：那里问的是**能不能测出一个比例差**，
    这里问的是**排序稳不稳**。排序只要相对顺序对就够，所以便宜得多 ——
    这正是"该测多少供体"的正确问法。
    """
    rng = np.random.default_rng(seed)
    rows = []
    for nd in donors:
        q = dict(p, n_donors=float(nd))
        tau, top1 = [], []
        for _ in range(n_rep):
            r = one_experiment(q, rng)
            tau.append(r["tau_primary_vs_truth"])
            top1.append(r["jurkat_pick_in_top_k"])
        rows.append(dict(n_donors=int(nd),
                         tau_mean=float(np.nanmean(tau)),
                         tau_p05=float(np.nanpercentile(tau, 5))))
    return rows


def ceiling_compression(p: dict) -> dict:
    """天花板效应把候选之间的差异压缩了多少倍（机制 J1 的定量版）。

    取两个效力相差 `ratio` 倍的候选，看读数之比在两个体系里各是多少。
    压缩倍数 = 原代的读数比 / Jurkat 的读数比。
    """
    r = p.get("probe_ratio", 3.0)
    th = np.array([p["theta_median"], p["theta_median"] * r])
    jx = p["basal_jurkat"] + p["g_prox"] * th
    px = p["basal_primary"] + p["g_prox"] * th
    jy = _sat(jx, p["K_reporter"])
    py = _sat(px, p["K_primary"])
    jr = float(jy[1] / jy[0])
    pr = float(py[1] / py[0])
    return dict(potency_ratio=r, jurkat_readout_ratio=jr,
                primary_readout_ratio=pr,
                compression_fold=pr / jr if jr > 0 else np.inf,
                jurkat_saturation=float(jy[0]),
                primary_saturation=float(py[0]))


def basal_tipping(p: dict, target: float = 1.0, lo: float = 0.001,
                  hi: float = 100.0) -> float:
    """解出使压缩倍数达到 `target` 的 Jurkat 基础张力。

    target = 1 意味着"报告细胞和原代把差异放大得一样多"，即没有压缩。
    PTEN 完好的亚株应该落在这个值附近。
    """
    f = lambda b: ceiling_compression(dict(p, basal_jurkat=b))["compression_fold"] - target
    if f(lo) * f(hi) > 0:
        return float("nan")
    for _ in range(80):
        m = np.sqrt(lo * hi)
        (lo, hi) = (m, hi) if f(m) * f(lo) > 0 else (lo, m)
    return float(np.sqrt(lo * hi))
