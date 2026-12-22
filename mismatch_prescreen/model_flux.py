"""Demo 5：A549 / GLS 抑制 / 培养液胱氨酸（机制 07 + 09 + 11）。

原表第 07 行的问题："培养液胱氨酸较高且交换活跃时，细胞可能更依赖谷氨酰胺补充
三羧酸循环"，"换为生理相关范围后，抑制 GLS 仍可维持生长所需通量"。
《首轮设计》A549 行要的方法也写明了：**按交换通量约束 FBA，比较胱氨酸变化前后**。

机理链条（这是全模型唯一的实质假设）：

    SLC7A11 是 1:1 反向转运体 —— 每进来 1 个胱氨酸，就**排出 1 个谷氨酸**。
    DMEM 胱氨酸约 200 µM，血浆/间质只有 40-50 µM。
    培养液里交换快 ⇒ 谷氨酸被持续抽走 ⇒ 回补三羧酸循环只能靠 GLS
    ⇒ 抑制 GLS 很有效。
    生理胱氨酸下这条抽水管小得多 ⇒ GLS 抑制被耐受 ⇒ **药效缩小**。

机制 09（氧化还原缓冲）从同一个地方进来：氧化负荷决定 GSH 的强制消耗量，
而 GSH 合成同时吃掉胱氨酸**和**谷氨酸，所以它直接放大或缩小上面那条链。

数学类别和前四条都不一样：**线性规划**。
  - 目标：最大化生物量通量（经典 FBA 口径）
  - 排序不用 Sobol 也能得到一套：**影子价格**（对偶变量）直接给出
    "每多一个单位这项约束，生长能多多少"，带量纲、可直接比
  - FVA 给出通量区间 —— 顺带暴露一个 ODE 模型没有的东西：**解的非唯一性**。
    生长速率相同但通量分布不唯一时，代谢示踪也分不出走的是哪条路。

**这是一个还原到 14 个反应的玩具网络，不是 Human1。** 它不做碳平衡，
不区分胞质与线粒体，也没有脂肪酸氧化。它能回答的只是"这条耦合在不在、
临界点在哪"，不能用来预测绝对通量。真做项目要换成 Human1 + FVA（原表指定的工具）。
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import linprog

# ---------------------------------------------------------------------------
# 网络定义
# ---------------------------------------------------------------------------

REACTIONS = [
    "glc_up",    # 0  → 2 PYR + 2 ATP           葡萄糖摄取（含糖酵解）
    "ldh",       # 1  PYR →                      乳酸外排
    "pdh",       # 2  PYR → AcCoA
    "pc",        # 3  PYR + ATP → OAA           丙酮酸羧化酶：葡萄糖来源的回补**后路**
    "gln_up",    # 4  → GLN                      谷氨酰胺摄取
    "gls",       # 5  GLN → GLU                  **药物靶点**
    "gdh",       # 6  GLU → AKG                  谷氨酰胺来源的回补
    "cs_idh",    # 7  AcCoA + OAA → AKG + ATP
    "akg_oaa",   # 8  AKG → OAA + 2 ATP
    "xct",       # 9  GLU → CYS                  SLC7A11 反向转运（排谷氨酸、进胱氨酸）
    "gsh_syn",   # 10 CYS + GLU → GSH
    "gsh_use",   # 11 GSH →                      氧化负荷强制消耗（机制 09）
    "cys_sink",  # 12 CYS →                      多余半胱氨酸的去路
    "atpm",      # 13 ATP →                      维持能耗
    "glu_up",    # 14 → GLU                      胞外谷氨酸摄取（GLS 之外的后路）
    "biomass",   # 15 消耗 AcCoA/OAA/GLU/ATP → 生长
]
METABOLITES = ["PYR", "AcCoA", "AKG", "OAA", "GLU", "CYS", "GSH", "ATP", "GLN"]
RI = {r: i for i, r in enumerate(REACTIONS)}
MI = {m: i for i, m in enumerate(METABOLITES)}


def stoichiometry(a_accoa: float, a_oaa: float, a_glu: float, a_atp: float
                  ) -> np.ndarray:
    """S 矩阵（代谢物 × 反应）。生物量系数由先验给。"""
    S = np.zeros((len(METABOLITES), len(REACTIONS)))

    def put(rxn, **kw):
        for m, c in kw.items():
            S[MI[m], RI[rxn]] += c

    put("glc_up", PYR=2.0, ATP=2.0)
    put("ldh", PYR=-1.0)
    put("pdh", PYR=-1.0, AcCoA=1.0)
    put("pc", PYR=-1.0, ATP=-1.0, OAA=1.0)
    put("gln_up", GLN=1.0)
    put("gls", GLN=-1.0, GLU=1.0)
    put("gdh", GLU=-1.0, AKG=1.0)
    put("cs_idh", AcCoA=-1.0, OAA=-1.0, AKG=1.0, ATP=1.0)
    put("akg_oaa", AKG=-1.0, OAA=1.0, ATP=2.0)
    put("xct", GLU=-1.0, CYS=1.0)          # 1:1 反向转运，这是全模型的关键耦合
    put("gsh_syn", CYS=-1.0, GLU=-1.0, GSH=1.0)
    put("gsh_use", GSH=-1.0)
    put("cys_sink", CYS=-1.0)
    put("atpm", ATP=-1.0)
    put("glu_up", GLU=1.0)
    put("biomass", AcCoA=-a_accoa, OAA=-a_oaa, GLU=-a_glu, ATP=-a_atp)
    return S


def _mm(conc, vmax, km):
    """米氏型摄取上界：浓度 → 通量容量。"""
    return vmax * conc / (km + conc)


def bounds(p: dict, cystine_uM: float, gls_inhibition: float
           ) -> tuple[np.ndarray, np.ndarray]:
    lb = np.zeros(len(REACTIONS))
    ub = np.full(len(REACTIONS), 1e3)
    ub[RI["glc_up"]] = p["v_glc"]
    ub[RI["gln_up"]] = p["v_gln"]
    ub[RI["glu_up"]] = p["v_glu_ext"]
    ub[RI["pc"]] = p["vmax_pc"]
    ub[RI["gls"]] = p["vmax_gls"] * (1.0 - gls_inhibition)
    # SLC7A11 是**顺梯度运转的强制交换体**：胱氨酸在外面多，它就往里拉，
    # 同时把谷氨酸推出去 —— 细胞不能因为"不缺半胱氨酸"就把它关掉。
    # 这正是第 07 行"交换活跃"的含义，也是整条机制的来源。
    v_ex = _mm(cystine_uM, p["vmax_xct"], p["Km_xct"])
    lb[RI["xct"]] = p["xct_obligate"] * v_ex     # 关不掉的那一部分
    ub[RI["xct"]] = v_ex
    lb[RI["atpm"]] = p["atp_maint"]        # 维持能耗必须付
    lb[RI["gsh_use"]] = p["ox_load"]       # 机制 09：氧化负荷必须用 GSH 抵掉
    return lb, ub


def solve(p: dict, cystine_uM: float, gls_inhibition: float = 0.0) -> dict:
    """一次 FBA。返回生长速率、通量，以及约束的影子价格。"""
    S = stoichiometry(p["a_accoa"], p["a_oaa"], p["a_glu"], p["a_atp"])
    lb, ub = bounds(p, cystine_uM, gls_inhibition)
    c = np.zeros(len(REACTIONS))
    c[RI["biomass"]] = -1.0                # linprog 求最小
    r = linprog(c, A_eq=S, b_eq=np.zeros(len(METABOLITES)),
                bounds=list(zip(lb, ub)), method="highs")
    if not r.success:
        # 不可行 = 这套约束下细胞活不了。返回零生长，调用方按"全抑制"处理。
        return dict(ok=False, mu=0.0, flux=np.zeros(len(REACTIONS)), shadow={},
                    glu_efflux=0.0, gls_flux=0.0, status=r.message)
    v = r.x
    # 上界约束的影子价格：松弛该上界 1 个单位，生长能多多少
    marg = np.asarray(r.ineqlin.marginals if hasattr(r, "ineqlin") else [])
    shadow = {}
    if getattr(r, "upper", None) is not None:
        # HiGHS 把变量界的对偶放在 r.upper.marginals / r.lower.marginals
        um = np.asarray(r.upper.marginals)
        lm = np.asarray(r.lower.marginals)
        for k in ("glc_up", "gln_up", "gls", "pc"):
            shadow[k] = float(-um[RI[k]])
        shadow["glu_ext"] = float(-um[RI["glu_up"]])
        # 强制交换是**下界**约束，松它一单位的价值在 lower.marginals 里
        shadow["xct_obligate"] = float(-lm[RI["xct"]])
        shadow["atpm"] = float(-lm[RI["atpm"]])
        shadow["gsh_use"] = float(-lm[RI["gsh_use"]])
    return dict(ok=True, mu=float(v[RI["biomass"]]), flux=v, shadow=shadow,
                glu_efflux=float(v[RI["xct"]]),
                gls_flux=float(v[RI["gls"]]))


def fva(p: dict, cystine_uM: float, gls_inhibition: float,
        mu_fraction: float = 1.0) -> dict:
    """通量变异性分析：在生长保持 mu_fraction 倍最优的前提下，每个反应能走多宽。

    用来回答一个 ODE 模型问不出来的问题：**解唯一吗**。
    不唯一就意味着同样的生长速率可以由不同的通量分布实现 —— 代谢示踪也分不出来。
    """
    base = solve(p, cystine_uM, gls_inhibition)
    if not base["ok"]:
        return dict(ok=False)
    S = stoichiometry(p["a_accoa"], p["a_oaa"], p["a_glu"], p["a_atp"])
    lb, ub = bounds(p, cystine_uM, gls_inhibition)
    lb = lb.copy()
    lb[RI["biomass"]] = mu_fraction * base["mu"]
    bnds = list(zip(lb, ub))
    rng = {}
    for name in ("gls", "gdh", "pc", "xct", "glu_up", "pdh", "ldh"):
        i = RI[name]
        c = np.zeros(len(REACTIONS))
        c[i] = 1.0
        lo = linprog(c, A_eq=S, b_eq=np.zeros(len(METABOLITES)),
                     bounds=bnds, method="highs")
        c[i] = -1.0
        hi = linprog(c, A_eq=S, b_eq=np.zeros(len(METABOLITES)),
                     bounds=bnds, method="highs")
        if lo.success and hi.success:
            rng[name] = (float(lo.x[i]), float(hi.x[i]))
    return dict(ok=True, mu=base["mu"], ranges=rng)


# ---------------------------------------------------------------------------
# 判据：与 D1/D3 同口径
# ---------------------------------------------------------------------------


def inhibition(p: dict, cystine_uM: float, gls_inhibition: float) -> float:
    """相对抑制率 E = 1 − μ_药 / μ_溶剂（同一培养液内的配对对照）。

    溶剂对照自己都长不起来时返回 NaN，**不是 0**。
    这两件事完全不同：E=0 的意思是"药没用"，而溶剂对照不可行的意思是
    "这组参数描述的细胞根本不活" —— 那不是失配，是参数集不成立。
    早先把后者记成 0 会让落差虚高，因为组织端一旦不可行，
    落差就等于培养液端的整个药效。
    """
    veh = solve(p, cystine_uM, 0.0)["mu"]
    if veh <= 1e-12:
        return float("nan")
    dru = solve(p, cystine_uM, gls_inhibition)["mu"]
    return 1.0 - dru / veh


def viable(p: dict) -> bool:
    """两个情境的溶剂对照都能长。先验要条件在这上面。"""
    return (solve(p, p["cystine_medium"], 0.0)["mu"] > 1e-12
            and solve(p, p["cystine_tissue"], 0.0)["mu"] > 1e-12)


def viable_mask(theta: dict) -> np.ndarray:
    n = max(int(np.size(v)) for v in theta.values())
    out = np.empty(n, dtype=bool)
    for j in range(n):
        q = {k: float(np.atleast_1d(v)[j if np.size(v) > 1 else 0])
             for k, v in theta.items()}
        out[j] = viable(q)
    return out


def mismatch_gap(theta: dict, i: int | None = None) -> dict:
    """情境 = 培养液胱氨酸 vs 生理胱氨酸。向量化入口（逐样本解 LP）。"""
    n = 1 if i is not None else len(np.atleast_1d(theta["cystine_medium"]))
    idx = [i] if i is not None else range(n)
    Ec, Et, gf_c, gf_t, gls_c, gls_t = ([] for _ in range(6))
    for j in idx:
        p = {k: float(np.atleast_1d(v)[j if np.size(v) > 1 else 0])
             for k, v in theta.items()}
        d = p["gls_inhib"]
        Ec.append(inhibition(p, p["cystine_medium"], d))
        Et.append(inhibition(p, p["cystine_tissue"], d))
        rc = solve(p, p["cystine_medium"], 0.0)
        rt = solve(p, p["cystine_tissue"], 0.0)
        gf_c.append(rc["glu_efflux"]); gf_t.append(rt["glu_efflux"])
        gls_c.append(rc["gls_flux"]);  gls_t.append(rt["gls_flux"])
    a = np.asarray
    return dict(E_cellline=a(Ec), E_tissue=a(Et), gap_pp=(a(Ec) - a(Et)) * 100.0,
                glu_efflux_cellline=a(gf_c), glu_efflux_tissue=a(gf_t),
                gls_flux_cellline=a(gls_c), gls_flux_tissue=a(gls_t))


def gap_only(theta: dict) -> np.ndarray:
    """落差，不可行处填 0。

    Saltelli 的采样设计不允许中途拒绝样本（A、B、AB 必须行行对应），
    所以这里不能像主概率那样条件在可行性上。
    填 0 的语义是明确的：**溶剂对照都长不起来的参数组合不算失配**，
    这正是决策指示函数要的。因此 D5 的方差分解是在
    *未加条件* 的先验上做的 —— 和主概率的口径不同，报数时要说清楚。
    """
    return np.nan_to_num(mismatch_gap(theta)["gap_pp"], nan=0.0)


# ---------------------------------------------------------------------------
# 机制 11：内源代谢物干扰（NOMO1 / 5-FU / 尿酸 ⊣ UMPS）
# ---------------------------------------------------------------------------


def fu_activation_fold(ua_culture_uM: float, ua_plasma_uM: float,
                       Ki_uM: float, Km_uM: float, fu_uM: float) -> dict:
    """常规培养缺生理尿酸，会把 5-FU 活化高估多少倍。

    尿酸对 UMPS 是竞争性抑制，所以表观 Km 被抬高 (1 + [UA]/Ki) 倍：

        v = Vmax·[FU] / ( Km·(1 + [UA]/Ki) + [FU] )

    培养液里 [UA] ≈ 0，血浆约 240-360 µM。高估倍数 = v(培养) / v(生理)。
    这是一个闭式解，不需要网络 —— 但它和上面那条属于同一类问题：
    **培养基的组成本身就是情境变量**。第 07 行是"多了"，第 11 行是"少了"。
    """
    def v(ua):
        return fu_uM / (Km_uM * (1.0 + ua / Ki_uM) + fu_uM)
    v_cult, v_phys = v(ua_culture_uM), v(ua_plasma_uM)
    return dict(v_culture=v_cult, v_plasma=v_phys,
                overestimate_fold=v_cult / max(v_phys, 1e-12),
                apparent_km_shift=1.0 + ua_plasma_uM / Ki_uM)
