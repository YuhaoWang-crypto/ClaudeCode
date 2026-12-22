"""参数先验、情境定义与决策判据。

每个参数带 `provenance` 标签，明确它在真实项目里应当怎么来：

  measure    可直接实测（流式、WB、ELISA、计数、LC-MS/MS）——这些是 VoI 排序的候选
  calibrate  需要一个专门的标定实验才能定（偶联效率、阈值位置）
  literature 文献取值，量级可信但背景依赖
  design     由实验设计固定（药物浓度、时长、终点）

`dist` 取值：
  'lognorm'  (median, gsd)  —— 几何标准差 gsd，95% 区间约 [median/gsd^1.96, median*gsd^1.96]
  'logitnorm'(median, gsd)  —— 用于**比例**（0-1 有界）：在 logit 尺度上做正态，
                               gsd 是优势比(odds)的几何标准差。小比例时与 lognorm
                               几乎重合，但绝不会溢出 1——比例参数必须用这个，
                               否则极端尾部会抽出 q>1，使"存活比例"变成负数。
  'uniform'  (lo, hi)
"""

from __future__ import annotations

import numpy as np

# ----------------------------------------------------------------------------
# 决策判据（事先锁定，不得在看到结果后修改）
# ----------------------------------------------------------------------------

DECISION = {
    # 相对抑制率 E = 1 - N_drug/N_vehicle（同批次、同时间终点的活细胞计数）
    # 失配判据：情境改变使 E 下降超过 DELTA_STAR 个百分点
    "DELTA_STAR_pp": 20.0,
    "T_readout_h": 72.0,          # 主要终点时间窗
    "T_early_h": 24.0,            # 早期读数（用于量化"只看早期会漏掉什么"）
    # 决策代价，单位 = 实验组数当量（与"减组核算"表同一口径）
    "cost_keep_arm": 4.0,         # 首轮保留该背景：对照+药物, 加 MET 单用+联合复核
    "cost_missed": 12.0,          # 漏检后果：补整轮共培养+旁路验证+一轮时间
}

# ----------------------------------------------------------------------------
# Demo 1 — HCC827 / 吉非替尼 / HGF–MET 旁路（机制 02 + 25，旁涉 20、23）
# ----------------------------------------------------------------------------

D1_PRIORS = {
    # --- 可直接实测：这些就是"该测什么数据"的候选 ---
    "R_met": dict(
        dist="lognorm", median=1.0, gsd=1.8, unit="相对 HCC827 基线",
        provenance="measure", assay="流式表面 MET / WB 总 MET",
        label="MET 受体密度",
    ),
    "HGF": dict(
        dist="lognorm", median=12.0, gsd=2.6, unit="ng/mL",
        provenance="measure", assay="共培养上清 ELISA / 组织 IF",
        label="靶区 HGF 浓度",
    ),
    "pAKT_basal": dict(
        dist="lognorm", median=0.08, gsd=2.0, unit="相对单位",
        provenance="measure", assay="基础 pAKT(S473) WB / MSD",
        label="基础 PI3K 张力",
    ),
    "gef_depth": dict(
        dist="lognorm", median=30.0, gsd=2.0, unit="D_free/Ki 倍数",
        provenance="measure", assay="游离药物浓度 + pEGFR 抑制深度",
        label="EGFR 抑制深度",
    ),
    "g_max": dict(
        dist="lognorm", median=0.035, gsd=1.3, unit="1/h",
        provenance="measure", assay="对照组增长曲线（倍增时间）",
        label="最大净增长率",
    ),
    "d_base": dict(
        dist="lognorm", median=0.005, gsd=1.6, unit="1/h",
        provenance="measure", assay="死亡/活细胞双染计数",
        label="基础死亡率",
    ),
    # --- 需标定：没有专门实验定不下来 ---
    "c_met_akt": dict(
        dist="lognorm", median=5.28, gsd=2.0, unit="无量纲",
        provenance="calibrate", assay="HGF 剂量-pAKT 标定曲线",
        label="MET→PI3K 偶联效率",
    ),
    "c_egfr_akt": dict(
        dist="lognorm", median=1.0, gsd=1.5, unit="无量纲",
        provenance="calibrate", assay="EGFR 抑制梯度-pAKT 标定",
        label="EGFR→PI3K 偶联效率",
    ),
    "c_met_erk": dict(
        dist="lognorm", median=0.40, gsd=2.0, unit="无量纲",
        provenance="calibrate", assay="HGF 剂量-pERK 标定曲线",
        label="MET→ERK 偶联效率",
    ),
    "S50": dict(
        dist="lognorm", median=0.967, gsd=1.4, unit="相对单位",
        provenance="calibrate", assay="信号-增殖传递函数标定",
        label="生存信号阈值位置",
    ),
    "n_S": dict(
        dist="uniform", lo=1.5, hi=4.0, unit="Hill 系数",
        provenance="calibrate", assay="同上，曲线陡度",
        label="生存阈值陡度",
    ),
    "w_a": dict(
        dist="uniform", lo=0.30, hi=0.90, unit="分数",
        provenance="calibrate", assay="AKT/ERK 双阻断拆分实验",
        label="AKT 在生存驱动中的占比",
    ),
    # --- 文献取值 ---
    "K_hgf": dict(
        dist="lognorm", median=10.0, gsd=1.6, unit="ng/mL",
        provenance="literature", assay="HGF→MET 活化 EC50",
        label="HGF 活化 EC50",
    ),
}

# 两个情境：细胞系标准单培养 vs 组织相关背景。
# 唯一结构性差异 = 是否存在基质来源的 HGF（机制 25 "谁提供信号"）。
D1_SCENARIOS = {
    "cellline": dict(label="细胞系单培养", hgf_scale=0.0),
    "tissue":   dict(label="组织/共培养背景", hgf_scale=1.0),
}

# 名义值 S50=0.967、c_met_akt=5.28 由 calibrate.py 标定得到：
# 使中位行为复现原表"减组核算"的示意锚点（E_cellline=0.75、E_tissue=0.20，
# 相差 55.0 个百分点）。该标定隐含一个可证伪的预测，见 REPORT 的"标定自检"。

# 每测一个参数要花的代价，单位 = 实验组数当量（用于 EVPPI 净值）
COST_MEASURE = {
    "measure": 0.5,      # 流式/WB/ELISA/计数：搭在已有组上，几乎不额外占组
    "calibrate": 2.0,    # 需要一条专门的剂量-响应标定曲线
    "literature": 1.0,   # 文献量级已知，但本背景仍需一次确认
    "design": 0.0,       # 实验者自己定的量（给药浓度、观察窗），不需要"测"
}

# ODE 固定结构参数（时间尺度，不参与敏感性分析）
D1_FIXED = dict(
    k_akt=0.9, kd_akt=0.9,     # pAKT 周转 (1/h)
    k_erk=1.6, kd_erk=1.6,     # pERK 周转 (1/h)，比 AKT 快
    w_e_from_wa=True,          # w_e = 1 - w_a
)

# ----------------------------------------------------------------------------
# Demo 2 — 二甲双胍 / 肺肿瘤 / 组织可达暴露（机制 29 + 10 + 30）
# ----------------------------------------------------------------------------
#
# 关键点：体外 IC50 是"培养液浓度"，体内可达是"血浆浓度"。
# 直接比较这两个数是错的口径——两者都要再经过
#   细胞摄取 (OCT/MATE)  →  线粒体 Nernst 富集
# 才到达复合体 I。只有当体内外的这两级富集倍数不同时，
# 朴素比较才会出错。所以模型显式写出两条级联并相除。

D2_PRIORS = {
    # --- 体内暴露侧 ---
    "Cmax_plasma": dict(
        dist="lognorm", median=15.0, gsd=1.6, unit="µM",
        provenance="measure", assay="患者/动物血药浓度 LC-MS/MS",
        label="血浆 Cmax",
    ),
    "fu_plasma": dict(
        dist="uniform", lo=0.90, hi=1.00, unit="分数",
        provenance="literature", assay="平衡透析（二甲双胍基本不结合血浆蛋白）",
        label="血浆游离分数",
    ),
    "Kp_tissue": dict(
        dist="lognorm", median=2.0, gsd=2.5, unit="组织:血浆 总浓度比",
        provenance="measure", assay="组织匀浆实测浓度 / 同步血浆",
        label="肺组织分配系数 Kp",
    ),
    "R_cell_vivo": dict(
        dist="lognorm", median=3.0, gsd=3.0, unit="胞内:间质",
        provenance="measure", assay="靶组织 OCT1/3、MATE1/2 表达 + 摄取实验",
        label="体内细胞摄取比",
    ),
    "R_mito_vivo": dict(
        dist="lognorm", median=60.0, gsd=2.2, unit="基质:胞质",
        provenance="measure", assay="TMRM 膜电位 Δψm → Nernst 估算",
        label="体内线粒体富集比",
    ),
    "t_half_h": dict(
        dist="lognorm", median=5.0, gsd=1.4, unit="h",
        provenance="literature", assay="终末消除半衰期",
        label="消除半衰期",
    ),
    # --- 体外有效窗侧 ---
    "IC50_medium": dict(
        dist="lognorm", median=2000.0, gsd=2.2, unit="µM（培养液）",
        provenance="measure", assay="同终点的体外浓度-效应曲线",
        label="体外有效浓度（培养液口径）",
    ),
    "R_cell_vitro": dict(
        dist="lognorm", median=8.0, gsd=2.5, unit="胞内:培养液",
        provenance="measure", assay="培养细胞 OCT 表达 + 胞内浓度实测",
        label="体外细胞摄取比",
    ),
    "R_mito_vitro": dict(
        dist="lognorm", median=120.0, gsd=2.0, unit="基质:胞质",
        provenance="measure", assay="培养条件下 Δψm（常氧高糖通常更极化）",
        label="体外线粒体富集比",
    ),
}

D2_DECISION = {
    # 失配判据：体外判定"有效"，但靶区同口径暴露达不到有效窗
    "rho_threshold": 1.0,         # ρ = 靶区线粒体浓度 / 体外 IC50 对应的线粒体浓度
    "tau_min_fraction": 0.50,     # 稳态给药下，一个给药间隔内 ρ>1 的时间占比下限
    "dose_interval_h": 12.0,      # BID
    "cost_keep_arm": 2.0,
    "cost_missed": 12.0,
}

# ----------------------------------------------------------------------------
# 抽样工具
# ----------------------------------------------------------------------------


def _expit(x):
    return 1.0 / (1.0 + np.exp(-np.asarray(x, dtype=float)))


def sample_prior(spec: dict, n: int, rng: np.random.Generator) -> np.ndarray:
    """按 spec 从先验抽 n 个样本。"""
    if spec["dist"] == "lognorm":
        sigma = np.log(spec["gsd"])
        return spec["median"] * np.exp(rng.normal(0.0, sigma, n))
    if spec["dist"] == "logitnorm":
        sigma = np.log(spec["gsd"])
        m = spec["median"]
        return _expit(np.log(m / (1.0 - m)) + rng.normal(0.0, sigma, n))
    if spec["dist"] == "uniform":
        return rng.uniform(spec["lo"], spec["hi"], n)
    if spec["dist"] == "norm":
        return rng.normal(spec["mean"], spec["sd"], n)
    raise ValueError(f"unknown dist {spec['dist']}")


def quantile_to_value(spec: dict, u: np.ndarray) -> np.ndarray:
    """把 [0,1) 上的均匀数 u 映射到先验分位数（Sobol/Saltelli 采样用）。"""
    from scipy.stats import norm

    if spec["dist"] == "lognorm":
        sigma = np.log(spec["gsd"])
        return spec["median"] * np.exp(norm.ppf(np.clip(u, 1e-9, 1 - 1e-9)) * sigma)
    if spec["dist"] == "logitnorm":
        sigma = np.log(spec["gsd"])
        m = spec["median"]
        return _expit(np.log(m / (1.0 - m))
                      + norm.ppf(np.clip(u, 1e-9, 1 - 1e-9)) * sigma)
    if spec["dist"] == "uniform":
        return spec["lo"] + u * (spec["hi"] - spec["lo"])
    if spec["dist"] == "norm":
        # pH 本身就是对数尺度上的量，再取对数正态没有道理 —— 用正态。
        return spec["mean"] + spec["sd"] * norm.ppf(np.clip(u, 1e-9, 1 - 1e-9))
    raise ValueError(f"unknown dist {spec['dist']}")


def nominal(priors: dict) -> dict:
    """先验中位数（lognorm / norm）/ 中点（uniform），作为"名义本底状态"。"""
    out = {}
    for k, s in priors.items():
        if s["dist"] in ("lognorm", "logitnorm"):
            out[k] = s["median"]
        elif s["dist"] == "norm":
            out[k] = s["mean"]
        else:
            out[k] = 0.5 * (s["lo"] + s["hi"])
    return out


# ----------------------------------------------------------------------------
# Demo 3 — RKO / 维莫非尼 / 负反馈解除（机制 01 + 18，旁涉 03）
# ----------------------------------------------------------------------------

D3_PRIORS = {
    # --- 可直接实测 ---
    "R_egfr": dict(
        dist="lognorm", median=1.0, gsd=2.0, unit="相对基准",
        provenance="measure", assay="EGFR 表面量 + 配体供给（培养基血清 / 组织 IF）",
        label="EGFR 供给基准",
    ),
    "vem_occ": dict(
        dist="lognorm", median=20.0, gsd=2.0, unit="D/Ki 倍数",
        provenance="measure", assay="游离药物浓度 + 早期 pERK 抑制深度",
        label="BRAF 抑制占有率",
    ),
    "g_max": dict(
        dist="lognorm", median=0.035, gsd=1.3, unit="1/h",
        provenance="measure", assay="对照组增长曲线",
        label="最大净增长率",
    ),
    "d_base": dict(
        dist="lognorm", median=0.005, gsd=1.6, unit="1/h",
        provenance="measure", assay="死活双染计数",
        label="基础死亡率",
    ),
    # --- 需标定 ---
    "K_fb": dict(
        dist="lognorm", median=0.4728, gsd=1.6, unit="相对 ERK 单位",
        provenance="calibrate", assay="ERK 梯度抑制 → 上游 pSOS/pEGFR 标定",
        label="负反馈半效点 K_fb",
    ),
    "n_fb": dict(
        dist="uniform", lo=1.5, hi=4.0, unit="Hill 系数",
        provenance="calibrate", assay="同上，曲线陡度",
        label="负反馈陡度",
    ),
    "k_s": dict(
        dist="lognorm", median=0.15, gsd=2.0, unit="1/h",
        provenance="calibrate", assay="反馈解除后上游活性的恢复时程",
        label="上游激活速率",
    ),
    "kd_s": dict(
        dist="lognorm", median=0.15, gsd=1.6, unit="1/h",
        provenance="calibrate", assay="同上，衰减支",
        label="上游失活速率",
    ),
    "v_braf": dict(
        dist="lognorm", median=1.0, gsd=1.4, unit="无量纲",
        provenance="calibrate", assay="BRAF V600E 对 ERK 的贡献拆分",
        label="BRAF→ERK 增益",
    ),
    "v_craf": dict(
        dist="lognorm", median=2.1701, gsd=2.2, unit="无量纲",
        provenance="calibrate", assay="CRAF 分支贡献（EGFR 刺激 ± RAF 抑制）",
        label="CRAF→ERK 增益",
    ),
    "Ec50": dict(
        dist="lognorm", median=0.4632, gsd=1.4, unit="相对 ERK 单位",
        provenance="calibrate", assay="ERK 活性-增殖传递函数标定",
        label="增殖的 ERK 阈值",
    ),
    "m_prolif": dict(
        dist="uniform", lo=1.5, hi=4.0, unit="Hill 系数",
        provenance="calibrate", assay="同上，曲线陡度",
        label="增殖阈值陡度",
    ),
    "egfri_occ": dict(
        dist="uniform", lo=0.80, hi=0.98, unit="分数",
        provenance="design", assay="EGFR 抑制剂浓度（由实验设计固定）",
        label="EGFR 抑制占有率",
    ),
}

# v_craf=2.1701、K_fb=0.4728 由 calibrate.py 的 calibrate_d3 标定：锚点是
# **同一条 pERK 时间曲线上的两个点**（组织情境加维莫非尼，1 h 与 72 h 相对基线）。
# Ec50=0.4632 = 未处理基线 ERK 的 40%，是给定假设而非拟合。
# 药效落差 39.5 pp 是**算出来的结果**，不是拟合目标。

D3_FIXED = dict(
    k_e=6.0, kd_e=6.0,        # ERK 活性周转约 10 min
    B0=1.0,                   # BRAF V600E 组成性活性（标度基准）
    egfr_cellline=0.05,       # 常规培养：血清贫乏、EGFR 配体支持弱
    egfr_tissue=1.00,         # 组织：配体充足
)

# ----------------------------------------------------------------------------
# Demo 4 — HeLa / TRAIL / 群体异质性与凋亡准备状态（机制 06 + 23 + 18）
# ----------------------------------------------------------------------------
#
# 单细胞死亡时间：τ_i = τ0 · A_i / (R_i · L_eff)
#   A_i 抗凋亡缓冲（Bcl-2/XIAP），R_i 促凋亡通路强度（DR4/5、Bid），均为对数正态
#   耐受亚群：占比 q 的细胞其 A 乘以 F_tol
# 观察窗 T 内死亡 ⟺ τ_i < T，故 E = 1 − P(τ > T)。
# （近似：忽略死亡前的分裂；存活细胞的增殖在配对对照里约掉。）

D4_PRIORS = {
    "sigma_R": dict(
        dist="lognorm", median=1.8, gsd=1.25, unit="GSD",
        provenance="measure", assay="单细胞免疫荧光 / 流式：DR4/5、Bid",
        label="促凋亡通路离散度",
    ),
    "sigma_A": dict(
        dist="lognorm", median=2.0, gsd=1.25, unit="GSD",
        provenance="measure", assay="单细胞 Bcl-2 / XIAP 定量",
        label="抗凋亡缓冲离散度",
    ),
    "q_cellline": dict(
        dist="logitnorm", median=0.004, gsd=2.5, unit="分数",
        provenance="measure", assay="长时程活细胞成像：窗内不死的细胞占比",
        label="细胞系耐受亚群占比",
    ),
    "q_tissue": dict(
        dist="logitnorm", median=0.030, gsd=2.5, unit="分数",
        provenance="measure", assay="同上，按供体/组织来源分层",
        label="组织背景耐受亚群占比",
    ),
    "F_tol": dict(
        dist="lognorm", median=8.0, gsd=2.0, unit="倍",
        provenance="calibrate", assay="分选耐受细胞后重测缓冲蛋白",
        label="耐受亚群缓冲倍数",
    ),
    "tau0": dict(
        dist="lognorm", median=6.0, gsd=1.6, unit="h",
        provenance="calibrate", assay="单细胞死亡时间分布拟合",
        label="死亡时间标度",
    ),
    "L_eff": dict(
        dist="uniform", lo=0.30, hi=1.00, unit="分数",
        provenance="design", assay="TRAIL 浓度（由实验设计固定）",
        label="TRAIL 有效占比",
    ),
}

D4_DECISION = dict(
    T_obs_h=72.0,            # 主要观察窗
    T_bulk_h=24.0,           # 常规 bulk 活力读数时间
    icc_donor=0.05,          # 供体/批次间的组内相关（设计效应用）
    alpha=0.05, power=0.80,
)


# ----------------------------------------------------------------------------
# Demo 5 — A549 / GLS 抑制 / 培养液胱氨酸（机制 07 + 09 + 11）
# ----------------------------------------------------------------------------
# 名义通量以葡萄糖摄取 = 10 为标度（任意单位），比例取文献量级。
# **没有做药效标定** —— 和 D3 一样，原表对这条机制没有给药效锚点，
# 所以落差是算出来的结果。

D5_PRIORS = {
    # --- 情境变量本身：培养液 vs 组织间质的胱氨酸 ---
    "cystine_medium": dict(
        dist="lognorm", median=200.0, gsd=1.15, unit="µM",
        provenance="literature", assay="培养基配方（DMEM/RPMI 已知）",
        label="培养液胱氨酸",
    ),
    "cystine_tissue": dict(
        dist="lognorm", median=45.0, gsd=1.8, unit="µM",
        provenance="measure", assay="血浆/间质微透析 + LC-MS/MS",
        label="组织间质胱氨酸",
    ),
    # --- 可直接实测的交换通量：原表《首轮设计》A549 行点名要的输入 ---
    "vmax_xct": dict(
        dist="lognorm", median=3.0, gsd=1.8, unit="相对通量",
        provenance="measure", assay="胱氨酸摄取速率（同位素或耗竭法）",
        label="SLC7A11 交换容量",
    ),
    "v_glu_ext": dict(
        dist="lognorm", median=1.8, gsd=2.0, unit="相对通量",
        provenance="measure", assay="培养上清谷氨酸交换速率",
        label="胞外谷氨酸可用量",
    ),
    "v_gln": dict(
        dist="lognorm", median=4.0, gsd=1.5, unit="相对通量",
        provenance="measure", assay="谷氨酰胺摄取速率",
        label="谷氨酰胺摄取容量",
    ),
    "v_glc": dict(
        dist="lognorm", median=10.0, gsd=1.3, unit="相对通量",
        provenance="measure", assay="葡萄糖消耗 / 乳酸生成",
        label="葡萄糖摄取容量",
    ),
    "ox_load": dict(
        dist="lognorm", median=0.4, gsd=2.0, unit="相对通量",
        provenance="measure", assay="脂质过氧化 / GSH 周转（机制 09）",
        label="氧化负荷",
    ),
    # --- 需标定：不做示踪定不下来 ---
    "xct_obligate": dict(
        dist="uniform", lo=0.50, hi=0.95, unit="分数",
        provenance="calibrate", assay="胱氨酸梯度-谷氨酸外排标定",
        label="强制交换占比",
    ),
    "vmax_pc": dict(
        dist="lognorm", median=2.0, gsd=2.0, unit="相对通量",
        provenance="calibrate", assay="¹³C 丙酮酸羧化酶通量示踪",
        label="PC 回补容量（后路）",
    ),
    "vmax_gls": dict(
        dist="lognorm", median=5.0, gsd=1.6, unit="相对通量",
        provenance="calibrate", assay="GLS 活性测定",
        label="GLS 容量",
    ),
    "atp_maint": dict(
        dist="lognorm", median=4.0, gsd=1.4, unit="相对通量",
        provenance="calibrate", assay="非生长相关维持能耗拟合",
        label="维持能耗",
    ),
    "a_accoa": dict(
        dist="lognorm", median=1.0, gsd=1.3, unit="系数",
        provenance="calibrate", assay="生物量组成测定", label="生物量 AcCoA 需求"),
    "a_oaa": dict(
        dist="lognorm", median=0.8, gsd=1.3, unit="系数",
        provenance="calibrate", assay="同上", label="生物量 OAA 需求"),
    "a_glu": dict(
        dist="lognorm", median=0.5, gsd=1.5, unit="系数",
        provenance="calibrate", assay="同上", label="生物量谷氨酸需求"),
    "a_atp": dict(
        dist="lognorm", median=10.0, gsd=1.3, unit="系数",
        provenance="calibrate", assay="同上", label="生物量 ATP 需求"),
    "Km_xct": dict(
        dist="lognorm", median=100.0, gsd=1.5, unit="µM",
        provenance="literature", assay="SLC7A11 胱氨酸 Km",
        label="胱氨酸转运 Km"),
    # --- 实验者自己定 ---
    "gls_inhib": dict(
        dist="uniform", lo=0.80, hi=0.98, unit="分数",
        provenance="design", assay="GLS 抑制剂浓度（如 CB-839）",
        label="GLS 抑制深度"),
}

# 机制 11 的闭式分支：NOMO1 / 5-FU / 尿酸 ⊣ UMPS
D5_MECH11 = dict(
    ua_culture_uM=0.0,      # 常规培养基不含尿酸
    ua_plasma_uM=300.0,     # 人血浆 240-360 µM
    Ki_uM=200.0,            # 尿酸对 UMPS 的竞争性抑制常数（量级）
    Km_uM=30.0,             # UMPS 对 5-FU 的 Km（量级）
    fu_uM=10.0,             # 常用体外 5-FU 浓度
)


# ----------------------------------------------------------------------------
# Demo 6 — Jurkat → 人原代 T 细胞（机制 J1 + 26 + 28）
# ----------------------------------------------------------------------------
# 判据换成**排序**：Jurkat 排第一的候选，在原代功能终点上是否进前三。

D6_DECISION = dict(
    n_candidates=8,          # 候选干预数（一轮报告细胞筛选的规模）
    top_k=3,                 # "进前三"才算迁移成功
    cost_keep_arm=3.0,       # 保留原代配对组的代价（组数当量）
    cost_missed=15.0,        # 选错冠军的代价：一整轮原代 + 时间
)

D6_PRIORS = {
    # --- 机制 J1：PTEN 缺陷抬高基础 PI3K 张力 ---
    "basal_jurkat": dict(
        dist="lognorm", median=2.5, gsd=2.2, unit="相对单位",
        provenance="measure", assay="基础 pAKT(S473) WB / 流式；先查亚株 PTEN 蛋白",
        label="Jurkat 基础 PI3K 张力",
    ),
    "basal_primary": dict(
        dist="lognorm", median=0.25, gsd=2.0, unit="相对单位",
        provenance="measure", assay="原代静息 pAKT，按供体分层",
        label="原代基础 PI3K 张力",
    ),
    "K_reporter": dict(
        dist="lognorm", median=3.0, gsd=1.6, unit="相对单位",
        provenance="calibrate", assay="报告基因刺激剂量-响应半效点",
        label="报告读数半饱和点",
    ),
    "K_primary": dict(
        dist="lognorm", median=3.0, gsd=1.6, unit="相对单位",
        provenance="calibrate", assay="原代杀伤剂量-响应半效点",
        label="原代功能半饱和点",
    ),
    "g_prox": dict(
        dist="lognorm", median=1.0, gsd=1.5, unit="无量纲",
        provenance="calibrate", assay="近端信号（pZAP70/pLAT）传递增益",
        label="近端信号增益",
    ),
    # --- 机制 26：黏附与共刺激（CD58-CD2），只在原代里存在 ---
    "adhesion_median": dict(
        dist="lognorm", median=1.0, gsd=1.4, unit="相对单位",
        provenance="measure", assay="CD58/CD2 表面表达 + 有效接触频率",
        label="黏附/共刺激强度",
    ),
    "adhesion_gsd": dict(
        dist="lognorm", median=1.6, gsd=1.3, unit="GSD",
        provenance="measure", assay="同上，跨供体离散度",
        label="黏附的供体间离散度",
    ),
    # --- 机制 28：人源效应记忆亚群，报告细胞里不存在 ---
    "frac_em_median": dict(
        dist="lognorm", median=0.20, gsd=1.6, unit="分数",
        provenance="measure", assay="CD4 效应记忆 T 亚群占比（流式）",
        label="效应记忆亚群占比",
    ),
    "frac_em_gsd": dict(
        dist="lognorm", median=1.5, gsd=1.25, unit="GSD",
        provenance="measure", assay="同上，跨供体离散度",
        label="亚群占比的供体间离散度",
    ),
    "w_cd28": dict(
        dist="lognorm", median=0.8, gsd=2.5, unit="相对单位",
        provenance="calibrate", assay="CD28 超激动的功能权重（需人源体系）",
        label="CD28 超激动通路权重",
    ),
    "frac_superagonist": dict(
        dist="uniform", lo=0.05, hi=0.30, unit="分数",
        provenance="design", assay="候选库里超激动类的占比",
        label="候选库中超激动占比",
    ),
    "phi_median": dict(
        dist="lognorm", median=1.0, gsd=2.0, unit="相对单位",
        provenance="calibrate", assay="超激动分量的效力", label="超激动效力"),
    "phi_gsd": dict(
        dist="lognorm", median=1.8, gsd=1.3, unit="GSD",
        provenance="calibrate", assay="同上，候选间离散度", label="超激动效力离散度"),
    # --- 候选库与读数噪声 ---
    "theta_median": dict(
        dist="lognorm", median=1.0, gsd=1.5, unit="相对单位",
        provenance="design", assay="候选库的近端效力中位", label="近端效力中位"),
    "theta_gsd": dict(
        dist="lognorm", median=2.0, gsd=1.3, unit="GSD",
        provenance="design", assay="候选库的效力跨度", label="候选间效力离散度"),
    "noise_jurkat_gsd": dict(
        dist="lognorm", median=1.15, gsd=1.08, unit="GSD",
        provenance="measure", assay="报告读数技术重复", label="报告读数噪声"),
    "noise_primary_gsd": dict(
        dist="lognorm", median=1.35, gsd=1.12, unit="GSD",
        provenance="measure", assay="杀伤测定技术重复", label="原代读数噪声"),
    "n_donors": dict(
        dist="uniform", lo=2.0, hi=12.0, unit="人",
        provenance="design", assay="纳入的独立供体数", label="原代供体数"),
}


# ----------------------------------------------------------------------------
# Demo 7 — HCT116 肿瘤球 / 多柔比星 / 空间梯度（机制 17 + 08 + 15）
# ----------------------------------------------------------------------------
# 名义值全部取自文献量级，**没有按结果挑**：
#   D_O2 组织内 ~2e-5 cm²/s = 2000 µm²/s
#   耗氧 ~1e-17 mol/cell/s × ~1e9 cells/mL ≈ 15 µM/s
#   多柔比星组织内有效扩散远低于水中，~1e-6 cm²/s 量级 → 160 µm²/s
#   k_bind 由"球内穿透深度约 100 µm"定：k = D/L² = 160/100² ≈ 0.016 /s

D7_DECISION = dict(
    T_readout_h=72.0,
    core_fraction=0.30,       # "核心" = 内层 30% 半径
    cost_keep_arm=5.0,        # 保留一组肿瘤球对照的代价（比单层贵）
    cost_missed=15.0,
)

D7_PRIORS = {
    # --- 几何：这是你自己定的，也是最该先定的 ---
    "R_spheroid": dict(
        dist="lognorm", median=200.0, gsd=1.5, unit="µm",
        provenance="design", assay="肿瘤球半径（接种数与培养时长决定）",
        label="肿瘤球半径",
    ),
    # --- 氧（机制 08）---
    "V_O2": dict(
        dist="lognorm", median=15.0, gsd=1.8, unit="µM/s",
        provenance="measure", assay="Seahorse OCR × 细胞密度",
        label="单位体积耗氧速率",
    ),
    "D_O2": dict(
        dist="lognorm", median=2000.0, gsd=1.3, unit="µm²/s",
        provenance="literature", assay="组织内氧扩散系数", label="氧扩散系数"),
    "K_O2": dict(
        dist="lognorm", median=1.0, gsd=2.0, unit="µM",
        provenance="literature", assay="线粒体呼吸的氧 Km", label="耗氧半饱和点"),
    "O2_surface": dict(
        dist="lognorm", median=160.0, gsd=1.2, unit="µM",
        provenance="design", assay="培养箱氧分压（21% O₂ ≈ 160 µM）",
        label="表面氧浓度"),
    # --- 密度（机制 15）---
    "rho_cell": dict(
        dist="lognorm", median=1.0, gsd=1.4, unit="相对密度",
        provenance="measure", assay="球内细胞密度（切片计数）",
        label="细胞堆积密度"),
    # --- 药物渗透（机制 17 的主干）---
    "D_drug": dict(
        dist="lognorm", median=160.0, gsd=2.2, unit="µm²/s",
        provenance="measure", assay="球内药物荧光的时间-深度剖面",
        label="药物有效扩散系数"),
    "k_bind": dict(
        dist="lognorm", median=0.016, gsd=2.2, unit="1/s",
        provenance="calibrate", assay="同上，由稳态穿透深度反解",
        label="药物结合/截留速率"),
    "drug_surface": dict(
        dist="uniform", lo=0.3, hi=3.0, unit="相对浓度",
        provenance="design", assay="给药浓度", label="表面药物浓度"),
    # --- 局部酸度 ---
    "dpH_per_hypoxia": dict(
        dist="lognorm", median=0.6, gsd=1.6, unit="pH 单位",
        provenance="measure", assay="比率荧光或 pH 微电极的球内剖面",
        label="缺氧引起的 pH 下降"),
    "pH_surface": dict(
        dist="uniform", lo=7.2, hi=7.5, unit="pH",
        provenance="design", assay="培养液 pH", label="表面 pH"),
    "pKa_drug": dict(
        dist="lognorm", median=8.2, gsd=1.04, unit="",
        provenance="literature", assay="多柔比星 pKa", label="药物 pKa"),
    # --- 增殖与杀伤 ---
    "g_max": dict(
        dist="lognorm", median=0.035, gsd=1.3, unit="1/h",
        provenance="measure", assay="常氧单层倍增时间", label="最大净增长率"),
    "K_g": dict(
        dist="lognorm", median=5.0, gsd=2.0, unit="µM",
        provenance="calibrate", assay="分级氧浓度下的增殖曲线",
        label="增殖的氧半效点"),
    "d_base": dict(
        dist="lognorm", median=0.005, gsd=1.6, unit="1/h",
        provenance="measure", assay="溶剂对照的基础死亡率", label="基础死亡率"),
    "k_kill": dict(
        dist="lognorm", median=0.25, gsd=2.0, unit="1/h/浓度",
        provenance="calibrate", assay="单层剂量-响应", label="杀伤速率常数"),
    "m_cycle": dict(
        dist="uniform", lo=0.5, hi=2.5, unit="指数",
        provenance="calibrate", assay="同步化细胞的 S 期依赖性测定",
        label="S 期依赖指数"),
}


# ----------------------------------------------------------------------------
# Demo 8 — WM989 黑色素瘤 / 维莫非尼 / 预存 vs 诱导（机制 22 + 20 + 24）
# ----------------------------------------------------------------------------

D8_DECISION = dict(
    FOLD_STAR=1.5,            # 失配判据：TTP 预测与真实差 > 1.5 倍
    cycle_total_h=216.0,
    cost_keep_arm=4.0,
    cost_missed=15.0,
    alpha=0.05,
)

D8_PRIORS = {
    "f_star_tissue": dict(
        dist="lognorm", median=1e-3, gsd=4.0, unit="比例",
        provenance="measure", assay="组织/原发样本中耐受亚群占比（单细胞或克隆形成）",
        label="组织耐受亚群占比"),
    "w_tissue": dict(
        dist="uniform", lo=0.0, hi=1.0, unit="比例",
        provenance="calibrate",
        assay="涨落检验（多个平行独立培养）+ 撤药再攻击",
        label="耐受中可遗传的份额 w"),
    "g_net": dict(
        dist="lognorm", median=0.030, gsd=1.3, unit="1/h",
        provenance="measure", assay="溶剂对照倍增时间", label="敏感细胞净增长率"),
    "g_res_ratio": dict(
        dist="uniform", lo=0.70, hi=1.00, unit="相对",
        provenance="calibrate", assay="耐受克隆单独培养的生长曲线",
        label="耐受细胞的相对增长（适应度代价）"),
    "d_sens": dict(
        dist="lognorm", median=0.055, gsd=1.5, unit="1/h",
        provenance="measure", assay="给药后敏感细胞的死亡速率", label="药物杀伤速率"),
    "k_off": dict(
        dist="lognorm", median=0.005, gsd=3.0, unit="1/h",
        provenance="calibrate", assay="撤药后耐受比例的弛豫曲线",
        label="可逆耐受的回复速率"),
    "n_passages": dict(
        dist="uniform", lo=5.0, hi=40.0, unit="代",
        provenance="design", assay="细胞系传代记录", label="传代次数"),
    "bottleneck": dict(
        dist="lognorm", median=1e5, gsd=4.0, unit="细胞",
        provenance="design", assay="每次传代带过去的细胞数（分种比×汇合数）",
        label="传代瓶颈大小"),
    "selection": dict(
        dist="uniform", lo=-0.03, hi=0.03, unit="每代相对适应度",
        provenance="measure", assay="长期传代中耐受比例的变化趋势",
        label="培养对耐受态的选择"),
    "holiday_frac": dict(
        dist="uniform", lo=0.0, hi=0.35, unit="比例",
        provenance="design", assay="给药方案（0 = 连续给药）",
        label="药物假期占周期的比例"),
}

# 涨落检验的设计量（不进 Sobol，单独扫）
D8_FLUCTUATION = dict(
    generations=20,        # 扩增代数：N = n0·2^20 ≈ 1e6
    n0=1,                  # 起始细胞数（单细胞来源）
    n_rep=600,             # 每个 C 重复多少次来估功效
    culture_counts=[2, 3, 4, 5, 6, 8, 12, 20, 40],
)


# ----------------------------------------------------------------------------
# Demo 9 — REF52 / 血清 / Rb–E2F 开关（机制 03 + 19）
# ----------------------------------------------------------------------------

D9_DECISION = dict(
    # 判据沿用全场标准的 20 个百分点，但**比的东西变了**：
    # 不是两个情境之间，而是同一个情境下**两种刺激历史**之间。
    DELTA_STAR_PP=20.0,
    cost_keep_arm=3.0,      # 多留一组"另一种历史"的对照：便宜
    cost_missed=15.0,
)

D9_PRIORS = {
    # --- 血清输入 ---
    "k_m": dict(
        dist="lognorm", median=0.50, gsd=1.5, unit="任意单位/h",
        provenance="calibrate", assay="血清剂量–E2F 报告基因标定曲线的上平台",
        label="血清→E2F 输入强度"),
    "K_m": dict(
        dist="lognorm", median=3.0, gsd=1.6, unit="% 血清",
        provenance="calibrate", assay="同一条标定曲线的半效血清浓度",
        label="血清半效浓度"),
    # --- 正反馈 ---
    "k_e": dict(
        dist="lognorm", median=2.00, gsd=1.35, unit="任意单位/h",
        provenance="calibrate", assay="E2F 报告基因在撤血清后的自维持程度",
        label="E2F 正反馈强度"),
    "K_e": dict(
        dist="lognorm", median=1.80, gsd=1.4, unit="任意单位",
        provenance="literature", assay="E2F 自激活的半效浓度",
        label="E2F 自激活半效点"),
    "K_r": dict(
        dist="lognorm", median=0.60, gsd=1.5, unit="任意单位",
        provenance="literature", assay="Rb 对 E2F 的抑制常数",
        label="Rb 抑制常数"),
    "d_e": dict(
        dist="lognorm", median=0.46, gsd=1.3, unit="/h",
        provenance="measure", assay="放线菌酮追踪 E2F1 蛋白半衰期（名义 ~1.5 h）",
        label="E2F 降解速率"),
    # --- Rb ---
    "k_r": dict(
        dist="lognorm", median=0.55, gsd=1.4, unit="任意单位/h",
        provenance="literature", assay="Rb 合成速率",
        label="Rb 合成速率"),
    "k_p": dict(
        dist="lognorm", median=1.40, gsd=1.5, unit="/h",
        provenance="calibrate", assay="CycE/CDK2 对 Rb 的磷酸化速率（pRb 时程）",
        label="E2F→Rb 磷酸化强度"),
    "K_p": dict(
        dist="lognorm", median=0.90, gsd=1.4, unit="任意单位",
        provenance="literature", assay="Rb 磷酸化的米氏常数",
        label="Rb 磷酸化半饱和点"),
    "d_r": dict(
        dist="lognorm", median=0.12, gsd=1.4, unit="/h",
        provenance="measure", assay="Rb 蛋白半衰期",
        label="Rb 降解速率"),
    # --- 细胞间差异：这一条**唯一**真正值得测的量 ---
    "cv_ke": dict(
        dist="lognorm", median=0.35, gsd=1.5, unit="变异系数",
        provenance="measure",
        assay="单细胞 E2F 报告基因分布的宽度（原表第 03 行指名要的读数）",
        label="反馈强度的细胞间变异"),
    "S_nominal": dict(
        dist="uniform", lo=0.5, hi=5.0, unit="% 血清",
        provenance="design", assay="实验选的血清浓度",
        label="名义血清浓度"),
}

# 机制 19：周期组成（不进 Sobol，单独算重加权）
D9_CYCLE = dict(
    frac_cycling_cellline=0.92,   # 常规培养：几乎全在周期里
    frac_cycling_tissue=0.08,     # 正常组织/静息肿瘤区：少数在增殖
    assay="基线单细胞周期评分 + Ki67/EdU 比例（原表第 19 行）",
)

# 血清尖峰：常规操作里会遇到的几个水平
D9_SPIKES = [2.5, 3.0, 4.0, 5.0, 10.0, 20.0]


# ----------------------------------------------------------------------------
# Demo 10 — MCF7 / DNA 损伤 / p53 脉冲还是持续（机制 18 + 05）
# ----------------------------------------------------------------------------

D10_DECISION = dict(
    # 判据仍是 20 个百分点，比的是"持续停滞"的细胞比例。
    # 但两个情境的 p53 **累积量按构造完全相同** —— 所以任何只读 AUC
    # 或单个时间点的预筛，在这一条上是零信息。
    DELTA_STAR_PP=20.0,
    cost_keep_arm=6.0,      # 保留一组活细胞延时成像：比一次 WB 贵得多
    cost_missed=15.0,
    T_hours=48.0,           # 观察窗
    dt=0.02,                # 积分步长（dt=0.02 相对 dt=0.005 差 0.26%）
)

D10_PRIORS = {
    # --- p53–MDM2 振荡器 ---
    "k_p": dict(
        dist="lognorm", median=1.0, gsd=1.3, unit="任意单位/h",
        provenance="calibrate", assay="损伤剂量–p53 合成速率标定",
        label="损伤→p53 合成强度"),
    "d_p": dict(
        dist="lognorm", median=16.0, gsd=1.5, unit="/(任意单位·h)",
        provenance="calibrate", assay="MDM2 依赖的 p53 降解速率（蛋白酶体抑制对照）",
        label="MDM2 介导的 p53 降解"),
    "b_p": dict(
        dist="lognorm", median=0.06, gsd=1.5, unit="/h",
        provenance="measure", assay="MDM2 无关的 p53 本底降解",
        label="p53 本底降解"),
    "k_m": dict(
        dist="lognorm", median=10.0, gsd=1.5, unit="任意单位/h",
        provenance="calibrate", assay="p53 诱导 MDM2 的最大转录速率",
        label="MDM2 最大诱导速率"),
    "K_p": dict(
        dist="lognorm", median=0.8, gsd=1.4, unit="任意单位",
        provenance="literature", assay="p53 激活 MDM2 启动子的半效浓度",
        label="MDM2 诱导半效点"),
    "h": dict(
        dist="lognorm", median=6.0, gsd=1.25, unit="希尔系数",
        provenance="literature", assay="p53→MDM2 转录响应的协同性",
        label="MDM2 诱导协同性"),
    "tau": dict(
        dist="lognorm", median=1.5, gsd=1.35, unit="h",
        provenance="measure",
        assay="加损伤后 MDM2 蛋白相对 p53 的滞后（这一条最该测的量之一）",
        label="MDM2 反馈延迟"),
    "d_mp": dict(
        dist="lognorm", median=2.0, gsd=1.4, unit="/h",
        provenance="measure", assay="MDM2 蛋白半衰期（名义 ~20 min）",
        label="MDM2 蛋白降解"),
    # --- 下游解码器（p21 → 命运） ---
    "k_q": dict(
        dist="lognorm", median=1.0, gsd=1.3, unit="任意单位/h",
        provenance="literature", assay="p21 最大转录速率",
        label="p21 最大合成速率"),
    "K_q": dict(
        dist="lognorm", median=0.4, gsd=1.5, unit="任意单位",
        provenance="calibrate",
        assay="p53→p21 剂量响应的半效点（决定解码器工作在凸区还是凹区）",
        label="p21 诱导半效点"),
    "n": dict(
        dist="lognorm", median=4.0, gsd=1.3, unit="希尔系数",
        provenance="calibrate", assay="p53→p21 响应的协同性",
        label="p21 诱导协同性"),
    "d_q": dict(
        dist="lognorm", median=0.1, gsd=1.4, unit="/h",
        provenance="measure", assay="p21 蛋白半衰期",
        label="p21 降解速率"),
    # --- 适应（脱敏）：机制 05 的"急性 vs 慢性"靠它 ---
    "k_a": dict(
        dist="lognorm", median=0.15, gsd=1.8, unit="/h",
        provenance="literature", assay="持续 p53 信号引起的脱敏累积速率",
        label="脱敏累积速率"),
    "d_a": dict(
        dist="lognorm", median=0.3, gsd=1.5, unit="/h",
        provenance="measure", assay="撤除信号后脱敏的消退速率",
        label="脱敏消退速率"),
    "K_a": dict(
        dist="lognorm", median=2.5, gsd=1.6, unit="任意单位",
        provenance="literature", assay="脱敏的半效强度",
        label="脱敏半效点"),
    # --- 命运判读 ---
    "Q_star": dict(
        dist="lognorm", median=167.0, gsd=1.4, unit="任意单位·h",
        provenance="calibrate",
        assay="p21 累积量与「持续停滞」的对应关系（延时成像 + 衰老标志）",
        label="命运阈值（p21 累积）"),
    "cv_Qstar": dict(
        dist="lognorm", median=0.4, gsd=1.4, unit="变异系数",
        provenance="measure",
        assay="单细胞命运阈值的离散度（原表第 18 行指名要的单细胞跟踪）",
        label="命运阈值的细胞间变异"),
}

# 固定的初值（不进 Sobol）
D10_INIT = dict(P0=0.1, M0=0.5)

# 采样定理：要查的采样间隔与测量噪声
D10_SAMPLING = dict(
    dt_sample_h=[0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0],
    noise_cv=[0.05, 0.15, 0.30, 0.60],
    n_rep=300,
)

# 群体平均：要查的细胞数
D10_POPULATION = dict(n_cells=[1, 2, 4, 8, 16, 32, 64], T_hours=48.0, dt=0.04)

# 机制 05：同一个终点抑制程度，不同的到达速度
D10_RAMPS = dict(target_knockdown=0.6, ramp_h=[0.0, 6.0, 24.0, 72.0, 168.0],
                 T_hours=240.0)


# ---------------------------------------------------------------------------
# D11 — HCT116 / 多柔比星 / pH 与离子分布（机制 12）
# ---------------------------------------------------------------------------

D11_DECISION = dict(
    DELTA_STAR_PP=20.0,
    cost_keep_arm=4.0,      # 保留参考 + 酸性背景两种条件，各配溶剂与药
    cost_missed=15.0,
    dose_uM=1.0,            # 培养液总药物浓度
)

# 情境：细胞系按标准培养（外 7.4 / 内 7.2），组织按实体瘤（外 6.7 / 内 7.4）。
# "外酸内碱"是肿瘤的标志性反转，而**内侧那个数常规实验根本不测**。
D11_SCENARIO = dict(
    pH_e_line=7.4, pH_c_line=7.2,
    pH_e_tissue=6.7, pH_c_tissue=7.4,
)

D11_PRIORS = {
    "pKa": dict(
        dist="lognorm", median=8.3, gsd=1.03, unit="",
        provenance="literature", assay="多柔比星柔红糖胺氨基的解离常数",
        label="药物 pKa"),
    "P_m": dict(
        dist="lognorm", median=2.0, gsd=1.6, unit="µm/s",
        provenance="measure", assay="中性态的被动膜通透性（PAMPA 或摄取初速率）",
        label="中性态膜通透性"),
    "V_pgp": dict(
        dist="lognorm", median=0.25, gsd=2.0, unit="µM/h",
        provenance="measure", assay="P-gp 外排最大速率（钙黄绿素或药物外排曲线）",
        label="P-gp 外排能力"),
    "K_pgp": dict(
        dist="lognorm", median=4.0, gsd=1.6, unit="µM",
        provenance="literature", assay="P-gp 的半饱和浓度",
        label="P-gp 半饱和浓度"),
    "k_exo": dict(
        dist="lognorm", median=0.010, gsd=2.2, unit="1/h",
        provenance="literature", assay="溶酶体胞吐速率（外泌体或 LAMP1 表面化）",
        label="溶酶体胞吐速率"),
    "V_lyso": dict(
        dist="lognorm", median=0.05, gsd=1.6, unit="体积份额",
        provenance="measure", assay="LysoTracker 体积份额",
        label="溶酶体体积份额"),
    "pH_l": dict(
        dist="norm", mean=5.0, sd=0.30, unit="pH",
        provenance="measure", assay="LysoSensor 比率法测溶酶体 pH",
        label="溶酶体 pH"),
    "beta_lyso": dict(
        dist="uniform", lo=0.0, hi=1.0, unit="pH/pH",
        provenance="literature", assay="胞外酸化对溶酶体 pH 的耦合斜率",
        label="溶酶体 pH 对胞外的耦合"),
    "Bmax": dict(
        dist="lognorm", median=60.0, gsd=1.5, unit="µM",
        provenance="literature", assay="核内 DNA 嵌入位点浓度",
        label="核内结合位点容量"),
    "Kd": dict(
        dist="lognorm", median=2.0, gsd=1.6, unit="µM",
        provenance="literature", assay="多柔比星–DNA 嵌入解离常数",
        label="DNA 结合解离常数"),
    "EC50_B": dict(
        dist="lognorm", median=14.0, gsd=1.5, unit="µM",
        provenance="calibrate", assay="核内结合药量–存活曲线的半效点",
        label="药效半效核内药量"),
    "g_hill": dict(
        dist="lognorm", median=1.6, gsd=1.25, unit="",
        provenance="calibrate", assay="同一条存活曲线的陡度",
        label="药效曲线陡度"),
    "dpH_nuc": dict(
        dist="norm", mean=0.0, sd=0.12, unit="pH",
        provenance="measure", assay="核内 pH 相对胞质的偏移（核定位 pH 探针）",
        label="核–胞质 pH 偏移"),
    "V_cyt": dict(
        dist="norm", mean=0.60, sd=0.06, unit="体积份额",
        provenance="literature", assay="胞质体积份额",
        label="胞质体积份额"),
    "V_nuc": dict(
        dist="norm", mean=0.08, sd=0.02, unit="体积份额",
        provenance="literature", assay="细胞核体积份额",
        label="细胞核体积份额"),
    "pH_c_tissue": dict(
        dist="norm", mean=7.40, sd=0.15, unit="pH",
        provenance="measure", assay="组织内胞质 pH（SNARF 或 pHluorin）——**常规不测**",
        label="组织胞质 pH"),
    "pH_e_tissue": dict(
        dist="norm", mean=6.70, sd=0.20, unit="pH",
        provenance="measure", assay="肿瘤间质 pH（微电极或 CEST-MRI）",
        label="组织间质 pH"),
}

D11_FIXED = dict(A_m=1.0, charge=1.0)


# ---------------------------------------------------------------------------
# D12 — Z-138 / EZH2 抑制 / EZH1 冗余（机制 04）
# ---------------------------------------------------------------------------

D12_DECISION = dict(
    DELTA_STAR_PP=20.0,
    cost_keep_arm=6.0,      # 原表要的四臂：对照 / 各单独 / 联合
    cost_missed=15.0,
)

D12_SCENARIO = dict(
    T_div_line=24.0, T_div_tissue=120.0,
    k1_line=0.012, k1_tissue=0.030,
    alpha_line=0.6, alpha_tissue=1.8,
)

D12_PRIORS = {
    "k2": dict(
        dist="lognorm", median=0.090, gsd=1.4, unit="1/h",
        provenance="calibrate", assay="EZH2 对 H3K27me3 的生成通量（剂量–标记曲线）",
        label="EZH2 甲基化通量"),
    "k1_line": dict(
        dist="lognorm", median=0.012, gsd=1.8, unit="1/h",
        provenance="measure", assay="细胞系 EZH1 蛋白量 × 比活",
        label="细胞系 EZH1 通量"),
    "k1_tissue": dict(
        dist="lognorm", median=0.030, gsd=1.8, unit="1/h",
        provenance="measure", assay="目标组织 EZH1 蛋白量 × 比活（原表要的共表达证据）",
        label="组织 EZH1 通量"),
    "IC50_2": dict(
        dist="lognorm", median=0.05, gsd=1.5, unit="µM",
        provenance="measure", assay="抑制剂对 EZH2 的酶学 IC50",
        label="对 EZH2 的 IC50"),
    "IC50_1": dict(
        dist="lognorm", median=5.0, gsd=2.5, unit="µM",
        provenance="measure", assay="同一抑制剂对 EZH1 的 IC50（选择性比）",
        label="对 EZH1 的 IC50"),
    "alpha_line": dict(
        dist="lognorm", median=0.6, gsd=1.8, unit="",
        provenance="measure", assay="细胞系中 EZH1 对标记丢失的转录上调幅度",
        label="细胞系补偿强度"),
    "alpha_tissue": dict(
        dist="lognorm", median=1.8, gsd=1.8, unit="",
        provenance="measure", assay="组织中同一上调幅度（原表的 GEARS/扰动数据）",
        label="组织补偿强度"),
    "q": dict(
        dist="lognorm", median=2.0, gsd=1.4, unit="",
        provenance="literature", assay="补偿响应对标记亏缺的协同性",
        label="补偿协同性"),
    "d_kdm": dict(
        dist="lognorm", median=0.004, gsd=1.8, unit="1/h",
        provenance="measure", assay="KDM6A/B 介导的主动去甲基化速率",
        label="去甲基化酶速率"),
    "T_div_line": dict(
        dist="lognorm", median=24.0, gsd=1.2, unit="h",
        provenance="measure", assay="细胞系倍增时间（生长曲线）",
        label="细胞系倍增时间"),
    "T_div_tissue": dict(
        dist="lognorm", median=120.0, gsd=1.6, unit="h",
        provenance="measure", assay="目标组织的增殖速率（Ki67/EdU 换算）",
        label="组织倍增时间"),
    "M_star": dict(
        dist="lognorm", median=0.42, gsd=1.25, unit="相对标记",
        provenance="calibrate", assay="增殖对 H3K27me3 的依赖阈值",
        label="增殖所需标记阈值"),
    "h_growth": dict(
        dist="lognorm", median=4.0, gsd=1.3, unit="",
        provenance="calibrate", assay="同一条依赖曲线的陡度",
        label="标记–增殖曲线陡度"),
    "M_max": dict(
        dist="norm", mean=1.0, sd=0.0001, unit="相对标记",
        provenance="design", assay="标记满度（归一化定义）",
        label="标记满度"),
    "combo_knockdown": dict(
        dist="uniform", lo=0.05, hi=0.6, unit="残余份额",
        provenance="design", assay="联合臂里 EZH1 被压到多低",
        label="联合干预的 EZH1 残余"),
    "dose": dict(
        dist="lognorm", median=0.5, gsd=1.6, unit="µM",
        provenance="design", assay="EZH2 抑制剂的使用浓度",
        label="抑制剂浓度"),
}

D12_FIXED = dict(g_max=0.0288811, T_readout=336.0)   # g_max = ln2/24
D12_READOUTS = [72.0, 120.0, 168.0, 240.0, 336.0, 504.0, 720.0]


# ----------------------------------------------------------------------------
# Demo 13 — BRAF 黑色素瘤 / RAF 抑制剂 / 基质硬度与机械记忆（机制 13 + 21 + 14）
# ----------------------------------------------------------------------------
# 这一条和 D11 正相反：D11 证明了落差的**符号不可能翻**；这里符号由一个
# 可测量的量（组织刚度）决定，而刚度正是成纤维细胞重塑所改变的东西。

D13_DECISION = {
    "DELTA_STAR_PP": 20.0,
    "cost_keep_arm": 5.0,     # 两种硬度 × (溶剂 + 药)，加一次 FAK 核查
    "cost_missed": 15.0,
}

D13_SCENARIO = dict(
    E_plastic=2.0e6,          # 组织培养塑料 ~2 GPa = 2e6 kPa
    ligand_plastic=1.0,       # 包被密度按饱和算
    T_expand=400.0,           # 塑料上扩增时长 (h)
)

D13_PRIORS = {
    # --- 可直接实测 ---
    "E_tissue": dict(
        dist="lognorm", median=15.0, gsd=3.0, unit="kPa",
        provenance="measure", assay="AFM / 流变仪测肿瘤基质弹性模量",
        label="组织基质刚度",
    ),
    "ligand_tissue": dict(
        dist="lognorm", median=0.8, gsd=2.0, unit="相对饱和包被",
        provenance="measure", assay="基质蛋白定量 / 整合素配体密度",
        label="黏附配体密度",
    ),
    "n_clutch": dict(
        dist="lognorm", median=75.0, gsd=1.7, unit="个/黏附斑",
        provenance="measure", assay="黏附斑 TIRF 计数 / 整合素 β1 流式",
        label="可用离合器数",
    ),
    "v_max": dict(
        dist="lognorm", median=120.0, gsd=1.5, unit="nm/s",
        provenance="measure", assay="肌动蛋白逆流 speckle 成像",
        label="肌动蛋白逆流速度",
    ),
    "tau_mem": dict(
        dist="lognorm", median=40.0, gsd=2.0, unit="h",
        provenance="measure", assay="换基底后核 YAP 时间序列拟合",
        label="机械记忆衰减时标",
    ),
    "w_fak": dict(
        dist="lognorm", median=1.1, gsd=1.6, unit="相对单位",
        provenance="measure", assay="pFAK(Y397) WB 对 pERK 的回归",
        label="FAK→ERK 回补权重",
    ),
    "w_mem": dict(
        dist="lognorm", median=0.5, gsd=2.0, unit="相对单位",
        provenance="measure", assay="同终末基底、不同历史两组的 pERK 差",
        label="记忆→ERK 回补权重",
    ),
    # --- 需要标定 ---
    "T_fak": dict(
        dist="lognorm", median=20.0, gsd=1.8, unit="牵引力单位",
        provenance="calibrate", assay="牵引力显微 + pFAK 剂量-响应",
        label="pFAK 半效牵引力",
    ),
    "T_yap": dict(
        dist="lognorm", median=28.0, gsd=1.8, unit="牵引力单位",
        provenance="calibrate", assay="牵引力显微 + 核 YAP 剂量-响应",
        label="核 YAP 半效牵引力",
    ),
    "A_star": dict(
        dist="lognorm", median=0.95, gsd=1.3, unit="ERK 活性单位",
        provenance="calibrate", assay="ERK 活性-增殖标定曲线",
        label="增殖 ERK 阈值",
    ),
    "IC50_raf": dict(
        dist="lognorm", median=1.0, gsd=2.0, unit="µM",
        provenance="calibrate", assay="pERK 对 RAF 抑制剂的剂量-响应",
        label="RAF 抑制剂 IC50",
    ),
    # --- 文献量级 ---
    "k_sub_coef": dict(
        dist="lognorm", median=0.02, gsd=2.2, unit="(pN/nm)/kPa",
        provenance="literature", assay="基质刚度到黏附斑局部弹簧常数的换算",
        label="基质弹簧换算系数",
    ),
    "F_b0": dict(
        dist="lognorm", median=2.0, gsd=1.5, unit="pN",
        provenance="literature", assay="单分子力谱滑移键特征力",
        label="键断裂特征力",
    ),
    "k_c": dict(
        dist="lognorm", median=0.8, gsd=1.4, unit="pN/nm",
        provenance="literature", assay="talin/整合素复合体弹簧常数",
        label="离合器弹簧常数",
    ),
    "k_on": dict(
        dist="lognorm", median=1.0, gsd=1.8, unit="1/s",
        provenance="literature", assay="整合素结合速率",
        label="离合器结合速率",
    ),
    "tau_0": dict(
        dist="lognorm", median=1.0, gsd=1.6, unit="s",
        provenance="literature", assay="零力下键寿命",
        label="零力键寿命",
    ),
    "F_stall": dict(
        dist="lognorm", median=1000.0, gsd=1.8, unit="牵引力单位",
        provenance="literature", assay="肌球蛋白失速力",
        label="逆流失速载荷",
    ),
    "K_lig": dict(
        dist="lognorm", median=0.5, gsd=1.8, unit="相对饱和包被",
        provenance="literature", assay="整合素-配体半饱和密度",
        label="配体半饱和密度",
    ),
    "h_fak": dict(
        dist="lognorm", median=2.0, gsd=1.4, unit="",
        provenance="literature", assay="pFAK 响应陡度",
        label="pFAK Hill 系数",
    ),
    "h_yap": dict(
        dist="lognorm", median=3.0, gsd=1.4, unit="",
        provenance="literature", assay="核 YAP 响应陡度",
        label="YAP Hill 系数",
    ),
    "h_growth": dict(
        dist="lognorm", median=4.0, gsd=1.3, unit="",
        provenance="literature", assay="ERK-增殖响应陡度",
        label="增殖 Hill 系数",
    ),
    "E_max_erk": dict(
        dist="lognorm", median=3.0, gsd=1.4, unit="ERK 活性单位",
        provenance="literature", assay="ERK 信号饱和上限",
        label="ERK 饱和上限",
    ),
    "g_max": dict(
        dist="lognorm", median=0.03, gsd=1.4, unit="1/h",
        provenance="literature", assay="最大净增长率",
        label="最大净增长率",
    ),
}

D13_FIXED = dict(
    n_eng_min=1.0,
    dose=3.0,                 # µM，设计量
    T_adapt=48.0,             # 铺板到读数的时间 (h)，设计量
    T_passage=72.0,
    T_readout_h=72.0,
    E_scan_lo=0.05, E_scan_hi=1.0e6,
)

# ----------------------------------------------------------------------------
# Demo 14 — 菌群–抗 PD-L1 关联的可迁移性（机制 27）
# ----------------------------------------------------------------------------
# 原表自己把这一条判成「C 实验优先」而不是「B 机制模拟」，并明说方法是
# 「按中心、饮食、合并用药和免疫状态分层，进行独立队列留出评估」。
# 所以这一条没有 ODE，只有因果推断与功效计算。

D14_DECISION = {
    # 失配判据（事先锁定）：合并分析判为阳性，但方向在留出中心上站不住。
    "OR_POSITIVE": 1.5,          # 合并 OR 超过这个才算"判为阳性"
    "AGREE_STAR": 2.0 / 3.0,     # 留一中心方向一致率低于这个算"不可迁移"
    "cost_keep_arm": 6.0,        # 再收一个独立中心的队列
    "cost_missed": 18.0,         # 据此推进菌群干预却不成立的后果
}

D14_PRIORS = {
    # --- 真实效应本身就是未知量，先验以零为中心（原表第 11 列：证据来自动物）---
    "beta_true": dict(
        dist="norm", mean=0.0, sd=0.5, unit="log odds",
        provenance="calibrate", assay="独立队列的因果估计（本研究要回答的量）",
        label="菌群特征的真实效应",
    ),
    # --- 可实测（在既有数据里就能查）---
    "rho_center": dict(
        dist="uniform", lo=0.0, hi=0.9, unit="",
        provenance="measure", assay="中心层面 菌群流行度 vs 基线应答率 的相关",
        label="中心混杂强度",
    ),
    "center_sd_exposure": dict(
        dist="lognorm", median=0.9, gsd=1.6, unit="logit 单位",
        provenance="measure", assay="各中心菌群特征流行度的离散度",
        label="中心间 菌群流行度 离散",
    ),
    "center_sd_outcome": dict(
        dist="lognorm", median=0.8, gsd=1.6, unit="logit 单位",
        provenance="measure", assay="各中心基线应答率的离散度",
        label="中心间 基线应答率 离散",
    ),
    "prevalence": dict(
        dist="logitnorm", median=0.45, gsd=1.6, unit="",
        provenance="measure", assay="菌群特征在队列中的总体流行度",
        label="菌群特征流行度",
    ),
    "response_base": dict(
        dist="logitnorm", median=0.30, gsd=1.5, unit="",
        provenance="measure", assay="未暴露组的客观缓解率",
        label="基线应答率",
    ),
    "tau_between_centers": dict(
        dist="lognorm", median=0.45, gsd=1.6, unit="log odds",
        provenance="measure", assay="随机效应荟萃分析的 tau（中心间真实效应异质）",
        label="中心间效应异质 tau",
    ),
}

D14_FIXED = dict(
    n_centers=6,              # 设计量：现有配对队列的中心数
    n_per_center=40,          # 设计量：每中心病例数
    icc=0.05,                 # 仅作占位；实际用模拟实测值
)

D14_DESIGN = dict(
    centers_grid=[3, 4, 6, 8, 12, 16, 24, 40],
    n_per_center_grid=[20, 40, 80, 160, 320],
)
