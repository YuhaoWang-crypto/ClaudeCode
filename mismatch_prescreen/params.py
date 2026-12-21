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
    raise ValueError(f"unknown dist {spec['dist']}")


def nominal(priors: dict) -> dict:
    """先验中位数（lognorm）/ 中点（uniform），作为"名义本底状态"。"""
    out = {}
    for k, s in priors.items():
        out[k] = (s["median"] if s["dist"] in ("lognorm", "logitnorm")
                  else 0.5 * (s["lo"] + s["hi"]))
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
