"""Demo 2：二甲双胍 / 肺肿瘤 的暴露级联与同口径比较（机制 29 + 10 + 30）。

原表机制 29 的要害用一句话说清：
    体外 IC50 是**培养液**浓度，体内可达是**血浆**浓度，直接相除是错的口径。
两边的药物都还要再经过两级富集才到达复合体 I：

    体内：血浆 --fu--> 间质 --Kp--> 组织 --R_cell(OCT/MATE)--> 胞质 --R_mito(Δψm)--> 基质
    体外：培养液 ----------------------> 胞质(R_cell_vitro) --R_mito_vitro--> 基质

只有当两条级联的富集倍数**不同**时，朴素比较才会出错。所以模型显式写出两条，
再相除：

    ρ_peak = (Cmax·fu·Kp·R_cell_vivo·R_mito_vivo) / (IC50_medium·R_cell_vitro·R_mito_vitro)

ρ ≥ 1 表示靶区暴露达到了体外有效窗（同口径）。机制 30（细胞器隔离）在这里
不是"损失"而是富集方向的一部分：线粒体是靶点所在，Δψm 驱动的富集是**有效**的，
把它当成损失会得到相反的结论——这正是原表 30 行"总药量不能解释靶点抑制"的另一面。

时间维：稳态 BID 给药下，一个给药间隔里 ρ(t) ≥ 1 的时间占比
    ρ(t) = ρ_peak · exp(-k·t),  k = ln2 / t_half
    frac = clip( ln(ρ_peak) / (k·τ), 0, 1 )
"""

from __future__ import annotations

import numpy as np

from .params import D2_DECISION


def cascade(theta: dict) -> dict:
    """返回同口径比较的全部中间量，便于画"暴露瀑布"。"""
    p = theta
    c_interstitial = p["Cmax_plasma"] * p["fu_plasma"]
    c_tissue = c_interstitial * p["Kp_tissue"]
    c_cyto_vivo = c_tissue * p["R_cell_vivo"]
    c_mito_vivo = c_cyto_vivo * p["R_mito_vivo"]

    c_cyto_vitro = p["IC50_medium"] * p["R_cell_vitro"]
    c_mito_vitro = c_cyto_vitro * p["R_mito_vitro"]

    rho_peak = c_mito_vivo / c_mito_vitro
    rho_naive = c_tissue / p["IC50_medium"]       # 错误口径：组织总浓度 / 培养液 IC50

    k = np.log(2.0) / p["t_half_h"]
    tau = D2_DECISION["dose_interval_h"]
    with np.errstate(divide="ignore", invalid="ignore"):
        frac = np.clip(np.log(np.maximum(rho_peak, 1e-300)) / (k * tau), 0.0, 1.0)

    # 同口径反推：靶区暴露等价于体外多少培养液浓度
    c_medium_equiv = c_mito_vivo / (p["R_cell_vitro"] * p["R_mito_vitro"])

    return dict(
        c_interstitial=c_interstitial, c_tissue=c_tissue,
        c_cyto_vivo=c_cyto_vivo, c_mito_vivo=c_mito_vivo,
        c_cyto_vitro=c_cyto_vitro, c_mito_vitro=c_mito_vitro,
        rho_peak=rho_peak, rho_naive=rho_naive,
        time_fraction=frac, c_medium_equiv=c_medium_equiv,
        fold_needed=1.0 / rho_peak,
    )


def log10_rho(theta: dict) -> np.ndarray:
    """log10(ρ_peak)——敏感性分析的连续读出（乘性级联在对数下是可加的）。"""
    return np.log10(cascade(theta)["rho_peak"])


def is_mismatch(theta: dict) -> np.ndarray:
    """失配 = 体外判"有效"，但靶区同口径暴露支持不了。

    两条都要满足才算"暴露支持"：峰值达标，且一个给药间隔内达标时间够长。
    """
    c = cascade(theta)
    ok = (c["rho_peak"] >= D2_DECISION["rho_threshold"]) & \
         (c["time_fraction"] >= D2_DECISION["tau_min_fraction"])
    return ~ok


def mismatch_components(theta: dict) -> dict:
    c = cascade(theta)
    return dict(
        peak_fail=c["rho_peak"] < D2_DECISION["rho_threshold"],
        duration_fail=(c["rho_peak"] >= D2_DECISION["rho_threshold"]) &
                      (c["time_fraction"] < D2_DECISION["tau_min_fraction"]),
    )
