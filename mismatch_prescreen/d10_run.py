"""Demo 10 的全部计算。结果写到 results/d10.json。

机制 18（信号脉冲与振荡）+ 05（突变引发转录适应）。

这一条和 D8 是一对：

  D8：**均值**在构造上分不出三个假说 ⇒ 要测的是方差（涨落检验）。
  D10：**曲线下面积**在构造上分不出两种波形 ⇒ 要测的是波形（时间分辨）。

两条都不是「测得不够准」，是「测错了量」。D10 还多一层：它同时判了
**单时间点**和 **AUC** 两种最常规的读数的死刑 —— 因为两个情境的 p53
累积量是按构造相同的。原表第 18 行那句"群体平滑曲线不能证明没有脉冲"，
在这里有了一个具体的倍数。
"""

from __future__ import annotations

import json
import pathlib

import numpy as np

from . import model_dynamic as MD
from . import sensitivity as SA
from .params import (COST_MEASURE, D10_DECISION, D10_INIT, D10_POPULATION,
                     D10_PRIORS, D10_RAMPS, D10_SAMPLING, nominal)

RESULTS = pathlib.Path(__file__).resolve().parent.parent / "results"

N_MC = 1200
N_SALTELLI = 96
DELTA_STAR = D10_DECISION["DELTA_STAR_PP"]
T_H = D10_DECISION["T_hours"]
DT = D10_DECISION["dt"]


def _ci(p: float, n: int):
    h = 1.96 * np.sqrt(max(p * (1.0 - p), 0.0) / max(n, 1))
    return [float(max(0.0, p - h)), float(min(1.0, p + h))]


def _fin(a):
    a = np.asarray(a, float)
    return a[np.isfinite(a)]


def _nom():
    return dict(nominal(D10_PRIORS), **D10_INIT)


# ---------------------------------------------------------------------------


def run_selfcheck():
    """三个自检。

    1) 同 AUC 的构造到底对不对（这是整条 demo 的地基）。
    2) 步长收敛。
    3) Hopf 分岔：延迟 τ 小到某个值以下就不振荡了 —— 把那个值找出来。
       τ 是可实测的（MDM2 蛋白相对 p53 的滞后），所以这是个能证伪的预测。
    """
    p = _nom()
    mp = MD.matched_pair(p, T=T_H, dt=DT)

    conv = []
    ref = None
    for dt in [0.005, 0.01, 0.02, 0.04, 0.08]:
        r = MD.matched_pair(p, T=T_H, dt=dt)
        v = r["p21_auc_pulsatile"]
        if ref is None:
            ref = v
        conv.append(dict(dt=dt, p21_auc=float(v),
                         rel_err=float(abs(v - ref) / max(abs(ref), 1e-12)),
                         period_h=r["period_h"]))

    # Hopf：扫 τ，找振荡出现的临界值
    taus = np.linspace(0.0, 3.0, 31)
    npul = []
    for t in taus:
        r = MD.p53_trajectory(dict(p, tau=float(t)), lambda _x: 1.0, T_H, DT)
        npul.append(MD.count_pulses(r["t"], r["P"])["n_pulses"])
    npul = np.array(npul)
    osc = npul >= 4
    tau_hopf = float(taus[np.where(osc)[0][0]]) if osc.any() else None

    return dict(
        matched_auc=dict(
            auc_pulsatile=mp["auc_pulsatile"], auc_sustained=mp["auc_sustained"],
            rel_diff=mp["auc_rel_diff"],
            n_pulses_pulsatile=mp["n_pulses_pulsatile"],
            n_pulses_sustained=mp["n_pulses_sustained"],
            period_h=mp["period_h"],
            D_pulsatile=mp["D_pulsatile"], D_sustained=mp["D_sustained"],
            note=("两条轨迹的 p53 时间积分按构造相同（相对差 ~1e-16），"
                  "但一条有 {} 个脉冲、一条一个都没有。"
                  "**任何只读 AUC 的预筛在这一条上是零信息** —— "
                  "这不是估计精度问题，是判据和机制不对齐。"
                  .format(mp["n_pulses_pulsatile"]))),
        step_convergence=conv,
        vectorised_kernel=_check_vectorised(),
        hopf=dict(tau=[float(x) for x in taus],
                  n_pulses=[int(x) for x in npul],
                  tau_critical_h=tau_hopf,
                  tau_nominal_h=float(p["tau"]),
                  margin_log2=(float(np.log2(p["tau"] / tau_hopf))
                               if tau_hopf and tau_hopf > 0 else None),
                  note=("延迟短于临界值就越不过 Hopf 分岔，系统不振荡。"
                        "τ 是能实测的（加损伤后 MDM2 蛋白相对 p53 的滞后），"
                        "所以这是个可以直接证伪的预测：实测 τ 若明显低于临界值，"
                        "这个细胞系就不该出现脉冲。")),
    )


def _check_vectorised(m: int = 60, seed: int = 0):
    """自检：向量化内核与逐样本实现必须给同一个数。

    蒙特卡洛和 Sobol 都走向量化路径（逐样本要跑几个小时），
    所以这条一致性检验是那些结果可信的前提。
    """
    th = SA.prior_sample(D10_PRIORS, m, seed=seed)
    for k, v in D10_INIT.items():
        th[k] = np.full(m, v)
    gv = MD.gap_only_vec(th, T_H, 0.04)
    gs = MD.gap_only(th, T_H, 0.04)
    d = np.abs(gv - gs)
    return dict(n=m, max_abs_err_pp=float(np.nanmax(d)),
                median_abs_err_pp=float(np.nanmedian(d)),
                gap_range_pp=[float(np.nanmin(gv)), float(np.nanmax(gv))])


def run_decoder():
    """为什么同 AUC 会给出不同命运：Jensen 不等式。

    这是 D7 空间平均谬误在**时间**上的同一件事：
    解码器是凹的（饱和），所以脉冲的峰被浪费、谷里不产 p21，
    平均下来比同样面积的持续信号少。凸的解码器方向正好相反。
    """
    p = _nom()
    mp = MD.matched_pair(p, T=T_H, dt=DT)
    out = {}
    for nm, tr in [("pulsatile", mp["pulsatile"]), ("sustained", mp["sustained"])]:
        P = tr["P"]
        hill = P ** p["n"] / (p["K_q"] ** p["n"] + P ** p["n"])
        out[nm] = dict(
            P_mean=float(P.mean()), P_min=float(P.min()), P_max=float(P.max()),
            frac_time_above_Kq=float((P > p["K_q"]).mean()),
            hill_mean=float(hill.mean()),
            p21_auc=float(np.trapezoid(tr["Q"], tr["t"])))
    # Jensen：f(E[P]) vs E[f(P)]
    Pm = out["pulsatile"]["P_mean"]
    f_of_mean = float(Pm ** p["n"] / (p["K_q"] ** p["n"] + Pm ** p["n"]))
    return dict(
        K_q=float(p["K_q"]), n=float(p["n"]),
        scenarios=out,
        f_of_mean=f_of_mean,
        mean_of_f_pulsatile=out["pulsatile"]["hill_mean"],
        jensen_gap=float(f_of_mean - out["pulsatile"]["hill_mean"]),
        p21_ratio=float(out["sustained"]["p21_auc"]
                        / max(out["pulsatile"]["p21_auc"], 1e-12)),
        note=("两条轨迹的 p53 时间均值相同，所以差别全在解码器的曲率上："
              "f(均值) ≠ 均值(f)。这里解码器在工作区间是**凹**的，"
              "于是持续信号赢。换一个在同一区间**凸**的解码器，"
              "结论会整个翻过来 —— 所以「脉冲和持续哪个更狠」不是普适的，"
              "它取决于下游在哪一段工作。这也正是 K_q 必须标定的原因。"),
    )


def run_probability(seed=0):
    """失配概率：细胞系（持续）与组织（脉冲）的持续停滞比例差 > 20 pp。"""
    theta = SA.prior_sample(D10_PRIORS, N_MC, seed=seed)
    for k, v in D10_INIT.items():
        theta[k] = np.full(N_MC, v)
    r = MD.waveform_gap_vec(theta, T=T_H, dt=0.04)
    gap = r["gap_pp"]
    ok = np.isfinite(gap)
    mism = (np.abs(gap) > DELTA_STAR) & ok
    p_m = float(mism.mean())
    qs = [0.05, 0.25, 0.5, 0.75, 0.95]
    return dict(
        n=N_MC, delta_star_pp=DELTA_STAR,
        p_mismatch=p_m, ci=_ci(p_m, N_MC),
        p_sustained_worse=float(((gap > DELTA_STAR) & ok).mean()),
        p_pulsatile_worse=float(((gap < -DELTA_STAR) & ok).mean()),
        frac_oscillating=float(np.mean(r["n_pulses"] >= 4)),
        max_auc_rel_diff=float(np.nanmax(r["auc_rel_diff"])),
        quantile_levels=qs,
        gap_pp_quantiles=[float(x) for x in np.quantile(_fin(gap), qs)],
        arrest_pulsatile_quantiles=[
            float(x) for x in np.quantile(_fin(r["frac_arrest_pulsatile"]), qs)],
        arrest_sustained_quantiles=[
            float(x) for x in np.quantile(_fin(r["frac_arrest_sustained"]), qs)],
        theta=theta, mismatch=mism, gap=gap,
    )


def run_population():
    """群体平均把脉冲抹掉多少倍 —— 原表那句话的定量版。

    细胞并非同时受损，所以相位不同步。平均曲线的振幅相对单细胞衰减，
    细胞越多衰减越狠。够多的时候，一条**纯粹由振荡细胞组成**的样本
    会给出一条平滑曲线。
    """
    p = _nom()
    r0 = MD.p53_trajectory(p, lambda _t: 1.0, T_H, DT)
    per = MD.count_pulses(r0["t"], r0["P"])["period_h"] or 5.5
    rng = np.random.default_rng(3)
    rows = []
    for n in D10_POPULATION["n_cells"]:
        a = MD.population_average(p, n, D10_POPULATION["T_hours"],
                                  D10_POPULATION["dt"], rng,
                                  period_hint=per)
        rows.append(dict(n_cells=n, amp_single=a["amp_single"],
                         amp_population=a["amp_population"],
                         damping_fold=a["damping_fold"],
                         damping_fold_q=a.get("damping_fold_q")))
    # 验证 ~sqrt(n) 的标度，而不是只断言它
    ns = np.array([r["n_cells"] for r in rows if r["n_cells"] > 1], float)
    fs = np.array([r["damping_fold"] for r in rows if r["n_cells"] > 1], float)
    expo = float(np.polyfit(np.log(ns), np.log(fs), 1)[0]) if ns.size >= 3 else None
    return dict(period_h=float(per), rows=rows,
                fitted_exponent=expo, expected_exponent=0.5,
                note=("每个细胞都在振荡，但相位不同步。平均曲线的振幅按 ~1/√n 衰减，"
                      "所以足够多的细胞一定给出一条平滑曲线。"
                      "**平滑的群体曲线不能证明没有脉冲** —— "
                      "它恰恰是脉冲存在时的预期结果。"))


def run_sampling():
    """采样要多密 —— 答案取决于你想要哪个结论，两者差很远。

    对原表"初次识别波形时保留足够时间分辨率"的定量回答。
    """
    p = _nom()
    mp = MD.matched_pair(p, T=T_H, dt=DT)
    per = mp["period_h"] or 5.5
    rng = np.random.default_rng(5)
    grid = []
    for cv in D10_SAMPLING["noise_cv"]:
        row = []
        for ds in D10_SAMPLING["dt_sample_h"]:
            pv = MD.detect_variability_sampled(
                mp["pulsatile"]["P"], mp["sustained"]["P"], mp["pulsatile"]["t"],
                ds, cv, rng, D10_SAMPLING["n_rep"])
            pp = MD.recover_period_sampled(
                mp["pulsatile"]["P"], mp["pulsatile"]["t"], per, ds, cv, rng,
                D10_SAMPLING["n_rep"])
            row.append(dict(dt_sample_h=ds,
                            samples_per_period=float(per / ds),
                            power_detect_variability=pv,
                            power_recover_period=pp))
        grid.append(dict(noise_cv=cv, points=row))

    req = []
    for g in grid:
        okv = [x for x in g["points"] if x["power_detect_variability"] >= 0.8]
        okp = [x for x in g["points"] if x["power_recover_period"] >= 0.8]
        req.append(dict(
            noise_cv=g["noise_cv"],
            max_dt_detect_variability=(max(x["dt_sample_h"] for x in okv)
                                       if okv else None),
            max_dt_recover_period=(max(x["dt_sample_h"] for x in okp)
                                   if okp else None),
            min_samples_per_period_for_period=(
                min(x["samples_per_period"] for x in okp) if okp else None)))
    return dict(
        period_h=float(per), grid=grid, requirement=req,
        nyquist_samples_per_period=2.0,
        note=("两个问题，两个答案，差得很远。"
              "(1)「这条轨迹在动吗」：统计量是采样序列的方差，"
              "而按任何间隔采样周期信号都不改变边缘分布（混叠只打乱相位），"
              "所以功效几乎**不随采样变粗而下降** —— 但它需要**单细胞**，"
              "群体平均会把方差按 ~1/n 抹掉。"
              "(2)「周期是多少」：必须把波形认出来，功效随采样变粗迅速崩掉，"
              "要求明显严于奈奎斯特的每周期 2 点。"
              "所以原表那句「初次识别波形时保留足够时间分辨率」是对的，"
              "但只对第二个问题成立。"))


def run_ramp():
    """机制 05：同一个终点抑制程度，急性给 vs 慢慢给。

    带适应的解码器对**变化率**敏感，所以同终点不同路径给出不同表型 ——
    这正是"长期敲除与急性抑制可能给出相反的靶点判断"的机制形式。
    """
    p = _nom()
    rows = []
    for rh in D10_RAMPS["ramp_h"]:
        r = MD.ramp_vs_step(p, D10_RAMPS["target_knockdown"], float(rh),
                            assay_h=72.0, dt=0.04)
        rows.append(dict(ramp_h=float(rh),
                         fate_acute=r["fate_acute"],
                         fate_chronic=r["fate_chronic"],
                         fate_ratio=r["fate_ratio"],
                         mean_P_acute=r["mean_P_acute"],
                         mean_P_chronic=r["mean_P_chronic"],
                         endpoint_rel_diff=r["endpoint_rel_diff"]))
    return dict(target_knockdown=D10_RAMPS["target_knockdown"], assay_h=72.0,
                rows=rows,
                max_fate_ratio=float(max(r["fate_ratio"] for r in rows)),
                min_fate_ratio=float(min(r["fate_ratio"] for r in rows)),
                max_endpoint_rel_diff=float(max(r["endpoint_rel_diff"]
                                                for r in rows)),
                note=("两边都在「达到目标抑制水平」之后才开始读，读同样长的 72 h。"
                      "窗口内 p53 的时间平均（mean_P_*）核对终点确实对齐了 —— "
                      "不能用瞬时值，p53 在振荡，瞬时值比的是相位不是水平。"))


def run_tipping():
    """临界点：各因素在哪个值上让波形落差跨过 20 pp。"""
    nom = _nom()

    def metric(th):
        # tipping_point 一次传整条扫描网格进来，必须返回数组而不是标量。
        return MD.gap_only_vec({k: np.atleast_1d(v) for k, v in th.items()},
                               T=T_H, dt=0.04)

    rows = {}
    for key, spec in D10_PRIORS.items():
        try:
            t = SA.tipping_point(metric, nom, key, DELTA_STAR, spec, n_scan=31)
        except Exception as exc:                        # noqa: BLE001
            rows[key] = dict(error=str(exc))
            continue
        rows[key] = dict(label=spec["label"], unit=spec["unit"],
                         provenance=spec["provenance"], nominal=float(nom[key]),
                         x_star=t.get("x_star"), crossings=t.get("crossings"),
                         margin_log2=t.get("margin_log2"),
                         two_sided=bool(len(t.get("crossings") or []) > 1))
    return dict(nominal_gap_pp=float(metric(nom)[0]), params=rows)


def run_ranking(theta, mism):
    keys, A, B, ABs = SA.saltelli_matrices(D10_PRIORS, N_SALTELLI, seed=7)
    for d in [A, B] + list(ABs):
        for k, v in D10_INIT.items():
            d[k] = np.full(N_SALTELLI, v)
    g = lambda d: MD.gap_only_vec(d, T=T_H, dt=0.06)
    yA, yB = g(A), g(B)
    yABs = [g(ab) for ab in ABs]
    cont = SA.sobol_indices(yA, yB, yABs, keys)
    bA = (np.abs(yA) > DELTA_STAR).astype(float)
    bB = (np.abs(yB) > DELTA_STAR).astype(float)
    dec = SA.sobol_indices(bA, bB, [(np.abs(y) > DELTA_STAR).astype(float)
                                    for y in yABs], keys)
    ev = SA.evppi(theta, mism, D10_PRIORS, D10_DECISION["cost_keep_arm"],
                  D10_DECISION["cost_missed"])
    rows = []
    for k in keys:
        c = COST_MEASURE[D10_PRIORS[k]["provenance"]]
        e = ev[k]["evppi_groups"]
        rows.append(dict(key=k, label=D10_PRIORS[k]["label"],
                         provenance=D10_PRIORS[k]["provenance"],
                         S1_gap=cont[k]["S1"], ST_gap=cont[k]["ST"],
                         S1_decision=dec[k]["S1"], ST_decision=dec[k]["ST"],
                         evppi_groups=e, cost_groups=c, net_groups=e - c))
    rows.sort(key=lambda r: -r["ST_decision"])
    return dict(ST_sum_gap=float(sum(cont[k]["ST"] for k in keys)),
                ST_sum_decision=float(sum(dec[k]["ST"] for k in keys)),
                p_prior=float(np.mean(mism)),
                p_star=float(D10_DECISION["cost_keep_arm"]
                             / D10_DECISION["cost_missed"]),
                rows=rows)


def _first_blind(rows, thresh: float = 0.999):
    """第一个让 bulk 读数在**所有**时刻都分不开的细胞数。"""
    for r in rows:
        if r["frac_timepoints_within_10pct"] >= thresh:
            return r["n_cells"]
    return rows[-1]["n_cells"] if rows else None


def run_consequence():
    """后果：三种常规读数在这一条上分别错成什么样 —— 按实际算出来的，不按直觉。"""
    p = _nom()
    mp = MD.matched_pair(p, T=T_H, dt=DT)
    cv = p["cv_Qstar"]
    a_p = MD.arrest_fraction(p, mp["pulsatile"], cv)
    a_s = MD.arrest_fraction(p, mp["sustained"], cv)

    tp, ts = mp["pulsatile"], mp["sustained"]
    tail = slice(tp["P"].size // 4, None)          # 跳过起始瞬态

    # (a) 单细胞 + 单时间点：两条轨迹在多少比例的时刻读数接近？
    same_single = float((np.abs(tp["P"] - ts["P"])
                         / np.maximum(ts["P"], 1e-9) < 0.10)[tail].mean())

    # (b) 群体平均（= 常规 WB / bulk）+ 单时间点：同样的问题。
    # 相位不同步的 n 个细胞，平均曲线趋近于极限环的时间均值，
    # 而那恰好等于持续型的水平（因为两者 AUC 相同）—— 所以 bulk 读数会收敛到
    # **分不开**。这才是真正杀死单时间点读数的那一步。
    c = MD.count_pulses(tp["t"], tp["P"])
    per = c["period_h"] or 5.5
    k = int(round(per / DT))
    rng = np.random.default_rng(17)
    bulk_rows = []
    if k >= 4 and tp["P"].size >= 2 * k:
        cyc = tp["P"][-k:]
        sus_level = float(ts["P"][tail].mean())
        for n in [1, 4, 16, 64, 256, 1024, 4096]:
            fr = []
            for _ in range(24 if n > 256 else 60):
                sh = rng.integers(0, k, n)
                mean = np.mean([np.roll(cyc, int(x)) for x in sh], axis=0)
                fr.append(float((np.abs(mean - sus_level) / sus_level
                                 < 0.10).mean()))
            bulk_rows.append(dict(n_cells=n,
                                  frac_timepoints_within_10pct=float(np.median(fr))))

    return dict(
        arrest_pulsatile=float(a_p), arrest_sustained=float(a_s),
        gap_pp=float((a_s - a_p) * 100.0),
        frac_timepoints_within_10pct_single_cell=same_single,
        bulk_rows=bulk_rows,
        readouts=[
            dict(readout="曲线下面积（AUC）", informative=False,
                 why=("两个情境的 p53 累积量**按构造**相同（相对差 ~1e-16）。"
                      "这一条是代数上的零信息，不是精度不够。")),
            dict(readout="单细胞 + 单个时间点", informative="partly",
                 why=(f"只有 {100*same_single:.0f}% 的时刻两条轨迹读数相差不到 10%，"
                      "所以单点通常**能**看出两者水平不同 —— 我原先把它说成零信息是错的。"
                      "它的真正局限是：单点给的是水平，不是波形，"
                      "而命运由波形决定。想从单点反推命运，就得先知道是哪种波形。")),
            dict(readout="群体平均（bulk WB）+ 单个时间点", informative=False,
                 why=(("相位不同步时平均曲线趋近极限环的时间均值，"
                       "而那恰好等于持续型的水平（两者 AUC 相同）。"
                       f"算出来：平均 {bulk_rows[-1]['n_cells']} 个细胞后，"
                       f"{100*bulk_rows[-1]['frac_timepoints_within_10pct']:.0f}% 的时刻"
                       "与持续型相差不到 10%。")
                      if bulk_rows else "相位不同步时平均曲线变平。")),
            dict(readout="单细胞延时成像（采样间隔 ≤ 奈奎斯特）", informative=True,
                 why="直接看波形。这是唯一既能分开两个情境、又能据此预测命运的读数。"),
        ],
    )


# ---------------------------------------------------------------------------


def _clean(o):
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, float) and not np.isfinite(o):
        return None
    if isinstance(o, (np.floating, np.integer)):
        v = o.item()
        return v if (not isinstance(v, float) or np.isfinite(v)) else None
    return o


def main():
    sc = run_selfcheck()
    pr = run_probability()
    theta, mism = pr.pop("theta"), pr.pop("mismatch")
    pr.pop("gap")
    out = dict(
        demo="D10",
        title="MCF7 / DNA 损伤 / p53 脉冲还是持续",
        mechanisms=["18 信号脉冲与振荡", "05 突变引发转录适应"],
        model=("p53–MDM2 时滞微分方程（延迟 τ 来自转录/出核/翻译，供相位滞后）"
               "+ p21 的 Hill 解码器 + 脱敏支路；用等 AUC 构造把「量」对齐，"
               "只留「波形」这一个差别"),
        priors={k: dict(v) for k, v in D10_PRIORS.items()},
        nominal=nominal(D10_PRIORS),
        init=dict(D10_INIT),
        criterion=("失配 ≝ 两种波形预测的「持续停滞」细胞比例差 "
                   f"> {DELTA_STAR:.0f} 个百分点（而两者的 p53 累积量按构造相同）"),
        decision=D10_DECISION,
        selfcheck=sc,
        decoder=run_decoder(),
        probability=pr,
        population=run_population(),
        sampling=run_sampling(),
        ramp=run_ramp(),
        tipping=run_tipping(),
        ranking=run_ranking(theta, mism),
        consequence=run_consequence(),
    )
    RESULTS.mkdir(exist_ok=True)
    (RESULTS / "d10.json").write_text(
        json.dumps(_clean(out), ensure_ascii=False, indent=1, allow_nan=False))
    print(f"wrote {RESULTS / 'd10.json'}")
    return out


if __name__ == "__main__":
    main()
