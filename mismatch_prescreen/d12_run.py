"""D12 — Z-138 / EZH2 抑制 / EZH1 冗余（机制 04）。

这一条的看点是**分解**：原表只点了"旁系同源酶缓冲"，
但算下来落差里更大的一份来自**复制稀释速率**——组织分裂慢，
H3K27me3 本来就掉不下去。两份还互相冗余，所以只修一个修不好。
"""

from __future__ import annotations

import json
import pathlib

import numpy as np

from . import model_redundancy as MR
from . import sensitivity as SA
from .params import (COST_MEASURE, D12_DECISION, D12_FIXED, D12_PRIORS,
                     D12_READOUTS, D12_SCENARIO, nominal)

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "d12.json"

DELTA_STAR = D12_DECISION["DELTA_STAR_PP"]
T_READ = D12_FIXED["T_readout"]
N_MC = 1500
N_SALTELLI = 128
DT = 0.5


def _nom() -> dict:
    p = dict(nominal(D12_PRIORS), **D12_FIXED)
    for k, v in D12_SCENARIO.items():
        p.setdefault(k, v)
    return p


def _rows(theta: dict, i: int) -> dict:
    p = {k: float(v[i]) for k, v in theta.items()}
    p.update(D12_FIXED)
    for k, v in D12_SCENARIO.items():
        p.setdefault(k, v)
    return p


# ---------------------------------------------------------------------------


def run_selfcheck() -> dict:
    p = _nom()
    st = MR.steady_check(p)
    rx = MR.relaxation_check(p)
    npar = MR.no_paralog_check(p)

    # 步长收敛
    conv = []
    ref = MR.gap(p, dt=0.05)["gap_pp"]
    for dt in (0.05, 0.1, 0.25, 0.5, 1.0):
        g = MR.gap(p, dt=dt)["gap_pp"]
        conv.append(dict(dt=dt, gap_pp=g,
                         rel_err=abs(g - ref) / max(abs(ref), 1e-12)))

    # 分解的加和性：三份之和必须等于总落差（恒等式，不是近似）
    d = MR.decompose(p)
    add = abs((d["dilution_pp"] + d["paralog_pp"] + d["interaction_pp"])
              - d["total_pp"])
    return dict(steady=st, relaxation=rx, no_paralog=npar,
                step_convergence=conv, decomposition_residual_pp=float(add),
                note=("分解按定义是恒等式（总 = 单独A + 单独B + 交互），"
                      "残差应当是浮点级别。"))


def run_probability(n: int = N_MC, seed: int = 12) -> dict:
    theta = SA.prior_sample(D12_PRIORS, n, seed=seed)
    gaps = np.empty(n)
    mark_l = np.empty(n)
    mark_t = np.empty(n)
    for i in range(n):
        g = MR.gap(_rows(theta, i), dt=DT)
        gaps[i] = g["gap_pp"]
        mark_l[i] = g["mark_rel_cellline"]
        mark_t[i] = g["mark_rel_tissue"]
    mism = np.abs(gaps) > DELTA_STAR
    p_hat = float(mism.mean())
    se = float(np.sqrt(p_hat * (1 - p_hat) / n))
    hist, edges = np.histogram(gaps, bins=40)
    return dict(
        p_mismatch=p_hat, ci=[p_hat - 1.96 * se, p_hat + 1.96 * se],
        n_mc=n, delta_star_pp=DELTA_STAR,
        p_cellline_overestimates=float((gaps > DELTA_STAR).mean()),
        p_tissue_overestimates=float((gaps < -DELTA_STAR).mean()),
        gap_pp_quantiles=[float(x) for x in
                          np.quantile(gaps, [0.05, 0.25, 0.5, 0.75, 0.95])],
        gap_hist=dict(counts=[int(c) for c in hist],
                      edges=[float(e) for e in edges]),
        mark_rel_cellline_quantiles=[float(x) for x in
                                     np.quantile(mark_l, [0.05, 0.5, 0.95])],
        mark_rel_tissue_quantiles=[float(x) for x in
                                   np.quantile(mark_t, [0.05, 0.5, 0.95])],
        theta=theta, gap=gaps, mismatch=mism,
    )


def run_decomposition(n: int = 400, seed: int = 77) -> dict:
    """名义分解 + 先验上的份额分布。"""
    p = _nom()
    nom = MR.decompose(p, dt=DT)
    theta = SA.prior_sample(D12_PRIORS, n, seed=seed)
    dil, par = [], []
    for i in range(n):
        d = MR.decompose(_rows(theta, i), dt=DT)
        if abs(d["total_pp"]) > 1.0:
            dil.append(d["dilution_share"])
            par.append(d["paralog_share"])
    return dict(
        nominal=nom, n_used=len(dil),
        dilution_share_quantiles=[float(x) for x in
                                  np.quantile(dil, [0.05, 0.5, 0.95])] if dil else None,
        paralog_share_quantiles=[float(x) for x in
                                 np.quantile(par, [0.05, 0.5, 0.95])] if par else None,
        dilution_dominates=float(np.mean(np.array(dil) > np.array(par)))
        if dil else None,
        note=("两份是用「把组织的那一面换回细胞系」算的，所以会**重复计数**："
              "任一个单独就几乎吃掉整条落差，于是交互项为负。"
              "这不是算错，是两条机制互相冗余的真实表现 —— "
              "实验含义是**只修一个修不好**。"),
    )


def run_readout_window() -> dict:
    """读数窗口怎么影响结论（原表没问，但它决定你几号收板）。"""
    p = _nom()
    rows = []
    for T in D12_READOUTS:
        g = MR.gap(p, T=T, dt=DT)
        d = MR.decompose(p, T=T, dt=DT)
        rows.append(dict(T_h=float(T), gap_pp=g["gap_pp"],
                         E_cellline=g["E_cellline"], E_tissue=g["E_tissue"],
                         mark_rel_cellline=g["mark_rel_cellline"],
                         mark_rel_tissue=g["mark_rel_tissue"],
                         dilution_share=d["dilution_share"]))
    rx = MR.relaxation_check(p)
    return dict(rows=rows, relaxation=rx["rows"],
                note=("名义参数下标记在窗口内**来得及**走到新稳态"
                      "（组织弛豫 ~102 h，窗口 336 h），"
                      "所以稀释那一份靠的是**新稳态更高**，不是"
                      "「还没来得及掉」。这一点与我最初的猜测相反。"))


def run_division_scan() -> dict:
    """只改组织的倍增时间，看落差怎么走 —— 以及把它调到和细胞系一样能救回多少。"""
    p = _nom()
    rows = []
    for Td in np.geomspace(18.0, 300.0, 25):
        g = MR.gap(dict(p, T_div_tissue=float(Td)), dt=DT)
        rows.append(dict(T_div=float(Td), gap_pp=g["gap_pp"],
                         E_tissue=g["E_tissue"]))
    matched = MR.gap(dict(p, T_div_tissue=p["T_div_line"]), dt=DT)
    return dict(rows=rows, gap_if_division_matched_pp=matched["gap_pp"],
                gap_nominal_pp=MR.gap(p, dt=DT)["gap_pp"],
                note=("把组织倍增时间调到和细胞系一样，落差仍然剩下一大截 —— "
                      "因为旁系同源酶那一份还在。印证了「只修一个修不好」。"))


def run_four_arms() -> dict:
    """原表第 8 列要的四臂设计，在两个情境里各算一遍。"""
    p = _nom()
    cv = MR.combo_value(p, dt=DT)
    return dict(cellline=cv["cellline"], tissue=cv["tissue"],
                benefit_gap_pp=cv["benefit_gap_pp"],
                note=("联合臂在细胞系里加分很多，在组织里加分少得多。"
                      "也就是说：**连「联合有效」这个结论本身都会失配**。"))


def run_tipping() -> dict:
    p = _nom()

    def metric(key):
        def f(x):
            x = np.atleast_1d(np.asarray(x, float))
            out = np.empty(x.size)
            for i, v in enumerate(x):
                out[i] = MR.gap(dict(p, **{key: float(v)}), dt=DT)["gap_pp"]
            return out
        return f

    tips = {}
    for k, spec in D12_PRIORS.items():
        try:
            t = SA.tipping_point(metric(k), p[k], spec,
                                 threshold=DELTA_STAR, n_scan=49)
            t["label"] = spec["label"]
            t["unit"] = spec["unit"]
            t["provenance"] = spec["provenance"]
            t["assay"] = spec["assay"]
            tips[k] = t
        except Exception as exc:                      # noqa: BLE001
            tips[k] = dict(error=str(exc), label=spec["label"])
    n2 = sum(1 for v in tips.values()
             if isinstance(v, dict) and v.get("two_sided"))
    return dict(params=tips, nominal=p,
                nominal_gap_pp=float(MR.gap(p, dt=DT)["gap_pp"]),
                n_two_sided=n2)


def run_ranking(theta: dict, mism: np.ndarray) -> dict:
    keys, A, B, ABs = SA.saltelli_matrices(D12_PRIORS, N_SALTELLI, seed=31)

    def run(mat):
        n = mat[keys[0]].size
        out = np.empty(n)
        for i in range(n):
            out[i] = MR.gap(_rows(mat, i), dt=1.0)["gap_pp"]
        return out

    yA, yB = run(A), run(B)
    yABs = [run(m) for m in ABs]
    cont = SA.sobol_indices(yA, yB, yABs, keys)
    dec = SA.sobol_indices((np.abs(yA) > DELTA_STAR).astype(float),
                           (np.abs(yB) > DELTA_STAR).astype(float),
                           [(np.abs(y) > DELTA_STAR).astype(float)
                            for y in yABs], keys)
    ev = SA.evppi(theta, mism, D12_PRIORS, D12_DECISION["cost_keep_arm"],
                  D12_DECISION["cost_missed"])

    rows = []
    for k in keys:
        spec = D12_PRIORS[k]
        cost = COST_MEASURE.get(spec["provenance"], 1.0)
        rows.append(dict(
            key=k, label=spec["label"], provenance=spec["provenance"],
            assay=spec["assay"], unit=spec["unit"],
            S1_gap=cont[k]["S1"], ST_gap=cont[k]["ST"],
            S1_decision=dec[k]["S1"], ST_decision=dec[k]["ST"],
            evppi_groups=ev[k]["evppi_groups"], cost_groups=cost,
            net_groups=ev[k]["evppi_groups"] - cost))
    rows.sort(key=lambda r: -r["ST_decision"])
    p_prior = float(mism.mean())
    p_star = D12_DECISION["cost_keep_arm"] / D12_DECISION["cost_missed"]
    ck, cm = D12_DECISION["cost_keep_arm"], D12_DECISION["cost_missed"]
    L_prior = float(min(ck, p_prior * cm))
    L_perfect = float(np.mean(np.minimum(ck, mism * cm)))
    return dict(rows=rows, p_prior=p_prior, p_star=p_star,
                L_prior=L_prior, L_perfect=L_perfect,
                evpi_groups=L_prior - L_perfect,
                best_measurement_evppi=max(r["evppi_groups"] for r in rows),
                ST_sum_decision=float(sum(dec[k]["ST"] for k in keys)),
                n_model_evals=int(yA.size * (2 + len(keys))))


def run_consequence() -> dict:
    p = _nom()
    g = MR.gap(p, dt=DT)
    fa = MR.combo_value(p, dt=DT)
    dec = MR.decompose(p, dt=DT)
    readouts = [
        dict(readout="增殖 / 存活（常规 72 h 活力）", informative="partly",
             why=("方向对，但幅度严重高估 —— 而且 72 h 时细胞系自己也只走到 "
                  f"{100 * MR.inhibition(MR.scenario(p, 'cellline'), p['dose'], 72.0, DT):.0f}%"
                  f"（336 h 时是 {100 * g['E_cellline']:.0f}%）。")),
        dict(readout="H3K27me3 总量（原表第 10 列要的）", informative=True,
             why=(f"标记剩余 {g['mark_rel_cellline']:.2f}（细胞系）vs "
                  f"{g['mark_rel_tissue']:.2f}（组织）。这是最直接的机制读数，"
                  "而且它把两条失配来源都反映出来了。")),
        dict(readout="EZH1 蛋白量", informative=True,
             why="原表第 10 列点名要的。它定 k1，是旁系那一份的直接输入。"),
        dict(readout="EZH2 靶点占有率 / 酶学 IC50", informative=False,
             why=("两个情境里药对 EZH2 的抑制**按设定相同** —— "
                  "靶点确实被抑住了，这正是单靶点读数骗人的地方："
                  "靶点 engagement 完好，功能却被顶上。")),
        dict(readout="增殖速率（Ki67 / EdU）", informative=True,
             why=(f"决定复制稀释，而稀释占名义落差的 "
                  f"{100 * dec['dilution_share']:.0f}% —— "
                  "**比原表点名的旁系同源酶那一份还大**。")),
    ]
    return dict(
        nominal_gap_pp=g["gap_pp"],
        mark_rel_cellline=g["mark_rel_cellline"],
        mark_rel_tissue=g["mark_rel_tissue"],
        combo_benefit_cellline_pp=fa["cellline"]["combo_benefit_pp"],
        combo_benefit_tissue_pp=fa["tissue"]["combo_benefit_pp"],
        decomposition=dec, readouts=readouts)


def _clean(o):
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()
                if k not in ("theta", "gap", "mismatch")}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return [_clean(v) for v in o.tolist()]
    if isinstance(o, float) and not np.isfinite(o):
        return None
    return o


def main() -> dict:
    sc = run_selfcheck()
    pr = run_probability()
    theta, mism = pr.pop("theta"), pr.pop("mismatch")
    pr.pop("gap")
    out = dict(
        demo="D12",
        title="Z-138 套细胞淋巴瘤 / EZH2 抑制 / EZH1 冗余",
        mechanisms=["04 同源蛋白功能冗余"],
        model=("共享底物池上的两酶竞争 ODE（EZH2 + EZH1 → H3K27me3），"
               "清除 = 去甲基化酶 + **复制稀释**，"
               "外加 EZH1 对标记亏缺的转录补偿；标记经 Hill 决定增殖"),
        criterion=f"失配 ≝ 两情境的相对抑制率落差绝对值 > {DELTA_STAR:.0f} 个百分点",
        decision=D12_DECISION,
        priors={k: dict(v) for k, v in D12_PRIORS.items()},
        nominal=_nom(),
        selfcheck=sc,
        probability=pr,
        decomposition=run_decomposition(),
        readout_window=run_readout_window(),
        division=run_division_scan(),
        four_arms=run_four_arms(),
        tipping=run_tipping(),
        ranking=run_ranking(theta, mism),
        consequence=run_consequence(),
    )
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(_clean(out), ensure_ascii=False,
                              allow_nan=False, separators=(",", ":")))
    print("wrote", OUT)
    return out


if __name__ == "__main__":
    main()
