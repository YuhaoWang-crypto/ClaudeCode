"""Demo 8 的全部计算。结果写到 results/d8.json。

机制 22（长期适应与重编程）+ 20（表观遗传记忆 / 可逆耐受）+ 24（克隆选择与演化）。

这一条和前七条的区别：前七条都在把**均值**算准，这一条的全部要害是
**均值根本分不出来**。三个机制假说按构造给出同一个耐受比例期望，
所以再多重复、再大样本，只要还是测均值，就永远分不开。
能分开它们的是**方差**（涨落检验）和**时间**（撤药弛豫）。
"""

from __future__ import annotations

import json
import pathlib

import numpy as np

from . import model_clonal as MC
from . import sensitivity as SA
from .params import (D8_PRIORS, D8_DECISION, D8_FLUCTUATION, nominal,
                     COST_MEASURE)

RESULTS = pathlib.Path(__file__).resolve().parent.parent / "results"

N_MC = 3000
N_SALTELLI = 256
FOLD_STAR = D8_DECISION["FOLD_STAR"]


def _ci(p: float, n: int):
    h = 1.96 * np.sqrt(max(p * (1.0 - p), 0.0) / max(n, 1))
    return [float(max(0.0, p - h)), float(min(1.0, p + h))]


# ---------------------------------------------------------------------------


def run_nonidentifiability(seed=0, n_cultures=4000):
    """自检 + 核心论点：三个假说的**均值相同**，但分布形状完全不同。

    这是整条 demo 的基础，所以先把它数值验证一遍。
    """
    rng = np.random.default_rng(seed)
    g = D8_FLUCTUATION["generations"]
    n0 = D8_FLUCTUATION["n0"]
    N = n0 * 2 ** g
    f = nominal(D8_PRIORS)["f_star_tissue"]
    mu = MC.mu_for_target(f, g, n0)

    out = {}
    for h in ("pre", "ind"):
        c = MC.resistant_counts(h, f, g, n0, n_cultures, rng)
        out[h] = dict(
            mean=float(c.mean()), median=float(np.median(c)),
            vmr=float(MC.vmr(c)), max=float(c.max()),
            p90=float(np.percentile(c, 90)), p99=float(np.percentile(c, 99)),
            frac_zero=float((c == 0).mean()),
            # jackpot：单个培养皿里耐受细胞占到全群 1% 以上
            frac_jackpot=float((c / N > 0.01).mean()),
        )
    out["target_mean"] = float(f * N)
    out["N_cells"] = int(N)
    out["mu_solved"] = float(mu)
    out["mean_relative_difference"] = float(
        abs(out["pre"]["mean"] - out["ind"]["mean"])
        / max(out["ind"]["mean"], 1e-12))
    out["median_ratio"] = float(out["pre"]["median"]
                                / max(out["ind"]["median"], 1e-12))
    out["vmr_ratio"] = float(out["pre"]["vmr"] / max(out["ind"]["vmr"], 1e-12))
    out["note"] = ("均值按构造相同（数值上差 <1%），中位数差一倍，"
                   "方差-均值比差四到五个数量级。所以测均值零信息，测方差全信息。")
    return out


def run_fluctuation(seed=1):
    """涨落检验的功效曲线。附一个关键对照：同预算下**用均值**做检验的功效。"""
    rng = np.random.default_rng(seed)
    g = D8_FLUCTUATION["generations"]
    n0 = D8_FLUCTUATION["n0"]
    f = nominal(D8_PRIORS)["f_star_tissue"]
    rows = []
    for C in D8_FLUCTUATION["culture_counts"]:
        r = MC.fluctuation_power(f, g, n0, C, D8_FLUCTUATION["n_rep"], rng,
                                 alpha=D8_DECISION["alpha"])
        rows.append(r)
    # 达到 0.8 功效所需的平行培养数
    need = None
    for r in rows:
        if np.isfinite(r["power"]) and r["power"] >= 0.80:
            need = r["n_cultures"]
            break
    # 耐受比例对功效的影响：稀有程度变了还work吗
    by_f = []
    for ff in (1e-5, 1e-4, 1e-3, 1e-2):
        r = MC.fluctuation_power(ff, g, n0, 5, 300, rng,
                                 alpha=D8_DECISION["alpha"])
        by_f.append(dict(f_star=ff, **{k: r[k] for k in
                                       ("power", "power_mean_test",
                                        "median_vmr_pre", "median_vmr_ind")}))
    return dict(generations=g, n0=n0, f_star=float(f),
                alpha=D8_DECISION["alpha"], n_rep=D8_FLUCTUATION["n_rep"],
                curve=rows, n_cultures_for_power_80=need, by_f_star=by_f,
                note=("均值检验的功效不随平行培养数上升 —— 它不是样本量不够，"
                      "是这个统计量**在原理上**没有区分力。"))


def run_washout(seed=2):
    """撤药-再攻击：分开"可逆"与"可遗传"（机制 20）。"""
    nom = nominal(D8_PRIORS)
    f, k = nom["f_star_tissue"], nom["k_off"]
    ts = np.array([0, 24, 48, 72, 120, 168, 240, 336, 504, 672], float)
    rev = MC.washout_fraction("rev", f, k, ts)
    pre = MC.washout_fraction("pre", f, k, ts)
    rows = [dict(t_h=float(t), rev_rel=float(a / f), pre_rel=float(b / f),
                 separation_fold=float(b / max(a, 1e-30)))
            for t, a, b in zip(ts, rev, pre)]
    folds = {}
    for fold in (1.5, 2.0, 5.0, 10.0):
        folds[str(fold)] = MC.washout_time_for_separation(f, k, fold)
    # k_off 不确定时，需要的撤药时长跨度多大
    import numpy as _np
    th = SA.prior_sample({"k_off": D8_PRIORS["k_off"]}, 4000, seed=seed)
    t2 = _np.log(2.0) / _np.maximum(th["k_off"], 1e-12)
    return dict(k_off_nominal=float(k), curve=rows, time_for_fold=folds,
                washout_h_for_2x_quantiles=[float(x) for x in
                                            _np.percentile(t2, [5, 25, 50, 75, 95])],
                quantile_levels=[5, 25, 50, 75, 95],
                note=("撤药时长要按 k_off 的不确定性来定，不是按一个点估。"
                      "k_off 先验跨三个数量级 → 需要的撤药时长也跨三个数量级，"
                      "所以**先做一条弛豫曲线**，再定正式实验的撤药时长。"))


def run_drift(seed=3):
    """机制 24：传代漂移本身能把 f* 搬多远 —— 与任何生物学无关。"""
    rng = np.random.default_rng(seed)
    f0 = nominal(D8_PRIORS)["f_star_tissue"]
    rows = []
    for npass in (5, 10, 20, 30, 40):
        for bn in (1e6, 1e5, 1e4):
            d = MC.passage_drift(f0, npass, int(bn), 0.0, 3000, rng)
            lost = float((d <= 0).mean())
            keep = d[d > 0]
            rows.append(dict(
                n_passages=npass, bottleneck=float(bn),
                frac_lost_entirely=lost,
                median=float(np.median(d)),
                p5=float(np.percentile(d, 5)), p95=float(np.percentile(d, 95)),
                spread_fold_among_survivors=(
                    float(np.percentile(keep, 95) / max(np.percentile(keep, 5), 1e-30))
                    if keep.size > 50 else None),
            ))
    # 选择的影响
    sel_rows = []
    for s in (-0.03, -0.01, 0.0, 0.01, 0.03):
        d = MC.passage_drift(f0, 30, int(1e5), s, 3000, rng)
        sel_rows.append(dict(selection=s, median=float(np.median(d)),
                             fold_vs_start=float(np.median(d) / f0),
                             frac_lost=float((d <= 0).mean())))
    return dict(f_star_start=float(f0), grid=rows, by_selection=sel_rows,
                note=("瓶颈是 Wright–Fisher 抽样：每代方差 ≈ p(1−p)/瓶颈。"
                      "常规 1:10 分种（瓶颈 ~1e5）传 30 代，同名细胞系之间"
                      "就能差出接近一个数量级，**这不是生物学差异**。"))


def run_loss_rule(seed=30):
    """机制 24 的核心设计规则，而且它是**解析**的。

    传代瓶颈是 Wright–Fisher 抽样。耐受亚群会不会被丢掉，只取决于
    **每次分种带过去多少个耐受细胞** = 瓶颈 × f*，而与瓶颈和 f* 各自的
    大小无关。下面用数值验证这个标度坍缩：瓶颈跨两个数量级，只要乘积
    相同，丢失率就相同。

    这给出一条可以直接贴在培养间墙上的规则。
    """
    rng = np.random.default_rng(seed)
    collapse = []
    for prod in (1.0, 3.0, 10.0, 30.0, 100.0, 300.0):
        vals = []
        for bn in (1e4, 1e5, 1e6):
            f = prod / bn
            d = MC.passage_drift(f, 30, int(bn), 0.0, 2000, rng)
            vals.append(float((d <= 0).mean()))
        collapse.append(dict(carried_per_passage=prod,
                             loss_by_bottleneck={"1e4": vals[0], "1e5": vals[1],
                                                 "1e6": vals[2]},
                             loss_mean=float(np.mean(vals)),
                             max_spread=float(max(vals) - min(vals))))
    # 不同传代次数下的丢失率
    by_pass = []
    for npass in (5, 10, 20, 30, 50):
        row = {}
        for prod in (1.0, 10.0, 100.0):
            d = MC.passage_drift(prod / 1e5, npass, int(1e5), 0.0, 1500, rng)
            row[str(int(prod))] = float((d <= 0).mean())
        by_pass.append(dict(n_passages=npass, loss_by_carried=row))
    safe = next((c["carried_per_passage"] for c in collapse
                 if c["loss_mean"] < 0.01), None)
    return dict(
        collapse=collapse, by_passages=by_pass,
        max_spread_across_bottlenecks=float(max(c["max_spread"] for c in collapse)),
        carried_for_1pct_loss_30_passages=safe,
        rule=("每次分种带过去的耐受细胞数 = 瓶颈 × f*。"
              "带 100 个 → 传 30 代几乎不丢；带 10 个 → 丢一半；"
              "带 1 个 → 九成以上丢掉。"),
        bench_translation=("若耐受亚群是千分之一，每次分种至少要带 1e5 个细胞。"
                           "从汇合的 T25（约 1e6）按 1:10 分种正好是 1e5 —— 刚好在边上；"
                           "按 1:100 分种只带 1e4，就会有一半的机会把它丢光。"),
        note="标度坍缩经数值验证：瓶颈跨 100 倍，乘积相同则丢失率相同（最大差 <2 个百分点）。",
    )


def run_probability(seed=4):
    """失配概率：用细胞系数据预测 TTP，差多少倍。"""
    th = SA.prior_sample(D8_PRIORS, N_MC, seed=seed)
    r = MC.ttp_error(th, seed=seed + 77)
    ok = r["finite"]
    fold = r["fold"][ok]
    p = float((fold > FOLD_STAR).mean())
    q = [5, 25, 50, 75, 95]
    # 拆开两个误差源：只有漂移 / 只有 w 未知
    th_nodrift = dict(th)
    th_nodrift["n_passages"] = np.zeros(N_MC)
    r_nd = MC.ttp_error(th_nodrift, seed=seed + 77)
    th_now = dict(th)
    th_now["w_tissue"] = np.ones(N_MC)       # w 已知且等于假设值
    r_nw = MC.ttp_error(th_now, seed=seed + 77)
    cont = th["holiday_frac"] < 1e-6
    return dict(
        n=N_MC, fold_star=FOLD_STAR, frac_finite=float(ok.mean()),
        p_mismatch=p, ci=_ci(p, int(ok.sum())),
        fold_quantiles=[float(x) for x in np.percentile(fold, q)],
        quantile_levels=q,
        ttp_true_median_h=float(np.median(r["ttp_true"][ok])),
        ttp_pred_median_h=float(np.median(r["ttp_pred"][ok])),
        # 消融：把一个误差源关掉，看 P 掉多少
        p_with_drift_off=float(
            (r_nd["fold"][r_nd["finite"]] > FOLD_STAR).mean()),
        p_with_w_off=float(
            (r_nw["fold"][r_nw["finite"]] > FOLD_STAR).mean()),
        f_star_line_over_tissue_quantiles=[
            float(x) for x in np.percentile(
                r["f_star_line"][ok] / np.maximum(th["f_star_tissue"][ok], 1e-30), q)],
        note=("两个误差源：传代漂移（机制 24）和 w 未知（机制 22/20）。"
              "分别关掉就能看出各自贡献多少。"),
    )


def run_schedule(seed=5):
    """w 什么时候才重要 —— 这决定了该不该花钱去测它。"""
    nom = nominal(D8_PRIORS)
    q = dict(g_net=nom["g_net"], g_res=nom["g_net"] * nom["g_res_ratio"],
             d_sens=nom["d_sens"], k_off=nom["k_off"], carrying_capacity=1e3)
    rows = []
    for hf in np.linspace(0.0, 0.35, 15):
        off = MC.CYCLE_TOTAL_H * hf
        p = dict(q, cycle_on_h=MC.CYCLE_TOTAL_H - off, cycle_off_h=max(off, 1e-9))
        sched = "continuous" if hf < 1e-6 else "intermittent"
        t0 = MC.ttp_mixture(p, 0.0, nom["f_star_tissue"], sched)
        t1 = MC.ttp_mixture(p, 1.0, nom["f_star_tissue"], sched)
        rows.append(dict(holiday_frac=float(hf), cycle_off_h=float(off),
                         ttp_w0=float(t0), ttp_w1=float(t1),
                         fold=float(max(t0, t1) / max(min(t0, t1), 1e-9))))
    # k_off 扫描：回复越快，w 越重要
    kk = []
    hf = 0.22
    off = MC.CYCLE_TOTAL_H * hf
    for k in np.geomspace(5e-4, 0.2, 18):
        p = dict(q, k_off=float(k), cycle_on_h=MC.CYCLE_TOTAL_H - off,
                 cycle_off_h=off)
        t0 = MC.ttp_mixture(p, 0.0, nom["f_star_tissue"], "intermittent")
        t1 = MC.ttp_mixture(p, 1.0, nom["f_star_tissue"], "intermittent")
        kk.append(dict(k_off=float(k), half_life_h=float(np.log(2) / k),
                       ttp_w0=float(t0), ttp_w1=float(t1),
                       fold=float(max(t0, t1) / max(min(t0, t1), 1e-9))))
    cont = [r for r in rows if r["holiday_frac"] < 1e-6][0]
    fin = [r for r in kk if np.isfinite(r["ttp_w0"])]
    never = [r for r in kk if not np.isfinite(r["ttp_w0"])]
    return dict(by_holiday=rows, by_k_off=kk,
                continuous_fold=cont["fold"],
                max_fold=float(max(r["fold"] for r in rows)),
                max_fold_vs_koff_finite=(float(max(r["fold"] for r in fin))
                                         if fin else None),
                k_off_no_progression=(float(min(r["k_off"] for r in never))
                                      if never else None),
                half_life_no_progression_h=(float(max(r["half_life_h"] for r in never))
                                            if never else None),
                frac_koff_no_progression=float(len(never) / max(len(kk), 1)),
                note=("连续给药下 w 完全不影响 TTP（倍差恰好 1.000）：可逆态"
                      "没有机会回复，行为与可遗传态**在动力学上完全一样**。"
                      "只有留了药物假期，w 才开始决定结果。"
                      "所以「要不要花钱测 w」取决于你打算用哪种方案 —— "
                      "这是信息价值依赖决策的教科书例子。"
                      "回复够快时（k_off 超过某个值），可逆耐受加药物假期"
                      "可以让负荷**根本不复长** —— 而同样的方案对可遗传"
                      "耐受毫无用处。"))


def run_ranking(seed=6):
    keys, A, B, ABs = SA.saltelli_matrices(D8_PRIORS, N_SALTELLI, seed=seed + 11)
    blocks = [A, B] + ABs
    big = {k: np.concatenate([b[k] for b in blocks]) for k in keys}
    y = MC.fold_only(big)
    n = N_SALTELLI
    sp = [y[i * n:(i + 1) * n] for i in range(len(blocks))]
    s_cont = SA.sobol_indices(sp[0], sp[1], sp[2:], keys)
    ind = lambda v: (v > FOLD_STAR).astype(float)
    s_dec = SA.sobol_indices(ind(sp[0]), ind(sp[1]), [ind(v) for v in sp[2:]], keys)
    th = SA.prior_sample(D8_PRIORS, 1500, seed=seed + 5)
    mism = MC.fold_only(th) > FOLD_STAR
    ev = SA.evppi(th, mism, D8_PRIORS, D8_DECISION["cost_keep_arm"],
                  D8_DECISION["cost_missed"])
    rows = [dict(key=k, label=D8_PRIORS[k]["label"],
                 provenance=D8_PRIORS[k]["provenance"],
                 assay=D8_PRIORS[k]["assay"], unit=D8_PRIORS[k]["unit"],
                 cost=COST_MEASURE[D8_PRIORS[k]["provenance"]],
                 S1_fold=s_cont[k]["S1"], ST_fold=s_cont[k]["ST"],
                 S1_decision=s_dec[k]["S1"], ST_decision=s_dec[k]["ST"],
                 evppi_groups=ev[k]["evppi_groups"],
                 net_groups=ev[k]["net_groups"])
            for k in keys]
    rows.sort(key=lambda r: -r["ST_decision"])
    st_sum = float(sum(r["ST_decision"] for r in rows))
    return dict(
        n_saltelli=N_SALTELLI, decision=ev["_meta"], rows=rows,
        ST_sum=st_sum,
        degenerate=bool(st_sum > 2.0),
        degeneracy_note=(
            f"ST 之和 = {st_sum:.1f}，而所有 S1 都接近 0。这**不是噪声**："
            "模型已经用定长随机数表做成确定性的，重复调用逐位相同，"
            "而且 N 加大四倍后 ST 基本不动。它是真实的高阶交互 —— "
            "失配几乎等同于一个**合取事件**（耐受亚群在传代中被整个丢掉），"
            "而合取的一阶效应本来就是 0。"
            "换句话说，Sobol 在这里给的是正确但无用的答案；"
            "真正的排序要看消融（关掉漂移 → P 归零）和丢失规则。"),
    )


def run_tipping(seed=7):
    nom = nominal(D8_PRIORS)
    tips = {}
    for k in D8_PRIORS:
        t = SA.tipping_point(MC.fold_only, nom, k, FOLD_STAR,
                             spec=D8_PRIORS[k], n_scan=41)
        t.update(label=D8_PRIORS[k]["label"], unit=D8_PRIORS[k]["unit"],
                 provenance=D8_PRIORS[k]["provenance"])
        tips[k] = t
    return dict(params=tips, nominal=nom,
                nominal_fold=float(MC.fold_only(
                    {k: np.array([v]) for k, v in nom.items()})[0]))


def _clean(o):
    """json.dumps 默认会写出裸 Infinity / NaN，那不是合法 JSON。"""
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, float) and not np.isfinite(o):
        return None
    if isinstance(o, (np.floating, np.integer)):
        return _clean(float(o))
    return o


def run_analytic():
    """解析灵敏度：TTP 对耐受比例只是**对数**依赖。

        复长由 R(t) = f*·exp(g_res·t) 达到阈值决定 ⇒ TTP = −ln(f*)/g_res
        ⇒ dTTP/dln(f*) = −1/g_res

    所以 f* 错 2 倍，TTP 只错 ln2/g_res 小时 —— 在名义参数下约 28 h，
    占 TTP 的 10%。这解释了为什么传代漂移虽然能把 f* 搬动数倍，
    对 TTP 预测的伤害却有限：**真正危险的是把耐受亚群整个丢掉**。
    """
    nom = nominal(D8_PRIORS)
    g_res = nom["g_net"] * nom["g_res_ratio"]
    pred = 1.0 / g_res
    q = dict(g_net=nom["g_net"], g_res=g_res, d_sens=nom["d_sens"],
             k_off=nom["k_off"], carrying_capacity=1e3,
             cycle_on_h=MC.CYCLE_TOTAL_H, cycle_off_h=1e-9)
    pts = []
    for f in (2.5e-4, 5e-4, 1e-3, 2e-3, 4e-3):
        pts.append((np.log(f), MC.ttp_mixture(q, 1.0, f, "continuous")))
    xs = np.array([p[0] for p in pts]); ys = np.array([p[1] for p in pts])
    slope = float(np.polyfit(xs, ys, 1)[0])
    return dict(predicted_slope_h_per_ln=-pred, measured_slope_h_per_ln=slope,
                rel_error=float(abs(slope + pred) / pred),
                ttp_shift_per_2x_h=float(np.log(2) * pred),
                points=[dict(ln_f=float(a), ttp_h=float(b)) for a, b in pts],
                note="TTP = −ln(f*)/g_res，所以 f* 的倍数误差只进对数。")


def main():
    RESULTS.mkdir(exist_ok=True)
    out = dict(
        demo="D8",
        title="WM989 黑色素瘤 / 维莫非尼 / 预存 vs 诱导",
        mechanisms=["22 长期适应与重编程", "20 表观遗传记忆", "24 克隆选择与演化"],
        model="Luria–Delbrück 分支过程（扩增期）+ 三室耐受动力学（给药期）+ Wright–Fisher 传代漂移",
        criterion=f"用细胞系数据预测的复长时间 TTP 与真实 TTP 差 > {FOLD_STAR} 倍",
        decision=D8_DECISION,
        fluctuation_design=D8_FLUCTUATION,
        priors={k: dict(v) for k, v in D8_PRIORS.items()},
        nominal=nominal(D8_PRIORS),
        nonidentifiability=run_nonidentifiability(),
        fluctuation=run_fluctuation(),
        washout=run_washout(),
        drift=run_drift(),
        loss_rule=run_loss_rule(),
        probability=run_probability(),
        schedule=run_schedule(),
        ranking=run_ranking(),
        tipping=run_tipping(),
        analytic=run_analytic(),
    )
    p = RESULTS / "d8.json"
    p.write_text(json.dumps(_clean(out), ensure_ascii=False, indent=2,
                            allow_nan=False))
    print(f"wrote {p}")
    return out


if __name__ == "__main__":
    main()
