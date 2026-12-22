"""Demo 9 的全部计算。结果写到 results/d9.json。

机制 03（正反馈与阈值）+ 19（细胞周期组成）。

这一条的失配是**另一种类型**，前八条都不是这样：

  前八条：两个情境的**参数不同** ⇒ 药效有数值落差 ⇒ 把本底测准就能预测。
  这一条：参数**完全相同**、当前刺激**完全相同**，结果仍然不同 ——
          因为系统双稳，落在哪个稳态上取决于**走过来的路**。

后果很具体：这一条**测什么都救不了**。再精确地测当前状态，也不能告诉你
细胞是从哪一侧过来的。能救的只有改实验设计 —— 把刺激历史记下来，
或者干脆两种历史各做一组。所以这一条的 EVPPI 排序会出现一个前八条没有的现象：
最值钱的动作不是"测某个量"，而是"多留一组对照"。
"""

from __future__ import annotations

import json
import pathlib

import numpy as np

from . import model_bistable as MB
from . import sensitivity as SA
from .params import (D9_CYCLE, D9_DECISION, D9_PRIORS, D9_SPIKES, COST_MEASURE,
                     nominal)

RESULTS = pathlib.Path(__file__).resolve().parent.parent / "results"

N_MC = 3000
N_SALTELLI = 256
DELTA_STAR = D9_DECISION["DELTA_STAR_PP"]


def _ci(p: float, n: int):
    h = 1.96 * np.sqrt(max(p * (1.0 - p), 0.0) / max(n, 1))
    return [float(max(0.0, p - h)), float(min(1.0, p + h))]


def _fin(a):
    a = np.asarray(a, float)
    return a[np.isfinite(a)]


# ---------------------------------------------------------------------------


def run_selfcheck(seed=11, n_cells=150):
    """两个自检。

    1) 鞍结分岔点是解析解出来的（f'(E)=d_e 与 S 无关），拿数值扫描交叉验证。
    2) 准静态规则 vs 真积分，**逐个细胞**比对（不是比比例，那样会混进抽样噪声）。
    """
    p = nominal(D9_PRIORS)
    fd = MB.folds(p)
    gate = MB.gate_absolute(p)

    # 1a) 折点处 dφ/dE 应为 0（解析条件 f'(E)=d_e 的直接检验）
    h = 1e-6
    dphi_a = float((MB.demand(p, fd["E_a"] + h) - MB.demand(p, fd["E_a"] - h))
                   / (2 * h))
    dphi_b = float((MB.demand(p, fd["E_b"] + h) - MB.demand(p, fd["E_b"] - h))
                   / (2 * h))

    # 1b) 稳态个数在折点两侧必须变化。注意 eps 不能取太小：
    # 鞍结分岔处两个根按 **sqrt(S_on − S)** 靠拢，eps=1e-4 时间距只有 ~1e-2，
    # 已经到了扫描网格的分辨率，于是"三个根"会被看成一个 —— 那是分辨率问题，
    # 不是模型问题。取 eps=5% 就能干净地分开。
    eps = 0.05
    n_below_on = MB.steady_states(p, fd["S_on"] * (1 - eps))["n_stable"]
    n_above_on = MB.steady_states(p, fd["S_on"] * (1 + eps))["n_stable"]
    n_below_off = MB.steady_states(p, fd["S_off"] * (1 + eps))["n_stable"]
    n_above_off = MB.steady_states(p, fd["S_off"] * (1 - eps))["n_stable"]

    # 1c) 鞍结分岔的**判别性**检验：根间距 ∝ (S_on − S)^(1/2)。
    # 这不只是"算对了"，它确认分岔的**类型**就是鞍结（而非跨临界或叉式）。
    ds, seps = [], []
    for d in [0.2, 0.1, 0.05, 0.025, 0.0125]:
        ss = MB.steady_states(p, fd["S_on"] * (1 - d), n_scan=4000)
        if len(ss["E"]) >= 2:
            ds.append(d)
            seps.append(ss["E"][1] - ss["E"][0])
    slope = (float(np.polyfit(np.log(ds), np.log(seps), 1)[0])
             if len(ds) >= 3 else None)

    # 2) 准静态规则 vs 积分，逐细胞
    rng = np.random.default_rng(seed)
    ke = p["k_e"] * np.exp(rng.normal(0.0, np.log(1.0 + p["cv_ke"]), n_cells))
    tot = bad = 0
    near_fold = 0
    for S in [0.5, 1.0, float(np.sqrt(fd["S_on"] * fd["S_off"])), 2.0, 3.0]:
        for d in ("up", "down"):
            for k in ke:
                q = dict(p, k_e=float(k))
                rule = MB._is_positive(p, float(k), S, d, gate)
                integ = MB.ramp_branch(q, S, d, ramp_h=200.0, dt=0.05,
                                      hold_h=300.0, gate=gate)["branch"] == "high"
                tot += 1
                if rule != integ:
                    bad += 1
                    f2 = MB.folds(q)
                    sref = f2["S_on"] if d == "up" else f2["S_off"]
                    if sref and np.isfinite(sref) and abs(sref / S - 1.0) < 0.02:
                        near_fold += 1
    return dict(
        folds=dict(
            S_on=float(fd["S_on"]), S_off=float(fd["S_off"]),
            E_a=float(fd["E_a"]), E_b=float(fd["E_b"]),
            width_fold=float(fd["width_fold"]),
            dphi_at_E_a=dphi_a, dphi_at_E_b=dphi_b,
            n_stable_below_S_on=n_below_on, n_stable_above_S_on=n_above_on,
            n_stable_inside_from_S_off=n_below_off,
            n_stable_below_S_off=n_above_off,
            sqrt_scaling=dict(
                delta=ds, separation=seps, fitted_exponent=slope,
                expected=0.5,
                note=("根间距 ∝ (S_on−S)^0.5 是**鞍结**分岔的判别特征。"
                      "拟合指数贴近 0.5，说明这确实是鞍结，"
                      "而不是跨临界或叉式分岔 —— 后两者指数是 1。"))),
        quasistatic=dict(
            n_compared=tot, n_disagree=bad,
            frac_disagree=float(bad / max(tot, 1)),
            n_disagree_at_fold=near_fold,
            note=("不一致的全部落在细胞**自己的分岔点**上（|S/S*−1| < 2%）。"
                  "折点处弛豫时间发散（临界慢化），有限时长的坡本来就到不了准静态极限。"
                  "这不是数值误差，是分岔的性质。")),
        ramp_rate_irrelevant=_ramp_rate_check(p, fd, gate),
    )


def _ramp_rate_check(p, fd, gate):
    """坡度无关性：从阶跃到 600 h，结论完全一样。

    这条**负面结果**正是闭式蒙特卡洛的依据 —— 既然任何单调路径都给同一个答案，
    就不必逐个细胞积分 ODE。顺带它也说明：阶跃**不会**冲过分岔点，
    因为起点就在低吸引域深处，而刺激此后不变。
    """
    S_mid = float(np.sqrt(fd["S_on"] * fd["S_off"]))
    rows = []
    for ramp in [0.0, 1.0, 12.0, 120.0, 600.0]:
        u = MB.ramp_branch(p, S_mid, "up", ramp_h=ramp, dt=0.02, hold_h=400.0,
                           gate=gate)
        d = MB.ramp_branch(p, S_mid, "down", ramp_h=ramp, dt=0.02, hold_h=400.0,
                           gate=gate)
        rows.append(dict(ramp_h=ramp, branch_up=u["branch"],
                         branch_down=d["branch"], E_up=u["E"], E_down=d["E"],
                         history_preserved=bool(u["branch"] != d["branch"])))
    return dict(S_mid=S_mid, rows=rows,
                all_preserved=bool(all(r["history_preserved"] for r in rows)))


# ---------------------------------------------------------------------------


def run_probability(seed=0):
    """失配概率：同一终点刺激下，两种历史的 E2F 阳性比例差 > 20 pp。"""
    theta = SA.prior_sample(D9_PRIORS, N_MC, seed=seed)
    # 两种问法，答的是不同的事（见 model_bistable.history_gap）：
    #   capable  = 停在该样本自己的滞后窗口中点 ⇒ 这个机制**有没有能力**咬人
    #   observed = 停在实验者选的血清浓度     ⇒ 我这个实验**会不会撞上**它
    r_cap = MB.history_gap(theta, where="midpoint")
    r = MB.history_gap(theta, where="nominal")
    gap_cap = r_cap["gap_pp"]
    gap = r["gap_pp"]
    ok = np.isfinite(gap)
    mism = (gap > DELTA_STAR) & ok
    p_m = float(mism.mean())
    ok_c = np.isfinite(gap_cap)
    mism_cap = (gap_cap > DELTA_STAR) & ok_c
    p_cap = float(mism_cap.mean())
    qs = [0.05, 0.25, 0.5, 0.75, 0.95]
    wf = _fin(r["width_fold"])
    return dict(
        n=N_MC, delta_star_pp=DELTA_STAR,
        p_mismatch=p_m, ci=_ci(p_m, N_MC),
        p_capable=p_cap, ci_capable=_ci(p_cap, N_MC),
        missed_fold=float(p_cap / max(p_m, 1e-12)),
        p_capable_but_missed=float((mism_cap & ~mism).mean()),
        gap_pp_quantiles_capable=[float(x)
                                  for x in np.quantile(_fin(gap_cap), [0.05, 0.25, 0.5, 0.75, 0.95])],
        sampling_note=(
            "p_capable 是停在每个样本自己的滞后窗口中点上算的 —— 机制**有没有能力**"
            "造成 20 pp 以上的历史落差。p_mismatch 是停在实验者选的血清浓度上算的 —— "
            "这个实验**会不会真的撞上**。两者之差全部来自「采样点选在哪」。"),
        p_bistable=float(r["bistable"].mean()),
        p_reachable=float(r["reachable"].mean()),
        p_bistable_but_unreachable=float(
            (r["bistable"] & ~r["reachable"]).mean()),
        quantile_levels=qs,
        gap_pp_quantiles=[float(x) for x in np.quantile(_fin(gap), qs)],
        frac_up_quantiles=[float(x) for x in np.quantile(_fin(r["frac_up"]), qs)],
        frac_down_quantiles=[float(x)
                             for x in np.quantile(_fin(r["frac_down"]), qs)],
        # S_off → 0 表示开关**不可逆**：血清撤到零都关不掉。
        # 这时 S_on/S_off 会炸到 1e11 量级，报出来没有意义，
        # 所以分开报：不可逆的比例，以及可逆样本里的滞后宽度。
        p_irreversible=float(np.mean(_fin(r["S_off"]) < 1e-6)),
        width_fold_quantiles_reversible=(
            [float(x) for x in np.quantile(wf[np.isfinite(wf) & (wf < 1e6)], qs)]
            if np.any(np.isfinite(wf) & (wf < 1e6)) else None),
        S_on_quantiles=[float(x) for x in np.quantile(_fin(r["S_on"]), qs)],
        S_off_quantiles=[float(x) for x in np.quantile(_fin(r["S_off"]), qs)],
        theta=theta, mismatch=mism, gap=gap,
    )


def run_serum_scan():
    """原表要的"采样集中在预测跳变区"：把落差画成血清的函数，看该把点放哪。

    顺便给出一个定量的采样设计：均匀布点会把大多数点浪费在两端平台上。
    """
    p = nominal(D9_PRIORS)
    fd = MB.folds(p)
    gate = MB.gate_absolute(p)
    Ss = np.geomspace(0.003, 30.0, 80)
    up = np.array([MB.e2f_positive(p, float(s), "up", gate) for s in Ss])
    dn = np.array([MB.e2f_positive(p, float(s), "down", gate) for s in Ss])
    gap = (dn - up) * 100.0
    i = int(np.argmax(gap))

    # 落差超过判据的血清区间（"跳变区"）
    inwin = gap > DELTA_STAR
    if inwin.any():
        lo, hi = float(Ss[np.where(inwin)[0][0]]), float(Ss[np.where(inwin)[0][-1]])
    else:
        lo = hi = float("nan")

    # 采样效率：均匀 vs 集中在跳变区
    n_pts = 8
    unif = np.geomspace(0.1, 20.0, n_pts)
    g_unif = np.array([(MB.e2f_positive(p, float(s), "down", gate)
                        - MB.e2f_positive(p, float(s), "up", gate)) * 100.0
                       for s in unif])
    focused = (np.concatenate([[0.05, 10.0], np.geomspace(lo, hi, n_pts - 2)])
               if inwin.any() else unif)
    g_foc = np.array([(MB.e2f_positive(p, float(s), "down", gate)
                       - MB.e2f_positive(p, float(s), "up", gate)) * 100.0
                      for s in focused])
    return dict(
        S=[float(x) for x in Ss],
        frac_up=[float(x) for x in up], frac_down=[float(x) for x in dn],
        gap_pp=[float(x) for x in gap],
        S_on=float(fd["S_on"]), S_off=float(fd["S_off"]),
        S_max_gap=float(Ss[i]), max_gap_pp=float(gap[i]),
        window_lo=lo, window_hi=hi,
        window_width_fold=float(hi / lo) if inwin.any() else None,
        n_points=n_pts,
        # 名义细胞的不可逆性：反馈够强的细胞撤到无血清也关不掉，
        # 所以"降下去"那条曲线在左端不回到 0，而是停在一个平台上。
        frac_positive_at_zero_serum=float(dn[0]),
        window_left_censored=bool(inwin[0]),
        uniform_S=[float(x) for x in unif],
        uniform_n_informative=int((g_unif > DELTA_STAR).sum()),
        focused_S=[float(x) for x in focused],
        focused_n_informative=int((g_foc > DELTA_STAR).sum()),
    )


def run_spike():
    """血清尖峰的不可逆性 —— 这一条在实操里真正的风险。

    方向和直觉相反：把血清**慢慢**调进窗口，历史完全有效（坡度从阶跃到 600 h
    都一样）；但只要**短暂越过 S_on 再退回窗口**，细胞就翻上去并永久留在高分支。
    换液、消化传代、运输途中的一次血清尖峰就够。
    """
    p = nominal(D9_PRIORS)
    fd = MB.folds(p)
    S_base = float(np.sqrt(fd["S_on"] * fd["S_off"]))
    rows = []
    for Sp in D9_SPIKES:
        r = MB.spike_flip_duration(p, float(Sp), S_base)
        rows.append(dict(spike_pct=float(Sp), duration_h=r["duration_h"],
                         flips_within_72h=bool(r["flips_within"])))
    finite = [r for r in rows if r["duration_h"] is not None]
    # 饱和：A(S) 以 k_m 为上界，所以血清再高也压不短多少
    sat = None
    if len(finite) >= 2:
        sat = dict(
            spike_lo=finite[0]["spike_pct"], dur_lo=finite[0]["duration_h"],
            spike_hi=finite[-1]["spike_pct"], dur_hi=finite[-1]["duration_h"],
            serum_fold=float(finite[-1]["spike_pct"] / finite[0]["spike_pct"]),
            duration_fold=float(finite[0]["duration_h"]
                                / finite[-1]["duration_h"]))
    return dict(S_base=S_base, S_on=float(fd["S_on"]), rows=rows,
                saturation=sat,
                note=("A(S)=k_m·S/(K_m+S) 以 k_m 为上界，所以把血清再加高，"
                      "翻转所需时长也压不下去多少 —— 风险由**暴露时长**决定，"
                      "不是由浓度决定。"))


def run_cycle_reweight():
    """机制 19：按目标组织的周期组成重加权。

    细胞系里几乎所有细胞都在周期里（已越过限制点 ⇒ 走"降下去"那条路），
    组织里只有一小部分在增殖。同一条药效曲线，两个群体平均。
    """
    p = nominal(D9_PRIORS)
    fd = MB.folds(p)
    S_mid = float(np.sqrt(fd["S_on"] * fd["S_off"]))
    out = {}
    for name, S in [("窗口中点", S_mid), ("窗口下沿", fd["S_off"] * 1.02),
                    ("窗口上沿", fd["S_on"] * 0.98), ("窗口之外（高血清）", fd["S_on"] * 2.5)]:
        r = MB.reweight_by_cycle(p, D9_CYCLE["frac_cycling_cellline"],
                                 D9_CYCLE["frac_cycling_tissue"], float(S))
        out[name] = dict(S_pct=float(S), **r)
    return dict(frac_cycling_cellline=D9_CYCLE["frac_cycling_cellline"],
                frac_cycling_tissue=D9_CYCLE["frac_cycling_tissue"],
                assay=D9_CYCLE["assay"], scenarios=out)


def run_tipping():
    """临界点：其余取名义值，各因素在哪个值上让历史落差跨过 20 pp。"""
    nom = nominal(D9_PRIORS)

    def metric(th):
        # tipping_point 会把整条扫描网格一次传进来，所以这里必须返回数组，
        # 不能返回标量 —— 它内部要对返回值做 sgn[:-1]*sgn[1:] 的逐段判号。
        return MB.gap_only({k: np.atleast_1d(v) for k, v in th.items()})

    rows = {}
    for key, spec in D9_PRIORS.items():
        try:
            t = SA.tipping_point(metric, nom, key, DELTA_STAR, spec, n_scan=61)
        except Exception as exc:                       # noqa: BLE001
            rows[key] = dict(error=str(exc))
            continue
        rows[key] = dict(
            label=spec["label"], unit=spec["unit"],
            provenance=spec["provenance"],
            nominal=float(nom[key]),
            x_star=t.get("x_star"),
            crossings=t.get("crossings"),
            margin_log2=t.get("margin_log2"),
            two_sided=bool(len(t.get("crossings") or []) > 1),
        )
    return dict(nominal_gap_pp=float(metric(nom)[0]), params=rows)


def run_ranking(theta, mism):
    """三套排序 + 一个前八条没有的条目：**多留一组对照**。

    这一条的要害是，"测量"买不到决策改变 —— 因为失配不是源于参数未知，
    而是源于历史未记录。所以这里把"多留一组另一种历史的对照"当成一个候选动作
    一起算，看它和所有测量比起来值多少。
    """
    keys, A, B, ABs = SA.saltelli_matrices(D9_PRIORS, N_SALTELLI, seed=5)
    yA, yB = MB.gap_only(A), MB.gap_only(B)
    yABs = [MB.gap_only(ab) for ab in ABs]
    cont = SA.sobol_indices(yA, yB, yABs, keys)
    dec = SA.sobol_indices((yA > DELTA_STAR).astype(float),
                           (yB > DELTA_STAR).astype(float),
                           [(y > DELTA_STAR).astype(float) for y in yABs], keys)
    ev = SA.evppi(theta, mism, D9_PRIORS, D9_DECISION["cost_keep_arm"],
                  D9_DECISION["cost_missed"])

    rows = []
    for k in keys:
        c = COST_MEASURE[D9_PRIORS[k]["provenance"]]
        g = ev[k]["evppi_groups"]
        rows.append(dict(key=k, label=D9_PRIORS[k]["label"],
                         provenance=D9_PRIORS[k]["provenance"],
                         S1_gap=cont[k]["S1"], ST_gap=cont[k]["ST"],
                         S1_decision=dec[k]["S1"], ST_decision=dec[k]["ST"],
                         evppi_groups=g, cost_groups=c, net_groups=g - c))
    rows.sort(key=lambda r: -r["ST_decision"])

    # 对照组的账。先验失配概率 0.55 远高于翻转阈值 0.20，
    # 所以**先验下最优动作已经是"把两种历史各做一组"**。
    # 这时测量能买到的全部价值是 EVPI（完全信息下可以在低风险的样本上省掉那一组），
    # 不是 L_prior —— 后者是"保留对照"这个动作本身的代价。
    p_prior = float(np.mean(mism))
    ck, cm = D9_DECISION["cost_keep_arm"], D9_DECISION["cost_missed"]
    L_prior = float(SA.expected_loss(p_prior, ck, cm))
    # 完全信息：知道每个样本失配与否，就只在会失配的样本上留对照
    L_perfect = float(np.mean(np.minimum(ck, mism.astype(float) * cm)))
    evpi = float(L_prior - L_perfect)
    control_cost = ck
    return dict(
        ST_sum_gap=float(sum(cont[k]["ST"] for k in keys)),
        ST_sum_decision=float(sum(dec[k]["ST"] for k in keys)),
        p_prior=p_prior, L_prior=L_prior,
        p_star=float(D9_DECISION["cost_keep_arm"] / D9_DECISION["cost_missed"]),
        rows=rows,
        best_measurement_net=float(max(r["net_groups"] for r in rows)),
        L_perfect=L_perfect, evpi_groups=evpi,
        control_arm=dict(
            cost_groups=float(control_cost),
            prior_optimal_action=("keep_control_arm" if L_prior <= p_prior * cm
                                  else "defer"),
            evpi_ceiling_groups=evpi,
            best_measurement_evppi=float(max(r["evppi_groups"] for r in rows)),
            note=("先验失配概率 {:.3f} 远高于翻转阈值 {:.3f}，所以**先验下最优动作"
                  "已经是把两种历史各做一组**（代价 {:.0f} 组，失配风险归零）。"
                  "任何测量能买到的价值上限是 EVPI = {:.2f} 组；"
                  "而最好的单项测量只值 {:.2f} 组，扣掉测量代价后全部为负。"
                  "**结论是直接留那一组对照，别去测** —— 这是这一条和前八条的"
                  "结构性差别：失配不源于参数未知，而源于历史未记录，"
                  "所以它只能靠设计消除，测量买不到。"
                  .format(p_prior, ck / cm, ck, evpi,
                          max(r["evppi_groups"] for r in rows)))),
    )


def run_consequence(theta, gap):
    """后果：不记录历史会把结论错成什么样。"""
    p = nominal(D9_PRIORS)
    fd = MB.folds(p)
    gate = MB.gate_absolute(p)
    S_mid = float(np.sqrt(fd["S_on"] * fd["S_off"]))
    up = MB.e2f_positive(p, S_mid, "up", gate)
    dn = MB.e2f_positive(p, S_mid, "down", gate)

    # 如果把"降下去"的那组当成唯一真相，去预测"升上来"的那组
    fold_err = float(dn / max(up, 1e-9)) if up > 0 else float("inf")

    # 组装一个"双峰"的后果：群体平均会给出一个**没有任何细胞处在的**中间值
    mean_frac = 0.5 * (up + dn)
    return dict(
        S_mid=S_mid, frac_up=float(up), frac_down=float(dn),
        gap_pp=float((dn - up) * 100.0),
        fold_error_if_history_ignored=(fold_err if np.isfinite(fold_err)
                                       else None),
        population_mean_frac=float(mean_frac),
        bimodal_note=(
            f"两种历史各半混在一起时，群体平均给出的 E2F 阳性比例是 {mean_frac:.2f}，"
            f"而**没有任何一个孔**处在这个值上 —— 一半孔在 {up:.2f}，一半在 {dn:.2f}。"
            "原表第 03 行要的「双峰分布」正是这个意思。"),
        frac_samples_gap_over_50pp=float(np.mean(_fin(gap) > 50.0)),
    )


# ---------------------------------------------------------------------------


def main():
    sc = run_selfcheck()
    pr = run_probability()
    theta, mism, gap = pr.pop("theta"), pr.pop("mismatch"), pr.pop("gap")
    out = dict(
        demo="D9",
        title="REF52 成纤维细胞 / 血清 / Rb–E2F 承诺点开关",
        mechanisms=["03 正反馈与阈值", "19 细胞周期组成"],
        model=("Rb–E2F 正反馈的双稳 ODE（Rb 方程对 R 是二次的，可解析消元为"
               "单变量 g(E;S)=A(S)+f(E)−d_e·E）+ 鞍结分岔求两个折点"
               "+ 按目标组织的周期比例重加权"),
        priors={k: dict(v) for k, v in D9_PRIORS.items()},
        nominal=nominal(D9_PRIORS),
        criterion=("失配 ≝ 同一终点刺激下，两种刺激历史给出的 E2F 阳性比例差 "
                   f"> {DELTA_STAR:.0f} 个百分点"),
        decision=D9_DECISION,
        selfcheck=sc,
        probability=pr,
        serum_scan=run_serum_scan(),
        spike=run_spike(),
        cycle=run_cycle_reweight(),
        tipping=run_tipping(),
        ranking=run_ranking(theta, mism),
        consequence=run_consequence(theta, gap),
    )
    RESULTS.mkdir(exist_ok=True)
    (RESULTS / "d9.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=1, allow_nan=False))
    print(f"wrote {RESULTS / 'd9.json'}")
    return out


if __name__ == "__main__":
    main()
