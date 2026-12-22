"""D14 — 菌群–抗 PD-L1 关联的可迁移性（机制 27）。

原表把这一条判成「C 实验优先」而不是「B 机制模拟」，方法栏写的是
「按中心、饮食、合并用药和免疫状态分层，进行独立队列留出评估」。
所以这一条里没有 ODE，只有因果推断：混杂、E 值、设计效应、功效。

本脚本回答的那个问题和前十三条不同。前面问的是「这个机制会不会让
预测失效」；这里问的是「**这个关联本身站不站得住**，以及要多少数据
才分得清站得住和站不住」。答案多半是否定的 —— 这正是原表第 11 列
那句「不可据此为患者判定疗效或推导菌群干预」的定量版本。
"""

from __future__ import annotations

import json
import pathlib

import numpy as np

from . import model_cohort as MH
from . import sensitivity as SA
from .params import (COST_MEASURE, D14_DECISION, D14_DESIGN, D14_FIXED,
                     D14_PRIORS, nominal)

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "d14.json"

OR_POS = D14_DECISION["OR_POSITIVE"]
AGREE_STAR = D14_DECISION["AGREE_STAR"]
N_MC = 2500
N_SALTELLI = 96
N_REP = 1          # 每个参数抽样跑一个队列（抽样本身提供外层方差）


def _nom() -> dict:
    return dict(nominal(D14_PRIORS), **D14_FIXED)


def _rows(theta: dict, i: int) -> dict:
    p = dict(D14_FIXED)
    for k, v in theta.items():
        p[k] = float(np.atleast_1d(v)[i]) if np.ndim(v) else float(v)
    return p


def run_selfcheck() -> dict:
    p = _nom()
    return dict(
        null=MH.null_check(p, n_rep=600),
        confounding=MH.confounding_check(p, n_rep=600),
        icc=MH.deff_check(p, n_rep=400),
        note=("`_or` 早先参数顺序写反了，null_check 当场抓到："
              "零效应零混杂下合并 OR 本该是 1，却给出 0.21。"),
    )


def _one(p: dict, rng) -> dict:
    co = MH.simulate_cohort(p, rng)
    po = MH.pooled_or(co)
    so = MH.stratified_or(co)
    lo = MH.leave_one_center_out(co)
    per = MH.per_center_or(co)
    return dict(pooled_or=po, strat_or=so, agreement=lo["agreement"],
                n_reversed=lo["n_reversed"],
                frac_centers_reversed=float((per < 1.0).mean()),
                positive=bool(po > OR_POS),
                not_transferable=bool(lo["agreement"] <= AGREE_STAR),
                beta_true=p["beta_true"])


def run_probability(n: int = N_MC, seed: int = 14) -> dict:
    theta = SA.prior_sample(D14_PRIORS, n, seed=seed)
    rng = np.random.default_rng(seed + 1)
    po = np.empty(n); so = np.empty(n); ag = np.empty(n)
    pos = np.zeros(n, bool); bad = np.zeros(n, bool)
    bt = np.empty(n)
    for i in range(n):
        r = _one(_rows(theta, i), rng)
        po[i], so[i], ag[i] = r["pooled_or"], r["strat_or"], r["agreement"]
        pos[i], bad[i], bt[i] = r["positive"], r["not_transferable"], r["beta_true"]

    mism = pos & bad                       # 判为阳性 + 不可迁移
    pm = float(mism.mean())
    se = float(np.sqrt(pm * (1 - pm) / n))
    # 条件概率：在"合并分析判为阳性"的那些里，有多少其实不可迁移
    cond = float(bad[pos].mean()) if pos.any() else float("nan")
    # 在判为阳性的那些里，有多少真实效应其实几乎为零
    near_null = float((np.abs(bt[pos]) < 0.1).mean()) if pos.any() else float("nan")
    return dict(
        n_mc=n, or_positive=OR_POS, agree_star=AGREE_STAR,
        p_mismatch=pm, ci=[pm - 1.96 * se, pm + 1.96 * se],
        p_pooled_positive=float(pos.mean()),
        p_not_transferable=float(bad.mean()),
        p_not_transferable_given_positive=cond,
        p_near_null_given_positive=near_null,
        pooled_or_quantiles=[float(np.quantile(po, q))
                             for q in (0.05, 0.25, 0.5, 0.75, 0.95)],
        strat_or_quantiles=[float(np.quantile(so, q))
                            for q in (0.05, 0.25, 0.5, 0.75, 0.95)],
        agreement_quantiles=[float(np.quantile(ag, q))
                             for q in (0.05, 0.25, 0.5, 0.75, 0.95)],
        or_hist=np.histogram(np.clip(np.log(po), -2, 3), bins=40,
                             range=(-2, 3))[0].tolist(),
        theta=theta, mismatch=mism)


def run_null_slice() -> dict:
    """真实效应**恰好为零**时会发生什么 —— 这一条最该带走的一张表。"""
    p = dict(_nom(), beta_true=0.0)
    rng = np.random.default_rng(99)
    po, so, ag, rev = [], [], [], []
    for _ in range(1500):
        r = _one(p, rng)
        po.append(r["pooled_or"]); so.append(r["strat_or"])
        ag.append(r["agreement"]); rev.append(r["n_reversed"])
    po, so, ag = np.array(po), np.array(so), np.array(ag)
    return dict(
        beta_true=0.0,
        pooled_or_median=float(np.median(po)),
        pooled_or_q=[float(np.quantile(po, q)) for q in (0.05, 0.5, 0.95)],
        strat_or_median=float(np.median(so)),
        strat_or_q=[float(np.quantile(so, q)) for q in (0.05, 0.5, 0.95)],
        p_pooled_calls_positive=float((po > OR_POS).mean()),
        p_strat_calls_positive=float((so > OR_POS).mean()),
        agreement_mean=float(ag.mean()),
        mean_centers_reversed=float(np.mean(rev)),
        K=int(p["n_centers"]))


def run_effect_scan() -> dict:
    """真实效应多大，留一中心验证才站得住。"""
    rng = np.random.default_rng(123)
    rows = []
    for beta in (0.0, 0.2, 0.4, 0.6, 0.8, 1.1, 1.6, 2.3):
        p = dict(_nom(), beta_true=beta)
        po, ag = [], []
        for _ in range(500):
            r = _one(p, rng)
            po.append(r["pooled_or"]); ag.append(r["agreement"])
        rows.append(dict(beta=beta, or_true=float(np.exp(beta)),
                         pooled_or_median=float(np.median(po)),
                         inflation=float(np.median(po) / np.exp(beta)),
                         agreement=float(np.mean(ag)),
                         p_transferable=float((np.array(ag) > AGREE_STAR).mean())))
    return dict(rows=rows)


def run_evalue() -> dict:
    """E 值：未测混杂要多强才能把观察到的关联解释掉。"""
    p = _nom()
    rng = np.random.default_rng(7)
    po = np.array([_one(p, rng)["pooled_or"] for _ in range(400)])
    med = float(np.median(po))
    rows = []
    for or_obs in (1.3, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0):
        rr = MH.or_to_rr(or_obs, p["response_base"])
        rows.append(dict(or_obs=or_obs, rr=float(rr),
                         e_value=float(MH.e_value(rr))))
    rr_med = MH.or_to_rr(med, p["response_base"])
    # 中心自己的强度能解释到多大的 OR —— 求 E(OR) = 中心强度 的那个 OR
    strength = float(np.exp(p["center_sd_outcome"]))
    lo, hi = 1.0001, 50.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if MH.e_value(MH.or_to_rr(mid, p["response_base"])) < strength:
            lo = mid
        else:
            hi = mid
    or_explicable = 0.5 * (lo + hi)
    return dict(rows=rows, median_pooled_or=med,
                or_fully_explicable_by_center=float(or_explicable),
                median_rr=float(rr_med),
                e_value_at_median=float(MH.e_value(rr_med)),
                center_or_strength=float(np.exp(p["center_sd_outcome"])),
                note=("中心本身的强度就按 exp(中心间应答离散) 算；"
                      "它若超过 E 值，中心一个因素就够把关联解释光。"))


def run_design() -> dict:
    """要多少中心 —— 以及再多收病人也到不了的那个上界。"""
    p = _nom()
    eff = MH.effective_n(p, icc=MH.deff_check(p, n_rep=200)["icc_simulated"])
    rows = []
    for beta in (0.4, 0.6, 1.1):
        c = MH.centers_needed(p, beta)
        rows.append(dict(beta=beta, **{k: v for k, v in c.items()
                                       if k != "beta"}))
    # 每中心扩大的回报
    grid = []
    for n_per in D14_DESIGN["n_per_center_grid"]:
        q = dict(p, n_per_center=n_per)
        c = MH.centers_needed(q, 0.6)
        grid.append(dict(n_per_center=n_per, K_needed=c["K_needed"],
                         K_floor=c["K_floor_infinite_n"]))
    return dict(effective_n=eff, rows=rows, per_center_grid=grid,
                K_now=int(p["n_centers"]), n_now=int(p["n_per_center"]))


def run_tipping() -> dict:
    """临界点：各因素推到哪里，"判为阳性但不可迁移"才跨过阈值。

    这一条的 metric 本身带随机性，所以用固定随机种子的平均，
    并把扫描点数压低 —— 精度不如前面几条，JSON 里如实标注。
    """
    p = _nom()

    def metric(key):
        def f(th):
            x = np.atleast_1d(np.asarray(th[key], float))
            out = np.empty(x.size)
            for i, v in enumerate(x):
                q = dict(p, **{key: float(v)})
                rng = np.random.default_rng(2024)
                r = [_one(q, rng) for _ in range(60)]
                out[i] = 100.0 * np.mean([x_["positive"] and x_["not_transferable"]
                                          for x_ in r])
            return out
        return f

    tips = {}
    for k, spec in D14_PRIORS.items():
        try:
            t = SA.tipping_point(metric(k), p, k, 50.0, spec, n_scan=15)
            t.update(label=spec["label"], unit=spec["unit"],
                     provenance=spec["provenance"], assay=spec["assay"])
            tips[k] = t
        except Exception as exc:                      # noqa: BLE001
            tips[k] = dict(error=str(exc), label=spec["label"])
    n2 = sum(1 for v in tips.values()
             if isinstance(v, dict) and v.get("two_sided"))
    return dict(params=tips, nominal=p, target_pct=50.0, n_two_sided=n2,
                note="metric 带蒙特卡洛噪声（每点 60 个队列，固定种子），精度低于前几条")


def run_ranking(theta: dict, mism: np.ndarray) -> dict:
    keys, A, B, ABs = SA.saltelli_matrices(D14_PRIORS, N_SALTELLI, seed=41)

    def run(mat):
        n = mat[keys[0]].size
        out = np.empty(n)
        rng = np.random.default_rng(5)
        for i in range(n):
            r = _one(_rows(mat, i), rng)
            out[i] = 1.0 if (r["positive"] and r["not_transferable"]) else 0.0
        return out

    yA, yB = run(A), run(B)
    yABs = [run(m) for m in ABs]
    dec = SA.sobol_indices(yA, yB, yABs, keys)
    ev = SA.evppi(theta, mism, D14_PRIORS, D14_DECISION["cost_keep_arm"],
                  D14_DECISION["cost_missed"])

    rows = []
    for k in keys:
        spec = D14_PRIORS[k]
        cost = COST_MEASURE.get(spec["provenance"], 1.0)
        rows.append(dict(
            key=k, label=spec["label"], provenance=spec["provenance"],
            assay=spec["assay"], unit=spec["unit"],
            S1_decision=dec[k]["S1"], ST_decision=dec[k]["ST"],
            S1_gap=dec[k]["S1"], ST_gap=dec[k]["ST"],
            evppi_groups=ev[k]["evppi_groups"], cost_groups=cost,
            net_groups=ev[k]["evppi_groups"] - cost))
    rows.sort(key=lambda r: -r["ST_decision"])
    p_prior = float(mism.mean())
    return dict(rows=rows, p_prior=p_prior,
                p_star=D14_DECISION["cost_keep_arm"] / D14_DECISION["cost_missed"],
                ST_sum_decision=float(sum(dec[k]["ST"] for k in keys)),
                n_model_evals=int(yA.size * (2 + len(keys))))


def run_consequence() -> dict:
    p = _nom()
    ns = run_null_slice()
    ev = MH.e_value(MH.or_to_rr(ns["pooled_or_median"], p["response_base"]))
    return dict(
        pooled_or_under_null=ns["pooled_or_median"],
        strat_or_under_null=ns["strat_or_median"],
        p_false_positive_pooled=ns["p_pooled_calls_positive"],
        p_false_positive_stratified=ns["p_strat_calls_positive"],
        agreement_under_null=ns["agreement_mean"],
        e_value_of_spurious=float(ev),
        center_strength=float(np.exp(p["center_sd_outcome"])),
        centers_reversed_under_null=ns["mean_centers_reversed"],
        K=int(p["n_centers"]))


def _clean(o):
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()
                if k not in ("theta", "mismatch")}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return _clean(o.tolist())
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, (bool, np.bool_)):
        return bool(o)
    if isinstance(o, float) and not np.isfinite(o):
        return None
    return o


def main() -> dict:
    pr = run_probability()
    out = dict(
        demo="D14",
        title="菌群–抗 PD-L1 关联的可迁移性",
        mechanisms="27 微生物组作用",
        model="多中心混杂结构 + Mantel–Haenszel 分层 + 留一中心验证 + E 值",
        criterion=(f"合并 OR > {OR_POS:g} 判为阳性，"
                   f"但留一中心方向一致率 ≤ {AGREE_STAR:.2f} ⇒ 不可迁移（事先锁定）"),
        decision=dict(D14_DECISION),
        priors={k: {kk: vv for kk, vv in v.items()} for k, v in D14_PRIORS.items()},
        nominal=_nom(),
        design=dict(D14_DESIGN),
        selfcheck=run_selfcheck(),
        probability={k: v for k, v in pr.items()
                     if k not in ("theta", "mismatch")},
        null_slice=run_null_slice(),
        effect_scan=run_effect_scan(),
        evalue=run_evalue(),
        design_power=run_design(),
        tipping=run_tipping(),
        ranking=run_ranking(pr["theta"], pr["mismatch"]),
        consequence=run_consequence(),
    )
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(_clean(out), ensure_ascii=False, indent=1))
    print(f"wrote {OUT}")
    return out


if __name__ == "__main__":
    main()
