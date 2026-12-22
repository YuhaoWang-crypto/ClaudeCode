"""标定驱动：读实验数据 → 先验预测检验 → 后验 → 决策有没有变。

    python3 -m mismatch_prescreen.run_calibration measurements.csv

没有数据文件时，跑一次**恢复检验**（用模型自己造的"真值"+真实量级的噪声），
证明这套管线在已知答案的情况下确实能把答案找回来。
"""

from __future__ import annotations

import json
import pathlib
import sys

import numpy as np

from . import bayes_calibrate as CAL
from . import observables as OB
from . import params as P
from . import sensitivity as SA

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "calibration.json"
N_PRIOR = 4000

# 每条 demo 的落差函数、判据、代价
GAPQ = {"D1": "gap_72h_pp", "D3": "gap_pp", "D11": "gap_pp", "D12": "gap_pp",
        "D13": "gap_pp"}
TWO_SIDED = {"D13"}


def _decision(demo: str) -> dict:
    d = getattr(P, f"{demo}_DECISION", None)
    if d is None:
        d = P.DECISION
        return dict(delta=d["DELTA_STAR_pp"], keep=d["cost_keep_arm"],
                    missed=d["cost_missed"])
    return dict(delta=d.get("DELTA_STAR_PP", d.get("DELTA_STAR_pp", 20.0)),
                keep=d["cost_keep_arm"], missed=d["cost_missed"])


def calibrate_demo_smc(demo: str, obs: list, n: int = 1500, seed: int = 0,
                       verbose: bool = True) -> dict:
    """用退火 SMC 标定 —— 观测条数多、参数维数高时唯一能用的那条路。"""
    demo = demo.upper()
    pri = getattr(P, f"{demo}_PRIORS")
    gapq = GAPQ.get(demo)
    want = sorted({o["quantity"] for o in obs} | ({gapq} if gapq else set()))

    def predict_fn(theta):
        return OB.predict_fast(demo, theta, want)

    # 先做先验预测检验（这一步必须在先验样本上做，不能在后验上做）
    th0 = SA.prior_sample(pri, min(n * 2, 3000), seed=seed + 7)
    pre0 = OB.predict_fast(demo, th0, want)
    checks = {o["quantity"]: CAL.prior_predictive_check(
        pre0.get(o["quantity"], np.array([np.nan])), o.get("value", np.nan))
        for o in obs}

    r = CAL.smc(pri, predict_fn, obs, n=n, seed=seed, verbose=verbose)
    dec = _decision(demo)
    out = dict(demo=demo, method="退火 SMC", observations=obs,
               prior_predictive=checks)
    if not r["ok"]:
        out.update(ok=False, reason=r["reason"])
        return out
    post = r["theta"]
    g_post = predict_fn(post).get(gapq) if gapq else None
    g_pri = pre0.get(gapq) if gapq else None
    eq = np.full(n, 1.0 / n)
    out.update(ok=True, n_particles=r["n_particles"], n_stages=r["n_stages"],
               n_model_evals=r["n_model_evals"], stages=r["stages"],
               unique_fraction=r["unique_fraction"],
               params={k: dict(
                   prior=[float(np.quantile(th0[k], q)) for q in (0.05, 0.5, 0.95)],
                   posterior=[float(np.quantile(post[k], q)) for q in (0.05, 0.5, 0.95)],
                   shrink=float(1.0 - (np.quantile(post[k], 0.95) - np.quantile(post[k], 0.05))
                                / max(np.quantile(th0[k], 0.95) - np.quantile(th0[k], 0.05), 1e-12)))
                   for k in pri})
    if g_post is not None:
        two = demo in TWO_SIDED
        pri_s = CAL.posterior_summary(g_pri, np.full(len(g_pri), 1.0 / len(g_pri)),
                                      dec["delta"], two)
        pos_s = CAL.posterior_summary(g_post, eq, dec["delta"], two)
        out.update(criterion_pp=dec["delta"], two_sided=two,
                   prior=pri_s, posterior=pos_s,
                   decision=CAL.decision_change(pri_s["p_mismatch"],
                                                pos_s["p_mismatch"],
                                                dec["keep"], dec["missed"]))
    return out


def calibrate_demo(demo: str, obs: list, n: int = N_PRIOR,
                   seed: int = 0) -> dict:
    demo = demo.upper()
    pri = getattr(P, f"{demo}_PRIORS")
    theta = SA.prior_sample(pri, n, seed=seed)
    gapq = GAPQ.get(demo)
    want = sorted({o["quantity"] for o in obs} | ({gapq} if gapq else set()))
    preds = OB.predict_all(demo, theta, want, n=n)

    w = CAL.weights_from_observations(obs, preds)
    dec = _decision(demo)
    out = dict(demo=demo, n_prior=n, observations=obs,
               prior_predictive=w.get("checks", {}),
               used=w.get("used", []), skipped=w.get("skipped", []))
    if not w["ok"]:
        out.update(ok=False, reason=w["reason"])
        return out

    g = preds.get(gapq) if gapq else None
    out.update(ok=True, ess=w["ess"], ess_frac=w["ess_frac"],
               max_weight=w["max_weight"], weight_verdict=w["verdict"],
               params=CAL.posterior_params(theta, w["w"]))
    if g is not None:
        two = demo in TWO_SIDED
        unif = np.full(n, 1.0 / n)
        pri_s = CAL.posterior_summary(g, unif, dec["delta"], two)
        pos_s = CAL.posterior_summary(g, w["w"], dec["delta"], two)
        out.update(
            criterion_pp=dec["delta"], two_sided=two,
            prior=pri_s, posterior=pos_s,
            decision=CAL.decision_change(pri_s["p_mismatch"],
                                         pos_s["p_mismatch"],
                                         dec["keep"], dec["missed"]))
    return out


# ------------------------------------------------------- 恢复检验 ----------


def recovery_test(demo: str = "D13", n: int = 4000, seed: int = 3,
                  verbose: bool = True) -> dict:
    """已知真值的自检：这套管线到底能不能把答案找回来。

    做法：从先验里抽一个"真实"参数组，按它算出若干个可观测量，
    加上该测法的真实量级噪声，然后当成"实验数据"喂进标定。
    合格的标准有三条：
      1. 后验把参数往真值方向移动（shift 的符号对）
      2. 后验区间比先验窄（shrink > 0）
      3. 后验的落差分布覆盖真值的落差
    """
    demo = demo.upper()
    pri = getattr(P, f"{demo}_PRIORS")
    rng = np.random.default_rng(seed)
    truth_theta = SA.prior_sample(pri, 1, seed=seed + 100)
    truth = OB.full_params(demo, truth_theta, 0)
    tobs = OB.observables_for(demo, truth)

    # 挑几个真做得出来的测量，配上该测法的实际精度
    plan = RECOVERY_PLAN.get(demo, [])
    obs, truth_vals = [], {}
    for q, gsd in plan:
        if q not in tobs:
            continue
        try:
            v = float(tobs[q](truth))
        except Exception:                                # noqa: BLE001
            continue
        if not np.isfinite(v) or v <= 0:
            continue
        truth_vals[q] = v
        noisy = float(v * np.exp(np.log(gsd) * rng.normal()))
        obs.append(dict(demo=demo, quantity=q, value=noisy, gsd=gsd,
                        kind="lognormal", note="恢复检验：模型自造"))

    res = calibrate_demo_smc(demo, obs, n=min(n, 1200), seed=seed,
                             verbose=verbose)
    gapq = GAPQ.get(demo)
    truth_gap = float(tobs[gapq](truth)) if gapq and gapq in tobs else None

    verdict = {}
    if res.get("ok"):
        moved, shrunk = 0, 0
        for k, v in res["params"].items():
            if k not in truth:
                continue
            t = truth[k]
            pri_m, pos_m = v["prior"][1], v["posterior"][1]
            if abs(pos_m - t) < abs(pri_m - t) - 1e-12:
                moved += 1
            if v["shrink"] > 0.02:
                shrunk += 1
        verdict = dict(
            n_params=len(res["params"]), n_moved_toward_truth=moved,
            n_shrunk=shrunk,
            truth_gap_pp=truth_gap,
            truth_inside_posterior_90=(
                bool(res["posterior"]["gap_quantiles"][0] <= truth_gap
                     <= res["posterior"]["gap_quantiles"][4])
                if truth_gap is not None and "posterior" in res else None))
    return dict(demo=demo, truth={k: float(truth[k]) for k in pri},
                truth_observables=truth_vals, observations=obs,
                result=res, verdict=verdict)


# 每条 demo 用哪几个量做恢复检验，以及该测法的真实几何标准差
RECOVERY_PLAN = {
    "D13": [("traction_ratio_tissue_over_plastic", 1.35),
            ("stiffness_at_peak_traction_kPa", 1.6),
            ("pFAK_tissue", 1.25), ("pFAK_plastic", 1.25),
            ("yap_48h_after_replating", 1.3),
            ("inhibition_tissue", 1.15), ("inhibition_cellline", 1.15),
            ("doublings_tissue_72h", 1.2)],
    "D11": [("cell_accum_ratio", 1.3), ("lyso_fraction_cellline", 1.25),
            ("nuclear_bound_ratio", 1.4),
            ("inhibition_cellline", 1.15), ("inhibition_tissue", 1.15)],
    "D12": [("mark_rel_cellline", 1.2), ("mark_rel_tissue", 1.2),
            ("mark_rel_cellline_72h", 1.2),
            ("inhibition_cellline", 1.15), ("inhibition_tissue", 1.15)],
}


def _clean(o):
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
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


def main(argv=None) -> dict:
    argv = sys.argv[1:] if argv is None else argv
    if argv and pathlib.Path(argv[0]).exists():
        rows = CAL.read_measurements(argv[0])
        by = {}
        for r in rows:
            by.setdefault(r["demo"], []).append(r)
        out = dict(mode="真实数据", source=str(argv[0]),
                   demos={d: calibrate_demo(d, o) for d, o in by.items()})
    else:
        if argv:
            print(f"找不到 {argv[0]}，改跑恢复检验。")
        out = dict(mode="恢复检验（模型自造真值，无真实数据）",
                   demos={d: recovery_test(d) for d in ("D13", "D11", "D12")})
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(_clean(out), ensure_ascii=False, indent=1))
    print(f"wrote {OUT}")
    return out


if __name__ == "__main__":
    main()


# =========================================================== 完整报告 ======
# 上面的 calibrate_demo / recovery_test 是零件，下面把它们组装成一份报告：
#   1. ESS 演示   —— 为什么朴素重加权不够用（这是管线的设计依据）
#   2. 恢复检验   —— 管线在已知答案时确实能把答案找回来
#   3. AFM 扫描   —— 十四条里唯一净值为正的那次测量，到底买到什么
# 真实数据到手之前，这三件事就能全部做完并被检验。

LABELS_D13 = None


def _labels(demo: str) -> dict:
    d = load_result(demo)
    return {r["key"]: r.get("label", r["key"])
            for r in (d or {}).get("ranking", {}).get("rows", [])}


def load_result(demo: str) -> dict | None:
    f = ROOT / "results" / f"{demo.lower()}.json"
    return json.loads(f.read_text()) if f.exists() else None


def ess_demo(demo: str = "D13", n: int = 3000, seed: int = 5) -> dict:
    """同一批观测，逐条累加，看两种方法的 ESS 怎么走。"""
    pri = getattr(P, f"{demo}_PRIORS")
    plan = [q for q, _ in RECOVERY_PLAN[demo]]
    truth_theta = SA.prior_sample(pri, 1, seed=seed + 100)
    truth = OB.full_params(demo, truth_theta, 0)
    tv = OB.predict_fast(demo, {k: np.array([v]) for k, v in truth_theta.items()},
                         plan)
    obs_all = [dict(demo=demo, quantity=q, value=float(np.ravel(tv[q])[0]),
                    gsd=g, kind="lognormal")
               for q, g in RECOVERY_PLAN[demo]
               if np.isfinite(np.ravel(tv[q])[0]) and np.ravel(tv[q])[0] > 0]

    th = SA.prior_sample(pri, n, seed=seed)
    preds = OB.predict_fast(demo, th, plan)
    ks, is_ess, smc_ess = [], [], []
    for k in range(1, len(obs_all) + 1):
        sub = obs_all[:k]
        w = CAL.weights_from_observations(sub, preds)
        ks.append(k)
        is_ess.append(float(w["ess"]) if w["ok"] else 1.0)
        r = CAL.smc(pri, lambda t: OB.predict_fast(demo, t, plan), sub,
                    n=800, seed=seed, verbose=False)
        # SMC 重采样后是等权粒子，有效样本量以"不重复粒子数"衡量
        smc_ess.append(float(r["unique_fraction"] * 800) if r["ok"] else 1.0)
    return dict(n_obs=ks, ess_is=is_ess, ess_smc=smc_ess,
                n_prior=n, n_smc_particles=800,
                note="朴素重加权的 ESS 按 (Σw)²/Σw² 算；SMC 用重采样后的唯一粒子数")


def afm_scan(n: int = 20000, seed: int = 42) -> dict:
    """D13：一次 AFM 读出不同刚度，决策分别变成什么。"""
    from scipy.optimize import brentq
    dec = P.D13_DECISION
    delta = dec["DELTA_STAR_PP"]
    ck, cm = dec["cost_keep_arm"], dec["cost_missed"]
    p_star = ck / cm
    th = SA.prior_sample(P.D13_PRIORS, n, seed=seed)
    pr = OB.predict_fast("D13", th, ["gap_pp", "E_tissue"])
    gap, Ep = np.asarray(pr["gap_pp"]), np.asarray(pr["E_tissue"])
    ok = np.isfinite(gap)
    g, E = gap[ok], Ep[ok]
    eq = np.full(len(g), 1.0 / len(g))
    p0 = CAL.posterior_summary(g, eq, delta, True)["p_mismatch"]

    def post(Eo):
        w = CAL.weights_from_observations(
            [dict(demo="D13", quantity="E_tissue", value=float(Eo), gsd=1.35)],
            {"E_tissue": E})
        return (CAL.posterior_summary(g, w["w"], delta, True), w) if w["ok"] \
            else (None, w)

    rows = []
    for Eo in (0.5, 1.0, 2.0, 4.0, 8.0, 12.0, 20.0, 34.0, 60.0, 120.0, 300.0):
        s, w = post(Eo)
        if s is None:
            continue
        d = CAL.decision_change(p0, s["p_mismatch"], ck, cm)
        rows.append(dict(E=Eo, ess=w["ess"], p=s["p_mismatch"],
                         gap=s["gap_quantiles"][2],
                         action=d["action_posterior"], changed=d["changed"],
                         prior_pred_tail=CAL.prior_predictive_check(E, Eo)["tail_p"]))
    thr = float(brentq(lambda x: post(x)[0]["p_mismatch"] - p_star, 12.0, 20.0,
                       xtol=1e-3))

    # 给仪表板用的细网格。这一张是**预先算好的查表**，不是页面上现场重算 ——
    # 后验重加权要在两万个先验样本上做，放进浏览器不现实。
    fine = np.geomspace(0.3, 400.0, 64)
    curve = []
    for Eo in fine:
        s_, w_ = post(float(Eo))
        curve.append(dict(E=float(Eo), p=s_["p_mismatch"],
                          gap=s_["gap_quantiles"][2],
                          lo=s_["gap_quantiles"][0], hi=s_["gap_quantiles"][4],
                          ess=w_["ess"],
                          keep=bool(s_["p_mismatch"] > p_star)))

    # 这次测量的期望价值：独立于 d13.json 的 EVPPI，是一道交叉验算
    L_no = min(ck, p0 * cm)
    grid = np.geomspace(E.min() * 1.01, E.max() * 0.99, 60)
    dens = np.histogram(np.log(E), bins=60)[0].astype(float)
    dens /= dens.sum()
    L_yes = float(sum(wt * min(ck, post(Eo)[0]["p_mismatch"] * cm)
                      for Eo, wt in zip(grid, dens)))
    return dict(rows=rows, curve=curve, threshold_kPa=thr,
                p_star=p_star, p_prior=p0,
                p_reading_above_threshold=float((E > thr).mean()),
                prior_stiffness_q=[float(np.quantile(E, q))
                                   for q in (0.05, 0.5, 0.95)],
                L_no_measure=L_no, L_with_measure=L_yes,
                evppi_groups=L_no - L_yes, afm_cost_groups=0.5,
                net_groups=L_no - L_yes - 0.5,
                cross_check_note="与 d13.json 里 EVPPI +0.68 独立算两遍")


def full_report(seed: int = 3) -> dict:
    print("1/3  ESS 演示 …", flush=True)
    ed = ess_demo(seed=seed)
    print("2/3  恢复检验 …", flush=True)
    rec = recovery_test("D13", n=2000, seed=seed, verbose=False)
    res = rec["result"]
    lab = _labels("D13")
    shrink_by = {k: v["shrink"] for k, v in res["params"].items()}
    covered = {k: bool(v["posterior"][0] <= rec["truth"][k] <= v["posterior"][2])
               for k, v in res["params"].items()}
    top = sorted(shrink_by, key=lambda k: -shrink_by[k])
    pq, sq = res["prior"]["gap_quantiles"], res["posterior"]["gap_quantiles"]
    rd = dict(prior_q=pq, posterior_q=sq,
              truth_gap_pp=rec["verdict"]["truth_gap_pp"],
              shrink=1.0 - (sq[4] - sq[0]) / max(pq[4] - pq[0], 1e-9),
              shrink_by_param=shrink_by, covered=covered, labels=lab,
              top_shrink_keys=top, stages=res["stages"],
              n_particles=res["n_particles"],
              n_model_evals=res["n_model_evals"],
              p_prior=res["prior"]["p_mismatch"],
              p_posterior=res["posterior"]["p_mismatch"],
              decision=res["decision"],
              n_covered=sum(covered.values()), n_params=len(covered),
              prior_predictive=res["prior_predictive"],
              observations=rec["observations"],
              truth={k: float(v) for k, v in rec["truth"].items()})
    print("3/3  AFM 扫描 …", flush=True)
    af = afm_scan()
    out = dict(
        mode="管线自检 + 数据需求（尚无真实数据）",
        ess_demo=ed, recovery={"D13": rd},
        afm_scan=af["rows"], afm_threshold_kPa=af["threshold_kPa"],
        p_star=af["p_star"], p_prior=af["p_prior"], afm=af)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(_clean(out), ensure_ascii=False, indent=1))
    print(f"wrote {OUT}")
    return out
