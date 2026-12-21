"""Demo 1 主程序：HCC827 / 吉非替尼 / HGF–MET 旁路（机制 02 + 25）。

输出 results/d1.json，含四块：
  prob      失配概率与落差分布
  ranking   Sobol / 决策方差归因 / EVPPI 三套排序
  tipping   一维临界点 + 二维失配边界
  consequence  早期读数陷阱、下游漏检代价、同预算回测
"""

from __future__ import annotations

import json
import pathlib

import numpy as np

from . import model_bypass as MB
from . import sensitivity as SA
from .params import D1_PRIORS, DECISION, nominal

N_MC = 20000
N_SALTELLI = 2048
RESULTS = pathlib.Path(__file__).resolve().parent.parent / "results"


def _gap(theta: dict, t: float | None = None) -> np.ndarray:
    return MB.mismatch_gap(theta, t)["gap_pp"]


# ----------------------------------------------------------------------------


def run_probability(seed: int = 0) -> tuple[dict, dict, np.ndarray]:
    theta = SA.prior_sample(D1_PRIORS, N_MC, seed=seed)
    r72 = MB.mismatch_gap(theta, DECISION["T_readout_h"])
    r24 = MB.mismatch_gap(theta, DECISION["T_early_h"])
    mism = r72["gap_pp"] > DECISION["DELTA_STAR_pp"]

    q = lambda a: [float(np.percentile(a, p)) for p in (5, 25, 50, 75, 95)]
    out = dict(
        n_mc=N_MC,
        delta_star_pp=DECISION["DELTA_STAR_pp"],
        p_mismatch=float(mism.mean()),
        p_mismatch_ci95=[
            float(mism.mean() - 1.96 * np.sqrt(mism.mean() * (1 - mism.mean()) / N_MC)),
            float(mism.mean() + 1.96 * np.sqrt(mism.mean() * (1 - mism.mean()) / N_MC)),
        ],
        gap_pp_quantiles=q(r72["gap_pp"]),
        E_cellline_quantiles=q(r72["E_cellline"]),
        E_tissue_quantiles=q(r72["E_tissue"]),
        gap_pp_24h_quantiles=q(r24["gap_pp"]),
        p_mismatch_24h=float((r24["gap_pp"] > DECISION["DELTA_STAR_pp"]).mean()),
        # 情境改变后，药物是否还能达到"有意义抑制"（这里取 E>0.5 为工作判据）
        p_tissue_E_below_50=float((r72["E_tissue"] < 0.5).mean()),
        p_cellline_E_above_50=float((r72["E_cellline"] > 0.5).mean()),
    )
    hist, edges = np.histogram(r72["gap_pp"], bins=60, range=(-20, 100))
    out["gap_hist"] = dict(counts=hist.tolist(), edges=edges.tolist())
    return out, theta, mism


def run_ranking(theta: dict, mism: np.ndarray) -> dict:
    keys, A, B, ABs = SA.saltelli_matrices(D1_PRIORS, N_SALTELLI, seed=11)
    blocks = [A, B] + ABs
    big = {k: np.concatenate([b[k] for b in blocks]) for k in keys}
    g = _gap(big)
    n = N_SALTELLI
    split = [g[i * n:(i + 1) * n] for i in range(len(blocks))]
    yA, yB, yABs = split[0], split[1], split[2:]

    s_cont = SA.sobol_indices(yA, yB, yABs, keys)
    ind = lambda y: (y > DECISION["DELTA_STAR_pp"]).astype(float)
    s_dec = SA.sobol_indices(ind(yA), ind(yB), [ind(y) for y in yABs], keys)

    ev = SA.evppi(theta, mism, D1_PRIORS,
                  DECISION["cost_keep_arm"], DECISION["cost_missed"])

    rows = []
    for k in keys:
        rows.append(dict(
            key=k,
            label=D1_PRIORS[k]["label"],
            provenance=D1_PRIORS[k]["provenance"],
            assay=D1_PRIORS[k]["assay"],
            unit=D1_PRIORS[k]["unit"],
            S1_gap=s_cont[k]["S1"], ST_gap=s_cont[k]["ST"],
            S1_decision=s_dec[k]["S1"], ST_decision=s_dec[k]["ST"],
            evppi_groups=ev[k]["evppi_groups"],
            measure_cost_groups=ev[k]["measure_cost_groups"],
            net_groups=ev[k]["net_groups"],
            p_mis_range=[ev[k]["p_mis_lo"], ev[k]["p_mis_hi"]],
        ))
    rows.sort(key=lambda r: -r["evppi_groups"])
    return dict(n_saltelli=N_SALTELLI,
                n_model_evals=(len(keys) + 2) * N_SALTELLI,
                var_gap=s_cont["_meta"]["var"],
                mean_gap=s_cont["_meta"]["mean"],
                decision=ev["_meta"],
                rows=rows)


def run_tipping() -> dict:
    nom = nominal(D1_PRIORS)
    target = DECISION["DELTA_STAR_pp"]
    tips = {}
    for k in D1_PRIORS:
        t = SA.tipping_point(_gap, nom, k, target, spec=D1_PRIORS[k])
        t["label"] = D1_PRIORS[k]["label"]
        t["unit"] = D1_PRIORS[k]["unit"]
        t["provenance"] = D1_PRIORS[k]["provenance"]
        tips[k] = t

    xs, ys, Z = SA.boundary_grid(_gap, nom, "HGF", "R_met",
                                 (0.3, 300.0), (0.05, 10.0), nx=70, ny=70)
    return dict(
        target_pp=target,
        nominal=nom,
        points={k: v for k, v in tips.items()},
        boundary=dict(hgf=xs.tolist(), r_met=ys.tolist(), gap_pp=Z.tolist()),
    )


def run_backtest(seed: int = 7) -> dict:
    """同预算回测：把"减组核算"表第四节的虚构数字换成模型算出来的数字。

    候选池 = 400 个"背景"（不同供体 / 基质来源 / 亚株），比单一背景的先验更宽，
    以覆盖真实筛选里会遇到的异质性。预算 = 池子的 40%。

    关键诚实处理：
      · recall 有天花板 min(K, n_pos)/n_pos —— 正例多于预算时谁也到不了 1.0
      · 归一化召回 = (recall - 随机) / (天花板 - 随机)，否则跨池不可比
      · oracle = 全部 13 个参数都已知，是本模型结构下的上界
    """
    rng = np.random.default_rng(seed)
    nom = nominal(D1_PRIORS)
    pool_n, budget_frac = 400, 0.40
    K = int(pool_n * budget_frac)

    # 候选池：把两个"背景性"因素的离散度放宽（不同供体/基质来源差别大）
    wide = {k: dict(s) for k, s in D1_PRIORS.items()}
    wide["HGF"]["gsd"] = 4.0
    wide["R_met"]["gsd"] = 3.0
    pool = SA.prior_sample(wide, pool_n, seed=seed + 1)
    truth = _gap(pool) > DECISION["DELTA_STAR_pp"]
    n_pos = int(truth.sum())
    ceiling = min(K, n_pos) / n_pos
    p_base = n_pos / pool_n          # 随机挑选的期望召回 = K/n_pool 的命中比例
    random_recall = K / pool_n

    measured = [k for k, s in D1_PRIORS.items() if s["provenance"] == "measure"]
    calib_cheap = ["c_met_akt", "S50"]       # 一条 HGF 剂量-pAKT-增殖标定曲线即可定下

    def model_score(known: list[str]) -> np.ndarray:
        th = {k: (pool[k] if k in known else np.full(pool_n, nom[k]))
              for k in D1_PRIORS}
        return _gap(th)

    def pick(score):
        idx = np.argsort(-score)[:K]
        sel = truth[idx]
        rec = float(sel.sum() / n_pos)
        return dict(
            recall=rec, precision=float(sel.mean()),
            missed=int(n_pos - sel.sum()), false_pos=int((~sel).sum()),
            norm_recall=float((rec - random_recall) / (ceiling - random_recall)),
        )

    def boot(score, B=600):
        rec = []
        for _ in range(B):
            ii = rng.integers(0, pool_n, pool_n)
            s, tr = score[ii], truth[ii]
            if tr.sum() == 0:
                continue
            rec.append(tr[np.argsort(-s)[:K]].sum() / tr.sum())
        return [float(np.percentile(rec, 2.5)), float(np.percentile(rec, 97.5))]

    methods = {
        "random": dict(score=rng.random(pool_n), inputs=[],
                       label="随机挑选", extra_cost_groups=0.0),
        "rule_met": dict(score=pool["R_met"], inputs=["R_met"],
                         label="单变量规则：MET 表达", extra_cost_groups=0.5),
        "rule_met_hgf": dict(
            score=pool["R_met"] * pool["HGF"] / (nom["K_hgf"] + pool["HGF"]),
            inputs=["R_met", "HGF"], label="两变量机制规则：MET×HGF 占有率",
            extra_cost_groups=1.0),
        "model_measured": dict(score=model_score(measured), inputs=measured,
                               label="虚拟预筛（仅用可实测量）",
                               extra_cost_groups=1.5),
        "model_calibrated": dict(score=model_score(measured + calib_cheap),
                                 inputs=measured + calib_cheap,
                                 label="虚拟预筛（先做标定曲线）",
                                 extra_cost_groups=1.5 + 2.0),
        "oracle": dict(score=_gap(pool), inputs=list(D1_PRIORS),
                       label="全知上界（参数全部已知）", extra_cost_groups=None),
    }
    results = {}
    for name, m in methods.items():
        r = pick(m["score"])
        r.update(label=m["label"], inputs=m["inputs"],
                 extra_cost_groups=m["extra_cost_groups"],
                 recall_ci95=boot(m["score"]))
        results[name] = r

    # 逐因素留一边际价值：从"全知"里拿掉一个因素，召回率掉多少
    oracle_rec = results["oracle"]["recall"]
    loo = []
    for k in D1_PRIORS:
        known = [x for x in D1_PRIORS if x != k]
        r = pick(model_score(known))
        loo.append(dict(key=k, label=D1_PRIORS[k]["label"],
                        provenance=D1_PRIORS[k]["provenance"],
                        recall_without=r["recall"],
                        drop=float(oracle_rec - r["recall"])))
    loo.sort(key=lambda r: -r["drop"])

    return dict(
        n_pool=pool_n, K=K, n_positive=n_pos,
        prevalence=float(p_base), recall_ceiling=float(ceiling),
        random_recall=float(random_recall),
        note="候选池放宽了 HGF (GSD 4.0) 与 MET (GSD 3.0) 的离散度以覆盖供体/基质异质性",
        methods=results,
        leave_one_out=loo,
    )


def run_cost_sweep(theta: dict, mism: np.ndarray) -> dict:
    """EVPPI 随代价比变化：说明"什么时候测才划算"。"""
    out = []
    for ratio in [1.5, 2, 3, 4, 6, 8, 12, 20]:
        ck, cm = DECISION["cost_keep_arm"], DECISION["cost_keep_arm"] * ratio
        ev = SA.evppi(theta, mism, D1_PRIORS, ck, cm)
        top = max((k for k in D1_PRIORS), key=lambda k: ev[k]["evppi_groups"])
        out.append(dict(
            cost_ratio=ratio, flip_threshold=float(ck / cm),
            prior_decision=ev["_meta"]["prior_decision"],
            L_prior=ev["_meta"]["L_prior"],
            best_factor=D1_PRIORS[top]["label"],
            best_evppi_groups=ev[top]["evppi_groups"],
        ))
    return dict(nominal_cost_keep=DECISION["cost_keep_arm"],
                nominal_cost_missed=DECISION["cost_missed"], sweep=out)


def run_consequence(theta: dict, mism: np.ndarray, seed: int = 7) -> dict:
    """三件事：早期读数陷阱、漏检代价、同预算回测。"""
    nom = nominal(D1_PRIORS)
    th1 = {k: np.array([v]) for k, v in nom.items()}

    # (a) 早期读数陷阱 —— 时间轴上落差怎么长出来
    times = [6, 12, 24, 36, 48, 60, 72, 96]
    curve = []
    for t in times:
        r = MB.mismatch_gap(th1, float(t))
        curve.append(dict(t=t, E_cellline=float(r["E_cellline"][0]),
                          E_tissue=float(r["E_tissue"][0]),
                          gap_pp=float(r["gap_pp"][0])))

    # (b) 漏检后果：若按细胞系结论推进，组织背景下残存细胞是预期的几倍
    E_c, E_t = curve[6]["E_cellline"], curve[6]["E_tissue"]
    surv_ratio = (1 - E_t) / (1 - E_c)

    # (c) 同预算回测
    backtest = run_backtest(seed=seed)

    # (d) 组数核算：与"减组核算"表同口径
    n_candidate_bg = 6
    groups = dict(
        full_first_round=2 * (n_candidate_bg + 1),
        prescreen_first_round=2 * (1 + 1 + 1 + 1),     # 基础 + 强证据 + 分歧 + 抽检
        follow_up_both=4,
        prescreen_extra=0,
    )
    groups["first_round_reduction"] = 1 - groups["prescreen_first_round"] / groups["full_first_round"]
    groups["net_reduction"] = 1 - (
        (groups["prescreen_first_round"] + groups["follow_up_both"] + groups["prescreen_extra"])
        / (groups["full_first_round"] + groups["follow_up_both"])
    )

    return dict(
        time_curve=curve,
        early_vs_late=dict(
            gap_24h=curve[2]["gap_pp"], gap_72h=curve[6]["gap_pp"],
            understated_pp=curve[6]["gap_pp"] - curve[2]["gap_pp"],
        ),
        survivor_fold=float(surv_ratio),
        backtest=backtest,
        groups=groups,
    )


def main() -> dict:
    RESULTS.mkdir(exist_ok=True)
    prob, theta, mism = run_probability()
    out = dict(
        demo="D1 HCC827 / 吉非替尼 / HGF–MET 旁路（机制 02+25）",
        model="信号网络 ODE：EGFR、MET → pAKT、pERK → 生存阈值 → 净增长",
        readout="相对抑制率 E = 1 - N_drug/N_vehicle（72 h，同批次配对对照）",
        probability=prob,
        ranking=run_ranking(theta, mism),
        cost_sweep=run_cost_sweep(theta, mism),
        tipping=run_tipping(),
        consequence=run_consequence(theta, mism),
    )
    (RESULTS / "d1.json").write_text(json.dumps(out, ensure_ascii=False, indent=1))
    return out


if __name__ == "__main__":
    r = main()
    p = r["probability"]
    print(f"P(失配) = {p['p_mismatch']:.3f}  "
          f"落差中位 {p['gap_pp_quantiles'][2]:.1f} pp "
          f"[{p['gap_pp_quantiles'][0]:.1f}, {p['gap_pp_quantiles'][4]:.1f}]")
    print("EVPPI 前 5：")
    for row in r["ranking"]["rows"][:5]:
        print(f"  {row['label']:<16} EVPPI {row['evppi_groups']:.2f} 组 "
              f"净 {row['net_groups']:+.2f}  S1(决策) {row['S1_decision']:.3f}")
