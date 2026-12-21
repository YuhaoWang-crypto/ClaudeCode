"""Demo 4 主程序：HeLa / TRAIL / 群体异质性与尾部（机制 06 + 23）。

这条机制和前三条最大的不同：**它打不动均值**。
所以主程序先做一件事 —— 证明事先锁定的那个判据（相对抑制率下降 ≥ 20 个百分点）
在这条机制上是**结构性失灵**，不是样本不够；再换一个问尾部的判据重做全套。
"""

from __future__ import annotations

import json
import pathlib

import numpy as np

from . import model_heterogeneity as MH
from . import sensitivity as SA
from .params import D4_DECISION, D4_PRIORS, DECISION, nominal

N_MC = 60000
N_SALTELLI = 16384
RHO_STAR = 2.0            # 判据 B：组织残存 ≥ 2 倍
RESULTS = pathlib.Path(__file__).resolve().parent.parent / "results"
T_OBS = D4_DECISION["T_obs_h"]


def _ratio(theta):
    return MH.residual_ratio(theta, T_OBS)


def _gap(theta):
    return MH.mismatch_gap(theta, T_OBS)["gap_pp"]


def run_criterion_a(seed=0):
    """判据 A（原判据）为什么在这条机制上必然失灵。"""
    theta = SA.prior_sample(D4_PRIORS, N_MC, seed=seed)
    gap = _gap(theta)
    bound = MH.structural_gap_bound(theta, T_OBS)
    p = float((gap > DECISION["DELTA_STAR_pp"]).mean())
    q = lambda a: [float(np.percentile(a, x)) for x in (5, 50, 95, 99.9)]
    return dict(
        delta_star_pp=DECISION["DELTA_STAR_pp"], n_mc=N_MC,
        p_mismatch=p,
        p_mismatch_ci95=[p - 1.96 * np.sqrt(p * (1 - p) / N_MC),
                         p + 1.96 * np.sqrt(p * (1 - p) / N_MC)],
        gap_pp_quantiles=q(gap), gap_pp_max=float(gap.max()),
        structural_bound_quantiles=q(bound),
        bound_check_max_violation=float((gap - bound).max()),
        verdict="判据 A 结构性失灵：落差上界 = (q_t−q_c)·(Φ_tol−Φ_norm) ≤ q_t，"
                "先验下 q_t 中位 3% ⇒ 落差最多几个百分点，而判据要 20 个。"
                "再多测细胞也不会让它跨过去。",
    )


def run_probability(seed=1):
    """判据 B：残存倍数。"""
    theta = SA.prior_sample(D4_PRIORS, N_MC, seed=seed)
    out = {}
    for T in (24.0, T_OBS, 168.0, 336.0):
        rr = MH.residual_ratio(theta, T)
        out[f"T{int(T)}"] = dict(
            p_ratio_ge_2=float((rr >= 2.0).mean()),
            p_ratio_ge_3=float((rr >= 3.0).mean()),
            ratio_quantiles=[float(np.percentile(rr, p)) for p in (5, 25, 50, 75, 95)],
        )
    rr = MH.residual_ratio(theta, T_OBS)
    mism = rr >= RHO_STAR
    p = float(mism.mean())
    out.update(
        rho_star=RHO_STAR, T_h=T_OBS, n_mc=N_MC, p_mismatch=p,
        p_mismatch_ci95=[p - 1.96 * np.sqrt(p * (1 - p) / N_MC),
                         p + 1.96 * np.sqrt(p * (1 - p) / N_MC)],
    )
    h, e = np.histogram(np.log10(np.clip(rr, 1e-3, 1e4)), bins=60, range=(-0.6, 2.0))
    out["log10_ratio_hist"] = dict(counts=h.tolist(), edges=e.tolist())
    return out, theta, mism


def run_ranking(theta, mism):
    keys, A, B, ABs = SA.saltelli_matrices(D4_PRIORS, N_SALTELLI, seed=11)
    blocks = [A, B] + ABs
    big = {k: np.concatenate([b[k] for b in blocks]) for k in keys}
    y = np.log(np.clip(_ratio(big), 1e-12, None))     # 在 log 尺度上做方差分解
    n = N_SALTELLI
    sp = [y[i * n:(i + 1) * n] for i in range(len(blocks))]
    s_cont = SA.sobol_indices(sp[0], sp[1], sp[2:], keys)
    ind = lambda v: (v >= np.log(RHO_STAR)).astype(float)
    s_dec = SA.sobol_indices(ind(sp[0]), ind(sp[1]), [ind(v) for v in sp[2:]], keys)
    ev = SA.evppi(theta, mism, D4_PRIORS,
                  D4_DECISION.get("cost_keep_arm", 3.0),
                  D4_DECISION.get("cost_missed", 12.0))
    rows = [dict(key=k, label=D4_PRIORS[k]["label"],
                 provenance=D4_PRIORS[k]["provenance"],
                 assay=D4_PRIORS[k]["assay"], unit=D4_PRIORS[k]["unit"],
                 S1_logratio=s_cont[k]["S1"], ST_logratio=s_cont[k]["ST"],
                 S1_decision=s_dec[k]["S1"], ST_decision=s_dec[k]["ST"],
                 evppi_groups=ev[k]["evppi_groups"],
                 net_groups=ev[k]["net_groups"],
                 p_mis_range=[ev[k]["p_mis_lo"], ev[k]["p_mis_hi"]])
            for k in keys]
    rows.sort(key=lambda r: -r["ST_decision"])
    return dict(n_saltelli=N_SALTELLI, n_model_evals=(len(keys) + 2) * N_SALTELLI,
                metric="ln(残存倍数)", decision=ev["_meta"], rows=rows)


def run_tipping():
    """临界点。

    注意名义状态本身的残存倍数就落在 2 倍线附近（见 ratio_at_nominal），
    所以 ρ*=2 下每个因素的裕度都极小。这是**名义值的位置**造成的，不是
    算法的问题 —— 为了让这一点可检验，同时给出 ρ*=3 的那一套。
    """
    nom = nominal(D4_PRIORS)
    ths = {k: np.array([v]) for k, v in nom.items()}
    out = dict(nominal=nom,
               ratio_at_nominal=float(_ratio(ths)[0]),
               note="名义残存倍数就在判据线附近，所以 ρ*=2 的裕度普遍 <0.4 log2："
                    "该机制在名义本底下**没有安全余量**，不能靠预筛判断，只能实测。")
    for rho in (RHO_STAR, 3.0):
        tips = {}
        for k in D4_PRIORS:
            t = SA.tipping_point(_ratio, nom, k, rho, spec=D4_PRIORS[k])
            t.update(label=D4_PRIORS[k]["label"], unit=D4_PRIORS[k]["unit"],
                     provenance=D4_PRIORS[k]["provenance"])
            tips[k] = t
        out[f"points_rho{rho:g}"] = tips
    out["points"] = out[f"points_rho{RHO_STAR:g}"]
    out["target_ratio"] = RHO_STAR
    xs, ys, Z = SA.boundary_grid(_ratio, nom, "q_tissue", "F_tol",
                                 (0.002, 0.4), (1.5, 60.0), nx=48, ny=48)
    out["boundary"] = dict(q_tissue=xs.tolist(), F_tol=ys.tolist(),
                           ratio=Z.tolist())
    return out


def run_window():
    """观察窗：什么时候才能说"这个活着的细胞是真耐受"。"""
    nom = nominal(D4_PRIORS)
    ths = {k: np.array([v]) for k, v in nom.items()}
    times = [12, 24, 48, 72, 120, 168, 240, 336, 504]
    curve = []
    for T in times:
        curve.append(dict(
            t=T,
            S_cellline=float(MH.survival(ths, nom["q_cellline"], float(T))[0]),
            S_tissue=float(MH.survival(ths, nom["q_tissue"], float(T))[0]),
            post_cellline=float(MH.p_true_tolerant(ths, nom["q_cellline"], float(T))[0]),
            post_tissue=float(MH.p_true_tolerant(ths, nom["q_tissue"], float(T))[0]),
            ratio=float(MH.residual_ratio(ths, float(T))[0]),
        ))
    out = dict(curve=curve)
    for tgt in (0.80, 0.90, 0.95):
        out[f"T_required_{int(tgt * 100)}"] = dict(
            cellline=MH.required_window(ths, nom["q_cellline"], tgt),
            tissue=MH.required_window(ths, nom["q_tissue"], tgt),
        )
    at72 = [c for c in curve if c["t"] == 72][0]
    out["at_standard_readout"] = dict(
        t=72, post_tissue=at72["post_tissue"],
        misread_fraction=1.0 - at72["post_tissue"],
        note="72 h 存活细胞里只有这个比例是真耐受，其余只是死得慢；"
             "按 72 h 残存判耐药，错判的就是 1 减去它",
    )
    return out


def run_sample_size():
    nom = nominal(D4_PRIORS)
    ths = {k: np.array([v]) for k, v in nom.items()}
    icc = D4_DECISION["icc_donor"]
    q_list = [0.01, 0.02, 0.03, 0.05, 0.10]
    tables = {}
    for T in (72.0, 168.0):
        rows = MH.sample_size_table(ths, nom["q_cellline"], q_list, T,
                                    m_per_donor=500.0)
        for r in rows:
            r["n_donors_floor"] = MH.donor_floor(r["n_cells_per_arm"], icc)
        tables[f"T{int(T)}"] = rows
    # 每供体细胞数扫描：证明"多测细胞"压不下供体数
    base = MH.sample_size_table(ths, nom["q_cellline"], [nom["q_tissue"]], 72.0,
                                m_per_donor=1.0)[0]["n_cells_per_arm"]
    m_sweep = []
    for m in (50, 100, 200, 500, 1000, 5000, 20000):
        deff = MH.design_effect(float(m), icc)
        m_sweep.append(dict(m_per_donor=m, deff=deff,
                            n_cells_total=base * deff,
                            n_donors=base * deff / m))
    # 换读法：直接读死亡时间
    tail = {f"T{int(T)}": MH.n_cells_for_tail(ths, nom["q_tissue"], T, 30.0)
            for T in (72.0, 168.0, 336.0)}
    bulk72 = tables["T72"][2]            # q_alt = 0.03，即名义组织占比
    return dict(
        icc_donor=icc, alpha=D4_DECISION["alpha"], power=D4_DECISION["power"],
        q_null=nom["q_cellline"], tables=tables, m_sweep=m_sweep,
        donor_floor_at_nominal=MH.donor_floor(base, icc),
        n_cells_unclustered_at_nominal=base,
        tail_route=tail,
        route_comparison=dict(
            bulk_cells=bulk72["n_cells_per_arm_clustered"],
            bulk_donors=bulk72["n_donors_per_arm"],
            tail_cells=tail["T168"]["n_cells_seeded"],
            fold_cheaper=(bulk72["n_cells_per_arm_clustered"]
                          / max(tail["T168"]["n_cells_seeded"], 1e-9)),
            note="bulk 路线要在 ~1 个百分点的水平上分辨两个存活比例；"
                 "单细胞路线只要数够 30 个耐受存活者。差距来自判据，不是仪器。",
        ),
    )


def run_consequence(ss: dict):
    nom = nominal(D4_PRIORS)
    ths = {k: np.array([v]) for k, v in nom.items()}
    blind = MH.bulk_blind_spot(ths, nom["q_tissue"], D4_DECISION["T_bulk_h"],
                               168.0, tol=0.01)
    # 组数口径：bulk 路线按"每个供体一组"折算
    arms = dict(
        bulk_viability=dict(
            donors_per_arm=ss["route_comparison"]["bulk_donors"],
            arms=2 * ss["route_comparison"]["bulk_donors"],
            verdict="不可行：一个首轮不可能摆上百个供体",
        ),
        single_cell_imaging=dict(
            cells_per_arm=ss["tail_route"]["T168"]["n_cells_seeded"],
            arms=4,
            verdict="可行：2 情境 × (溶剂 / TRAIL) = 4 组长时程成像，"
                    "必须含 ≥168 h 的晚期点",
        ),
    )
    return dict(bulk_blind_spot=blind, arms=arms,
                recommendation="第一轮**不要**给这条机制单独留组：用原判据读不出来。"
                               "把它挂在已有的 TRAIL 组上，改成长时程单细胞成像，"
                               "并把终点从 72 h 推到 ≥168 h。")


def run_backtest(seed=5):
    """同预算回测：判据 B 下，哪些量真的能预判高残存背景。"""
    rng = np.random.default_rng(seed)
    pool_n, K = 400, 160
    pool = SA.prior_sample(D4_PRIORS, pool_n, seed=seed + 1)
    truth = _ratio(pool) >= RHO_STAR
    n_pos = int(truth.sum())
    ceiling = min(K, n_pos) / max(n_pos, 1)
    nom = nominal(D4_PRIORS)
    measured = [k for k, s in D4_PRIORS.items() if s["provenance"] == "measure"]
    calib = [k for k, s in D4_PRIORS.items() if s["provenance"] == "calibrate"]

    def score(known):
        th = {k: (pool[k] if k in known else np.full(pool_n, nom[k]))
              for k in D4_PRIORS}
        return _ratio(th)

    def pick(sc):
        idx = np.argsort(-sc)[:K]
        sel = truth[idx]
        rec = float(sel.sum() / max(n_pos, 1))
        return dict(recall=rec, precision=float(sel.mean()),
                    missed=int(n_pos - sel.sum()),
                    norm_recall=float((rec - K / pool_n)
                                      / (ceiling - K / pool_n)))

    methods = {
        "random": (rng.random(pool_n), "随机挑选"),
        "rule_q": (pool["q_tissue"], "单变量规则：组织耐受亚群占比"),
        "bulk_72h": (-(1.0 - MH.survival(pool, pool["q_tissue"], 72.0)),
                     "bulk 72 h 活力（常规读数）"),
        "model_measured": (score(measured), "虚拟预筛（仅用可实测量）"),
        "model_calibrated": (score(measured + calib), "虚拟预筛（加标定死亡时间分布）"),
        "oracle": (_ratio(pool), "全知上界"),
    }
    bt = {}
    for k, (sc, lab) in methods.items():
        r = pick(sc)
        r["label"] = lab
        bt[k] = r
    return dict(n_pool=pool_n, K=K, n_positive=n_pos,
                recall_ceiling=float(ceiling), random_recall=K / pool_n,
                rho_star=RHO_STAR, methods=bt)


def main():
    RESULTS.mkdir(exist_ok=True)
    prob, theta, mism = run_probability()
    ss = run_sample_size()
    out = dict(
        demo="D4 HeLa / TRAIL / 群体异质性与尾部（机制 06+23）",
        model="单细胞死亡时间 τ = τ0·A/(R·L_eff) 的对数正态混合；耐受亚群占比 q，缓冲放大 F_tol",
        readout="判据 A = 相对抑制率落差（均值）；判据 B = 组织/细胞系残存倍数（尾部）",
        criterion_a=run_criterion_a(),
        probability=prob,
        ranking=run_ranking(theta, mism),
        tipping=run_tipping(),
        window=run_window(),
        sample_size=ss,
        consequence=run_consequence(ss),
        backtest=run_backtest(),
    )
    (RESULTS / "d4.json").write_text(json.dumps(out, ensure_ascii=False, indent=1))
    return out


if __name__ == "__main__":
    r = main()
    a = r["criterion_a"]
    print(f"判据 A：P(失配) = {a['p_mismatch']:.4f}  落差中位 "
          f"{a['gap_pp_quantiles'][1]:.2f} pp（结构上界中位 "
          f"{a['structural_bound_quantiles'][1]:.2f} pp）")
    p = r["probability"]
    print(f"判据 B：P(残存 ≥ {RHO_STAR}×) = {p['p_mismatch']:.3f} @72h，"
          f"168h 时 {p['T168']['p_ratio_ge_2']:.3f}")
    w = r["window"]
    print(f"72 h 存活细胞中真耐受占 {w['at_standard_readout']['post_tissue']:.3f}"
          f" → 误判 {w['at_standard_readout']['misread_fraction']:.1%}")
    print(f"P(耐受|存活) ≥ 0.90 需要 T* = {w['T_required_90']['tissue']:.0f} h（组织）")
    rc = r["sample_size"]["route_comparison"]
    print(f"bulk 路线 {rc['bulk_donors']:.0f} 供体/组 vs 单细胞路线 "
          f"{rc['tail_cells']:.0f} 细胞/组")
