"""Demo 7 的全部计算。结果写到 results/d7.json。

机制 17（组织内空间梯度）+ 08（氧与低氧适应）+ 15（接触与密度）。

这一条的核心不是"失配概率有多大"，而是**同一个实验的两种读法会给出相反的结论**：
整球平均说"没失配"，核心说"失配得厉害"。原表第 17 行自己写了这句话，
这里把它变成一个可以算的数。
"""

from __future__ import annotations

import json
import pathlib

import numpy as np

from . import model_spatial as MS
from . import sensitivity as SA
from .params import D7_PRIORS, D7_DECISION, nominal, COST_MEASURE

RESULTS = pathlib.Path(__file__).resolve().parent.parent / "results"


def _ci(p: float, n: int):
    """正态近似的 95% 置信区间。"""
    h = 1.96 * np.sqrt(max(p * (1.0 - p), 0.0) / max(n, 1))
    return [float(max(0.0, p - h)), float(min(1.0, p + h))]

N_MC = 4000
N_SALTELLI = 384
N_GRID = 161          # 主结果的径向网格
N_GRID_FAST = 81      # Sobol 用的粗网格（已验证收敛）

T = D7_DECISION["T_readout_h"]
CORE = D7_DECISION["core_fraction"]
DELTA_STAR = 20.0     # 与 D1/D3/D5 同一判据：相对抑制率落差 > 20 个百分点


# ---------------------------------------------------------------------------


def run_selfcheck():
    """两个自检：解析解核对 + 网格收敛。

    药物方程是线性的，所以有闭式解：
        C(r)/C_s = (R/r)·sinh(φr/R)/sinh(φ),  φ = R·sqrt(k/D)
    数值解必须对得上。氧方程是非线性的（米氏），没有闭式解，只能查网格收敛。
    """
    nom = nominal(D7_PRIORS)
    ana = []
    for R in (100.0, 200.0, 400.0, 800.0):
        num = MS.solve_drug(nom, R, 321)
        cf = MS.analytic_linear(nom, R, 321)
        ana.append(dict(R_um=R, thiele=float(MS.thiele(nom, R)),
                        max_abs_err=float(np.max(np.abs(num - cf))
                                          / nom["drug_surface"]),
                        center_frac=float(num[0] / nom["drug_surface"])))
    grid = []
    ref = MS.inhibition(nom, nom["R_spheroid"], T, 481)
    for n in (41, 81, 121, 161, 241):
        v = MS.inhibition(nom, nom["R_spheroid"], T, n)
        grid.append(dict(n=n, E=float(v), rel_err=float(abs(v - ref) / max(ref, 1e-12))))
    return dict(analytic=ana, grid=grid, E_reference=float(ref),
                note="药物方程线性 → 有闭式解可核对；氧方程非线性 → 只能查网格收敛。")


def run_probability(seed=0):
    """失配概率。两个读数各算一次，差别就是平均化谬误的大小。"""
    th = SA.prior_sample(D7_PRIORS, N_MC, seed=seed)
    r = MS.mismatch_gap(th, T, n=N_GRID)
    gap_bulk = r["gap_pp"]
    gap_core = r["gap_core_pp"]
    p_bulk = float((gap_bulk > DELTA_STAR).mean())
    p_core = float((gap_core > DELTA_STAR).mean())
    # 两个读数判断不一致的比例 —— 这才是真正该报的数
    disagree = (gap_bulk <= DELTA_STAR) & (gap_core > DELTA_STAR)
    q = [5, 25, 50, 75, 95]
    return dict(
        n=N_MC, delta_star=DELTA_STAR,
        p_mismatch_bulk=p_bulk, ci_bulk=_ci(p_bulk, N_MC),
        p_mismatch_core=p_core, ci_core=_ci(p_core, N_MC),
        p_bulk_says_fine_core_says_mismatch=float(disagree.mean()),
        ci_disagree=_ci(float(disagree.mean()), N_MC),
        gap_bulk_quantiles=[float(x) for x in np.percentile(gap_bulk, q)],
        gap_core_quantiles=[float(x) for x in np.percentile(gap_core, q)],
        E_monolayer_median=float(np.median(r["E_monolayer"])),
        E_spheroid_median=float(np.median(r["E_spheroid"])),
        E_core_median=float(np.median(r["E_core"])),
        thiele_quantiles=[float(x) for x in np.percentile(r["thiele"], q)],
        penetration_um_quantiles=[float(x) for x in
                                  np.percentile(r["penetration_um"], q)],
        frac_anoxic_core=float((r["O2_core"] < 5.0).mean()),
        O2_core_quantiles=[float(x) for x in np.percentile(r["O2_core"], q)],
        quantile_levels=q,
    )


def run_decomposition(seed=1, n=1200):
    """把失配拆成"药进不去"与"细胞不分裂"。

    这两份对应**相反的补救措施**：前者改递送，后者换药物类别。
    所以这个拆分不是学术兴趣，它直接决定下一步做什么。
    """
    th = SA.prior_sample(D7_PRIORS, n, seed=seed)
    rows = []
    for j in range(n):
        p = {k: float(th[k][j]) for k in D7_PRIORS}
        rows.append(MS.decompose(p, p["R_spheroid"], T, N_GRID_FAST))
    keys = ["gap_total_pp", "gap_quiescence_pp", "gap_penetration_pp",
            "interaction_pp", "share_quiescence", "share_penetration"]
    arr = {k: np.array([r[k] for r in rows], float) for k in keys}
    big = arr["gap_total_pp"] > DELTA_STAR
    q = [5, 25, 50, 75, 95]
    nom = nominal(D7_PRIORS)
    nd = MS.decompose(nom, nom["R_spheroid"], T, N_GRID)
    # 在真正失配的那些样本里，哪一个原因占主导
    with np.errstate(invalid="ignore"):
        dom_pen = float(np.nanmean(arr["share_penetration"][big] > 0.5)) if big.any() else float("nan")
    return dict(
        n=n,
        nominal={k: float(v) for k, v in nd.items()},
        quantiles={k: [float(x) for x in np.nanpercentile(arr[k], q)] for k in keys},
        quantile_levels=q,
        frac_mismatch=float(big.mean()),
        frac_penetration_dominant_given_mismatch=dom_pen,
        mean_share_quiescence=float(np.nanmean(arr["share_quiescence"])),
        mean_share_penetration=float(np.nanmean(arr["share_penetration"])),
        note=("两份对应相反的补救：渗透占优 → 改递送（小分子化、载体、"
              "瘤内给药）；静息占优 → 换药物类别（不依赖细胞周期的），"
              "改递送没用。"),
    )


def run_tipping(seed=2):
    """临界点。这一条最有用的是 R*：球多大才看得见失配 —— 而球多大是你定的。"""
    nom = nominal(D7_PRIORS)

    def gap_fn(th):
        return MS.gap_only(th, T, n=N_GRID_FAST)

    tips = {}
    for k in D7_PRIORS:
        t = SA.tipping_point(gap_fn, nom, k, DELTA_STAR,
                             spec=D7_PRIORS[k], n_scan=61)
        t.update(label=D7_PRIORS[k]["label"], unit=D7_PRIORS[k]["unit"],
                 provenance=D7_PRIORS[k]["provenance"])
        tips[k] = t

    # R 的扫描单独做，因为它是设计量，要给出完整曲线
    Rs = np.linspace(40.0, 600.0, 36)
    curve = []
    for R in Rs:
        p = dict(nom)
        p["R_spheroid"] = float(R)
        Em = MS.inhibition(p, 0.0, T, N_GRID)
        Es = MS.inhibition(p, R, T, N_GRID)
        Ec = MS.core_inhibition(p, R, T, CORE, N_GRID)
        curve.append(dict(R_um=float(R), E_monolayer=float(Em),
                          E_spheroid=float(Es), E_core=float(Ec),
                          gap_bulk_pp=float((Em - Es) * 100.0),
                          gap_core_pp=float((Em - Ec) * 100.0),
                          thiele=float(MS.thiele(p, R)),
                          O2_core=float(MS.solve_oxygen(p, R, N_GRID)[0])))

    def _root(key):
        xs = np.array([c["R_um"] for c in curve])
        ys = np.array([c[key] for c in curve]) - DELTA_STAR
        s = np.where(np.sign(ys[:-1]) != np.sign(ys[1:]))[0]
        if s.size == 0:
            return None
        i = s[0]
        w = -ys[i] / (ys[i + 1] - ys[i])
        return float(xs[i] + w * (xs[i + 1] - xs[i]))

    return dict(
        params=tips,
        R_curve=curve,
        R_star_bulk=_root("gap_bulk_pp"),
        R_star_core=_root("gap_core_pp"),
        R_nominal=float(nom["R_spheroid"]),
        note=("R* 是**设计量**的临界点，不是生物学的：球小于它，这个实验"
              "本身就看不见失配，再多重复也没用。"),
    )


def run_ranking(theta, mism, seed=3):
    """因素排序：Sobol（连续落差与二值判定）+ 留一 EVPPI。"""
    keys, A, B, ABs = SA.saltelli_matrices(D7_PRIORS, N_SALTELLI, seed=seed + 21)
    blocks = [A, B] + ABs
    big = {k: np.concatenate([b[k] for b in blocks]) for k in keys}
    g = MS.gap_only(big, T, n=N_GRID_FAST)
    n = N_SALTELLI
    sp = [g[i * n:(i + 1) * n] for i in range(len(blocks))]
    s_cont = SA.sobol_indices(sp[0], sp[1], sp[2:], keys)
    ind = lambda y: (y > DELTA_STAR).astype(float)
    s_dec = SA.sobol_indices(ind(sp[0]), ind(sp[1]), [ind(y) for y in sp[2:]], keys)
    ev = SA.evppi(theta, mism, D7_PRIORS,
                  D7_DECISION["cost_keep_arm"], D7_DECISION["cost_missed"])
    rows = [dict(key=k, label=D7_PRIORS[k]["label"],
                 provenance=D7_PRIORS[k]["provenance"],
                 assay=D7_PRIORS[k]["assay"], unit=D7_PRIORS[k]["unit"],
                 cost=COST_MEASURE[D7_PRIORS[k]["provenance"]],
                 S1_gap=s_cont[k]["S1"], ST_gap=s_cont[k]["ST"],
                 S1_decision=s_dec[k]["S1"], ST_decision=s_dec[k]["ST"],
                 evppi_groups=ev[k]["evppi_groups"],
                 net_groups=ev[k]["net_groups"])
            for k in keys]
    rows.sort(key=lambda r: -r["ST_decision"])
    return dict(n_saltelli=N_SALTELLI,
                n_model_evals=(len(keys) + 2) * N_SALTELLI,
                decision=ev["_meta"], rows=rows,
                grid_note=f"Sobol 用 n={N_GRID_FAST} 的粗网格（自检显示相对误差 <1%），"
                          f"主结果用 n={N_GRID}。")


def run_consequence(seed=4):
    """后果：常规读数漏掉了什么，漏掉之后会怎样。"""
    nom = nominal(D7_PRIORS)
    R = nom["R_spheroid"]
    pr = MS.profile(nom, R, T, 241)

    # 残存细胞的空间分布：按体积权重，药后还剩多少、在哪儿
    surv = pr["weight"] * np.exp(pr["ln_drug"])
    surv_v = pr["weight"] * np.exp(pr["ln_veh"])
    tot = surv.sum()
    inner = pr["r"] <= CORE * R
    frac_from_core = float(surv[inner].sum() / max(tot, 1e-300))
    vol_frac_core = float(pr["weight"][inner].sum())

    # 不同球径下，"整球读数"相对核心读数低估了多少
    rows = []
    for R2 in (100.0, 200.0, 300.0, 400.0, 500.0):
        p = dict(nom)
        p["R_spheroid"] = R2
        Eb = MS.inhibition(p, R2, T, N_GRID)
        Ec = MS.core_inhibition(p, R2, T, CORE, N_GRID)
        rows.append(dict(R_um=R2, E_bulk=float(Eb), E_core=float(Ec),
                         hidden_pp=float((Eb - Ec) * 100.0)))

    # 复长：停药后核心残存细胞长回原始总量要多久
    g_core = float(np.average(pr["g"][inner], weights=pr["weight"][inner]))
    d_core = nom["d_base"]
    net = max(g_core - d_core, 1e-6)
    regrow_h = float(np.log(max(surv_v.sum(), 1e-300) / max(tot, 1e-300)) / net)

    # 读数时间：早读会看到什么
    times = []
    for t in (24.0, 48.0, 72.0, 120.0, 168.0):
        times.append(dict(t_h=t,
                          gap_bulk_pp=float((MS.inhibition(nom, 0.0, t, N_GRID)
                                             - MS.inhibition(nom, R, t, N_GRID)) * 100.0),
                          gap_core_pp=float((MS.inhibition(nom, 0.0, t, N_GRID)
                                             - MS.core_inhibition(nom, R, t, CORE, N_GRID)) * 100.0)))

    return dict(
        R_um=float(R),
        core_volume_fraction=vol_frac_core,
        frac_survivors_from_core=frac_from_core,
        enrichment=float(frac_from_core / max(vol_frac_core, 1e-12)),
        hidden_by_size=rows,
        regrowth_h=regrow_h,
        core_net_growth_per_h=float(net),
        time_course=times,
        note=("核心只占很小的体积，却贡献了大部分残存细胞 —— 这正是"
              "整球平均掩盖差异的机制：它按体积加权，而体积权重恰好"
              "压低了最该看的那一层。"),
    )


def run_backtest(seed=5):
    """同预算回测：哪种读数真能预判"这个球会失配"。

    重点看一个对照：**整球活力**（常规读数）作为分流依据有多差。
    """
    rng = np.random.default_rng(seed)
    pool_n, K = 400, 160
    pool = SA.prior_sample(D7_PRIORS, pool_n, seed=seed + 1)
    truth_r = MS.mismatch_gap(pool, T, n=N_GRID_FAST)
    truth = truth_r["gap_pp"] > DELTA_STAR
    n_pos = int(truth.sum())
    ceiling = min(K, n_pos) / max(n_pos, 1)
    nom = nominal(D7_PRIORS)
    measured = [k for k, s in D7_PRIORS.items() if s["provenance"] == "measure"]
    design = [k for k, s in D7_PRIORS.items() if s["provenance"] == "design"]
    calib = [k for k, s in D7_PRIORS.items() if s["provenance"] == "calibrate"]

    def score(known):
        th = {k: (pool[k] if k in known else np.full(pool_n, nom[k]))
              for k in D7_PRIORS}
        return MS.gap_only(th, T, n=N_GRID_FAST)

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
        "rule_R": (pool["R_spheroid"], "单变量规则：球越大越可疑"),
        "bulk_viability": (-truth_r["E_spheroid"],
                           "整球活力（常规读数：抑制率越低越可疑）"),
        "rule_thiele": (truth_r["thiele"], "两变量规则：Thiele 模数 φ"),
        "model_design": (score(design), "虚拟预筛（只知道几何与给药）"),
        "model_measured": (score(design + measured), "虚拟预筛（加可实测量）"),
        "model_calibrated": (score(design + measured + calib),
                             "虚拟预筛（再加标定量）"),
        "oracle": (truth_r["gap_pp"], "全知上界"),
    }
    bt = {}
    for k, (sc, lab) in methods.items():
        r = pick(sc)
        r["label"] = lab
        bt[k] = r
    return dict(n_pool=pool_n, K=K, n_positive=n_pos,
                recall_ceiling=float(ceiling), random_recall=K / pool_n,
                methods=bt)


def main():
    RESULTS.mkdir(exist_ok=True)
    theta_mc = SA.prior_sample(D7_PRIORS, N_MC, seed=0)
    mism_mc = MS.gap_only(theta_mc, T, n=N_GRID_FAST) > DELTA_STAR
    out = dict(
        demo="D7",
        title="HCT116 肿瘤球 / 多柔比星 / 空间梯度",
        mechanisms=["17 组织内空间梯度", "08 氧浓度与低氧适应", "15 细胞接触与密度"],
        model="球对称稳态反应扩散偏微分方程（氧：米氏消耗；药：一级结合）+ 局部酸度与弱碱分配",
        criterion=f"相对抑制率落差 > {DELTA_STAR:.0f} 个百分点（与 D1/D3/D5 同一判据）",
        decision=D7_DECISION,
        priors={k: {kk: vv for kk, vv in v.items()} for k, v in D7_PRIORS.items()},
        nominal=nominal(D7_PRIORS),
        selfcheck=run_selfcheck(),
        probability=run_probability(),
        decomposition=run_decomposition(),
        tipping=run_tipping(),
        ranking=run_ranking(theta_mc, mism_mc),
        consequence=run_consequence(),
        backtest=run_backtest(),
    )
    p = RESULTS / "d7.json"
    p.write_text(json.dumps(out, ensure_ascii=False, indent=2))
    print(f"wrote {p}")
    return out


if __name__ == "__main__":
    main()
