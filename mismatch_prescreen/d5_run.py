"""Demo 5 主程序：A549 / GLS 抑制 / 培养液胱氨酸（机制 07 + 09 + 11）。"""

from __future__ import annotations

import json
import pathlib

import numpy as np

from . import model_flux as MX
from . import sensitivity as SA
from .params import D5_MECH11, D5_PRIORS, DECISION, nominal

N_MC = 4000
N_SALTELLI = 384          # 每个样本 4 次 LP，别把预算全花在这儿
RESULTS = pathlib.Path(__file__).resolve().parent.parent / "results"


def run_probability(seed=0):
    """先验**条件在细胞活得下去**这件事上。

    未加条件的先验里有相当一部分参数组合让溶剂对照自己都长不起来。
    那不是失配，是参数集不成立 —— A549 在培养里确实活着。
    所以这里做拒绝采样：只保留两个情境的溶剂对照都可行的样本，
    并把拒绝率报出来（拒绝率高本身就是"先验太宽"的证据）。
    """
    draw = SA.prior_sample(D5_PRIORS, int(N_MC * 2.2), seed=seed)
    ok = MX.viable_mask(draw)
    idx = np.flatnonzero(ok)[:N_MC]
    theta = {k: np.atleast_1d(v)[idx] for k, v in draw.items()}
    n_eff = idx.size
    r = MX.mismatch_gap(theta)
    mism = r["gap_pp"] > DECISION["DELTA_STAR_pp"]
    p = float(mism.mean())
    q = lambda a: [float(np.percentile(a, x)) for x in (5, 25, 50, 75, 95)]
    out = dict(
        n_mc=n_eff, delta_star_pp=DECISION["DELTA_STAR_pp"], p_mismatch=p,
        p_mismatch_ci95=[p - 1.96 * np.sqrt(p * (1 - p) / n_eff),
                         p + 1.96 * np.sqrt(p * (1 - p) / n_eff)],
        viability=dict(
            frac_viable=float(ok.mean()), n_drawn=int(ok.size), n_kept=int(n_eff),
            note="未加条件的先验里有 %.0f%% 的参数组合让溶剂对照自己都长不起来。"
                 "那些样本已剔除 —— 它们不是失配，是先验放得太宽。"
                 % (100 * (1 - ok.mean())),
        ),
        gap_pp_quantiles=q(r["gap_pp"]),
        E_cellline_quantiles=q(r["E_cellline"]),
        E_tissue_quantiles=q(r["E_tissue"]),
        glu_efflux_cellline_quantiles=q(r["glu_efflux_cellline"]),
        glu_efflux_tissue_quantiles=q(r["glu_efflux_tissue"]),
    )
    # 比值在组织端外排趋近 0 时没有意义（分母爆掉），只在它确实非零时报。
    ok = r["glu_efflux_tissue"] > 1e-3
    out["glu_efflux_ratio"] = dict(
        quantiles=q(r["glu_efflux_cellline"][ok] / r["glu_efflux_tissue"][ok]),
        frac_defined=float(ok.mean()),
        note="组织端强制外排趋近 0 的那 %.0f%% 样本里比值发散，已排除；"
             "那一端的物理含义是'胱氨酸低到交换几乎停了'，"
             "此时该看的是差值不是比值。" % (100 * (1 - ok.mean())),
    )
    h, e = np.histogram(r["gap_pp"], bins=50, range=(-10, 90))
    out["gap_hist"] = dict(counts=h.tolist(), edges=e.tolist())
    return out, theta, mism


def run_shadow_prices():
    """影子价格：不用抽样也能得到的一套排序，而且带量纲。

    线性规划的对偶变量直接回答"每多一个单位这项约束，生长能多多少"。
    影子价格为 0 的约束**此刻不限制生长** —— 测它一点用都没有。
    """
    nom = nominal(D5_PRIORS)
    out = {}
    for name, cy in (("cellline", nom["cystine_medium"]),
                     ("tissue", nom["cystine_tissue"])):
        row = {}
        for d, tag in ((0.0, "vehicle"), (nom["gls_inhib"], "drug")):
            s = MX.solve(nom, cy, d)
            row[tag] = dict(mu=s["mu"], shadow=s["shadow"],
                            glu_efflux=s["glu_efflux"], gls_flux=s["gls_flux"],
                            binding=[k for k, v in s["shadow"].items()
                                     if abs(v) > 1e-9])
        out[name] = row

    # 解析自检。整条机制能压缩成一个路径积分：
    #     μ(组织) - μ(培养液) = ∫ λ(c) d(强制谷氨酸外排)
    # λ = 谷氨酸的边际价值（对偶变量）。两个因子都可测 ——
    # 所以机制的大小由**一次谷氨酸交换测定**加一条对偶曲线决定。
    #
    # 注意：单项形式 λ·Δ(外排) 只在**活性约束集不变**时精确。
    # 下面同时报两者，并把活性集切换点找出来 —— 那本身就是一类临界点，
    # 而且是 ODE 模型给不出来的。
    lo, hi = nom["cystine_tissue"], nom["cystine_medium"]
    checks = []
    for d, tag in ((0.0, "vehicle"), (nom["gls_inhib"], "drug")):
        cs = np.geomspace(lo, hi, 601)
        sols = [MX.solve(nom, float(c), d) for c in cs]
        mu = np.array([s["mu"] for s in sols])
        ef = np.array([s["glu_efflux"] for s in sols])
        lam = np.array([s["shadow"]["glu_ext"] for s in sols])
        # cs 从组织端升到培养液端，外排随之上升、生长随之下降，所以
        #     μ(组织) - μ(培养液) = ∫ λ d(外排)   （积分方向同为升序）
        path = float(np.trapezoid(lam, ef))
        a, b = sols[-1], sols[0]          # a = 培养液端, b = 组织端
        single = b["shadow"]["glu_ext"] * (a["glu_efflux"] - b["glu_efflux"])
        actual = b["mu"] - a["mu"]
        # 活性集切换：非零影子价格的指纹变了
        fp = lambda s: tuple(abs(v) > 1e-9 for _, v in sorted(s["shadow"].items()))
        sw, prev = [], None
        for c, s in zip(cs, sols):
            f = fp(s)
            if prev is not None and f != prev:
                sw.append(float(c))
            prev = f
        checks.append(dict(
            case=tag, dmu_actual=actual,
            dmu_path_integral=path,
            residual_path=actual - path,
            dmu_single_term=single, residual_single=actual - single,
            lambda_tissue=float(lam[0]), lambda_medium=float(lam[-1]),
            regime_switch_cystine_uM=sw,
        ))
    out["decomposition"] = dict(
        checks=checks,
        statement="μ(组织) - μ(培养液) = ∫ λ(c) d(强制谷氨酸外排)，"
                  "λ = 谷氨酸的边际价值（对偶变量）。"
                  "路径积分恒成立；单项形式 λ·Δ外排 只在活性约束集不变时成立。",
        regime_note="活性集切换点 = 限制生长的约束换了一个。"
                    "这是 LP 独有的一类临界点：不是某个量越过阈值，"
                    "而是**瓶颈本身换了** —— 换挡之后，先前最该测的量不再是最该测的。",
    )
    return out


def run_fva():
    """通量变异性：哪些反应的通量是唯一的，哪些根本定不下来。

    这直接决定"代谢示踪该做哪一支"。
    """
    nom = nominal(D5_PRIORS)
    out = {}
    for name, cy in (("cellline", nom["cystine_medium"]),
                     ("tissue", nom["cystine_tissue"])):
        for d, tag in ((0.0, "vehicle"), (nom["gls_inhib"], "drug")):
            f = MX.fva(nom, cy, d)
            if not f["ok"]:
                continue
            rows = {}
            for k, (lo, hi) in f["ranges"].items():
                span = hi - lo
                rows[k] = dict(lo=lo, hi=hi, span=span,
                               determined=bool(span < 1e-6 * max(abs(hi), 1.0)))
            out[f"{name}_{tag}"] = dict(mu=f["mu"], ranges=rows)
    det = out.get("cellline_drug", {}).get("ranges", {})
    out["tracing_guidance"] = dict(
        determined=[k for k, v in det.items() if v["determined"]],
        undetermined=[k for k, v in det.items() if not v["determined"]],
        note="通量唯一的那几支，示踪能证伪模型；通量不唯一的那几支，"
             "同样的生长速率可以由不同分布实现，示踪**分不出来**，别花钱。",
    )
    return out


def run_ranking(theta, mism):
    keys, A, B, ABs = SA.saltelli_matrices(D5_PRIORS, N_SALTELLI, seed=21)
    blocks = [A, B] + ABs
    big = {k: np.concatenate([b[k] for b in blocks]) for k in keys}
    g = MX.gap_only(big)
    n = N_SALTELLI
    sp = [g[i * n:(i + 1) * n] for i in range(len(blocks))]
    s_cont = SA.sobol_indices(sp[0], sp[1], sp[2:], keys)
    ind = lambda y: (y > DECISION["DELTA_STAR_pp"]).astype(float)
    s_dec = SA.sobol_indices(ind(sp[0]), ind(sp[1]), [ind(y) for y in sp[2:]], keys)
    ev = SA.evppi(theta, mism, D5_PRIORS,
                  DECISION["cost_keep_arm"], DECISION["cost_missed"])
    sh = MX.solve(nominal(D5_PRIORS), nominal(D5_PRIORS)["cystine_medium"], 0.0)["shadow"]
    rows = [dict(key=k, label=D5_PRIORS[k]["label"],
                 provenance=D5_PRIORS[k]["provenance"],
                 assay=D5_PRIORS[k]["assay"], unit=D5_PRIORS[k]["unit"],
                 S1_gap=s_cont[k]["S1"], ST_gap=s_cont[k]["ST"],
                 S1_decision=s_dec[k]["S1"], ST_decision=s_dec[k]["ST"],
                 evppi_groups=ev[k]["evppi_groups"],
                 net_groups=ev[k]["net_groups"])
            for k in keys]
    rows.sort(key=lambda r: -r["ST_decision"])
    vm = MX.viable_mask(big)
    return dict(n_saltelli=N_SALTELLI, n_model_evals=(len(keys) + 2) * N_SALTELLI * 4,
                decision=ev["_meta"], rows=rows, shadow_at_nominal=sh,
                frac_viable_in_saltelli=float(vm.mean()),
                scope_note="方差分解在**未加条件**的先验上做，不可行样本的落差记为 0"
                           "（Saltelli 的 A/B/AB 必须行行对应，不能中途拒绝）。"
                           "主概率则条件在可行性上。两者口径不同，不要混着读。")


def run_tipping():
    nom = nominal(D5_PRIORS)
    tips = {}
    for k in D5_PRIORS:
        t = SA.tipping_point(MX.gap_only, nom, k, DECISION["DELTA_STAR_pp"],
                             spec=D5_PRIORS[k], n_scan=61)
        t.update(label=D5_PRIORS[k]["label"], unit=D5_PRIORS[k]["unit"],
                 provenance=D5_PRIORS[k]["provenance"])
        tips[k] = t
    # 胱氨酸扫描：这是实验上唯一真正要调的变量
    sweep = []
    for cy in np.geomspace(5.0, 400.0, 28):
        p = dict(nom)
        E = MX.inhibition(p, float(cy), nom["gls_inhib"])
        s = MX.solve(p, float(cy), 0.0)
        sweep.append(dict(cystine=float(cy), E=float(E),
                          glu_efflux=s["glu_efflux"], mu_vehicle=s["mu"]))
    e_tis = MX.inhibition(nom, nom["cystine_tissue"], nom["gls_inhib"])
    cross = None
    for a, b in zip(sweep[:-1], sweep[1:]):
        f1 = (a["E"] - e_tis) * 100 - DECISION["DELTA_STAR_pp"]
        f2 = (b["E"] - e_tis) * 100 - DECISION["DELTA_STAR_pp"]
        if f1 * f2 < 0:
            w = -f1 / (f2 - f1)
            cross = float(np.exp(np.log(a["cystine"])
                                 + w * (np.log(b["cystine"]) - np.log(a["cystine"]))))
            break
    return dict(target_pp=DECISION["DELTA_STAR_pp"], nominal=nom, points=tips,
                cystine_sweep=sweep, cystine_star=cross,
                note="cystine_star = 在组织情境固定的前提下，培养液胱氨酸降到多少，"
                     "两者的药效落差才回到判据线以内")


def run_mech11():
    m = D5_MECH11
    base = MX.fu_activation_fold(m["ua_culture_uM"], m["ua_plasma_uM"],
                                 m["Ki_uM"], m["Km_uM"], m["fu_uM"])
    sweep = [dict(fu_uM=float(c),
                  **{k: float(v) for k, v in
                     MX.fu_activation_fold(m["ua_culture_uM"], m["ua_plasma_uM"],
                                           m["Ki_uM"], m["Km_uM"], float(c)).items()})
             for c in np.geomspace(0.3, 300.0, 24)]
    return dict(settings=m, nominal=base, fu_sweep=sweep,
                statement="第 07 行是培养基**多了**（胱氨酸），第 11 行是**少了**（尿酸）。"
                          "同一类问题：培养基组成本身就是情境变量。"
                          "高估倍数随 5-FU 浓度下降而增大 —— 低剂量端误差最大，"
                          "而低剂量端恰恰是临床相关的那一端。")


def run_consequence():
    nom = nominal(D5_PRIORS)
    cl = MX.solve(nom, nom["cystine_medium"], 0.0)
    ti = MX.solve(nom, nom["cystine_tissue"], 0.0)
    groups = dict(
        full_medium_matrix=2 * 2 * 4,   # 4 种培养基 × 2 药物 × 2 重复
        single_variable=2 * 2 * 2,      # 只动胱氨酸：2 浓度 × 2 药物 × 2 重复
        note="原表《首轮设计》明确写了'直接更换整套培养基无法把变化归因于胱氨酸'，"
             "所以首轮就该是单变量设计，其余成分固定。",
    )
    groups["reduction"] = 1 - groups["single_variable"] / groups["full_medium_matrix"]
    return dict(
        glu_efflux=dict(cellline=cl["glu_efflux"], tissue=ti["glu_efflux"],
                        ratio=cl["glu_efflux"] / max(ti["glu_efflux"], 1e-9)),
        gls_flux=dict(cellline=cl["gls_flux"], tissue=ti["gls_flux"]),
        mu_vehicle=dict(cellline=cl["mu"], tissue=ti["mu"]),
        growth_confound=dict(
            ratio=ti["mu"] / max(cl["mu"], 1e-9),
            note="两种培养液下**溶剂对照的生长速率本身就不同**。原表写的"
                 "'若只有基础增长不同，先校正增殖'就是指这个 —— "
                 "相对抑制率已经按各自对照归一，但绝对读数没有。",
        ),
        groups=groups,
        prediction="可直接证伪：谷氨酸外排速率在两种胱氨酸下应相差约 "
                   f"{cl['glu_efflux'] / max(ti['glu_efflux'], 1e-9):.1f} 倍，"
                   "且 GLS 抑制的效果应当跟着外排速率走，而不是跟着胱氨酸浓度走。",
    )


def main():
    RESULTS.mkdir(exist_ok=True)
    prob, theta, mism = run_probability()
    out = dict(
        demo="D5 A549 / GLS 抑制 / 培养液胱氨酸（机制 07+09+11）",
        model="14 反应玩具化学计量网络的 FBA/FVA（线性规划），不是 Human1",
        readout="相对抑制率 E = 1 - μ_药/μ_溶剂；情境变量 = 胱氨酸浓度（单变量）",
        probability=prob,
        shadow_prices=run_shadow_prices(),
        fva=run_fva(),
        ranking=run_ranking(theta, mism),
        tipping=run_tipping(),
        mech11=run_mech11(),
        consequence=run_consequence(),
    )
    (RESULTS / "d5.json").write_text(json.dumps(out, ensure_ascii=False, indent=1))
    return out


if __name__ == "__main__":
    r = main()
    p = r["probability"]
    print(f"P(失配) = {p['p_mismatch']:.3f}  落差中位 {p['gap_pp_quantiles'][2]:.0f} pp")
    c = r["consequence"]
    print(f"谷氨酸外排 培养液 {c['glu_efflux']['cellline']:.2f} vs 组织 "
          f"{c['glu_efflux']['tissue']:.2f}（{c['glu_efflux']['ratio']:.1f}×）")
    d = r["shadow_prices"]["decomposition"]["checks"][1]
    print(f"解析自检 Δμ（GLS 抑制）：实际 {d['dmu_actual']:.4f}  "
          f"路径积分 {d['dmu_path_integral']:.4f}（残差 {d['residual_path']:.1e}）  "
          f"单项 {d['dmu_single_term']:.4f}（残差 {d['residual_single']:.1e}）")
    print(f"换挡点（胱氨酸 µM）：{d['regime_switch_cystine_uM']}")
    print(f"胱氨酸临界点 {r['tipping']['cystine_star']}")
    print(f"机制 11：5-FU 活化被高估 {r['mech11']['nominal']['overestimate_fold']:.2f} 倍")
