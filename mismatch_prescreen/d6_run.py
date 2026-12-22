"""Demo 6 主程序：Jurkat → 人原代 T 细胞（机制 J1 + 26 + 28）。

判据换了：前五条问"落差有多大"，这一条问"**冠军会不会选错**"。
"""

from __future__ import annotations

import json
import pathlib

import numpy as np

from . import model_ranking as MR
from . import sensitivity as SA
from .params import D6_DECISION, D6_PRIORS, nominal

N_MC = 6000
N_REP = 4                  # 每个先验样本跑几次实验
N_SALTELLI = 4096
N_CRN = 32
RESULTS = pathlib.Path(__file__).resolve().parent.parent / "results"


def _ind(theta, seed=3):
    """失配指示：Jurkat 冠军不在原代前三。"""
    return MR.run_many(theta, 1, seed=seed)["mismatch"]


def run_probability(seed=0):
    theta = SA.prior_sample(D6_PRIORS, N_MC, seed=seed)
    r = MR.run_many(theta, N_REP, seed=seed + 1)
    n = r["mismatch"].size
    p = float(r["mismatch"].mean())
    q = lambda a: [float(np.nanpercentile(a, x)) for x in (5, 25, 50, 75, 95)]
    out = dict(
        n_mc=N_MC, n_rep=N_REP, n_experiments=int(n),
        n_candidates=D6_DECISION["n_candidates"], top_k=D6_DECISION["top_k"],
        p_mismatch=p,
        p_mismatch_ci95=[p - 1.96 * np.sqrt(p * (1 - p) / n),
                         p + 1.96 * np.sqrt(p * (1 - p) / n)],
        p_false_inert=float(r["false_inert"].mean()),
        tau_jurkat_quantiles=q(r["tau_jurkat_vs_truth"]),
        tau_primary_quantiles=q(r["tau_primary_vs_truth"]),
        tau_jurkat_mean=float(np.nanmean(r["tau_jurkat_vs_truth"])),
        tau_primary_mean=float(np.nanmean(r["tau_primary_vs_truth"])),
        n_donors_nominal=float(nominal(D6_PRIORS)["n_donors"]),
        spread_jurkat_median=float(np.nanmedian(r["jurkat_spread"])),
        spread_primary_median=float(np.nanmedian(r["primary_spread"])),
    )
    h, e = np.histogram(r["tau_jurkat_vs_truth"][~np.isnan(r["tau_jurkat_vs_truth"])],
                        bins=29, range=(-1, 1))
    h2, _ = np.histogram(r["tau_primary_vs_truth"][~np.isnan(r["tau_primary_vs_truth"])],
                         bins=29, range=(-1, 1))
    out["tau_hist"] = dict(edges=e.tolist(), jurkat=h.tolist(), primary=h2.tolist())
    # 一个先验样本内重复多次，可以分出"选错是随机还是系统性"
    m = r["mismatch"].reshape(N_MC, N_REP).mean(axis=1)
    out["within_prior_rate"] = dict(
        frac_always_right=float((m == 0).mean()),
        frac_always_wrong=float((m == 1).mean()),
        note="同一本底重复 %d 次都选错的比例 —— 这部分不是运气问题，"
             "是该本底下报告体系**系统性**选错。" % N_REP,
    )
    return out, theta, r["mismatch"].reshape(N_MC, N_REP)[:, 0].astype(bool)


def run_ablation(n_rep=20000, seed=7):
    """2×2 结构消融：两条机制各贡献多少。

    这是另一套"因素排序" —— 不是方差归因，是**结构归因**。
    比 Sobol 更直接回答"关掉哪条机制，问题就没了"。
    """
    nom = nominal(D6_PRIORS)
    cells = {}
    for pten, bj in (("PTEN 缺陷", nom["basal_jurkat"]),
                     ("PTEN 完好", nom["basal_primary"])):
        for sa, w in (("有超激动类", nom["w_cd28"]), ("无超激动类", 1e-9)):
            th = {k: np.array([v]) for k, v in
                  dict(nom, basal_jurkat=bj, w_cd28=w).items()}
            r = MR.run_many(th, n_rep, seed=seed)
            cells[f"{pten} / {sa}"] = dict(
                p_mismatch=float(r["mismatch"].mean()),
                p_false_inert=float(r["false_inert"].mean()),
                tau_jurkat=float(np.nanmean(r["tau_jurkat_vs_truth"])),
                spread_jurkat=float(np.nanmedian(r["jurkat_spread"])),
            )
            seed += 1
    base = cells["PTEN 缺陷 / 有超激动类"]["p_mismatch"]
    fix_pten = cells["PTEN 完好 / 有超激动类"]["p_mismatch"]
    fix_sa = cells["PTEN 缺陷 / 无超激动类"]["p_mismatch"]
    both = cells["PTEN 完好 / 无超激动类"]["p_mismatch"]
    return dict(
        n_rep=n_rep, cells=cells,
        effect_of_fixing_pten=base - fix_pten,
        effect_of_removing_superagonist=base - fix_sa,
        floor=both,
        verdict="换一株 PTEN 完好的亚株，失配概率从 %.3f 掉到 %.3f（差 %.1f 倍），"
                "而这件事**不花一组实验** —— 只是先查亚株和 PTEN 蛋白。"
                "超激动类对**排序**影响小，但它主导的是另一个数：结构性盲区。"
                % (base, fix_pten, base / max(fix_pten, 1e-9)),
    )


def run_ranking(theta, mism):
    """因素排序。这里有一个方法学坑，必须先踩明白再报数。

    Sobol 这类方差分解默认模型是确定性的。本模型是随机模拟器：
    同一组参数下，候选库和读数噪声每次都重抽。那份**与参数无关**的内在随机性
    会被分解算成交互项，结果是所有 ST 都贴近 1、S1 贴近 0 —— 排序读不出来。

    修法是公共随机数：把随机数账本固定，只让参数变。
    下面两套都报，好让这个坑看得见。
    """
    keys, A, B, ABs = SA.saltelli_matrices(D6_PRIORS, N_SALTELLI, seed=41)
    blocks = [A, B] + ABs
    big = {k: np.concatenate([b[k] for b in blocks]) for k in keys}
    n = N_SALTELLI

    # (1) 朴素版：每个采样点只跑一次实验
    y_naive = MR.run_many(big, 1, seed=9)["mismatch"]
    sp = [y_naive[i * n:(i + 1) * n] for i in range(len(blocks))]
    s_naive = SA.sobol_indices(sp[0], sp[1], sp[2:], keys)

    # (2) 公共随机数版：同一本账本，重复 N_CRN 次取均值
    y_crn = MR.p_mismatch_crn(big, N_CRN, seed=19)
    sc = [y_crn[i * n:(i + 1) * n] for i in range(len(blocks))]
    s_crn = SA.sobol_indices(sc[0], sc[1], sc[2:], keys)

    ev = SA.evppi(theta, mism, D6_PRIORS,
                  D6_DECISION["cost_keep_arm"], D6_DECISION["cost_missed"])
    rows = [dict(key=k, label=D6_PRIORS[k]["label"],
                 provenance=D6_PRIORS[k]["provenance"],
                 assay=D6_PRIORS[k]["assay"], unit=D6_PRIORS[k]["unit"],
                 S1_crn=s_crn[k]["S1"], ST_crn=s_crn[k]["ST"],
                 S1_naive=s_naive[k]["S1"], ST_naive=s_naive[k]["ST"],
                 evppi_groups=ev[k]["evppi_groups"],
                 net_groups=ev[k]["net_groups"])
            for k in keys]
    rows.sort(key=lambda r: -r["ST_crn"])
    st_naive = [r["ST_naive"] for r in rows]
    return dict(
        n_saltelli=N_SALTELLI, n_crn=N_CRN,
        n_model_evals=(len(keys) + 2) * N_SALTELLI * (1 + N_CRN),
        decision=ev["_meta"], rows=rows,
        method_note="朴素版所有 ST 落在 [%.2f, %.2f]（跨度 %.2f）—— 分不出来，"
                    "因为方差被与参数无关的内在随机性占满。"
                    "公共随机数版的 ST 跨度 %.2f。两套一起看，才知道排序是真信号。"
                    % (min(st_naive), max(st_naive), max(st_naive) - min(st_naive),
                       max(r["ST_crn"] for r in rows) - min(r["ST_crn"] for r in rows)),
    )


def run_tipping(n_rep=8000, seed=11):
    """临界点：Jurkat 基础 PI3K 张力到什么程度，排序就不可信了。"""
    nom = nominal(D6_PRIORS)
    sweep = []
    for b in np.geomspace(0.05, 20.0, 22):
        th = {k: np.array([v]) for k, v in dict(nom, basal_jurkat=float(b)).items()}
        r = MR.run_many(th, n_rep, seed=seed)
        comp = MR.ceiling_compression(dict(nom, basal_jurkat=float(b)))
        sweep.append(dict(basal_jurkat=float(b),
                          p_mismatch=float(r["mismatch"].mean()),
                          tau_jurkat=float(np.nanmean(r["tau_jurkat_vs_truth"])),
                          compression_fold=comp["compression_fold"],
                          jurkat_saturation=comp["jurkat_saturation"]))
        seed += 1
    # P(失配) 跨过 1/3 的位置（= 决策翻转阈值 cost_keep/cost_missed 的量级）
    thr = D6_DECISION["cost_keep_arm"] / D6_DECISION["cost_missed"]
    star = None
    for a, b in zip(sweep[:-1], sweep[1:]):
        if (a["p_mismatch"] - thr) * (b["p_mismatch"] - thr) < 0:
            w = (thr - a["p_mismatch"]) / (b["p_mismatch"] - a["p_mismatch"])
            star = float(np.exp(np.log(a["basal_jurkat"]) + w *
                                (np.log(b["basal_jurkat"]) - np.log(a["basal_jurkat"]))))
            break
    comp = MR.ceiling_compression(nom)
    return dict(
        nominal_params=nom,
        basal_sweep=sweep, flip_threshold=thr, basal_star=star,
        nominal_basal=nom["basal_jurkat"],
        margin_log2=(float(np.log2(nom["basal_jurkat"] / star))
                     if star else None),
        compression_at_nominal=comp,
        no_compression_basal=MR.basal_tipping(nom),
        analytic_note="当两个体系的基础张力与半饱和点都相同时，压缩倍数恰为 1。"
                      "所以压缩的全部来源就是 log2(Jurkat 基础张力 / 原代基础张力) = "
                      "%.2f —— PTEN 缺陷把它抬高了 %.1f 倍。"
                      % (np.log2(nom["basal_jurkat"] / nom["basal_primary"]),
                         nom["basal_jurkat"] / nom["basal_primary"]),
    )


def run_donors(n_rep=3000, seed=13):
    """该测多少供体 —— 但问的是"排序稳不稳"，不是"比例测不测得出"。"""
    nom = nominal(D6_PRIORS)
    rows = MR.donor_curve(nom, [1, 2, 3, 4, 6, 8, 12, 16, 24, 48, 96],
                          n_rep=n_rep, seed=seed)
    # τ 有上限，而且上限**不由供体数决定** —— 由单次读数噪声和候选间距决定。
    # 所以"要多少供体"只能相对这个上限来问。
    ceiling = rows[-1]["tau_mean"]
    for r in rows:
        r["frac_of_ceiling"] = r["tau_mean"] / ceiling
    # 边际收益：每多一个供体买到多少 τ
    for a, b in zip(rows[:-1], rows[1:]):
        b["tau_per_extra_donor"] = ((b["tau_mean"] - a["tau_mean"])
                                    / (b["n_donors"] - a["n_donors"]))
    rows[0]["tau_per_extra_donor"] = None
    at = {r["n_donors"]: r for r in rows}
    need95 = next((r["n_donors"] for r in rows
                   if r["tau_mean"] >= 0.95 * ceiling), None)
    return dict(
        curve=rows, tau_ceiling=ceiling, tau_target=0.95 * ceiling,
        n_donors_for_target=need95,
        at_8=at[8]["tau_mean"], frac_at_8=at[8]["frac_of_ceiling"],
        at_3=at[3]["tau_mean"], frac_at_3=at[3]["frac_of_ceiling"],
        marginal=dict(
            d3_to_8=(at[8]["tau_mean"] - at[3]["tau_mean"]) / 5,
            d24_to_48=(at[48]["tau_mean"] - at[24]["tau_mean"]) / 24,
        ),
        ceiling_note="τ 的上限 %.2f 由原代读数噪声和候选间距决定，"
                     "再加供体也压不过去。想抬上限只能降噪或拉开候选浓度梯度。"
                     % ceiling,
        note="收益递减得很快：8 个供体拿到上限的 %.0f%%，"
             "要拿到 %.0f%% 得 %s 个 —— 多花 %d 个供体只买到 %.03f 的 τ。"
             "所以'该测多少供体'的答案取决于你要排序准到什么程度，"
             "不是一个固定数字。"
             % (100 * at[8]["frac_of_ceiling"], 95, need95,
                need95 - 8, at[need95]["tau_mean"] - at[8]["tau_mean"]),
        vs_d4="对比 D4：那里为了分辨一个 1.3 个百分点的比例差，"
              "需要 97 个供体才有 80%% 把握，而且 93 个是硬下界。"
              "这里 8 个供体就拿到可达排序精度的 %.0f%%。"
              "差别不在样本量算法，在**问的问题**：秩比量便宜。"
              % (100 * at[8]["frac_of_ceiling"]))


def run_consequence():
    nom = nominal(D6_PRIORS)
    comp = MR.ceiling_compression(nom)
    groups = dict(
        reporter_only=D6_DECISION["n_candidates"] * 2,        # 8 候选 × (未刺激/刺激)
        with_primary=D6_DECISION["n_candidates"] * 2 + 3 * 2 * 3,  # 加 3 候选 × 3 供体 × 2
        note="先用报告细胞筛 8 个，再把前 3 个放到 3 个独立供体的原代上复核。"
             "原表《首轮设计》要的就是'每种背景保留未刺激、刺激对照、刺激加候选，"
             "并留独立原代供体'。",
    )
    return dict(
        compression=comp,
        groups=groups,
        free_fix=dict(
            action="先查亚株与 PTEN 蛋白，换一株 PTEN 完好的",
            cost_groups=0.0,
            note="这是全项目唯一一个**零成本**就能大幅降低失配概率的动作。",
        ),
        safety=dict(
            statement="结构性盲区不随数据量减少。CD28 超激动那一类在报告细胞里"
                      "信号为零，再多 Jurkat 重复也看不见它。"
                      "原表第 28 行写'不得依据虚拟结果省去人源安全评价'，"
                      "本模型给这句话一个数：见 p_false_inert。",
        ),
    )


def main():
    RESULTS.mkdir(exist_ok=True)
    prob, theta, mism = run_probability()
    out = dict(
        demo="D6 Jurkat → 人原代 T 细胞（机制 J1+26+28）",
        model="天花板压缩 + 供体分层的候选打分；判据是**秩**不是量",
        readout="失配 ≝ Jurkat 排第一的候选，在原代功能终点上不在前 %d"
                % D6_DECISION["top_k"],
        probability=prob,
        ablation=run_ablation(),
        ranking=run_ranking(theta, mism),
        tipping=run_tipping(),
        donors=run_donors(),
        consequence=run_consequence(),
    )
    (RESULTS / "d6.json").write_text(json.dumps(out, ensure_ascii=False, indent=1))
    return out


if __name__ == "__main__":
    r = main()
    p = r["probability"]
    print(f"P(选错冠军) = {p['p_mismatch']:.3f}  "
          f"（Jurkat τ={p['tau_jurkat_mean']:.2f} vs 原代 τ={p['tau_primary_mean']:.2f}）")
    print(f"结构性盲区 P(报告读成最不活跃档，原代却最强) = {p['p_false_inert']:.3f}")
    a = r["ablation"]
    print("2×2 消融：")
    for k, v in a["cells"].items():
        print(f"   {k:24s} P={v['p_mismatch']:.3f}  盲区={v['p_false_inert']:.3f}"
              f"  τ={v['tau_jurkat']:.2f}")
    t = r["tipping"]
    print(f"基础张力临界点 {t['basal_star']} （名义 {t['nominal_basal']}）")
    dn = r["donors"]
    print(f"供体数：τ 上限 {dn['tau_ceiling']:.2f}（噪声决定）；"
          f"8 人达 {100 * dn['frac_at_8']:.0f}%，"
          f"{dn['n_donors_for_target']} 人达 95%")
    rk = r["ranking"]
    print("排序（公共随机数）：" + "、".join(
        f"{x['label']} {x['ST_crn']:.2f}" for x in rk["rows"][:3]))
    print("  " + rk["method_note"])
