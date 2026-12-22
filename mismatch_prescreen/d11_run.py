"""D11 — HCT116 / 多柔比星 / pH 与离子分布（机制 12）。

产出同前十条：概率、排序、临界点、后果，全部折算到实验组数。
这一条的特产是**方向**：原表写「若胞内 pH 未知，方向可能不稳定」，
本脚本把这句话做成可以证伪的命题，并给出答案（见 run_direction）。
"""

from __future__ import annotations

import json
import pathlib

import numpy as np

from . import model_partition as MP
from . import sensitivity as SA
from .params import (COST_MEASURE, D11_DECISION, D11_FIXED, D11_PRIORS,
                     D11_SCENARIO, nominal)

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "d11.json"

DELTA_STAR = D11_DECISION["DELTA_STAR_PP"]
DOSE = D11_DECISION["dose_uM"]
N_MC = 4000
N_SALTELLI = 256


def _nom() -> dict:
    p = dict(nominal(D11_PRIORS), **D11_FIXED)
    for k, v in D11_SCENARIO.items():
        p.setdefault(k, v)
    p.setdefault("pH_e", p["pH_e_line"])
    p.setdefault("pH_c", p["pH_c_line"])
    p.setdefault("pH_n", p["pH_c_line"])
    return p


def _rows(theta: dict, i: int) -> dict:
    """从向量化的先验样本里取第 i 行，补上固定量与情境量。"""
    p = {k: float(v[i]) for k, v in theta.items()}
    p.update(D11_FIXED)
    for k, v in D11_SCENARIO.items():
        p.setdefault(k, v)
    p.setdefault("pH_e", p["pH_e_line"])
    p.setdefault("pH_c", p["pH_c_line"])
    p.setdefault("pH_n", p["pH_c_line"])
    return p


# ---------------------------------------------------------------------------


def run_selfcheck() -> dict:
    p = _nom()
    eq = MP.equilibrium_check(p, DOSE)
    ly = MP.lysosome_matters_check(p, DOSE)
    th = MP.base_sign_theorem(p, DOSE)
    mono = MP.monotone_check(p, DOSE)
    return dict(equilibrium=eq, lysosome=ly, sign_theorem=th, monotone=mono)


def run_probability(n: int = N_MC, seed: int = 11) -> dict:
    theta = SA.prior_sample(D11_PRIORS, n, seed=seed)
    gaps = np.empty(n)
    accum_l = np.empty(n)
    accum_t = np.empty(n)
    for i in range(n):
        g = MP.gap(_rows(theta, i), DOSE)
        gaps[i] = g["gap_pp"]
        accum_l[i] = g["cell_accum_cellline"]
        accum_t[i] = g["cell_accum_tissue"]
    mism = np.abs(gaps) > DELTA_STAR
    p_hat = float(mism.mean())
    se = float(np.sqrt(p_hat * (1 - p_hat) / n))
    hist, edges = np.histogram(gaps, bins=40)
    return dict(
        p_mismatch=p_hat, ci=[p_hat - 1.96 * se, p_hat + 1.96 * se],
        n_mc=n, delta_star_pp=DELTA_STAR,
        p_negative=float((gaps < 0).mean()),
        p_tissue_worse=float((gaps > DELTA_STAR).mean()),
        p_tissue_better=float((gaps < -DELTA_STAR).mean()),
        gap_pp_quantiles=[float(x) for x in
                          np.quantile(gaps, [0.05, 0.25, 0.5, 0.75, 0.95])],
        gap_hist=dict(counts=[int(c) for c in hist],
                      edges=[float(e) for e in edges]),
        accum_cellline_quantiles=[float(x) for x in
                                  np.quantile(accum_l, [0.05, 0.5, 0.95])],
        accum_tissue_quantiles=[float(x) for x in
                                np.quantile(accum_t, [0.05, 0.5, 0.95])],
        theta=theta, gap=gaps, mismatch=mism,
    )


def run_direction() -> dict:
    """原表那句「方向可能不稳定」，到底成不成立。"""
    p = _nom()
    th = MP.base_sign_theorem(p, DOSE, n=19)
    flip = MP.pH_c_flip(p, DOSE)
    charge = MP.charge_flip(p, DOSE)
    bflip = MP.beta_flip(p, DOSE, 0.0, 3.0)

    # beta 扫描：溶酶体耦合最多能把落差压掉多少（看它会不会饱和）
    bscan = []
    for b in np.linspace(0.0, 3.0, 13):
        g = MP.gap(dict(p, beta_lyso=float(b)), DOSE)
        bscan.append(dict(beta=float(b), gap_pp=g["gap_pp"],
                          pH_l_tissue=g["pH_l_tissue"],
                          E_tissue=g["E_tissue"]))

    # 胞质 pH 扫描（胞外钉在组织值）
    cscan = []
    for pc in np.linspace(6.3, 7.8, 31):
        g = MP.gap(dict(p, pH_c_tissue=float(pc)), DOSE)
        cscan.append(dict(pH_c=float(pc), gap_pp=g["gap_pp"],
                          E_tissue=g["E_tissue"]))

    return dict(
        sign_theorem=th, pH_c_flip=flip, charge=charge, beta_flip=bflip,
        beta_scan=bscan, pH_c_scan=cscan,
        verdict=("在这套模型里，弱碱 + 组织「外酸内碱」⇒ 落差**恒正**，"
                 "方向是稳的。原表「若胞内 pH 未知，方向可能不稳定」这一句"
                 "在弱碱上不成立：胞内 pH 不确定影响的是**幅度**，不是符号。"
                 "真正决定方向的是**电荷类型** —— 换成弱酸，同一套 pH 下"
                 "组织反而略占优。"),
    )


def run_three_arms() -> dict:
    """「只酸化培养液」这个常做的实验，能复现多少真实失配。"""
    p = _nom()
    A = MP.inhibition(dict(p, pH_e=p["pH_e_line"], pH_c=p["pH_c_line"],
                           pH_n=p["pH_c_line"] + p["dpH_nuc"]), DOSE)
    B = MP.inhibition(dict(p, pH_e=p["pH_e_tissue"], pH_c=p["pH_c_line"],
                           pH_n=p["pH_c_line"] + p["dpH_nuc"]), DOSE)
    C = MP.inhibition(dict(p, pH_e=p["pH_e_tissue"], pH_c=p["pH_c_tissue"],
                           pH_n=p["pH_c_tissue"] + p["dpH_nuc"]), DOSE)
    true_gap = 100.0 * (A - C)
    seen = 100.0 * (A - B)
    return dict(
        E_standard=A, E_acidified_medium_only=B, E_true_tissue=C,
        true_gap_pp=true_gap, gap_seen_pp=seen,
        missed_pp=100.0 * (B - C),
        frac_reproduced=float(seen / true_gap) if abs(true_gap) > 1e-9 else 0.0,
        note=("A = 标准培养；B = 只把培养液酸化到组织水平（最常做的那个对照）；"
              "C = 连胞质 pH 一起换成组织值。B 复现了大部分但不是全部，"
              "缺口就是「胞内 pH 没测」的代价。"),
    )


def run_dose() -> dict:
    """剂量扫描：P-gp 会饱和，所以落差不是剂量无关的。"""
    p = _nom()
    rows = []
    for d in np.geomspace(0.05, 50.0, 25):
        g = MP.gap(p, float(d))
        rows.append(dict(dose=float(d), gap_pp=g["gap_pp"],
                         E_cellline=g["E_cellline"], E_tissue=g["E_tissue"],
                         accum_cellline=g["cell_accum_cellline"],
                         accum_tissue=g["cell_accum_tissue"]))
    best = max(rows, key=lambda r: r["gap_pp"])
    inside = [r for r in rows if r["gap_pp"] > DELTA_STAR]
    return dict(rows=rows, best_dose=best["dose"], best_gap_pp=best["gap_pp"],
                window_lo=inside[0]["dose"] if inside else None,
                window_hi=inside[-1]["dose"] if inside else None,
                window_fold=(inside[-1]["dose"] / inside[0]["dose"]
                             if inside else None))


def run_tipping() -> dict:
    p = _nom()

    def metric(key):
        def f(x):
            x = np.atleast_1d(np.asarray(x, float))
            out = np.empty(x.size)
            for i, v in enumerate(x):
                out[i] = MP.gap(dict(p, **{key: float(v)}), DOSE)["gap_pp"]
            return out
        return f

    tips = {}
    for k, spec in D11_PRIORS.items():
        try:
            t = SA.tipping_point(metric(k), p[k], spec,
                                 threshold=DELTA_STAR, n_scan=61)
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
                nominal_gap_pp=float(MP.gap(p, DOSE)["gap_pp"]),
                n_two_sided=n2)


def run_ranking(theta: dict, mism: np.ndarray) -> dict:
    keys, A, B, ABs = SA.saltelli_matrices(D11_PRIORS, N_SALTELLI, seed=23)

    def run(mat):
        n = mat[keys[0]].size
        out = np.empty(n)
        for i in range(n):
            out[i] = MP.gap(_rows(mat, i), DOSE)["gap_pp"]
        return out

    yA, yB = run(A), run(B)
    yABs = [run(m) for m in ABs]
    cont = SA.sobol_indices(yA, yB, yABs, keys)
    dec = SA.sobol_indices((np.abs(yA) > DELTA_STAR).astype(float),
                           (np.abs(yB) > DELTA_STAR).astype(float),
                           [(np.abs(y) > DELTA_STAR).astype(float)
                            for y in yABs], keys)
    ev = SA.evppi(theta, mism, D11_PRIORS, D11_DECISION["cost_keep_arm"],
                  D11_DECISION["cost_missed"])

    rows = []
    for k in keys:
        spec = D11_PRIORS[k]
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
    p_star = D11_DECISION["cost_keep_arm"] / D11_DECISION["cost_missed"]
    return dict(rows=rows, p_prior=p_prior, p_star=p_star,
                ST_sum_decision=float(sum(dec[k]["ST"] for k in keys)),
                ST_sum_gap=float(sum(cont[k]["ST"] for k in keys)),
                n_model_evals=int(yA.size * (2 + len(keys))))


def run_consequence() -> dict:
    p = _nom()
    g = MP.gap(p, DOSE)
    three = run_three_arms()
    # 哪些读数分得开、哪些分不开
    readouts = [
        dict(readout="培养液药物浓度", informative=False,
             why="两边按定义相同（同一剂量），这是出发点不是读数。"),
        dict(readout="整细胞药量（流式 / HPLC）", informative=True,
             why=(f"细胞系 {g['cell_accum_cellline']:.1f}× vs 组织 "
                  f"{g['cell_accum_tissue']:.1f}×，差 "
                  f"{g['cell_accum_cellline'] / max(g['cell_accum_tissue'], 1e-9):.1f} 倍，"
                  "容易测且差别大。但它把溶酶体里的药也算进去了，"
                  "而那部分不杀细胞 —— 见下一行。")),
        dict(readout="核内药物分布（共聚焦）", informative=True,
             why=("原表第 10 列点名要的就是它。核内结合量才是驱动损伤的量，"
                  "整细胞药量会被溶酶体那一坨带偏。")),
        dict(readout="只测培养液 pH", informative="partly",
             why=(f"只把培养液酸化能复现真实失配的 "
                  f"{100 * three['frac_reproduced']:.0f}%，"
                  f"剩下 {three['missed_pp']:.1f} 个百分点要靠测胞内 pH 才看得到。")),
        dict(readout="荧光强度当浓度用", informative=False,
             why=("多柔比星自发荧光是 pH 敏感的 —— 原表第 10 列专门警告过。"
                  "不做 pH 校正时，信号变化里混着浓度和质子化态两件事。")),
    ]
    return dict(nominal_gap_pp=g["gap_pp"], three_arms=three,
                accum_fold=float(g["cell_accum_cellline"]
                                 / max(g["cell_accum_tissue"], 1e-9)),
                nuclear_fold=float(g["B_cellline"] / max(g["B_tissue"], 1e-9)),
                readouts=readouts)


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
        demo="D11",
        title="HCT116 结直肠癌 / 多柔比星 / 胞内外 pH",
        mechanisms=["12 酸碱度和离子分布"],
        model=("四室（培养液/胞质/核/溶酶体）弱电解质分配的**通量平衡稳态**："
               "只有中性态透膜（Henderson–Hasselbalch），"
               "P-gp 外排与溶酶体胞吐两条不可逆损失把平衡态推成非平衡稳态，"
               "核内再叠一层 DNA 结合"),
        criterion=(f"失配 ≝ 两情境的相对抑制率落差绝对值 > {DELTA_STAR:.0f} 个百分点"),
        decision=D11_DECISION,
        priors={k: dict(v) for k, v in D11_PRIORS.items()},
        nominal=_nom(),
        selfcheck=sc,
        probability=pr,
        direction=run_direction(),
        three_arms=run_three_arms(),
        dose=run_dose(),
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
