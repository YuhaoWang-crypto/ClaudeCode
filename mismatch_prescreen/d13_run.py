"""D13 — BRAF 黑色素瘤 / RAF 抑制剂 / 基质硬度与机械记忆（机制 13 + 21 + 14）。

这一条的特产是**符号**。D11 证明了弱碱药物的落差恒正，符号翻不了；
这里恰恰相反：落差的符号由组织刚度决定，而刚度正是成纤维细胞重塑所改的量。
原表第 14 行「不同三维体系的变化方向**可相反**」在数学上就是这件事。
"""

from __future__ import annotations

import json
import pathlib

import numpy as np

from . import model_clutch as MC
from . import sensitivity as SA
from .params import (COST_MEASURE, D13_DECISION, D13_FIXED, D13_PRIORS,
                     D13_SCENARIO, nominal)

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "d13.json"

DELTA_STAR = D13_DECISION["DELTA_STAR_PP"]
N_MC = 3000
N_SALTELLI = 128


def _nom() -> dict:
    return dict(nominal(D13_PRIORS), **D13_FIXED, **D13_SCENARIO)


def _rows(theta: dict, i: int) -> dict:
    p = dict(D13_FIXED, **D13_SCENARIO)
    for k, v in theta.items():
        p[k] = float(np.atleast_1d(v)[i]) if np.ndim(v) else float(v)
    return p


def run_selfcheck() -> dict:
    p = _nom()
    bi = MC.biphasic_check(p)
    mem = MC.memory_check(p)
    # 向量化与逐点一致
    E = np.geomspace(1.0, 1e5, 25)
    tv = np.asarray(MC.traction(p, E))
    ts = np.array([float(MC.traction(p, float(e))) for e in E])
    return dict(biphasic=bi, memory=mem,
                vectorized_max_rel_err=float(
                    np.max(np.abs(tv - ts) / np.maximum(np.abs(ts), 1e-12))))


def run_probability(n: int = N_MC, seed: int = 13) -> dict:
    theta = SA.prior_sample(D13_PRIORS, n, seed=seed)
    gaps = np.empty(n)
    for i in range(n):
        try:
            gaps[i] = MC.gap(_rows(theta, i))["gap_pp"]
        except Exception:                             # noqa: BLE001
            gaps[i] = np.nan
    ok = np.isfinite(gaps)
    g = gaps[ok]
    mism = np.abs(gaps) > DELTA_STAR
    pm = float(mism[ok].mean())
    se = float(np.sqrt(pm * (1 - pm) / ok.sum()))
    return dict(
        n_mc=n, n_valid=int(ok.sum()), delta_star_pp=DELTA_STAR,
        p_mismatch=pm, ci=[pm - 1.96 * se, pm + 1.96 * se],
        # 这一条的关键三个数：两个方向各占多少
        p_tissue_resistant=float((g > DELTA_STAR).mean()),
        p_tissue_sensitive=float((g < -DELTA_STAR).mean()),
        p_gap_positive=float((g > 0).mean()),
        gap_pp_quantiles=[float(np.quantile(g, q))
                          for q in (0.05, 0.25, 0.5, 0.75, 0.95)],
        gap_hist=np.histogram(np.clip(g, -100, 100), bins=40,
                              range=(-100, 100))[0].tolist(),
        theta=theta, mismatch=mism)


def run_sign() -> dict:
    """符号翻转的那个刚度 —— 这一条的核心。"""
    p = _nom()
    sc = MC.sign_flip_stiffness(p)
    rows = [dict(E=float(e), gap_pp=float(g))
            for e, g in zip(sc["E_scan"][::12], sc["gap_scan"][::12])]
    bi = MC.biphasic_check(p)
    # 两个情境各自的牵引力
    T_plastic = float(np.asarray(MC.traction(p, p["E_plastic"],
                                             p["ligand_plastic"])).ravel()[0])
    T_tissue = float(np.asarray(MC.traction(p, p["E_tissue"],
                                            p["ligand_tissue"])).ravel()[0])
    g = MC.gap(p)
    return dict(
        rows=rows, sign_flips=sc["sign_flips"], n_flips=sc["n_flips"],
        gap_at_soft=sc["gap_at_soft"], gap_at_stiff=sc["gap_at_stiff"],
        gap_min=sc["gap_min"], gap_max=sc["gap_max"],
        E_at_min=sc["E_at_min"], E_at_max=sc["E_at_max"],
        E_optimal_traction=bi["E_optimal"], biphasic=bi["is_biphasic"],
        fold_over_soft=bi["fold_over_soft"], fold_over_stiff=bi["fold_over_stiff"],
        T_plastic=T_plastic, T_tissue=T_tissue,
        T_plastic_vs_optimum=float(T_plastic / max(bi["T_max"], 1e-12)),
        nominal=g)


def run_memory() -> dict:
    """机制 21：同终末基底、不同历史的两组。"""
    p = _nom()
    wash = MC.washout_time(p)
    rows = []
    for T in (6.0, 12.0, 24.0, 48.0, 72.0, 120.0, 168.0, 336.0):
        hp = MC.history_pair(p, T)
        rows.append(dict(T_read_h=T, **{k: v for k, v in hp.items()
                                        if k != "T_read_h"}))
    # 读数时间越晚，历史造成的假差异越小
    at_std = [r for r in rows if r["T_read_h"] == p["T_adapt"]][0]
    # 记忆占"软基底效应"的多少
    g_mem = MC.gap(p, use_memory=True)["gap_pp"]
    g_eq = MC.gap(p, use_memory=False)["gap_pp"]
    return dict(rows=rows, washout=wash,
                artifact_at_standard_pp=at_std["history_artifact_pp"],
                gap_with_memory_pp=g_mem, gap_equilibrated_pp=g_eq,
                memory_contribution_pp=g_mem - g_eq,
                T_adapt_h=p["T_adapt"])


def run_precision() -> dict:
    """软基底上对照长得慢 —— 那一组要做多久、做几个平行。"""
    p = _nom()
    out = {}
    for name, E in (("组织（名义）", p["E_tissue"]),
                    ("未重塑 1 kPa", 1.0), ("重塑 50 kPa", 50.0)):
        q = dict(p, E_tissue=E)
        out[name] = MC.control_growth_penalty(q)
    return out


def run_tipping() -> dict:
    p = _nom()

    def metric(key):
        def f(th):
            x = np.atleast_1d(np.asarray(th[key], float))
            out = np.empty(x.size)
            for i, v in enumerate(x):
                try:
                    out[i] = MC.gap(dict(p, **{key: float(v)}))["gap_pp"]
                except Exception:                     # noqa: BLE001
                    out[i] = np.nan
            return out
        return f

    tips = {}
    for k, spec in D13_PRIORS.items():
        try:
            t = SA.tipping_point(metric(k), p, k, DELTA_STAR, spec, n_scan=61)
            t.update(label=spec["label"], unit=spec["unit"],
                     provenance=spec["provenance"], assay=spec["assay"])
            tips[k] = t
        except Exception as exc:                      # noqa: BLE001
            tips[k] = dict(error=str(exc), label=spec["label"])
    # 还要一类临界点：使落差**变号**的（跨 0，不是跨判据）
    zero_tips = {}
    for k, spec in D13_PRIORS.items():
        try:
            t = SA.tipping_point(metric(k), p, k, 0.0, spec, n_scan=61)
            t.update(label=spec["label"], unit=spec["unit"])
            zero_tips[k] = t
        except Exception as exc:                      # noqa: BLE001
            zero_tips[k] = dict(error=str(exc), label=spec["label"])
    n2 = sum(1 for v in tips.values()
             if isinstance(v, dict) and v.get("two_sided"))
    n_sign = sum(1 for v in zero_tips.values()
                 if isinstance(v, dict) and v.get("crossings"))
    return dict(params=tips, sign_params=zero_tips, nominal=p,
                nominal_gap_pp=float(MC.gap(p)["gap_pp"]),
                n_two_sided=n2, n_sign_flipping=n_sign)


def run_ranking(theta: dict, mism: np.ndarray) -> dict:
    keys, A, B, ABs = SA.saltelli_matrices(D13_PRIORS, N_SALTELLI, seed=31)

    def run(mat):
        n = mat[keys[0]].size
        out = np.empty(n)
        for i in range(n):
            try:
                out[i] = MC.gap(_rows(mat, i))["gap_pp"]
            except Exception:                         # noqa: BLE001
                out[i] = 0.0
        return out

    yA, yB = run(A), run(B)
    yABs = [run(m) for m in ABs]
    cont = SA.sobol_indices(yA, yB, yABs, keys)
    dec = SA.sobol_indices((np.abs(yA) > DELTA_STAR).astype(float),
                           (np.abs(yB) > DELTA_STAR).astype(float),
                           [(np.abs(y) > DELTA_STAR).astype(float)
                            for y in yABs], keys)
    # 第三套排序：对**符号**的敏感性（这一条独有）
    sgn = SA.sobol_indices((yA > 0).astype(float), (yB > 0).astype(float),
                           [(y > 0).astype(float) for y in yABs], keys)
    ev = SA.evppi(theta, mism, D13_PRIORS, D13_DECISION["cost_keep_arm"],
                  D13_DECISION["cost_missed"])

    rows = []
    for k in keys:
        spec = D13_PRIORS[k]
        cost = COST_MEASURE.get(spec["provenance"], 1.0)
        rows.append(dict(
            key=k, label=spec["label"], provenance=spec["provenance"],
            assay=spec["assay"], unit=spec["unit"],
            S1_gap=cont[k]["S1"], ST_gap=cont[k]["ST"],
            S1_decision=dec[k]["S1"], ST_decision=dec[k]["ST"],
            ST_sign=sgn[k]["ST"],
            evppi_groups=ev[k]["evppi_groups"], cost_groups=cost,
            net_groups=ev[k]["evppi_groups"] - cost))
    rows.sort(key=lambda r: -r["ST_decision"])
    p_prior = float(mism.mean())
    return dict(rows=rows, p_prior=p_prior,
                p_star=D13_DECISION["cost_keep_arm"] / D13_DECISION["cost_missed"],
                ST_sum_decision=float(sum(dec[k]["ST"] for k in keys)),
                ST_sum_sign=float(sum(sgn[k]["ST"] for k in keys)),
                evpi_groups=float(ev["_evpi_groups"]) if "_evpi_groups" in ev
                else float("nan"),
                n_model_evals=int(yA.size * (2 + len(keys))))


def run_consequence() -> dict:
    p = _nom()
    g = MC.gap(p)
    # 原表第 8 列要的：两种硬度的溶剂对照及药物
    arms = {}
    for name, E in (("硬塑料", p["E_plastic"]), ("未重塑 1 kPa", 1.0),
                    ("名义组织", p["E_tissue"]), ("重塑 50 kPa", 50.0)):
        q = dict(p, E_tissue=E)
        gg = MC.gap(q)
        arms[name] = dict(
            E_kPa=float(E), inhibition=gg["E_tissue"],
            traction=float(np.asarray(
                MC.traction(q, E, q["ligand_tissue"])).ravel()[0]),
            pFAK=float(np.asarray(MC.pFAK(q, E, q["ligand_tissue"])).ravel()[0]))
    return dict(nominal_gap_pp=g["gap_pp"], arms=arms,
                E_cellline=g["E_cellline"], E_tissue=g["E_tissue"])


def _clean(o):
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()
                if k not in ("theta", "mismatch", "E_scan", "gap_scan",
                             "trajectory")}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return _clean(o.tolist())
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, float) and not np.isfinite(o):
        return None
    return o


def main() -> dict:
    pr = run_probability()
    out = dict(
        demo="D13",
        title="BRAF 黑色素瘤 / RAF 抑制剂 / 基质硬度与机械记忆",
        mechanisms="13 基质硬度与黏附 + 21 机械记忆 + 14 二维与三维结构",
        model="分子离合器（力-寿命耦合的平均场）+ 一阶机械记忆 + FAK/ERK 回补",
        criterion=f"相对抑制率落差绝对值 > {DELTA_STAR:g} 个百分点（双向，事先锁定）",
        decision=dict(D13_DECISION),
        priors={k: {kk: vv for kk, vv in v.items()} for k, v in D13_PRIORS.items()},
        nominal=_nom(),
        selfcheck=run_selfcheck(),
        probability={k: v for k, v in pr.items()
                     if k not in ("theta", "mismatch")},
        sign=run_sign(),
        memory=run_memory(),
        precision=run_precision(),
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
