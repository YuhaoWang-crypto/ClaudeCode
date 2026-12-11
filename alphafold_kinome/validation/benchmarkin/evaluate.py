#!/usr/bin/env python3
"""Does AFK fill the gap where PhosphoSitePlus cannot score a kinase?

benchmarKIN perturbation benchmark (Hernandez-Armenta 2017 collection + Hijazi
2020): 225 experiments, each with known perturbed kinase(s) and the expected
direction of change (sign). Only Ser/Thr and dual-specificity targets.

Settings fixed in advance (same as validation/hijazi2020/combine_psp.py):
AFK top-1 kinase, tier >= medium, residue must match; log2FC clipped +-2;
classic KSEA z; >= 5 measured sites per kinase set. Score = z * sign, so a
correctly recovered target ranks near the top. Percentile = rank / n kinases
tested (lower = better; 0.5 = chance).

Primary analysis (declared before running): experiment-target pairs where PSP
cannot score the target (< 5 measured PSP sites). Is the AFK percentile
better than chance?
"""
import math
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import binomtest, wilcoxon

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from annotate import ksea, load_psp  # noqa: E402

TIERS = ["very low", "low", "medium", "high", "very high"]
CLIP, MIN_SUB = 2.0, 5


def pct_of(res, acc, sign):
    if res is None or res.empty or acc not in set(res.kinase_acc):
        return np.nan, np.nan, 0
    s = res.assign(score=res.z * sign).sort_values("score", ascending=False).reset_index(drop=True)
    i = s.index[s.kinase_acc == acc][0]
    return (i + 1) / len(s), s.score.iloc[i], len(s)


def main(work=None):
    work = work or os.path.join(HERE, "work")
    L = pd.read_csv(f"{work}/sites_long.tsv.gz", sep="\t")
    M = pd.read_csv(f"{work}/meta.tsv", sep="\t")
    M = M[M["class"].isin(["Serine/Threonine", "Dual-specificity"])]
    A = pd.read_csv(f"{work}/afk_long.tsv.gz", sep="\t")
    aa = L.drop_duplicates("key").set_index("key").aa
    A = A[(A["rank"] == 1) & A.tier.isin(TIERS[2:]) & (A.aa == A.key.map(aa))]
    A = A[["key", "kinase", "kinase_acc"]]
    P = load_psp()
    psp_total = P.groupby("kinase_acc").key.nunique()
    afk_kinases = set(A.kinase_acc)

    rows = []
    for exp, g in L[L.exp.isin(M.exp)].groupby("exp"):
        x = g.set_index("key").logFC.clip(-CLIP, CLIP)
        meas = set(x.index)
        Pm, Am = P[P.key.isin(meas)], A[A.key.isin(meas)]
        nP = Pm.groupby("kinase_acc").key.nunique()
        nA = Am.groupby("kinase_acc").key.nunique()
        keepP = set(nP[nP >= MIN_SUB].index)
        fill = pd.concat([Pm[Pm.kinase_acc.isin(keepP)], Am[~Am.kinase_acc.isin(keepP)]])
        res = {"PSP": ksea(x, Pm, MIN_SUB), "AFK": ksea(x, Am, MIN_SUB),
               "fill": ksea(x, fill, MIN_SUB)}
        for _, t in M[M.exp == exp].iterrows():
            r = {"exp": exp, "target": t.target, "sign": t.sign, "n_sites": len(x),
                 "PSP_total": int(psp_total.get(t.target_acc, 0)),
                 "PSP_measured": int(nP.get(t.target_acc, 0)),
                 "AFK_measured": int(nA.get(t.target_acc, 0)),
                 "in_AFK_kinome": t.target_acc in afk_kinases}
            for m, rr in res.items():
                r[f"{m}_pct"], r[f"{m}_score"], r[f"{m}_n"] = pct_of(rr, t.target_acc, t.sign)
            rows.append(r)
    R = pd.DataFrame(rows)
    R.to_csv(os.path.join(HERE, "pair_results.tsv"), sep="\t", index=False)
    report(R)


def describe(v):
    v = v.dropna()
    if len(v) == 0:
        return "n=0"
    w = wilcoxon(v - 0.5, alternative="less").pvalue if len(v) >= 5 else float("nan")
    b = binomtest(int((v < 0.5).sum()), len(v), 0.5, alternative="greater").pvalue
    return (f"n={len(v)}, median pct={v.median():.2f}, mean={v.mean():.2f}, "
            f"better-than-chance {int((v < 0.5).sum())}/{len(v)}, top-10% {int((v <= 0.1).sum())}, "
            f"Wilcoxon p={w:.3g}, sign-test p={b:.3g}")


def report(R):
    out = []
    p = out.append
    R["PSP_testable"] = R.PSP_pct.notna()
    R["AFK_testable"] = R.AFK_pct.notna()
    p(f"S/T + dual-specificity experiment-target pairs: {len(R)} "
      f"({R.exp.nunique()} experiments, {R.target.nunique()} distinct targets)")
    p(f"  PSP can score target: {R.PSP_testable.sum()}   AFK can score: {R.AFK_testable.sum()}   "
      f"kinase-fill can score: {R.fill_pct.notna().sum()}   neither: "
      f"{(~R.PSP_testable & ~R.AFK_testable).sum()}")
    p(f"  targets absent from AFK kinome (e.g. lipid kinases): "
      f"{sorted(R[~R.in_AFK_kinome].target.unique())}")

    gap = R[~R.PSP_testable]
    p("\n## PRIMARY: pairs PSP cannot score (the gap kinase-fill is meant to fill)")
    p(f"  pairs: {len(gap)}; AFK can score {gap.AFK_testable.sum()} of them")
    p("  AFK percentile: " + describe(gap.AFK_pct))
    per_t = gap.groupby("target").AFK_pct.mean()
    p("  per-target mean (removes repeated experiments): " + describe(per_t))
    p("  by target: " + ", ".join(f"{t} {v:.2f} (n={n})" for t, v, n in
                                    zip(per_t.index, per_t.values,
                                        gap.groupby("target").AFK_pct.count().values)
                                    if not math.isnan(v)))

    ok = R[R.PSP_testable & R.AFK_testable]
    p("\n## SECONDARY: pairs both can score — head-to-head")
    p("  PSP: " + describe(ok.PSP_pct))
    p("  AFK: " + describe(ok.AFK_pct))
    p(f"  AFK better than PSP in {int((ok.AFK_pct < ok.PSP_pct).sum())}/{len(ok)} pairs")

    p("\n## OVERALL (untestable pair counted as chance, 0.5)")
    for m in ("PSP", "AFK", "fill"):
        v = R[f"{m}_pct"]
        p(f"  {m:5s} coverage {v.notna().mean():.0%}, mean pct {v.fillna(0.5).mean():.3f}, "
          f"top-10% {int((v <= 0.1).sum())}, better-than-chance {int((v < 0.5).sum())}/{len(v)}")

    lit = R[R.PSP_total < 20]
    p("\n## Literature-understudied targets (< 20 PSP substrates in total)")
    p(f"  targets: {sorted(lit.target.unique())}")
    for m in ("PSP", "AFK", "fill"):
        p(f"  {m:5s}: " + describe(lit[f'{m}_pct']))
    txt = "\n".join(out)
    print(txt)
    with open(os.path.join(HERE, "RESULTS_raw.txt"), "w") as f:
        f.write(txt + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
