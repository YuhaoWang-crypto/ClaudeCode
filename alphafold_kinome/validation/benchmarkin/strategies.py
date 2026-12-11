#!/usr/bin/env python3
"""Robustness checks on the benchmarKIN result: paired AFK-vs-PSP tests with
per-target aggregation, the two independent sub-collections (Hernandez vs
Hijazi), and the six combination strategies from validation/hijazi2020."""
import math
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(HERE, "..", "hijazi2020"))
from annotate import load_psp  # noqa: E402
from combine_psp import methods  # noqa: E402  (A..F strategies, same settings)

TIERS = ["very low", "low", "medium", "high", "very high"]


def pct(res, acc, sign):
    if res is None or len(res) == 0 or acc not in res.index:
        return np.nan
    s = (res.z * sign).sort_values(ascending=False)
    return (list(s.index).index(acc) + 1) / len(s)


def main(work=None):
    work = work or os.path.join(HERE, "work")
    R = pd.read_csv(os.path.join(HERE, "pair_results.tsv"), sep="\t")
    R["coll"] = R.exp.str.split(":").str[0]
    out = []
    p = out.append

    p("## 1. Paired AFK vs PSP on pairs both can score")
    both = R[R.PSP_pct.notna() & R.AFK_pct.notna()]
    for label, d in [("all", both)] + [(c, both[both.coll == c]) for c in ("hernandez", "hijazi")]:
        dd = d.AFK_pct - d.PSP_pct
        t = d.groupby("target")[["AFK_pct", "PSP_pct"]].mean()
        td = t.AFK_pct - t.PSP_pct
        p(f"  {label:9s} pairs n={len(d)}: median AFK {d.AFK_pct.median():.2f} vs PSP "
          f"{d.PSP_pct.median():.2f}; AFK better {int((dd < 0).sum())}/{len(d)}; paired "
          f"Wilcoxon p={wilcoxon(dd).pvalue:.3g} | per-target n={len(t)}: AFK better "
          f"{int((td < 0).sum())}/{len(t)}, p={wilcoxon(td).pvalue:.3g}")

    p("\n## 2. Six strategies (mean percentile, untestable = 0.5; per-target averaged in [])")
    M = pd.read_csv(f"{work}/meta.tsv", sep="\t")
    M = M[M["class"].isin(["Serine/Threonine", "Dual-specificity"])]
    L = pd.read_csv(f"{work}/sites_long.tsv.gz", sep="\t")
    A = pd.read_csv(f"{work}/afk_long.tsv.gz", sep="\t")
    aa = L.drop_duplicates("key").set_index("key").aa
    A = A[(A["rank"] == 1) & A.tier.isin(TIERS[2:]) & (A.aa == A.key.map(aa))][["key", "kinase_acc"]]
    P = load_psp()[["key", "kinase_acc"]]
    rows = []
    for exp, g in L[L.exp.isin(M.exp)].groupby("exp"):
        x = g.set_index("key").logFC.clip(-2, 2)
        res = methods(x, P, A)
        for _, t in M[M.exp == exp].iterrows():
            rows.append({"exp": exp, "target": t.target,
                         **{m: pct(r, t.target_acc, t.sign) for m, r in res.items()}})
    S = pd.DataFrame(rows)
    S["coll"] = S.exp.str.split(":").str[0]
    S.to_csv(os.path.join(HERE, "strategy_results.tsv"), sep="\t", index=False)
    ms = [c for c in S.columns if c[:2] in ("A ", "B ", "C ", "D ", "E ", "F ")]
    for label, d in [("all", S), ("hernandez", S[S.coll == "hernandez"]),
                     ("hijazi", S[S.coll == "hijazi"])]:
        per_t = d.groupby("target")[ms].mean()
        p(f"  [{label}: {len(d)} pairs, {d.target.nunique()} targets]")
        for m in ms:
            v = d[m]
            p(f"    {m:14s} coverage {v.notna().mean():4.0%}  mean pct {v.fillna(.5).mean():.3f} "
              f"[{per_t[m].fillna(.5).mean():.3f}]  top-10% {int((v <= .1).sum()):3d}")
    txt = "\n".join(out)
    print(txt)
    with open(os.path.join(HERE, "RESULTS_strategies.txt"), "w") as f:
        f.write(txt + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
