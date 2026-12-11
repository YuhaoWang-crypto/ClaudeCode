#!/usr/bin/env python3
"""Accuracy-only check: union / Stouffer / site-fill vs PSP on pairs PSP can score."""
import os
import pandas as pd
from scipy.stats import wilcoxon
HERE = os.path.dirname(os.path.abspath(__file__))
S = pd.read_csv(os.path.join(HERE, "strategy_results.tsv"), sep="\t")
lines = []
for other in ("C union", "E site-fill", "F Stouffer", "B AFK only"):
    for label, d in [("all", S), ("hernandez", S[S.coll == "hernandez"]), ("hijazi", S[S.coll == "hijazi"])]:
        d = d[d["A PSP only"].notna() & d[other].notna()]
        dd = d[other] - d["A PSP only"]
        t = d.groupby("target")[["A PSP only", other]].mean()
        td = t[other] - t["A PSP only"]
        lines.append(f"{other:12s} vs PSP [{label:9s}] pairs {len(d):3d}: median {d[other].median():.2f} vs "
                     f"{d['A PSP only'].median():.2f}, better {int((dd < 0).sum())}/{len(d)}, "
                     f"p={wilcoxon(dd).pvalue:.3g} | targets {len(t)}: better {int((td < 0).sum())}/{len(t)}, "
                     f"p={wilcoxon(td).pvalue:.3g}")
gap = S[S["A PSP only"].isna()]
for m in ("B AFK only", "C union", "E site-fill"):
    v = gap[m].dropna()
    lines.append(f"PSP-gap pairs, {m}: scored {len(v)}/{len(gap)}, median {v.median():.2f}, "
                 f"better-than-chance {int((v < .5).sum())}/{len(v)}")
txt = "\n".join(lines); print(txt)
open(os.path.join(HERE, "RESULTS_union_check.txt"), "w").write(txt + "\n")
