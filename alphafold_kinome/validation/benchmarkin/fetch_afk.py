#!/usr/bin/env python3
"""Fetch AFK predictions for every S/T site in work/sites_long.tsv.gz into the
shared sqlite cache, then write work/afk_long.tsv.gz (key, rank, kinase, P, tier)."""
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from annotate import fetch_all  # noqa: E402


def main(work=None):
    work = work or os.path.join(HERE, "work")
    keys = sorted(pd.read_csv(f"{work}/sites_long.tsv.gz", sep="\t", usecols=["key"]).key.unique())
    res = fetch_all(keys, workers=8)
    rows = [{"key": k, "aa": r["aa"], "tier": r["tier"], "ETD10": r["etd"], "rank": i + 1,
             "kinase": x[0], "kinase_acc": x[1], "P": x[2]}
            for k in keys if (r := res.get(k)) for i, x in enumerate(r["k"][:3])]
    pd.DataFrame(rows).to_csv(f"{work}/afk_long.tsv.gz", sep="\t", index=False)
    print(f"{sum(1 for k in keys if res.get(k))}/{len(keys)} sites have AFK predictions",
          file=sys.stderr)


if __name__ == "__main__":
    main(*sys.argv[1:])
