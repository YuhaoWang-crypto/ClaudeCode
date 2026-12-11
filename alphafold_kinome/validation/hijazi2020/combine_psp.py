#!/usr/bin/env python3
"""AFK + PhosphoSitePlus combined KSEA on the Hijazi 2020 inhibitor benchmark.

PhosphoSitePlus (PSP) kinase-substrate links are taken from OmniPath
(enz_sub, source token 'PhosphoSite'; PSP licence CC BY-NC-SA 3.0, academic
use). Kinases are matched by UniProt accession.

Fixed settings (declared before looking at results): AFK top-1 kinase,
tier >= medium; log2FC clipped at +-2; classic KSEA z; >= 5 sites per set.

Methods
  A  PSP only
  B  AFK only
  C  union          set_k = PSP_k U AFK_k
  D  kinase-fill    PSP_k if it has >= 5 measured sites, else AFK_k
  E  site-fill      site keeps its PSP kinases; PSP-unannotated sites get AFK top-1
  F  Stouffer       z = (sqrt(nP) zP + sqrt(nA) zA) / sqrt(nP + nA)

Run after run_validation.py (reuses its work dir).
Usage: python combine_psp.py [workdir]
"""
import math
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from annotate import ksea, bh, load_psp  # noqa: E402

TIERS = ["very low", "low", "medium", "high", "very high"]
EXPECTED = {  # inhibitor -> expected inhibited kinases (UniProt)
    "MEK.Trametinib": {"P28482": "MAPK1", "P27361": "MAPK3"},
    "ERK.GDC0994": {"P28482": "MAPK1", "P27361": "MAPK3"},
    "PI3K.GDC0941": {"P31749": "AKT1", "P31751": "AKT2", "Q9Y243": "AKT3"},
    "AKT.AZD5363": {"P31749": "AKT1", "P31751": "AKT2", "Q9Y243": "AKT3"},
    "CDK4.6.LY2835219": {"P11802": "CDK4", "Q00534": "CDK6"},
    "CDK2.1.9.AZD5438": {"P06493": "CDK1", "P24941": "CDK2"},
}
CLIP, MIN_SUB = 2.0, 5


def run_ksea(x, sets):
    """sets: DataFrame key, kinase_acc. Returns kinase_acc-indexed result."""
    r = ksea(x, sets.assign(kinase=sets.kinase_acc)[["key", "kinase", "kinase_acc"]], MIN_SUB)
    return r.set_index("kinase_acc") if len(r) else r


def methods(x, psp, afk):
    measured = set(x.index)
    P = psp[psp.key.isin(measured)]
    A = afk[afk.key.isin(measured)]
    out = {"A PSP only": run_ksea(x, P), "B AFK only": run_ksea(x, A)}
    out["C union"] = run_ksea(x, pd.concat([P, A]).drop_duplicates(["key", "kinase_acc"]))
    nP = P.groupby("kinase_acc").key.nunique()
    keepP = set(nP[nP >= MIN_SUB].index)
    out["D kinase-fill"] = run_ksea(x, pd.concat([P[P.kinase_acc.isin(keepP)],
                                                  A[~A.kinase_acc.isin(keepP)]]))
    out["E site-fill"] = run_ksea(x, pd.concat([P, A[~A.key.isin(set(P.key))]]))
    zp, za = out["A PSP only"], out["B AFK only"]
    idx = zp.index.union(za.index)
    rows = []
    for k in idx:
        num = den = 0.0
        for r in (zp, za):
            if k in r.index:
                num += math.sqrt(r.at[k, "n_sites"]) * r.at[k, "z"]
                den += r.at[k, "n_sites"]
        z = num / math.sqrt(den)
        rows.append({"kinase_acc": k, "z": z, "n_sites": den,
                     "p": math.erfc(abs(z) / math.sqrt(2))})
    st = pd.DataFrame(rows).set_index("kinase_acc")
    st["FDR"] = bh(st.p).values
    out["F Stouffer"] = st
    return out


def score(res, expected):
    r = res.sort_values("z")
    r = r.assign(rank=range(1, len(r) + 1))
    hit = r[r.index.isin(expected)]
    if hit.empty:
        return None
    best = hit.iloc[0]
    return {"rank": int(best["rank"]), "n": len(r), "pct": best["rank"] / len(r),
            "z": best.z, "FDR": best.FDR, "kinase": expected[best.name]}


def main(work=None):
    work = work or os.path.join(HERE, "work")
    psp = load_psp(work)
    L = pd.read_csv(f"{work}/afk/site_kinase_long.tsv", sep="\t")
    L["key"] = L.substrate_acc + ":" + L.site.str[1:]
    afk = L[(L["rank"] == 1) & L.tier.isin(TIERS[2:])][["key", "kinase_acc"]]

    d = pd.read_csv(f"{work}/hijazi2020_MCF7_inhibitors_sites.tsv", sep="\t")
    d = d[~d.SiteID.str.contains("_Y")]
    d["key"] = d.SiteID.str.replace(r"_[ST]", ":", regex=True)
    S = d.groupby("key")[[f"FC_{c}" for c in EXPECTED]].mean()
    S.columns = list(EXPECTED)
    C = S.copy()
    for c in S.columns:
        C[c] = S[c] - S.drop(columns=c).mean(axis=1)
    sites = set(S.index)
    print(f"measured S/T sites {len(sites)}; with PSP kinase {len(sites & set(psp.key))}; "
          f"with AFK top-1 (tier>=medium) {len(sites & set(afk.key))}; "
          f"with either {len(sites & (set(psp.key) | set(afk.key)))}", file=sys.stderr)

    rows = []
    for fcname, X in [("raw", S), ("contrast", C)]:
        for c, exp in EXPECTED.items():
            x = X[c].dropna().clip(-CLIP, CLIP)
            for m, res in methods(x, psp, afk).items():
                s = score(res, exp) if len(res) else None
                rows.append({"FC": fcname, "inhibitor": c, "method": m,
                             **(s or {"rank": None, "n": len(res), "pct": None})})
    R = pd.DataFrame(rows)
    R.to_csv(os.path.join(HERE, "combined_results.tsv"), sep="\t", index=False)

    def cell(r):
        if pd.isna(r["rank"]):
            return "not testable"
        sig = "*" if r.FDR < 0.05 else ""
        return f"{int(r['rank'])}/{int(r.n)} ({r.z:.1f}){sig}"
    for fcname in ("raw", "contrast"):
        sub = R[R.FC == fcname]
        tab = sub.assign(cell=sub.apply(cell, axis=1)).pivot(
            index="method", columns="inhibitor", values="cell")[list(EXPECTED)]
        summ = sub.groupby("method").agg(
            mean_pct=("pct", lambda p: p.fillna(1).mean()),
            top5=("rank", lambda r: int((r <= 5).sum())),
            sig=("FDR", lambda f: int((f < 0.05).sum())))
        tab = tab.join(summ.round(2))
        print(f"\n### FC = {fcname}   (rank/kinases tested (z); * FDR<0.05; "
              f"mean_pct = mean percentile rank, untestable = 1)\n")
        print(tab.to_string())


if __name__ == "__main__":
    main(*sys.argv[1:])
