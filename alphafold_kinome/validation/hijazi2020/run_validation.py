#!/usr/bin/env python3
"""Validate AFK-based KSEA on public data: Hijazi et al. 2020 (Nat Biotech 38:493).

MCF-7 cells, 6 kinase inhibitors vs DMSO (Supplementary Dataset 5 = MOESM7).
The expected (on-target) kinase is known for each inhibitor, so the test is
blind: does AFK-KSEA rank the target kinase among the most inhibited?

Steps
  1. download MOESM4 (site IDs) + MOESM7 (fold changes, p-values, authors' KSEA)
  2. build a site-level table (multi-site peptides expanded; duplicates averaged)
  3. annotate every site with AFK via ../../annotate.py (cached)
  4. score KSEA under several pre-declared settings, in two variants:
     raw FC vs DMSO, and "contrast" (FC minus the mean of the other 5
     inhibitors, removing the shared-DMSO-control component)
  5. compare with the authors' PhosphoSitePlus-based KSEA (sheet ksea_psite)

Usage:  python run_validation.py [workdir]
"""
import math
import os
import re
import subprocess
import sys
import urllib.request

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from annotate import ksea, _ctx  # noqa: E402

BASE = ("https://static-content.springer.com/esm/art%3A10.1038%2Fs41587-019-0391-9/"
        "MediaObjects/41587_2019_391_MOESM{}_ESM.xlsm")
EXPECTED = {"MEK.Trametinib": ["MAPK1", "MAPK3"],
            "ERK.GDC0994": ["MAPK1", "MAPK3"],
            "PI3K.GDC0941": ["AKT1", "AKT2", "AKT3"],
            "AKT.AZD5363": ["AKT1", "AKT2", "AKT3"],
            "CDK4.6.LY2835219": ["CDK4", "CDK6"],
            "CDK2.1.9.AZD5438": ["CDK1", "CDK2"]}
TIERS = ["very low", "low", "medium", "high", "very high"]
SETTINGS = [  # (top-K, min tier, min P, statistic, FC clip)
    (3, "medium", 0, "mean", None), (1, "medium", 0, "mean", None),
    (1, "high", 0, "mean", None), (1, "medium", 0, "mean", 2),
    (1, "high", 0, "mean", 2), (1, "medium", 0, "rank", None),
    (1, "high", 0, "rank", None)]


def download(work):
    for i in (4, 7):
        dst = f"{work}/MOESM{i}.xlsm"
        if not os.path.exists(dst):
            print(f"downloading MOESM{i} ...", file=sys.stderr)
            req = urllib.request.Request(BASE.format(i), headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=600, context=_ctx()) as r, \
                    open(dst, "wb") as f:
                f.write(r.read())


def build_sites(work):
    out = f"{work}/hijazi2020_MCF7_inhibitors_sites.tsv"
    if os.path.exists(out):
        return out
    ids = pd.read_excel(f"{work}/MOESM4.xlsm", sheet_name="ids")
    fold = pd.read_excel(f"{work}/MOESM7.xlsm", sheet_name="folds")
    pv = pd.read_excel(f"{work}/MOESM7.xlsm", sheet_name="pvalues")
    pmap = {}
    for db, gs, acc in zip(*(ids[c].fillna("").astype(str) for c in
                             (ids.columns[0], ids.columns[1], "Accessions"))):
        a = acc.split(";")[0].strip()
        sites = [(m.group(1), m.group(2), int(m.group(3)))
                 for m in re.finditer(r"([^;()]+)\(([STY])(\d+)\)", gs)]
        if re.match(r"^[A-Z0-9]{6,10}(-\d+)?$", a) and sites:
            for p in db.split(";"):
                if p:
                    pmap.setdefault(p, (a, sites))
    comps = [c for c in fold.columns if c != "ids"]
    rows = []
    for i, r in fold.iterrows():
        hit = next((pmap[p] for p in str(r.ids).split(";") if p in pmap), None)
        if not hit:
            continue
        a, sites = hit
        for g, aa, pos in sites:
            x = {"SiteID": f"{a}_{aa}{pos}", "Gene": g, "n_sites_on_peptide": len(sites)}
            for c in comps:
                x["FC_" + c.split("_vs")[0]] = r[c]
                x["p_" + c.split("_vs")[0]] = pv.loc[i, c]
            rows.append(x)
    pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
    return out


def main(work=None):
    work = work or os.path.join(HERE, "work")
    os.makedirs(work, exist_ok=True)
    download(work)
    table = build_sites(work)
    ann = f"{work}/afk"
    if not os.path.exists(f"{ann}/site_kinase_long.tsv"):
        subprocess.run([sys.executable, os.path.join(HERE, "..", "..", "annotate.py"), table,
                        "--site-col", "SiteID", "--out", ann], check=True)

    d = pd.read_csv(table, sep="\t")
    d = d[~d.SiteID.str.contains("_Y")]
    d["key"] = d.SiteID.str.replace(r"_[ST]", ":", regex=True)
    S = d.groupby("key")[[f"FC_{c}" for c in EXPECTED]].mean()
    S.columns = list(EXPECTED)
    C = S.copy()
    for c in S.columns:
        C[c] = S[c] - S.drop(columns=c).mean(axis=1)
    L = pd.read_csv(f"{ann}/site_kinase_long.tsv", sep="\t")
    L["key"] = L.substrate_acc + ":" + L.site.str[1:]

    rows = []
    for fcname, X in [("raw", S), ("contrast", C)]:
        for topk, tier, pmin, stat, clip in SETTINGS:
            A = L[(L["rank"] <= topk) & L.tier.isin(TIERS[TIERS.index(tier):])
                  & (L.P >= pmin)][["key", "kinase", "kinase_acc"]]
            row = {"FC": fcname, "setting": f"top{topk}, tier≥{tier}, {stat}"
                   + (f", clip±{clip}" if clip else "")}
            for c, ks in EXPECTED.items():
                x = X[c].dropna()
                x = x.clip(-clip, clip) if clip else x
                r = ksea(x, A, 5, stat).sort_values("z").reset_index(drop=True)
                hit = r[r.kinase.isin(ks)]
                row[c] = (f"{hit.index.min() + 1}/{len(r)} ({hit.z.iloc[0]:.1f})"
                          if len(hit) else "not testable")
            rows.append(row)
    res = pd.DataFrame(rows)

    raw = pd.read_excel(f"{work}/MOESM7.xlsm", sheet_name="ksea_psite", header=None)
    hdr = raw.iloc[1].tolist()
    psp = raw.iloc[2:, :7].copy()
    psp.columns = ["kinase"] + [h.split("_vs")[0] for h in hdr[1:7]]
    prow = {"FC": "raw", "setting": "authors' KSEA, PhosphoSitePlus sets"}
    for c, ks in EXPECTED.items():
        p = psp[["kinase", c]].dropna()
        p[c] = pd.to_numeric(p[c])
        p = p.sort_values(c).reset_index(drop=True)
        hit = p[p.kinase.isin(ks)]
        prow[c] = (f"{hit.index.min() + 1}/{len(p)} ({hit[c].iloc[0]:.1f})"
                   if len(hit) else "not testable")
    res = pd.concat([res, pd.DataFrame([prow])], ignore_index=True)
    res.to_csv(os.path.join(HERE, "validation_results.tsv"), sep="\t", index=False)
    print(res.to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:])
