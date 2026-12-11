#!/usr/bin/env python3
"""Download the benchmarKIN perturbation benchmark (Müller-Dott et al. 2025,
Nat Commun 16:4771; Zenodo 10.5281/zenodo.14824013, CC BY 4.0) and map its
gene-based site IDs to UniProt 'ACC:pos' keys. Writes work/sites_long.tsv.gz
(exp, key, logFC) and work/meta.tsv (exp, target, sign)."""
import os
import sys
import urllib.request

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from annotate import _ctx  # noqa: E402

ZEN = "https://zenodo.org/api/records/14824013/files/{}/content"
UNIPROT = ("https://rest.uniprot.org/uniprotkb/stream?query=organism_id:9606+AND+"
           "reviewed:true&fields=accession,gene_primary,gene_synonym&format=tsv")
FILES = ["benchmark_data_hernandez.csv", "benchmark_metadata_hernandez.csv",
         "benchmark_data_hijazi.csv", "benchmark_metadata_hijazi.csv", "kinase_class.csv"]


def fetch(url, dst):
    if not os.path.exists(dst):
        print("downloading", os.path.basename(dst), file=sys.stderr)
        req = urllib.request.Request(url, headers={"User-Agent": "afk-validation"})
        with urllib.request.urlopen(req, timeout=900, context=_ctx()) as r:
            data = r.read()
        with open(dst, "wb") as f:
            f.write(data)


def main(work=None):
    work = work or os.path.join(HERE, "work")
    os.makedirs(work, exist_ok=True)
    for f in FILES:
        fetch(ZEN.format(f), f"{work}/{f}")
    fetch(UNIPROT, f"{work}/uniprot_human.tsv")

    u = pd.read_csv(f"{work}/uniprot_human.tsv", sep="\t").fillna("")
    g2a = {}
    for acc, g, syn in zip(u.Entry, u["Gene Names (primary)"], u["Gene Names (synonym)"]):
        if g:
            g2a.setdefault(g, acc)
    for acc, syn in zip(u.Entry, u["Gene Names (synonym)"]):  # synonyms only as fallback
        for s in syn.split():
            g2a.setdefault(s, acc)

    longs, metas = [], []
    for name in ("hernandez", "hijazi"):
        d = pd.read_csv(f"{work}/benchmark_data_{name}.csv", index_col=0)
        parts = d.index.to_series().str.split("|")
        gene = parts.str[0].str.split("_").str[0]
        site = parts.apply(lambda p: next((x for x in p[1:] if x[:1] in "STY"
                                           and x[1:].isdigit()), ""))
        acc = gene.map(g2a)
        keep = acc.notna() & site.str.match(r"^[ST]\d+$")
        key = acc[keep] + ":" + site[keep].str[1:]
        m = d[keep].copy()
        m.index = key.values
        lf = (m.stack().rename("logFC").reset_index()
              .rename(columns={"level_0": "key", "level_1": "exp"}))
        lf["exp"] = name + ":" + lf["exp"].astype(str)
        aa = dict(zip(key.values, site[keep].str[0].values))
        lf = lf.groupby(["exp", "key"], as_index=False).logFC.mean()
        lf["aa"] = lf.key.map(aa)
        longs.append(lf)
        print(f"{name}: {len(d)} sites, {keep.sum()} S/T mapped to UniProt "
              f"({gene[~acc.notna()].nunique()} unmapped genes)", file=sys.stderr)
        meta = pd.read_csv(f"{work}/benchmark_metadata_{name}.csv")
        meta["exp"] = name + ":" + meta["id"].astype(str)
        meta = meta.assign(target=meta.target.astype(str).str.split(";")).explode("target")
        metas.append(meta[["exp", "target", "sign"]])
    L = pd.concat(longs)
    M = pd.concat(metas)
    kc = (pd.read_csv(f"{work}/kinase_class.csv").drop_duplicates("source")
          .set_index("source")["class"])
    M["class"] = M.target.map(kc)
    M["target_acc"] = M.target.map(g2a)
    L.to_csv(f"{work}/sites_long.tsv.gz", sep="\t", index=False)
    M.to_csv(f"{work}/meta.tsv", sep="\t", index=False)
    print(f"{L.exp.nunique()} experiments, {L.key.nunique()} unique S/T sites, "
          f"{len(M)} experiment-target pairs", file=sys.stderr)


if __name__ == "__main__":
    main(*sys.argv[1:])
