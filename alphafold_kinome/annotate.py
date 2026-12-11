#!/usr/bin/env python3
"""Annotate a phosphoproteomics site table with AlphaFold Kinome predictions.

For every measured Ser/Thr site, fetch AFK's calibrated kinase probabilities
P(k,s) and the site trust score ETD@10 from the AlphaFold DB API. Then:

  * add top-N upstream kinases + trust tier to every row (annotated.tsv)
  * write a long site x kinase table (site_kinase_long.tsv)
  * count how often each kinase is the predicted upstream kinase (kinase_summary.tsv)
  * if a log2 fold-change column is given: run KSEA-style kinase activity
    inference using AFK top-K assignments as substrate sets (ksea.tsv, ksea.png)

Accepted input formats (auto-detected; .txt/.tsv/.csv/.xlsx):
  - MaxQuant  Phospho (STY)Sites.txt  (Proteins / Positions within proteins / Amino acid)
  - Spectronaut PTM site report        (PTM.CollapseKey, or PG.UniProtIds + PTM.SiteAA + PTM.SiteLocation)
  - DIA-NN site report                  (Protein + Residue + Site)
  - any table with a site-ID column like  P04637_S15 / sp|P04637|P53_HUMAN_S15 / P04637;S15
  - or say which columns to use: --protein-col --pos-col [--aa-col] / --site-col

Example:
  python annotate.py "Phospho (STY)Sites.txt" --fc-col "log2FC" --out results/
  python annotate.py sites.csv --site-col SiteID --fc-col logFC --p-col adj.P.Val

AFK data licence: CC BY-NC 4.0 (non-commercial use only).
"""
import argparse
import json
import math
import os
import re
import sqlite3
import ssl
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed

import pandas as pd

API = "https://alphafold.ebi.ac.uk/api/kinase-annotations/{acc}?residue={pos}"
TIERS = ["very low", "low", "medium", "high", "very high"]
CACHE = os.path.expanduser(os.environ.get("AFK_CACHE", "~/.cache/afk/sites.sqlite"))

ACC_RE = r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})"
SITE_ID_RE = re.compile(
    rf"^(?:(?:sp|tr)\|)?(?P<acc>{ACC_RE})(?P<iso>-\d+)?(?:\|[A-Z0-9_]+)?"
    rf"[_;:|\- ]+(?P<aa>[STY])(?P<pos>\d+)(?!\d)")


# --------------------------------------------------------------------------
# input parsing
# --------------------------------------------------------------------------

def read_table(path):
    if path.lower().endswith((".xlsx", ".xls")):
        return pd.read_excel(path)
    with open(path, "r", errors="replace") as f:
        head = f.readline()
    sep = "\t" if head.count("\t") >= head.count(",") else ","
    return pd.read_csv(path, sep=sep, low_memory=False)


def norm_acc(raw):
    """'sp|P04637|P53_HUMAN' / 'P04637-1' -> ('P04637', iso_suffix or '')."""
    m = re.match(rf"^(?:(?:sp|tr)\|)?({ACC_RE})(-\d+)?", str(raw).strip())
    return (m.group(1), m.group(2) or "") if m else (None, "")


def pick_canonical(prot_field, pos_field=None):
    """Return (acc, pos) for the first canonical accession of a protein group."""
    accs = str(prot_field).split(";")
    poss = str(pos_field).split(";") if pos_field is not None else [None] * len(accs)
    if len(poss) != len(accs):
        poss = [poss[0]] * len(accs)
    fallback = None
    for a, p in zip(accs, poss):
        if a.startswith(("REV__", "CON__")):
            continue
        acc, iso = norm_acc(a)
        if not acc:
            continue
        if iso in ("", "-1"):
            return acc, p, ""
        fallback = fallback or (acc, p, iso)
    return fallback if fallback else (None, None, "")


def parse_sites(df, a):
    """Add columns _acc, _aa, _pos, _iso to df; returns (df, format_name)."""
    cols = set(df.columns)
    out = df.copy()

    def from_parts(prot, pos, aa):
        rows = [pick_canonical(pr, po) for pr, po in zip(out[prot], out[pos])]
        out["_acc"] = [r[0] for r in rows]
        out["_pos"] = pd.to_numeric([r[1] for r in rows], errors="coerce")
        out["_iso"] = [r[2] for r in rows]
        out["_aa"] = (out[aa].astype(str).str.strip().str.upper().str[:1] if aa
                      else pd.Series(None, index=out.index, dtype=object))

    if a.site_col:
        fmt = f"site-id column '{a.site_col}'"
        parsed = out[a.site_col].astype(str).str.split(";").str[0].str.extract(SITE_ID_RE)
        out["_acc"], out["_iso"] = parsed["acc"], parsed["iso"].fillna("")
        out["_aa"], out["_pos"] = parsed["aa"], pd.to_numeric(parsed["pos"], errors="coerce")
    elif a.protein_col and a.pos_col:
        fmt = f"columns '{a.protein_col}' + '{a.pos_col}'"
        from_parts(a.protein_col, a.pos_col, a.aa_col)
    elif {"Amino acid"} <= cols and ({"Proteins", "Positions within proteins"} <= cols
                                     or {"Protein", "Position"} <= cols):
        fmt = "MaxQuant Phospho (STY)Sites"
        for flag in ("Reverse", "Potential contaminant", "Contaminant"):
            if flag in cols:
                out = out[out[flag].astype(str).str.strip() != "+"]
        if "Localization prob" in cols and a.min_loc > 0:
            out = out[pd.to_numeric(out["Localization prob"], errors="coerce") >= a.min_loc]
        if {"Proteins", "Positions within proteins"} <= cols:
            from_parts("Proteins", "Positions within proteins", "Amino acid")
        else:
            from_parts("Protein", "Position", "Amino acid")
    elif "PTM.CollapseKey" in cols:
        fmt = "Spectronaut (PTM.CollapseKey)"
        parsed = out["PTM.CollapseKey"].astype(str).str.extract(SITE_ID_RE)
        out["_acc"], out["_iso"] = parsed["acc"], parsed["iso"].fillna("")
        out["_aa"], out["_pos"] = parsed["aa"], pd.to_numeric(parsed["pos"], errors="coerce")
    elif {"PTM.SiteAA", "PTM.SiteLocation"} <= cols:
        fmt = "Spectronaut PTM site report"
        prot = "PG.UniProtIds" if "PG.UniProtIds" in cols else "PG.ProteinGroups"
        from_parts(prot, "PTM.SiteLocation", "PTM.SiteAA")
    elif {"Protein", "Residue", "Site"} <= cols:
        fmt = "DIA-NN site report"
        from_parts("Protein", "Site", "Residue")
    else:
        best, frac = None, 0.0
        for c in df.columns:
            if pd.api.types.is_numeric_dtype(df[c]):
                continue
            f = df[c].astype(str).head(500).str.match(SITE_ID_RE).mean()
            if f > frac:
                best, frac = c, f
        if best is None or frac < 0.5:
            sys.exit("Could not detect site columns. Use --site-col, or --protein-col + "
                     "--pos-col [--aa-col]. Columns: " + ", ".join(map(str, df.columns)))
        a.site_col = best
        return parse_sites(df, a)
    # AFK also has predictions for some isoform accessions: query them as-is
    iso = out["_iso"].fillna("")
    keep = out["_acc"].notna() & ~iso.isin(["", "-1"])
    out.loc[keep, "_acc"] = out.loc[keep, "_acc"] + iso[keep]
    return out, fmt


# --------------------------------------------------------------------------
# AFK fetching with sqlite cache
# --------------------------------------------------------------------------

def _ctx():
    ca = os.environ.get("SSL_CERT_FILE") or os.environ.get("REQUESTS_CA_BUNDLE")
    return ssl.create_default_context(cafile=ca) if ca else None


def fetch_site(acc, pos, retries=5):
    url = API.format(acc=acc, pos=pos)
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=90, context=_ctx()) as r:
                res = json.load(r)["results"][0]
            return {"etd": res["site_prediction_confidence"],
                    "tier": res["confidence_classification"],
                    "aa": res["unp_residue_name"],
                    "desc": res.get("substrate_description"),
                    "k": [[k["kinase_name"], k["kinase_accession"], k["score"],
                           k["kinase_group"], k["kinase_family"]]
                          for k in res["kinases"]]}  # already sorted by score
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            if e.code not in (429, 500, 502, 503, 504):
                raise
        except (urllib.error.URLError, TimeoutError, ConnectionError):
            pass
        time.sleep(2 ** i)
    raise RuntimeError(f"failed after {retries} tries: {url}")


def fetch_all(keys, workers=8):
    os.makedirs(os.path.dirname(CACHE), exist_ok=True)
    db = sqlite3.connect(CACHE)
    db.execute("CREATE TABLE IF NOT EXISTS site (key TEXT PRIMARY KEY, data TEXT)")
    have = {}
    for i in range(0, len(keys), 900):
        chunk = keys[i:i + 900]
        q = f"SELECT key, data FROM site WHERE key IN ({','.join('?' * len(chunk))})"
        have.update({k: json.loads(d) for k, d in db.execute(q, chunk)})
    todo = [k for k in keys if k not in have]
    print(f"[afk] {len(keys)} unique sites: {len(have)} cached, {len(todo)} to fetch",
          file=sys.stderr)
    t0, done = time.time(), 0
    with ThreadPoolExecutor(workers) as ex:
        futs = {ex.submit(fetch_site, *k.split(":")): k for k in todo}
        for f in as_completed(futs):
            k = futs[f]
            have[k] = f.result()
            db.execute("INSERT OR REPLACE INTO site VALUES (?, ?)", (k, json.dumps(have[k])))
            done += 1
            if done % 200 == 0 or done == len(todo):
                db.commit()
                rate = done / (time.time() - t0)
                print(f"[afk] {done}/{len(todo)}  {rate:.1f} sites/s  "
                      f"ETA {(len(todo) - done) / rate / 60:.1f} min", file=sys.stderr)
    db.commit()
    db.close()
    return have


# --------------------------------------------------------------------------
# KSEA (Casado et al. 2013 z-score) on AFK substrate sets
# --------------------------------------------------------------------------

OMNIPATH = ("https://omnipathdb.org/enz_sub?genesymbols=yes&fields=sources"
            "&license=academic&organisms={tax}")


def load_psp(cache_dir=os.path.dirname(CACHE), taxid=9606):
    """PhosphoSitePlus S/T kinase-substrate links via OmniPath (CC BY-NC-SA 3.0).

    Returns DataFrame key ('ACC:pos'), kinase, kinase_acc. Cached on disk.
    """
    os.makedirs(cache_dir, exist_ok=True)
    path = os.path.join(cache_dir, f"omnipath_enz_sub_{taxid}.tsv")
    if not os.path.exists(path):
        print("[afk] downloading PhosphoSitePlus links via OmniPath ...", file=sys.stderr)
        req = urllib.request.Request(OMNIPATH.format(tax=taxid),
                                     headers={"User-Agent": "afk-annotate"})
        with urllib.request.urlopen(req, timeout=300, context=_ctx()) as r:
            data = r.read()
        with open(path, "wb") as f:
            f.write(data)
    o = pd.read_csv(path, sep="\t")
    o = o[(o.modification == "phosphorylation") & o.residue_type.isin(["S", "T"])
          & o.sources.str.split(";").apply(lambda x: "PhosphoSite" in x)]
    return pd.DataFrame({"key": o.substrate + ":" + o.residue_offset.astype(str),
                         "kinase": o.enzyme_genesymbol, "kinase_acc": o.enzyme}
                        ).drop_duplicates(["key", "kinase_acc"])


def build_sets(measured, afk_sets, psp=None, mode="afk", min_sub=5):
    """Substrate sets for KSEA.

    afk          AFK only
    psp          PhosphoSitePlus only (via OmniPath)
    union        PSP_k U AFK_k for every kinase  (recommended; best on the
                 benchmarKIN perturbation benchmark, 295 pairs - see validation/)
    kinase-fill  PSP_k if it has >= min_sub measured sites, else AFK_k
    """
    A = afk_sets[afk_sets.key.isin(measured)].assign(source="AFK")
    if mode == "afk" or psp is None:
        return A
    P = psp[psp.key.isin(measured)].assign(source="PSP")
    if mode == "psp":
        return P
    if mode == "union":
        U = pd.concat([P, A], ignore_index=True)
        src = U.groupby("kinase_acc").source.agg(lambda s: "+".join(sorted(set(s))))
        U = U.drop_duplicates(["key", "kinase_acc"])
        # keep one display name per kinase (prefer the PSP gene symbol)
        U["kinase"] = U.kinase_acc.map(U.sort_values("source", ascending=False)
                                       .drop_duplicates("kinase_acc")
                                       .set_index("kinase_acc").kinase)
        return U.assign(source=U.kinase_acc.map(src))
    nP = P.groupby("kinase_acc").key.nunique()
    keep = set(nP[nP >= min_sub].index)
    return pd.concat([P[P.kinase_acc.isin(keep)], A[~A.kinase_acc.isin(keep)]],
                     ignore_index=True)


def bh(p):
    p = pd.Series(p, dtype=float)
    n = p.notna().sum()
    order = p.sort_values().index
    q = p.loc[order] * n / pd.Series(range(1, len(order) + 1), index=order)
    q = q[::-1].cummin()[::-1].clip(upper=1)
    return q.reindex(p.index)


def ksea(site_fc, assign, min_sub=5, stat="mean"):
    """site_fc: Series key->log2FC. assign: DataFrame(key, kinase, kinase_acc).

    stat="mean": Casado 2013 KSEA z = (mean_k - mean_all) * sqrt(m) / sd_all
    stat="rank": Mann-Whitney-style rank-sum z (robust to heavy-tailed FCs)
    """
    mu, sd = site_fc.mean(), site_fc.std(ddof=1)
    rk, n = site_fc.rank(), len(site_fc)
    rows = []
    for (kin, kacc), g in assign.groupby(["kinase", "kinase_acc"]):
        fc = site_fc.reindex(g["key"].unique()).dropna()
        m = len(fc)
        if m < min_sub or m >= n:
            continue
        if stat == "rank":
            z = ((rk.loc[fc.index].sum() - m * (n + 1) / 2)
                 / math.sqrt(m * (n - m) * (n + 1) / 12))
        else:
            z = (fc.mean() - mu) * math.sqrt(m) / sd
        rows.append({"kinase": kin, "kinase_acc": kacc, "n_sites": m,
                     "mean_log2FC": fc.mean(), "median_log2FC": fc.median(), "z": z,
                     "p": math.erfc(abs(z) / math.sqrt(2))})
    res = pd.DataFrame(rows)
    if res.empty:
        return res
    res["FDR"] = bh(res["p"]).values
    return res.sort_values("z", key=abs, ascending=False).reset_index(drop=True)


def plot_ksea(res, path, n=25):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    top = res.head(n).sort_values("z")
    fig, ax = plt.subplots(figsize=(6.5, 0.28 * len(top) + 1.4))
    colors = ["#c0392b" if (z > 0 and q < 0.05) else "#2c6fbb" if (z < 0 and q < 0.05)
              else "#b0b0b0" for z, q in zip(top["z"], top["FDR"])]
    ax.barh([f"{k} (n={m})" for k, m in zip(top["kinase"], top["n_sites"])],
            top["z"], color=colors)
    ax.axvline(0, color="k", lw=0.6)
    ax.set_xlabel("KSEA z-score (AFK substrate sets)")
    ax.set_title("Inferred kinase activity  (coloured: FDR < 0.05)", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def md(d, index=True):
    """Minimal markdown table (no tabulate dependency)."""
    d = d.reset_index() if index else d
    hdr = "| " + " | ".join(map(str, d.columns)) + " |"
    sep = "|" + "---|" * len(d.columns)
    body = ["| " + " | ".join("" if pd.isna(v) else str(v) for v in r) + " |"
            for r in d.itertuples(index=False)]
    return "\n".join([hdr, sep] + body)


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("table")
    p.add_argument("--out", default="afk_results")
    p.add_argument("--site-col"); p.add_argument("--protein-col")
    p.add_argument("--pos-col"); p.add_argument("--aa-col")
    p.add_argument("--fc-col", help="log2 fold-change column (enables KSEA)")
    p.add_argument("--fc-linear", action="store_true", help="FC column is a ratio; log2 it")
    p.add_argument("--p-col", help="p / q-value column (carried into outputs)")
    p.add_argument("--min-loc", type=float, default=0.75,
                   help="MaxQuant localisation prob filter (default 0.75; 0 = off)")
    p.add_argument("--top", type=int, default=3, help="kinases listed per row (default 3)")
    p.add_argument("--fc-clip", type=float,
                   help="clip |log2FC| at this value before KSEA (tames imputation outliers)")
    p.add_argument("--ksea-stat", choices=["mean", "rank"], default="mean",
                   help="mean = classic KSEA z; rank = rank-sum z (robust)")
    p.add_argument("--ksea-topk", type=int, default=1,
                   help="assign a site to kinases ranked <= K (default 1; see validation/)")
    p.add_argument("--ksea-min-tier", default="medium", choices=TIERS)
    p.add_argument("--ksea-min-sub", type=int, default=5)
    p.add_argument("--ksea-sets", choices=["afk", "psp", "union", "kinase-fill"],
                   default="afk",
                   help="substrate sets: AFK only; PhosphoSitePlus only (via OmniPath, human); "
                        "union = PSP U AFK per kinase (recommended for human data, see "
                        "validation/benchmarkin); kinase-fill = PSP where >= min-sub sites, "
                        "else AFK")
    p.add_argument("--workers", type=int, default=8)
    a = p.parse_args()

    df = read_table(a.table)
    df, fmt = parse_sites(df, a)
    print(f"[afk] format: {fmt}; {len(df)} rows", file=sys.stderr)
    os.makedirs(a.out, exist_ok=True)

    df["AFK_site"] = [f"{x}:{int(y)}" if isinstance(x, str) and pd.notna(y) else None
                      for x, y in zip(df["_acc"], df["_pos"])]
    st = pd.Series("ok", index=df.index)
    st[df["AFK_site"].isna()] = "unparsed"
    has_aa = df["_aa"].notna().any()
    if has_aa:
        st[(st == "ok") & (df["_aa"] == "Y")] = "tyrosine (not covered by AFK)"
    keys = sorted(df.loc[st == "ok", "AFK_site"].unique())
    res = fetch_all(keys, a.workers)

    st[(st == "ok") & df["AFK_site"].map(lambda k: res.get(k) is None)] = \
        "no AFK prediction (site absent from AFK atlas)"
    df["AFK_status"] = st

    def g(k, f):
        r = res.get(k) if k else None
        return f(r) if r else None
    df["AFK_ETD10"] = df["AFK_site"].map(lambda k: g(k, lambda r: r["etd"]))
    df["AFK_tier"] = df["AFK_site"].map(lambda k: g(k, lambda r: r["tier"]))
    df["AFK_substrate"] = df["AFK_site"].map(lambda k: g(k, lambda r: r["desc"]))
    for i in range(a.top):
        df[f"AFK_kinase{i + 1}"] = df["AFK_site"].map(lambda k: g(k, lambda r: r["k"][i][0]))
        df[f"AFK_P{i + 1}"] = df["AFK_site"].map(lambda k: g(k, lambda r: r["k"][i][2]))
    df["AFK_top10"] = df["AFK_site"].map(
        lambda k: g(k, lambda r: ";".join(f"{x[0]}:{x[2]}" for x in r["k"][:10])))
    # residue mismatch check (wrong numbering / isoform)
    if has_aa:
        mism = df["AFK_site"].map(lambda k: g(k, lambda r: r["aa"])) != df["_aa"]
        bad = mism & df["AFK_tier"].notna()
        df.loc[bad, "AFK_status"] = "residue mismatch (check numbering)"

    helper = ["_acc", "_aa", "_pos", "_iso"]
    df.drop(columns=helper).to_csv(f"{a.out}/annotated.tsv", sep="\t", index=False)

    # long table
    long = []
    for k in keys:
        r = res.get(k)
        if not r:
            continue
        acc, pos = k.split(":")
        for rank, (kn, ka, sc, grp, fam) in enumerate(r["k"][:10], 1):
            long.append({"key": k, "substrate_acc": acc, "site": f'{r["aa"]}{pos}',
                         "substrate": r["desc"], "ETD10": r["etd"], "tier": r["tier"],
                         "rank": rank, "kinase": kn, "kinase_acc": ka, "P": sc,
                         "kinase_group": grp, "kinase_family": fam})
    long = pd.DataFrame(long)
    long.drop(columns="key").to_csv(f"{a.out}/site_kinase_long.tsv", sep="\t", index=False)

    # kinase summary over measured sites
    trusted = long["tier"].isin(TIERS[TIERS.index(a.ksea_min_tier):])
    summ = (long.assign(top1=long["rank"] == 1, topK=long["rank"] <= 3)
            .assign(top1_trusted=lambda d: d.top1 & trusted,
                    topK_trusted=lambda d: d.topK & trusted)
            .groupby(["kinase", "kinase_acc", "kinase_group", "kinase_family"])
            [["top1", "topK", "top1_trusted", "topK_trusted"]].sum().astype(int)
            .rename(columns={"topK": "top3", "topK_trusted": "top3_trusted"})
            .sort_values("top1_trusted", ascending=False).reset_index())
    summ.to_csv(f"{a.out}/kinase_summary.tsv", sep="\t", index=False)

    # status counts
    counts = df["AFK_status"].value_counts()
    tiers = df.loc[df["AFK_status"] == "ok", "AFK_tier"].value_counts().reindex(TIERS[::-1])
    lines = [f"# AFK annotation summary\n", f"- input: `{a.table}` ({fmt})",
             f"- rows: {len(df)}; unique annotatable S/T sites: {len(keys)}\n",
             "## Row status\n", md(counts.to_frame("rows")), "",
             "## Trust tiers (annotated rows)\n", md(tiers.fillna(0).astype(int)
                .to_frame("rows")), "",
             f"## Most frequent predicted top-1 kinases (tier ≥ {a.ksea_min_tier})\n",
             md(summ.head(15)[["kinase", "kinase_family", "top1_trusted",
                               "top3_trusted"]], index=False), ""]

    # KSEA
    if a.fc_col:
        fc = pd.to_numeric(df[a.fc_col], errors="coerce")
        if a.fc_linear:
            fc = fc.where(fc > 0).apply(math.log2)
        usable = df["AFK_status"].isin(["ok", "no AFK prediction (site absent from AFK atlas)"])
        okm = usable & fc.notna() & fc.apply(math.isfinite)
        site_fc = fc[okm].groupby(df.loc[okm, "AFK_site"]).mean()
        rsd = 1.4826 * (site_fc - site_fc.median()).abs().median()
        tail = (site_fc - site_fc.median()).abs().gt(6 * rsd).mean()
        if tail > 0.01 and not a.fc_clip and a.ksea_stat == "mean":
            lines += [f"> ⚠️ {tail:.1%} of sites have |log2FC| > 6 robust SD (often imputation "
                      "artefacts). Consider `--fc-clip 2` or `--ksea-stat rank`.\n"]
        if a.fc_clip:
            site_fc = site_fc.clip(-a.fc_clip, a.fc_clip)
        afk_sets = long[(long["rank"] <= a.ksea_topk) & trusted][["key", "kinase", "kinase_acc"]]
        psp = load_psp() if a.ksea_sets != "afk" else None
        assign = build_sets(set(site_fc.index), afk_sets, psp, a.ksea_sets, a.ksea_min_sub)
        kres = ksea(site_fc, assign[["key", "kinase", "kinase_acc"]], a.ksea_min_sub, a.ksea_stat)
        if not kres.empty:
            src = assign.drop_duplicates("kinase_acc").set_index("kinase_acc")["source"]
            kres.insert(2, "set_source", kres.kinase_acc.map(src))
            if psp is not None:
                cov = (f"sites with PSP kinase: {site_fc.index.isin(psp.key).sum()}, "
                       f"with AFK top-{a.ksea_topk} (tier ≥ {a.ksea_min_tier}): "
                       f"{site_fc.index.isin(afk_sets.key).sum()} of {len(site_fc)}")
                lines += [f"Substrate-set coverage — {cov}\n"]
            kres.to_csv(f"{a.out}/ksea.tsv", sep="\t", index=False)
            plot_ksea(kres, f"{a.out}/ksea.png")
            lines += [f"## KSEA (fold change `{a.fc_col}`; {len(site_fc)} sites; sets = "
                      f"{a.ksea_sets}; AFK set = kinase rank ≤ {a.ksea_topk} & tier ≥ "
                      f"{a.ksea_min_tier}; "
                      f"≥ {a.ksea_min_sub} sites; stat = {a.ksea_stat}"
                      + (f"; FC clipped at ±{a.fc_clip}" if a.fc_clip else "") + ")\n",
                      md(kres.head(20).round({"mean_log2FC": 3, "median_log2FC": 3, "z": 2})
                         .assign(p=lambda d: d.p.map("{:.2e}".format),
                                 FDR=lambda d: d.FDR.map("{:.2e}".format)), index=False), "", "![ksea](ksea.png)", ""]
    if a.fc_col and a.ksea_sets != "afk":
        lines += ["_PhosphoSitePlus links via OmniPath (PSP: CC BY-NC-SA 3.0; Hornbeck et al. "
                  "2015; Türei et al. 2021)._"]
    lines += ["\n_AlphaFold Kinome data: CC BY-NC 4.0, non-commercial use only. Predictions "
              "are computational; validate key kinase–substrate links experimentally._"]
    with open(f"{a.out}/summary.md", "w") as f:
        f.write("\n".join(lines))
    print("\n".join(lines))
    print(f"\n[afk] outputs in {a.out}/", file=sys.stderr)


if __name__ == "__main__":
    main()
