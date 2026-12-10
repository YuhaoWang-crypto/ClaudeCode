#!/usr/bin/env python3
"""AlphaFold Kinome (AFK) predictions client for the AlphaFold DB REST API.

AFK model code and weights are not public yet (the preprint says they will be
released on peer-reviewed publication). The precomputed predictions are public:
548k Ser/Thr phosphosites x 1,303 kinases across 6 organisms, served by the
EMBL-EBI AlphaFold DB API. This script queries them using only the standard
library.

Data licence: AlphaFold Kinome data are CC BY-NC 4.0 (non-commercial only).

Usage:
  python afk.py site    P04637 15            # which kinases phosphorylate TP53 S15?
  python afk.py protein P04637 --min-tier high
  python afk.py kinase  Q13315 --rank 1 --limit 20   # ATM substrates where ATM ranks #1
  python afk.py kinase  Q13315 --rank 3 --all --csv atm.csv
  python afk.py sites   P04637 P38398          # predicted P-sites per protein
"""
import argparse
import csv
import json
import os
import ssl
import sys
import urllib.parse
import urllib.request

API = "https://alphafold.ebi.ac.uk/api"
TIERS = ["very low", "low", "medium", "high", "very high"]


def _ctx():
    cafile = os.environ.get("SSL_CERT_FILE") or os.environ.get("REQUESTS_CA_BUNDLE")
    return ssl.create_default_context(cafile=cafile) if cafile else None


def _req(path, params=None, body=None):
    params = {k: v for k, v in (params or {}).items() if v is not None}
    url = f"{API}{path}" + (f"?{urllib.parse.urlencode(params)}" if params else "")
    data, headers = None, {"Accept": "application/json"}
    if body is not None:
        data = json.dumps(body).encode()
        headers["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=data, headers=headers)
    with urllib.request.urlopen(req, timeout=120, context=_ctx()) as r:
        return json.load(r)


# ---- API wrappers ---------------------------------------------------------

def kinase_annotations(substrate, residue=None, min_tier=None):
    """Per-residue predicted upstream kinases for a substrate UniProt accession."""
    return _req(f"/kinase-annotations/{substrate}",
                {"residue": residue, "confidence_threshold": min_tier})["results"]


def kinase_substrates(kinase, rank=None, min_tier=None, limit=100, offset=0):
    """Predicted substrates/sites for one kinase, ranked by kinase score (paged)."""
    return _req(f"/kinase-substrates/{kinase}",
                {"kinase_score_rank": rank, "confidence_threshold": min_tier,
                 "limit": limit, "offset": offset})


def kinase_substrates_all(kinase, rank=None, min_tier=None, page=1000):
    out, offset = [], 0
    while True:
        r = kinase_substrates(kinase, rank, min_tier, page, offset)
        out += r["results"]
        offset += page
        if offset >= r["total"] or not r["results"]:
            return out


def kinase_summary(kinase):
    return _req(f"/kinase-summary/{kinase}")


def phosphorylation_sites(accessions):
    return _req("/phosphorylation-sites", body=list(accessions))["results"]


# ---- CLI ------------------------------------------------------------------

def _write(rows, path):
    if not rows:
        print("no rows", file=sys.stderr)
        return
    f = open(path, "w", newline="") if path else sys.stdout
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="," if path else "\t")
    w.writeheader()
    w.writerows(rows)
    if path:
        f.close()
        print(f"wrote {len(rows)} rows -> {path}", file=sys.stderr)


def cmd_site(a):
    rows = []
    for site in kinase_annotations(a.accession, a.residue, a.min_tier):
        for i, k in enumerate(site["kinases"][: a.top], 1):
            rows.append({"substrate": site["substrate_accession"],
                         "site": f'{site["unp_residue_name"]}{site["unp_residue_number"]}',
                         "ETD@10": site["site_prediction_confidence"],
                         "tier": site["confidence_classification"],
                         "rank": i, "kinase": k["kinase_name"],
                         "kinase_acc": k["kinase_accession"],
                         "P(k,s)": k["score"], "group": k["kinase_group"],
                         "family": k["kinase_family"]})
    _write(rows, a.csv)


def cmd_kinase(a):
    if a.all:
        res = kinase_substrates_all(a.accession, a.rank, a.min_tier)
    else:
        r = kinase_substrates(a.accession, a.rank, a.min_tier, a.limit)
        print(f"# total substrates matching: {r['total']}", file=sys.stderr)
        res = r["results"]
    rows = [{"kinase": a.accession, "substrate": s["substrate_accession"],
             "description": s.get("substrate_description"),
             "site": f'{p["residue"]}{p["residue_number"]}',
             "P(k,s)": p["kinase_score"], "ETD@10": p["site_prediction_confidence"],
             "tier": p["confidence_classification"]}
            for s in res for p in s["sites"]]
    _write(rows, a.csv)


def cmd_sites(a):
    rows = [{"accession": r["accession"], "site": f'{s["residue"]}{s["residue_number"]}',
             "ETD@10": s["score"]}
            for r in phosphorylation_sites(a.accessions) for s in r["sites"]]
    _write(rows, a.csv)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("site", help="kinases predicted for one substrate site")
    s.add_argument("accession"); s.add_argument("residue", type=int)
    s.add_argument("--top", type=int, default=10)
    s.add_argument("--min-tier", choices=TIERS); s.add_argument("--csv")
    s.set_defaults(fn=cmd_site)

    s = sub.add_parser("protein", help="kinases predicted for every site of a substrate")
    s.add_argument("accession"); s.add_argument("--top", type=int, default=3)
    s.add_argument("--min-tier", choices=TIERS); s.add_argument("--csv")
    s.set_defaults(fn=cmd_site, residue=None)

    s = sub.add_parser("kinase", help="substrates predicted for a kinase")
    s.add_argument("accession")
    s.add_argument("--rank", type=int,
                   help="keep sites where this kinase ranks <= N among all kinases")
    s.add_argument("--min-tier", choices=TIERS)
    s.add_argument("--limit", type=int, default=50)
    s.add_argument("--all", action="store_true", help="page through every result")
    s.add_argument("--csv"); s.set_defaults(fn=cmd_kinase)

    s = sub.add_parser("sites", help="predicted phosphosites for proteins")
    s.add_argument("accessions", nargs="+"); s.add_argument("--csv")
    s.set_defaults(fn=cmd_sites)

    a = p.parse_args()
    a.fn(a)


if __name__ == "__main__":
    try:
        main()
    except BrokenPipeError:  # e.g. piped into `head`
        sys.stderr.close()
