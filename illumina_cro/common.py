"""Shared helpers for the Illumina-CRO demo suite.

Every demo follows the same "pretrained asset x single client sample" pattern:
  F0/F1  pre-computed public reference (1000G, gnomAD, GTEx, CPIC, HPO, LINCS ...)
  F2     pre-trained model (AlphaMissense, SpliceAI, ESM2, CADD, REVEL, clocks ...)
  F3     public supervised baseline trained/validated on open data
  -> project ONE client sample onto those assets -> customised report.

Conventions
  * raw downloads are cached under illumina_cro/cache/ (git-ignored)
  * each demo writes illumina_cro/results/<demo_id>/ : summary.json + csv + png
  * summary.json schema: see write_summary()
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import time
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "cache"
RESULTS = ROOT / "results"
CACHE.mkdir(exist_ok=True)
RESULTS.mkdir(exist_ok=True)

UA = {"User-Agent": "cro-demo-pipeline/0.1 (research demo)"}

KG_HC = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/"
         "working/20220422_3202_phased_SNV_INDEL_SV/"
         "1kGP_high_coverage_Illumina.{chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz")
KG_PED = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/"
          "20130606_g1k_3202_samples_ped_population.txt")


def outdir(demo_id: str) -> Path:
    d = RESULTS / demo_id
    d.mkdir(parents=True, exist_ok=True)
    return d


def _key(*parts) -> str:
    return hashlib.sha1(json.dumps(parts, sort_keys=True, default=str).encode()).hexdigest()[:20]


def http_get(url, params=None, as_json=True, cache=True, retries=4, timeout=120, headers=None):
    """GET with on-disk cache + retry/backoff (handles 429)."""
    f = CACHE / "http" / (_key("GET", url, params) + (".json" if as_json else ".txt"))
    f.parent.mkdir(parents=True, exist_ok=True)
    if cache and f.exists():
        txt = f.read_text()
        return json.loads(txt) if as_json else txt
    h = dict(UA)
    if as_json:
        h["Accept"] = "application/json"
    if headers:
        h.update(headers)
    last = None
    for i in range(retries):
        try:
            r = requests.get(url, params=params, headers=h, timeout=timeout)
            if r.status_code == 429:
                time.sleep(float(r.headers.get("Retry-After", 2 ** i)))
                continue
            r.raise_for_status()
            f.write_text(r.text)
            return r.json() if as_json else r.text
        except Exception as e:  # noqa
            last = e
            time.sleep(2 ** i)
    raise RuntimeError(f"GET failed {url}: {last}")


def http_post(url, payload, cache=True, retries=4, timeout=300, headers=None):
    f = CACHE / "http" / (_key("POST", url, payload) + ".json")
    f.parent.mkdir(parents=True, exist_ok=True)
    if cache and f.exists():
        return json.loads(f.read_text())
    h = dict(UA, **{"Content-Type": "application/json", "Accept": "application/json"})
    if headers:
        h.update(headers)
    last = None
    for i in range(retries):
        try:
            r = requests.post(url, json=payload, headers=h, timeout=timeout)
            if r.status_code == 429:
                time.sleep(float(r.headers.get("Retry-After", 2 ** i)))
                continue
            r.raise_for_status()
            f.write_text(r.text)
            return r.json()
        except Exception as e:  # noqa
            last = e
            time.sleep(2 ** (i + 1))
    raise RuntimeError(f"POST failed {url}: {last}")


def download(url, name=None, force=False) -> Path:
    """Stream a file into cache/files/ once."""
    name = name or url.rstrip("/").split("/")[-1].split("?")[0]
    p = CACHE / "files" / name
    p.parent.mkdir(parents=True, exist_ok=True)
    if p.exists() and not force and p.stat().st_size > 0:
        return p
    tmp = p.with_suffix(p.suffix + ".part")
    with requests.get(url, headers=UA, stream=True, timeout=600) as r:
        r.raise_for_status()
        with open(tmp, "wb") as fh:
            for chunk in r.iter_content(1 << 20):
                fh.write(chunk)
    tmp.rename(p)
    return p


def open_text(p):
    p = str(p)
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


# ---------------------------------------------------------------- Ensembl VEP
VEP_URL = "https://rest.ensembl.org/vep/human/region"
VEP_FLAGS = {"AlphaMissense": 1, "SpliceAI": 1, "CADD": 1, "Conservation": 1,
             "dbNSFP": "REVEL_score,ESM1b_score", "canonical": 1, "hgvs": 1,
             "mane": 1, "numbers": 1}


def vep_region(variants, flags=None, chunk=200, grch37=False):
    """Annotate variants with VEP REST + pretrained-model plugins.

    variants: list of VCF-style strings 'chrom pos id ref alt . . .' (no 'chr').
    Returns list of VEP JSON records (one per input, order not guaranteed).
    """
    url = VEP_URL.replace("rest.ensembl.org", "grch37.rest.ensembl.org") if grch37 else VEP_URL
    flags = dict(VEP_FLAGS if flags is None else flags)
    out = []
    for i in range(0, len(variants), chunk):
        payload = {"variants": variants[i:i + chunk], **flags}
        out.extend(http_post(url, payload))
        time.sleep(0.3)
    return out


def pick_tx(rec):
    """Pick MANE/canonical transcript consequence from a VEP record."""
    tcs = rec.get("transcript_consequences") or []
    for k in ("mane_select", "canonical"):
        c = [t for t in tcs if t.get(k)]
        if c:
            return c[0]
    return tcs[0] if tcs else {}


def first_num(x):
    """dbNSFP fields come as comma-joined per-transcript strings -> first numeric."""
    if x is None:
        return None
    if isinstance(x, (int, float)):
        return float(x)
    for t in str(x).split(","):
        try:
            return float(t)
        except ValueError:
            continue
    return None


# ---------------------------------------------------------------- 1000 Genomes
def kg_samples():
    """3202-sample pedigree/population table of the 1000G high-coverage panel."""
    import pandas as pd
    p = download(KG_PED, "kg3202_ped.txt")
    df = pd.read_csv(p, sep=r"\s+")
    return df.rename(columns={"SampleID": "sample", "Population": "pop", "Superpopulation": "superpop"})


_VCF = {}


def kg_vcf(chrom: str):
    import pysam
    chrom = chrom if str(chrom).startswith("chr") else f"chr{chrom}"
    if chrom not in _VCF:
        cwd = os.getcwd()
        os.chdir(CACHE)  # pysam drops the remote .tbi in cwd
        try:
            _VCF[chrom] = pysam.VariantFile(KG_HC.format(chrom=chrom))
        finally:
            os.chdir(cwd)
    return _VCF[chrom]


# ---------------------------------------------------------------- summary
def write_summary(demo_id, **kw):
    """Standard result card consumed by the report builder.

    expected keys: title, business_line, client_sample, inputs, pretrained_assets (list),
    methods (list), key_results (list of str), validation (dict metric->value/str),
    deliverables (list of file names), limitations (list), honesty (list of
    [claim, 'rigorous'|'hypothesis'|'demo-only']).
    """
    d = outdir(demo_id)
    kw["demo_id"] = demo_id
    kw["generated"] = time.strftime("%Y-%m-%d %H:%M")
    (d / "summary.json").write_text(json.dumps(kw, indent=2, ensure_ascii=False, default=str))
    return d / "summary.json"
