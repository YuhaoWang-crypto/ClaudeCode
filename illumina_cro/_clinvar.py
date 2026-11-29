"""ClinVar GRCh38 VCF -> compact cached table (shared by D2/D3)."""
from __future__ import annotations

import gzip

import pandas as pd

from .common import CACHE, download

CLINVAR_VCF = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"
STARS = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_single_submitter": 1,
    "criteria_provided,_conflicting_classifications": 1,
    "criteria_provided,_conflicting_interpretations": 1,
}
SIG_MAP = {
    "Pathogenic": "P", "Likely_pathogenic": "P", "Pathogenic/Likely_pathogenic": "P",
    "Benign": "B", "Likely_benign": "B", "Benign/Likely_benign": "B",
    "Uncertain_significance": "VUS",
}


def clinvar_table() -> pd.DataFrame:
    out = CACHE / "files" / "clinvar_compact.tsv.gz"
    if out.exists():
        return pd.read_csv(out, sep="\t", dtype={"chrom": str})
    p = download(CLINVAR_VCF)
    rows = []
    with gzip.open(p, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            c = line.rstrip("\n").split("\t", 8)
            chrom, pos, vid, ref, alt, info = c[0], c[1], c[2], c[3], c[4], c[7]
            if alt == "." or "," in alt:
                continue
            d = {}
            for kv in info.split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    d[k] = v
            sig = SIG_MAP.get(d.get("CLNSIG", ""))
            if sig is None:
                continue
            stars = STARS.get(d.get("CLNREVSTAT", ""), 0)
            if stars < 1:
                continue
            mc = d.get("MC", "")
            gene = d.get("GENEINFO", "").split(":")[0]
            rows.append((chrom, int(pos), vid, ref, alt, gene, sig, stars,
                         "|".join(x.split("|")[-1] for x in mc.split(",")) if mc else "",
                         d.get("CLNDN", ""), d.get("CLNDISDB", ""), d.get("CLNVC", ""),
                         d.get("ORIGIN", "")))
    df = pd.DataFrame(rows, columns=["chrom", "pos", "id", "ref", "alt", "gene", "sig", "stars",
                                     "mc", "clndn", "clndisdb", "vclass", "origin"])
    df.to_csv(out, sep="\t", index=False)
    return df


if __name__ == "__main__":
    t = clinvar_table()
    print(t.shape)
    print(t.sig.value_counts())
