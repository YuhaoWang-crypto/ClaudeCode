#!/usr/bin/env python3
"""Build a SYNTHETIC positive-control phosphoproteome in MaxQuant format.

Scenario simulated: DNA damage (ATM/ATR up) + AKT inhibition (AKT down).
  - literature ATM/ATR sites  -> log2FC ~ N(+2, 0.5)
  - literature AKT sites      -> log2FC ~ N(-1.8, 0.5)
  - ~600 background sites     -> log2FC ~ N(0, 0.6)
plus edge cases: a tyrosine site, a non-canonical isoform, a reverse hit,
a contaminant and a poorly localised site.

The fold changes are simulated. Only use this to check the pipeline.
"""
import json
import random
import sys
import urllib.request

sys.path.insert(0, __import__("os").path.dirname(__file__))
from afk import _ctx  # noqa: E402

random.seed(7)
API = "https://alphafold.ebi.ac.uk/api"

# canonical UniProt numbering
ATM_ATR = [("P04637", "S", 15), ("P04637", "S", 37), ("O96017", "T", 68),
           ("P16104", "S", 140), ("Q13263", "S", 824), ("O60934", "S", 343),
           ("P38398", "S", 1524), ("P38398", "S", 1387), ("P38398", "S", 1423),
           ("Q14683", "S", 957), ("Q14683", "S", 966), ("Q12888", "S", 25),
           ("Q00987", "S", 395), ("O14757", "S", 317), ("O14757", "S", 345),
           ("P15927", "S", 33), ("Q13315", "S", 1981), ("O75943", "S", 645),
           ("Q9BXW9", "S", 222)]
AKT = [("P49841", "S", 9), ("O43524", "T", 32), ("Q96B36", "T", 246),
       ("P49815", "T", 1462), ("Q12778", "S", 256), ("Q00987", "S", 166),
       ("P49840", "S", 21), ("Q92934", "S", 99), ("O43524", "S", 253),
       ("Q12778", "T", 24), ("P42345", "S", 2448)]
BG_KINASES = ["P06493", "P68400", "P17612", "P28482", "Q96GD4", "P53350",
              "Q16539", "P49759", "Q13153", "P45983"]


def get(path, body=None):
    req = urllib.request.Request(API + path,
                                 data=json.dumps(body).encode() if body else None,
                                 headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=120, context=_ctx()) as r:
        return json.load(r)


def main(out="demo_MaxQuant_Phospho_STY_Sites.txt"):
    bg = set()
    for k in BG_KINASES:
        for s in get(f"/kinase-substrates/{k}?limit=40&offset=200")["results"]:
            sites = s["sites"]
            for site in random.sample(sites, min(2, len(sites))):
                bg.add((s["substrate_accession"], site["residue"], site["residue_number"]))
    planted = {(a, r, p) for a, r, p in ATM_ATR + AKT}
    bg = [x for x in sorted(bg) if x not in planted]

    rows = []
    def add(acc, aa, pos, fc, loc=0.99, prefix="", iso=""):
        prot = f"{prefix}{acc}{iso}"
        rows.append({"Proteins": prot, "Positions within proteins": pos,
                     "Leading proteins": prot, "Protein": prot, "Position": pos,
                     "Amino acid": aa, "Localization prob": loc,
                     "Reverse": "+" if prefix == "REV__" else "",
                     "Potential contaminant": "+" if prefix == "CON__" else "",
                     "log2FC_treated_vs_ctrl": round(fc, 3)})
    for a, r, p in ATM_ATR:
        add(a, r, p, random.gauss(2.0, 0.5))
    for a, r, p in AKT:
        add(a, r, p, random.gauss(-1.8, 0.5))
    for a, r, p in bg:
        add(a, r, p, random.gauss(0, 0.6))
    add("P00533", "Y", 1197, 0.3)                    # tyrosine -> not covered
    add("P04637", "S", 15, 0.1, iso="-2")            # non-canonical isoform
    add("P04637", "S", 46, 0.2, prefix="REV__")      # reverse -> filtered
    add("P02768", "S", 82, 0.1, prefix="CON__")      # contaminant -> filtered
    add("P04637", "S", 392, 0.5, loc=0.4)            # poorly localised -> filtered
    random.shuffle(rows)
    cols = list(rows[0])
    with open(out, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"wrote {len(rows)} rows ({len(ATM_ATR)} ATM/ATR, {len(AKT)} AKT, "
          f"{len(bg)} background) -> {out}")


if __name__ == "__main__":
    main(*sys.argv[1:])
