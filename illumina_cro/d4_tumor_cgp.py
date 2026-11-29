"""D4 · 肿瘤 CGP 特征与体细胞三级解读 (open replacement of TSO500 + Connected Insights).

Pretrained / pre-computed assets (F0-F2):
  * TCGA PanCancer Atlas somatic calls + MANTIS/MSIsensor/TMB (cBioPortal public API) -> reference cohort
  * COSMIC SBS v3.4 reference signatures (GRCh37), exome-renormalised with hg19 trinucleotide counts
  * Cancer Hotspots v2 (Chang 2016/2018), OncoKB curated cancer-gene list (oncogene / TSG role)
  * CIViC evidence knowledge base (GraphQL), Ensembl VEP GRCh37 (AlphaMissense, CADD, REVEL)
  * ClinicalTrials.gov API v2 (recruiting trials)
Client (n=1): one tumour's somatic variant list -> TMB / MSI / signature-HRD / Tier I-IV / therapies / trials.

Run: python3 -m illumina_cro.d4_tumor_cgp
"""
from __future__ import annotations

import json
import re
from collections import Counter, defaultdict

import numpy as np
import pandas as pd

from .common import (download, http_get, http_post, outdir, pick_tx, vep_region,
                     write_summary, first_num, CACHE)

DEMO = "d4"
OUT = outdir(DEMO)
PK = CACHE / "d4"  # intermediate pickles (not deliverables)
PK.mkdir(exist_ok=True)
CBIO = "https://www.cbioportal.org/api"
RNG = np.random.default_rng(7)

STUDIES = {
    "LUAD": "luad_tcga_pan_can_atlas_2018",
    "COADREAD": "coadread_tcga_pan_can_atlas_2018",
    "STAD": "stad_tcga_pan_can_atlas_2018",
    "UCEC": "ucec_tcga_pan_can_atlas_2018",
    "OV": "ov_tcga_pan_can_atlas_2018",
    "BRCA": "brca_tcga_pan_can_atlas_2018",
}
N_PER_STUDY = 140
EXOME_MB = 38.0  # cBioPortal TMB_NONSYNONYMOUS convention (nonsyn / ~38 Mb)

NONSYN = {"Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
          "In_Frame_Del", "In_Frame_Ins", "Splice_Site", "Nonstop_Mutation",
          "Translation_Start_Site"}
TRUNC = {"Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "Nonstop_Mutation"}
CODING = NONSYN | {"Silent"}

# Signatures fitted (restricted set common in these tumour types; avoids NNLS over-fitting on WES counts)
SIG_SET = ["SBS1", "SBS2", "SBS3", "SBS4", "SBS5", "SBS6", "SBS7a", "SBS10a", "SBS10b",
           "SBS13", "SBS15", "SBS17b", "SBS18", "SBS20", "SBS26", "SBS40a", "SBS44", "SBS92"]
MMR_SIGS = ["SBS6", "SBS15", "SBS20", "SBS26", "SBS44"]


# ============================================================ reference genome / context
_TB = None


def genome():
    global _TB
    if _TB is None:
        import py2bit
        _TB = py2bit.open(str(download("https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.2bit")))
    return _TB


COMP = str.maketrans("ACGTN", "TGCAN")
CTX96 = [f"{a}[{r}>{v}]{b}" for r, alts in (("C", "AGT"), ("T", "ACG")) for v in alts
         for a in "ACGT" for b in "ACGT"]
CTX96 = sorted(CTX96, key=lambda s: (s[2:5], s[0], s[6]))


def sbs96(chrom, pos, ref, alt):
    """pyrimidine-centred trinucleotide channel for a GRCh37 SNV (1-based pos)."""
    tri = genome().sequence(f"chr{chrom}", pos - 2, pos + 1).upper()
    if len(tri) != 3 or tri[1] != ref:
        return None
    if ref in "GA":
        tri = tri.translate(COMP)[::-1]
        ref, alt = ref.translate(COMP), alt.translate(COMP)
    return f"{tri[0]}[{ref}>{alt}]{tri[2]}"


def homopolymer_len(chrom, start, ref, alt):
    """longest mononucleotide run touching an indel (MSI-type indel if >=5)."""
    seq = genome().sequence(f"chr{chrom}", max(0, start - 12), start + 12 + max(len(ref), 1)).upper()
    centre = 12
    best = 1
    unit = (alt if ref == "-" else ref).strip("-")
    for base in set(unit) if unit else "ACGT":
        # run of `base` overlapping the indel position
        i = centre
        while i > 0 and seq[i - 1] == base:
            i -= 1
        j = centre
        while j < len(seq) and seq[j] == base:
            j += 1
        best = max(best, j - i)
    return best


def trinuc_counts(intervals=None):
    """trinucleotide (pyrimidine-centred, 32 classes) counts genome-wide or over intervals."""
    tb = genome()
    lut = np.full(256, 4, dtype=np.int64)
    for i, c in enumerate("ACGT"):
        lut[ord(c)] = i
        lut[ord(c.lower())] = i
    counts = np.zeros(125, dtype=np.int64)

    def add(seq):
        a = lut[np.frombuffer(seq.encode(), dtype=np.uint8)]
        if len(a) < 3:
            return
        code = a[:-2] * 25 + a[1:-1] * 5 + a[2:]
        counts[:] += np.bincount(code, minlength=125)

    if intervals is None:
        for chrom in [f"chr{c}" for c in list(range(1, 23)) + ["X", "Y"]]:
            L = tb.chroms(chrom)
            for s in range(0, L, 20_000_000):
                add(tb.sequence(chrom, s, min(L, s + 20_000_002)))
    else:
        for chrom, s, e in intervals:
            add(tb.sequence(chrom, max(0, s - 1), e + 1))
    res = Counter()
    B = "ACGTN"
    for code in np.nonzero(counts)[0]:
        a, b, c = B[code // 25], B[(code // 5) % 5], B[code % 5]
        if "N" in (a, b, c):
            continue
        tri = a + b + c
        if b in "GA":
            tri = tri.translate(COMP)[::-1]
        res[tri] += int(counts[code])
    return res


def refgene_cds(genes=None):
    """merged CDS intervals (hg19 refGene) for all / selected genes."""
    p = download("https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/refGene.txt.gz")
    rg = pd.read_csv(p, sep="\t", header=None, usecols=[1, 2, 6, 7, 9, 10, 12])
    rg.columns = ["tx", "chrom", "cdsS", "cdsE", "exS", "exE", "gene"]
    rg = rg[rg.tx.str.startswith("NM_") & ~rg.chrom.str.contains("_")]
    if genes is not None:
        rg = rg[rg.gene.isin(genes)]
    iv = defaultdict(list)
    for r in rg.itertuples():
        for s, e in zip(map(int, r.exS.strip(",").split(",")), map(int, r.exE.strip(",").split(","))):
            s, e = max(s, r.cdsS), min(e, r.cdsE)
            if e > s:
                iv[r.chrom].append((s, e))
    merged = []
    for c, lst in iv.items():
        lst.sort()
        cs, ce = lst[0]
        for s, e in lst[1:]:
            if s <= ce:
                ce = max(ce, e)
            else:
                merged.append((c, cs, ce))
                cs, ce = s, e
        merged.append((c, cs, ce))
    return merged


def cosmic_exome_signatures():
    f = OUT / "cosmic_sbs_v3.4_exome_renorm.csv"
    if f.exists():
        return pd.read_csv(f, index_col=0)
    sig = pd.read_csv(download("https://cancer.sanger.ac.uk/signatures/documents/2123/COSMIC_v3.4_SBS_GRCh37.txt"),
                      sep="\t", index_col=0)
    cache = CACHE / "files" / "hg19_trinuc_genome_exome.json"
    if cache.exists():
        tc = json.loads(cache.read_text())
    else:
        tc = {"genome": trinuc_counts(), "exome": trinuc_counts(refgene_cds())}
        cache.write_text(json.dumps(tc))
    g, ex = tc["genome"], tc["exome"]
    w = np.array([ex[c[0] + c[2] + c[6]] / g[c[0] + c[2] + c[6]] for c in sig.index])
    es = sig.mul(w, axis=0)
    es = es / es.sum(0)
    es.to_csv(f)
    return es


def nnls_fit(counts: np.ndarray, S: np.ndarray):
    from scipy.optimize import nnls
    if counts.sum() == 0:
        return np.zeros(S.shape[1])
    x, _ = nnls(S, counts / counts.sum())
    return x / x.sum() if x.sum() > 0 else x


# ============================================================ cBioPortal access
def study_samples(study):
    ids = http_get(f"{CBIO}/sample-lists/{study}_sequenced/sample-ids")
    return list(ids)


def clinical(study, sample_ids, attrs=("TMB_NONSYNONYMOUS", "MSI_SCORE_MANTIS", "MSI_SENSOR_SCORE",
                                       "MUTATION_COUNT", "CANCER_TYPE_DETAILED", "SUBTYPE")):
    rows = http_post(f"{CBIO}/studies/{study}/clinical-data/fetch?clinicalDataType=SAMPLE",
                     {"attributeIds": list(attrs), "ids": sample_ids})
    df = pd.DataFrame(rows)
    if df.empty:
        return pd.DataFrame(index=sample_ids)
    return df.pivot(index="sampleId", columns="clinicalAttributeId", values="value")


def mutations(study, sample_ids, genes=None, chunk=20):
    out = []
    for i in range(0, len(sample_ids), chunk):
        body = {"sampleIds": sample_ids[i:i + chunk]}
        if genes:
            body["entrezGeneIds"] = genes
        out += http_post(f"{CBIO}/molecular-profiles/{study}_mutations/mutations/fetch?projection=SUMMARY", body)
    df = pd.DataFrame(out)
    return df


def gene_mutations_all(study, entrez):
    body = {"sampleListId": f"{study}_sequenced", "entrezGeneIds": entrez}
    return pd.DataFrame(http_post(f"{CBIO}/molecular-profiles/{study}_mutations/mutations/fetch?projection=SUMMARY",
                                  {"entrezGeneIds": entrez, "sampleListId": f"{study}_sequenced"}))


def gistic_deep_del(study, entrez):
    try:
        rows = http_post(f"{CBIO}/molecular-profiles/{study}_gistic/discrete-copy-number/fetch?discreteCopyNumberEventType=HOMDEL_AND_AMP",
                         {"entrezGeneIds": entrez, "sampleListId": f"{study}_cna"})
    except RuntimeError:
        return set()
    return {r["sampleId"] for r in rows if r.get("alteration") == -2}


_ENTREZ = {}


def entrez2sym(ids):
    need = [int(i) for i in set(ids) if int(i) not in _ENTREZ]
    for i in range(0, len(need), 500):
        rows = http_post(f"{CBIO}/genes/fetch?geneIdType=ENTREZ_GENE_ID", [str(x) for x in need[i:i + 500]])
        for r in rows:
            _ENTREZ[r["entrezGeneId"]] = r["hugoGeneSymbol"]
    return [_ENTREZ.get(int(i), str(i)) for i in ids]


def panel_genes(panel="IMPACT468"):
    gp = http_get(f"{CBIO}/gene-panels/{panel}")
    return sorted({g["hugoGeneSymbol"] for g in gp["genes"]})


# ============================================================ per-sample features
def sample_features(m: pd.DataFrame, panel_set, panel_mb, S, sig_names):
    feats = {}
    for sid, g in m.groupby("sampleId"):
        mt = g.mutationType
        nonsyn = mt.isin(NONSYN).sum()
        coding = g[mt.isin(CODING)]
        pan = coding[coding.gene.isin(panel_set)]
        indel = g[g.variantType.isin(["DEL", "INS"])]
        hp = 0
        for r in indel.itertuples():
            try:
                if homopolymer_len(r.chr, int(r.startPosition), r.referenceAllele, r.variantAllele) >= 5:
                    hp += 1
            except Exception:  # noqa
                pass
        snv = g[g.variantType == "SNP"]
        cnt = Counter()
        for r in snv.itertuples():
            if r.chr in ("MT", "M"):
                continue
            try:
                c = sbs96(r.chr, int(r.startPosition), r.referenceAllele, r.variantAllele)
            except Exception:  # noqa
                c = None
            if c:
                cnt[c] += 1
        vec = np.array([cnt[c] for c in sig_index])
        expo = nnls_fit(vec, S)
        f = {"n_mut": len(g), "n_nonsyn": int(nonsyn), "TMB_ours": nonsyn / EXOME_MB,
             "panelTMB": len(pan) / panel_mb, "n_indel": len(indel),
             "indel_frac": len(indel) / max(1, len(g)), "hp_indel": hp,
             "hp_indel_per_mb": hp / EXOME_MB, "n_snv_ctx": int(vec.sum())}
        for n, e in zip(sig_names, expo):
            f[n] = e
        feats[sid] = f
        feats[sid]["_sbs96"] = vec
    return feats


sig_index = None


# ============================================================ knowledge bases for tiering
def hotspots():
    p = download("https://www.cancerhotspots.org/files/hotspots_v2.xls")
    x = pd.read_excel(p, sheet_name=None)
    hs = set()
    for k, df in x.items():
        for r in df.itertuples():
            pos = str(r.Amino_Acid_Position)
            for tok in re.findall(r"\d+", pos)[:2]:
                hs.add((r.Hugo_Symbol, int(tok)))
    return hs


def oncokb_genes():
    txt = http_get("https://www.oncokb.org/api/v1/utils/allCuratedGenes.txt", as_json=False)
    from io import StringIO
    df = pd.read_csv(StringIO(txt), sep="\t")
    return dict(zip(df["Hugo Symbol"], df["Gene Type"].fillna("")))


CIVIC_Q = """query($n:String!, $after:String){ evidenceItems(molecularProfileName:$n, status:ACCEPTED, first:100, after:$after){
 pageInfo{ hasNextPage endCursor }
 nodes{ id evidenceLevel evidenceType evidenceDirection significance disease{name} therapies{name}
        molecularProfile{name} } } }"""


def civic_gene(gene):
    nodes, after = [], None
    for _ in range(20):
        r = http_post("https://civicdb.org/api/graphql", {"query": CIVIC_Q, "variables": {"n": gene + " ", "after": after}})
        ei = (r.get("data") or {}).get("evidenceItems") or {}
        nodes += ei.get("nodes", [])
        if not ei.get("pageInfo", {}).get("hasNextPage"):
            break
        after = ei["pageInfo"]["endCursor"]
    return [n for n in nodes if n["molecularProfile"]["name"].split(" ")[0] == gene]


GENERIC_PROFILE = re.compile(r"\b(MUTATION|LOSS-OF-FUNCTION|LOSS|TRUNCATING|DELETERIOUS|INACTIVATING|FRAMESHIFT|NONSENSE)\b", re.I)


def match_civic(gene, prot, mtype, ev):
    """CIViC evidence matching the exact variant, or generic gene-level LoF/mutation profiles."""
    hits = []
    p = (prot or "").replace("p.", "")
    for e in ev:
        name = e["molecularProfile"]["name"]
        parts = [x.strip() for x in re.split(r"\bOR\b|\bAND\b", name.replace(gene, " ").upper())]
        if " AND " in name.upper():
            continue  # combination profiles need all components -> skip in demo
        exact = p and any(x == p.upper() for x in parts)
        generic = False
        if not exact:
            for x in parts:
                if x in ("MUTATION", "ONCOGENIC MUTATION") and mtype in NONSYN:
                    generic = True
                elif GENERIC_PROFILE.search(x) and x not in ("MUTATION",) and mtype in TRUNC:
                    generic = True
        if exact or generic:
            hits.append({**e, "match": "exact" if exact else "gene-level"})
    return hits


DISEASE_KEYS = {
    "LUAD": ["lung", "non-small cell"], "COADREAD": ["colorectal", "colon", "rectal", "rectum"],
    "OV": ["ovarian", "ovary", "fallopian", "serous"], "BRCA": ["breast"], "STAD": ["stomach", "gastric"],
    "UCEC": ["endometrial", "uterine"],
}


def tier_variant(ev_hits, same_disease_keys, hotspot, role, mtype, am, msi_passenger=False):
    """AMP/ASCO/CAP 2017-like tiering (simplified, research use).

    * exact-variant evidence may use broad 'Cancer / Solid Tumor' disease labels (tissue-agnostic);
      gene-level (Mutation / LoF) evidence must name this tumour type to reach Tier I.
    * a homopolymer frameshift inside an MSI-H tumour is treated as a probable MSI passenger
      (capped at Tier II) - mimics the expert-review step Connected Insights leaves to the curator.
    """
    def same(e):
        d = (e["disease"] or {}).get("name", "").lower()
        if any(k in d for k in same_disease_keys):
            return True
        return e["match"] == "exact" and d in ("cancer", "solid tumor")
    lv = [(e["evidenceLevel"], same(e), e["evidenceType"].lower()) for e in ev_hits
          if e["evidenceType"] in ("PREDICTIVE", "DIAGNOSTIC", "PROGNOSTIC") and e["evidenceDirection"] == "SUPPORTS"]
    t1 = sorted({t for l, s, t in lv if l in "AB" and s})
    if t1 and not msi_passenger:
        return "Tier I", "Level A/B in this tumour type (" + "/".join(t1) + ")"
    if t1 and msi_passenger:
        return "Tier II", "A/B gene-level evidence but homopolymer indel in MSI-H tumour (probable passenger)"
    if any(l in "AB" for l, s, t in lv):
        return "Tier II", "Level A/B evidence in another tumour type (off-label)"
    if any(l in "CD" for l, s, t in lv):
        return "Tier II", "Level C/D (clinical/preclinical) evidence"
    tsg = "TSG" in role.upper() or "INSUFFICIENT" in role.upper()
    if hotspot or (mtype in TRUNC and tsg) or (am is not None and am >= 0.564 and role):
        return "Tier III", "VUS-oncogenic-candidate (hotspot / LoF in TSG / AlphaMissense LP in cancer gene)"
    if role:
        return "Tier III", "VUS in cancer gene"
    if mtype == "Silent" or (am is not None and am < 0.34):
        return "Tier IV", "benign/likely-benign or passenger (non-cancer gene)"
    return "Tier IV", "passenger in non-cancer gene (no evidence)"


def trials(cond, term, n=10):
    params = {"query.cond": cond, "query.term": term, "filter.overallStatus": "RECRUITING",
              "pageSize": n, "fields": "NCTId,BriefTitle,Phase,InterventionName,LocationCountry"}
    try:
        r = http_get("https://clinicaltrials.gov/api/v2/studies", params=params)
    except RuntimeError:
        return []
    res = []
    for s in r.get("studies", []):
        ps = s.get("protocolSection", {})
        res.append({"nct": ps.get("identificationModule", {}).get("nctId"),
                    "title": ps.get("identificationModule", {}).get("briefTitle"),
                    "phase": ",".join(ps.get("designModule", {}).get("phases", []) or []),
                    "interventions": "; ".join(i.get("name", "") for i in ps.get("armsInterventionsModule", {}).get("interventions", [])[:4]),
                    "query": f"{cond} | {term}"})
    return res


# ============================================================ main
def auroc(y, s):
    from sklearn.metrics import roc_auc_score
    y, s = np.asarray(y), np.asarray(s)
    if len(set(y)) < 2:
        return float("nan")
    return float(roc_auc_score(y, s))


def build_cohort():
    global sig_index
    S_df = cosmic_exome_signatures()
    sig_index = list(S_df.index)
    S = S_df[SIG_SET].values
    panel = panel_genes("IMPACT468")
    panel_iv = refgene_cds(panel)
    panel_mb = sum(e - s for _, s, e in panel_iv) / 1e6
    tables = []
    for tt, st in STUDIES.items():
        f = PK / f"cohort_{tt}.pkl"
        if f.exists():
            tables.append(pd.read_pickle(f))
            continue
        ids = study_samples(st)
        pick = list(RNG.choice(ids, size=min(N_PER_STUDY, len(ids)), replace=False))
        hrd_pos = set()
        if tt in ("OV", "BRCA"):
            bm = gene_mutations_all(st, [672, 675])
            trunc = set(bm[bm.mutationType.isin(TRUNC)].sampleId) if len(bm) else set()
            hrd_pos = trunc | gistic_deep_del(st, [672, 675])
            extra = [s for s in hrd_pos if s in ids and s not in pick]
            pick = pick[:N_PER_STUDY - min(len(extra), 40)] + extra[:40]
        m = mutations(st, pick)
        m["gene"] = entrez2sym(m.entrezGeneId)
        m.to_pickle(PK / f"muts_{tt}.pkl")
        feats = sample_features(m, set(panel), panel_mb, S, SIG_SET)
        cl = clinical(st, pick)
        df = pd.DataFrame({k: {kk: vv for kk, vv in v.items() if kk != "_sbs96"} for k, v in feats.items()}).T
        sb = pd.DataFrame({k: v["_sbs96"] for k, v in feats.items()}, index=sig_index).T
        df = df.join(cl, how="left")
        df["tumor"] = tt
        df["BRCA12_somatic_LoF_or_HomDel"] = df.index.isin(hrd_pos)
        df = df.join(sb.add_prefix("ctx_"))
        df.to_pickle(f)
        tables.append(df)
        print(tt, len(df), "samples")
    co = pd.concat(tables)
    for c in ("TMB_NONSYNONYMOUS", "MSI_SCORE_MANTIS", "MSI_SENSOR_SCORE"):
        co[c] = pd.to_numeric(co[c], errors="coerce")
    return co, S_df, panel, panel_mb


def figures(co, S_df):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from sklearn.metrics import roc_curve
    fig, ax = plt.subplots(1, 4, figsize=(20, 4.6))
    a = ax[0]
    for tt, g in co.groupby("tumor"):
        a.scatter(g.TMB_NONSYNONYMOUS + 0.01, g.TMB_ours + 0.01, s=8, label=tt, alpha=.7)
    a.set_xscale("log"); a.set_yscale("log"); a.plot([0.01, 500], [0.01, 500], "k--", lw=.8)
    a.set_xlabel("cBioPortal TMB_NONSYNONYMOUS"); a.set_ylabel("our WES TMB (nonsyn/38Mb)"); a.legend(fontsize=7)
    a.set_title("A. WES-TMB recomputation")
    a = ax[1]
    a.scatter(co.TMB_ours + 0.05, co.panelTMB + 0.05, s=8, c=np.where(co.TMB_ours >= 10, "C3", "C0"), alpha=.6)
    a.set_xscale("log"); a.set_yscale("log"); a.axvline(10, ls=":", c="k"); a.axhline(10, ls=":", c="k")
    a.plot([0.05, 500], [0.05, 500], "k--", lw=.8)
    a.set_xlabel("WES TMB"); a.set_ylabel("in-silico IMPACT468 panel TMB"); a.set_title("B. panel-TMB vs WES (10 mut/Mb)")
    a = ax[2]
    msi = co[co.tumor.isin(["COADREAD", "STAD", "UCEC"]) & co.MSI_SCORE_MANTIS.notna()]
    y = (msi.MSI_SCORE_MANTIS >= 0.4).astype(int)
    for col, lab in [("hp_indel_per_mb", "homopolymer indels/Mb"), ("indel_frac", "indel fraction"),
                     ("MMR_sig", "MMR signature fraction"), ("TMB_ours", "TMB")]:
        fpr, tpr, _ = roc_curve(y, msi[col])
        a.plot(fpr, tpr, label=f"{lab} AUC={auroc(y, msi[col]):.3f}")
    a.plot([0, 1], [0, 1], "k:"); a.set_xlabel("FPR"); a.set_ylabel("TPR"); a.legend(fontsize=7)
    a.set_title(f"C. MSI-H (MANTIS≥0.4) n={len(msi)}, pos={y.sum()}")
    a = ax[3]
    mean = co.groupby("tumor")[SIG_SET].mean()
    keep = [s for s in SIG_SET if mean[s].max() > 0.05]
    im = a.imshow(mean[keep].values, aspect="auto", cmap="viridis")
    a.set_xticks(range(len(keep))); a.set_xticklabels(keep, rotation=70, fontsize=7)
    a.set_yticks(range(len(mean))); a.set_yticklabels(mean.index)
    plt.colorbar(im, ax=a, fraction=.04); a.set_title("D. mean signature exposure (NNLS)")
    plt.tight_layout(); plt.savefig(OUT / "d4_cohort_validation.png", dpi=130); plt.close()

    # SBS3 vs BRCA status
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    hr = co[co.tumor.isin(["OV", "BRCA"]) & (co.n_snv_ctx >= 25)]
    for i, (tt, g) in enumerate(hr.groupby("tumor")):
        d = [g[~g.BRCA12_somatic_LoF_or_HomDel].SBS3, g[g.BRCA12_somatic_LoF_or_HomDel].SBS3]
        ax[i].boxplot(d, tick_labels=["BRCA1/2 WT", "BRCA1/2 LoF/HomDel"])
        ax[i].set_title(f"{tt}: SBS3 fraction (AUC={auroc(g.BRCA12_somatic_LoF_or_HomDel, g.SBS3):.2f})")
    plt.tight_layout(); plt.savefig(OUT / "d4_sbs3_hrd.png", dpi=130); plt.close()


def plot_sbs96(vec, title, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cols = {"C>A": "#1ebff0", "C>G": "#050708", "C>T": "#e62725", "T>A": "#cbcacb", "T>C": "#a1cf64", "T>G": "#edc8c5"}
    fig, a = plt.subplots(figsize=(12, 2.6))
    a.bar(range(96), vec, color=[cols[c[2:5]] for c in sig_index])
    a.set_xticks([8 + 16 * i for i in range(6)]); a.set_xticklabels(list(cols)); a.set_title(title, fontsize=9)
    plt.tight_layout(); plt.savefig(path, dpi=120); plt.close()


def client_report(co, tt, sid, label, S_df):
    st = STUDIES[tt]
    m = pd.read_pickle(PK / f"muts_{tt}.pkl") if (PK / f"muts_{tt}.pkl").exists() else None
    if m is None or sid not in set(m.sampleId):
        m = mutations(st, [sid]); m["gene"] = entrez2sym(m.entrezGeneId)
    m = m[m.sampleId == sid].copy()
    row = co.loc[sid] if sid in co.index else None
    if row is None:  # compute features on the fly
        panel = panel_genes(); piv = refgene_cds(panel); pmb = sum(e - s for _, s, e in piv) / 1e6
        f = sample_features(m, set(panel), pmb, S_df[SIG_SET].values, SIG_SET)[sid]
        cl = clinical(st, [sid])
        row = pd.Series({k: v for k, v in f.items() if k != "_sbs96"})
        for c in cl.columns:
            row[c] = cl.iloc[0][c]
        vec = f["_sbs96"]
    else:
        vec = row[[f"ctx_{c}" for c in sig_index]].astype(float).values
    row = row.copy()
    row["MMR_sig"] = float(sum(row[s] for s in MMR_SIGS))
    roles = oncokb_genes()
    hs = hotspots()
    ns = m[m.mutationType.isin(NONSYN)].copy()
    ns["role"] = ns.gene.map(lambda g: roles.get(g, ""))
    # VEP for missense in cancer genes (AlphaMissense/CADD) - pretrained model layer
    mis = ns[(ns.mutationType == "Missense_Mutation") & (ns.role != "")]
    am = {}
    if len(mis):
        vs = [f"{r.chr} {int(r.startPosition)} . {r.referenceAllele} {r.variantAllele} . . ." for r in mis.itertuples()]
        for rec in vep_region(vs, flags={"AlphaMissense": 1, "CADD": 1, "canonical": 1}, grch37=True):
            t = pick_tx(rec)
            k = (str(rec.get("seq_region_name")), int(rec.get("start")))
            am[k] = ((t.get("alphamissense") or {}).get("am_pathogenicity"), t.get("cadd_phred"))
    rows, therapies = [], []
    civic_cache = {}
    for r in ns.itertuples():
        g = r.gene
        if r.role or g in ("EGFR", "BRAF", "KRAS"):
            if g not in civic_cache:
                civic_cache[g] = civic_gene(g)
            hits = match_civic(g, r.proteinChange, r.mutationType, civic_cache[g])
        else:
            hits = []
        a = am.get((str(r.chr), int(r.startPosition)), (None, None))
        hot = (g, int(r.proteinPosStart)) in hs if pd.notna(r.proteinPosStart) and r.proteinPosStart > 0 else False
        # gene-level evidence only applies to variants that are plausibly functional
        functional = (r.mutationType in TRUNC) or hot or (a[0] is not None and a[0] >= 0.564)
        if not functional:
            hits = [e for e in hits if e["match"] == "exact"]
        hp_ind = False
        if r.variantType in ("DEL", "INS") and row["hp_indel_per_mb"] >= MSI_CUT:
            try:
                hp_ind = homopolymer_len(r.chr, int(r.startPosition), r.referenceAllele, r.variantAllele) >= 5
            except Exception:  # noqa
                pass
        tier, why = tier_variant(hits, DISEASE_KEYS[tt], hot, r.role, r.mutationType, a[0], msi_passenger=hp_ind)
        vaf = r.tumorAltCount / max(1, (r.tumorAltCount + r.tumorRefCount)) if r.tumorAltCount and r.tumorAltCount > 0 else np.nan
        rows.append({"gene": g, "protein": r.proteinChange, "type": r.mutationType, "VAF": round(vaf, 3),
                     "oncokb_role": r.role, "hotspot": hot, "AlphaMissense": a[0], "CADD": a[1],
                     "civic_items": len(hits), "msi_homopolymer_indel": hp_ind, "tier": tier, "tier_reason": why})
        for e in ([] if hp_ind else hits):
            if e["evidenceType"] == "PREDICTIVE" and e["evidenceDirection"] == "SUPPORTS" and e["therapies"]:
                therapies.append({"gene": g, "variant": r.proteinChange, "profile": e["molecularProfile"]["name"],
                                  "match": e["match"], "therapy": " + ".join(t["name"] for t in e["therapies"]),
                                  "significance": e["significance"], "level": e["evidenceLevel"],
                                  "disease": (e["disease"] or {}).get("name"), "civic_eid": f"EID{e['id']}"})
    vt = pd.DataFrame(rows)
    order = {"Tier I": 0, "Tier II": 1, "Tier III": 2, "Tier IV": 3}
    vt = vt.sort_values(["tier", "hotspot", "AlphaMissense"], key=lambda s: s.map(order) if s.name == "tier" else s,
                        ascending=[True, False, False])
    # biomarkers
    tmb = float(row["TMB_ours"]); panel_tmb = float(row["panelTMB"])
    mantis = pd.to_numeric(row.get("MSI_SCORE_MANTIS"), errors="coerce")
    msi_call = "MSI-H" if row["hp_indel_per_mb"] >= MSI_CUT else "MSS"
    hrd_call = "HRD-signature+" if row["SBS3"] >= SBS3_CUT and row["n_snv_ctx"] >= 25 else "HRD-signature−/indeterminate"
    bio = {"TMB_WES": round(tmb, 2), "TMB_panel_insilico": round(panel_tmb, 2),
           "TMB_high(>=10)": tmb >= 10, "MSI_proxy_hp_indel_per_Mb": round(float(row["hp_indel_per_mb"]), 2),
           "MSI_call_ours": msi_call, "MANTIS_reference": None if pd.isna(mantis) else float(mantis),
           "SBS3_fraction": round(float(row["SBS3"]), 3), "MMR_signature_fraction": round(float(row["MMR_sig"]), 3),
           "SBS4_smoking_fraction": round(float(row["SBS4"]), 3), "HRD_call_ours": hrd_call,
           "n_SNV_for_signatures": int(row["n_snv_ctx"])}
    # guideline-level biomarker therapies (FDA tissue-agnostic / class labels - stated as curated rules)
    if msi_call == "MSI-H":
        therapies.append({"gene": "MSI-H/dMMR", "variant": "", "profile": "MSI-H", "match": "biomarker rule",
                          "therapy": "Pembrolizumab / Dostarlimab (anti-PD-1)", "significance": "SENSITIVITYRESPONSE",
                          "level": "A (FDA tissue-agnostic)", "disease": "solid tumours", "civic_eid": "rule"})
    if tmb >= 10:
        therapies.append({"gene": "TMB-H", "variant": "", "profile": "TMB>=10", "match": "biomarker rule",
                          "therapy": "Pembrolizumab", "significance": "SENSITIVITYRESPONSE",
                          "level": "A (FDA tissue-agnostic, F1CDx-defined)", "disease": "solid tumours", "civic_eid": "rule"})
    brca_lof = any(vt.gene.isin(["BRCA1", "BRCA2"]) & vt.type.isin(TRUNC) & ~vt.msi_homopolymer_indel)
    if tt in ("OV", "BRCA") and (hrd_call.startswith("HRD-signature+") or brca_lof):
        therapies.append({"gene": "HRD/BRCA", "variant": "", "profile": "HRD", "match": "biomarker rule",
                          "therapy": "PARP inhibitor (olaparib / niraparib)", "significance": "SENSITIVITYRESPONSE",
                          "level": "A (ovarian/breast labels; requires validated HRD/gBRCA test)", "disease": tt, "civic_eid": "rule"})
    th = pd.DataFrame(therapies).drop_duplicates(subset=["gene", "therapy", "disease", "level"]) if therapies else pd.DataFrame()
    if len(th):
        th["lv"] = th.level.str[0]
        th = th.sort_values(["lv", "match"]).drop(columns="lv")
    # trials
    cond = {"LUAD": "non-small cell lung cancer", "COADREAD": "colorectal cancer", "OV": "ovarian cancer",
            "BRCA": "breast cancer", "STAD": "gastric cancer", "UCEC": "endometrial cancer"}[tt]
    terms = []
    pred_genes = set(th.gene) if len(th) else set()
    t12 = vt[vt.tier.isin(["Tier I", "Tier II"])].copy()
    t12["has_tx"] = t12.gene.isin(pred_genes)
    t12 = t12.sort_values(["has_tx", "tier"], ascending=[False, True])
    for g, p in t12[["gene", "protein"]].values[:3]:
        terms.append(f"{g} {p}" if g in ("EGFR", "BRAF", "KRAS") else g)
    if msi_call == "MSI-H":
        terms.append("MSI-H OR dMMR")
    if bio["HRD_call_ours"].startswith("HRD-signature+") or "BRCA" in " ".join(terms):
        terms.append("BRCA OR HRD")
    tr = []
    for t in dict.fromkeys(terms):
        tr += trials(cond, t, n=6)
    trd = pd.DataFrame(tr).drop_duplicates("nct").head(10) if tr else pd.DataFrame()
    safe = sid.replace("-", "_")
    vt.to_csv(OUT / f"client_{label}_{safe}_variants_tiered.csv", index=False)
    if len(th):
        th.to_csv(OUT / f"client_{label}_{safe}_therapies.csv", index=False)
    if len(trd):
        trd.to_csv(OUT / f"client_{label}_{safe}_trials.csv", index=False)
    plot_sbs96(vec, f"{sid} ({tt}) SBS96 — top sigs: " + ", ".join(
        f"{s}={row[s]:.2f}" for s in sorted(SIG_SET, key=lambda s: -row[s])[:4]), OUT / f"client_{label}_sbs96.png")
    rep = {"sample": sid, "tumor": tt, "label": label, "biomarkers": bio,
           "tier_counts": vt.tier.value_counts().to_dict(),
           "tier_I_II": vt[vt.tier.isin(["Tier I", "Tier II"])].head(12).to_dict("records"),
           "top_tier_III": vt[vt.tier == "Tier III"].head(8).to_dict("records"),
           "therapies_top": th.head(10).to_dict("records") if len(th) else [],
           "trials": trd.to_dict("records") if len(trd) else []}
    (OUT / f"client_{label}_{safe}_report.json").write_text(json.dumps(rep, indent=2, ensure_ascii=False, default=str))
    return rep


MSI_CUT = 1.0     # homopolymer indels / Mb; tuned on cohort (Youden) and reported
SBS3_CUT = 0.2


def pick_clients(co):
    picks = []
    luad = gene_mutations_all(STUDIES["LUAD"], [1956])
    l858 = luad[luad.proteinChange == "L858R"].sampleId.unique().tolist()
    if l858:
        picks.append(("LUAD", sorted(l858)[0], "LUAD_EGFR_L858R"))
    crc = co[(co.tumor == "COADREAD") & (co.MSI_SCORE_MANTIS >= 0.6)].sort_values("MSI_SCORE_MANTIS", ascending=False)
    if len(crc):
        picks.append(("COADREAD", crc.index[min(2, len(crc) - 1)], "CRC_MSI_H"))
    ov = co[(co.tumor == "OV") & co.BRCA12_somatic_LoF_or_HomDel & (co.n_snv_ctx >= 25)].sort_values("SBS3", ascending=False)
    if len(ov):
        picks.append(("OV", ov.index[0], "OV_BRCA_LoF"))
    return picks


def main():
    global MSI_CUT
    co, S_df, panel, panel_mb = build_cohort()
    co["MMR_sig"] = co[MMR_SIGS].sum(1)
    for c in SIG_SET + ["TMB_ours", "panelTMB", "hp_indel_per_mb", "indel_frac", "n_snv_ctx"]:
        co[c] = co[c].astype(float)
    from scipy.stats import spearmanr
    from sklearn.metrics import roc_curve
    ok = co.TMB_NONSYNONYMOUS.notna()
    rho_tmb = spearmanr(co.TMB_ours[ok], co.TMB_NONSYNONYMOUS[ok]).correlation
    med_ratio = float(np.median((co.TMB_ours[ok] + 1e-9) / (co.TMB_NONSYNONYMOUS[ok] + 1e-9)))
    rho_panel = spearmanr(co.TMB_ours, co.panelTMB).correlation
    wes_h, pan_h = co.TMB_ours >= 10, co.panelTMB >= 10
    agree = float((wes_h == pan_h).mean())
    ppa = float((wes_h & pan_h).sum() / max(1, wes_h.sum()))
    npa = float((~wes_h & ~pan_h).sum() / max(1, (~wes_h).sum()))
    # MSI
    msi = co[co.tumor.isin(["COADREAD", "STAD", "UCEC"]) & co.MSI_SCORE_MANTIS.notna()]
    y = (msi.MSI_SCORE_MANTIS >= 0.4).astype(int)
    auc_hp = auroc(y, msi.hp_indel_per_mb); auc_if = auroc(y, msi.indel_frac); auc_mmr = auroc(y, msi.MMR_sig)
    fpr, tpr, thr = roc_curve(y, msi.hp_indel_per_mb)
    MSI_CUT = float(thr[np.argmax(tpr - fpr)])
    pred = msi.hp_indel_per_mb >= MSI_CUT
    sens = float((pred & (y == 1)).sum() / max(1, y.sum())); spec = float((~pred & (y == 0)).sum() / max(1, (y == 0).sum()))
    sens_rho = spearmanr(msi.hp_indel_per_mb, msi.MSI_SENSOR_SCORE, nan_policy="omit").correlation
    # HRD
    hr = co[co.tumor.isin(["OV", "BRCA"]) & (co.n_snv_ctx >= 25)]
    auc_sbs3 = auroc(hr.BRCA12_somatic_LoF_or_HomDel, hr.SBS3)
    auc_sbs3_ov = auroc(hr[hr.tumor == "OV"].BRCA12_somatic_LoF_or_HomDel, hr[hr.tumor == "OV"].SBS3)
    n_hrd_pos = int(hr.BRCA12_somatic_LoF_or_HomDel.sum())
    # SBS4 tissue specificity
    sbs4_luad = float(co[co.tumor == "LUAD"].SBS4.mean()); sbs4_other = float(co[co.tumor != "LUAD"].SBS4.mean())
    auc_sbs4 = auroc((co.tumor == "LUAD").astype(int), co.SBS4)
    rho_sbs4_tmb = spearmanr(co[co.tumor == "LUAD"].SBS4, co[co.tumor == "LUAD"].TMB_ours).correlation
    mmr_msi = float(msi[y == 1].MMR_sig.mean()); mmr_mss = float(msi[y == 0].MMR_sig.mean())
    figures(co, S_df)
    keep_cols = ["tumor", "n_mut", "n_nonsyn", "TMB_ours", "TMB_NONSYNONYMOUS", "panelTMB", "n_indel", "indel_frac",
                 "hp_indel", "hp_indel_per_mb", "MSI_SCORE_MANTIS", "MSI_SENSOR_SCORE", "BRCA12_somatic_LoF_or_HomDel",
                 "n_snv_ctx", "MMR_sig"] + SIG_SET
    co[keep_cols].to_csv(OUT / "cohort_features.csv")
    val = {
        "cohort_n": int(len(co)), "tumor_types": {k: int(v) for k, v in co.tumor.value_counts().items()},
        "WES_TMB_vs_cBioPortal_spearman": round(float(rho_tmb), 4), "WES_TMB_median_ratio": round(med_ratio, 3),
        "panel_IMPACT468_CDS_Mb": round(panel_mb, 3),
        "panelTMB_vs_WES_spearman": round(float(rho_panel), 3), "TMB10_overall_agreement": round(agree, 3),
        "TMB10_PPA": round(ppa, 3), "TMB10_NPA": round(npa, 3), "n_WES_TMB_high": int(wes_h.sum()),
        "MSI_n": int(len(msi)), "MSI_H_n(MANTIS>=0.4)": int(y.sum()),
        "MSI_AUROC_homopolymer_indel_per_Mb": round(auc_hp, 3), "MSI_AUROC_indel_fraction": round(auc_if, 3),
        "MSI_AUROC_MMR_signatures": round(auc_mmr, 3), "MSI_cut_hp_indel_per_Mb(Youden)": round(MSI_CUT, 3),
        "MSI_sens@cut": round(sens, 3), "MSI_spec@cut": round(spec, 3),
        "MSI_proxy_vs_MSIsensor_spearman": round(float(sens_rho), 3),
        "MMR_sig_mean_MSI_H_vs_MSS": [round(mmr_msi, 3), round(mmr_mss, 3)],
        "HRD_n(OV+BRCA, >=25 SNV)": int(len(hr)), "HRD_pos_BRCA12_somatic_LoF_or_HomDel": n_hrd_pos,
        "SBS3_AUROC_BRCA12_status_OV+BRCA": round(auc_sbs3, 3), "SBS3_AUROC_OV_only": round(auc_sbs3_ov, 3),
        "SBS4_mean_LUAD_vs_other": [round(sbs4_luad, 3), round(sbs4_other, 3)],
        "SBS4_AUROC_LUAD_vs_other": round(auc_sbs4, 3), "SBS4_vs_TMB_spearman_LUAD": round(float(rho_sbs4_tmb), 3),
    }
    (OUT / "cohort_validation.json").write_text(json.dumps(val, indent=2))
    print(json.dumps(val, indent=1))
    reps = []
    for tt, sid, label in pick_clients(co):
        print("client", label, sid)
        reps.append(client_report(co, tt, sid, label, S_df))
    write_outputs(val, reps)


def write_outputs(val, reps):
    kr = [
        f"队列验证：TCGA PanCancer 6 癌种 {val['cohort_n']} 例；自算 WES-TMB 与 cBioPortal TMB Spearman ρ={val['WES_TMB_vs_cBioPortal_spearman']}（中位比值 {val['WES_TMB_median_ratio']}）。",
        f"In-silico IMPACT468 panel-TMB（CDS {val['panel_IMPACT468_CDS_Mb']} Mb）vs WES-TMB ρ={val['panelTMB_vs_WES_spearman']}；10 mut/Mb 切点总一致率 {val['TMB10_overall_agreement']}（PPA {val['TMB10_PPA']} / NPA {val['TMB10_NPA']}）——小 panel 在切点附近存在分类抖动。",
        f"MSI：同聚物 indel/Mb 代理对 MANTIS≥0.4 的 AUROC={val['MSI_AUROC_homopolymer_indel_per_Mb']}（n={val['MSI_n']}, MSI-H={val['MSI_H_n(MANTIS>=0.4)']}），切点 {val['MSI_cut_hp_indel_per_Mb(Youden)']} 时 Sens {val['MSI_sens@cut']} / Spec {val['MSI_spec@cut']}；MMR 签名 AUROC={val['MSI_AUROC_MMR_signatures']}。",
        f"HRD：外显子 SBS3 暴露区分 BRCA1/2 体细胞 LoF/纯合缺失 AUROC={val['SBS3_AUROC_BRCA12_status_OV+BRCA']}（OV 单独 {val['SBS3_AUROC_OV_only']}；阳性 {val['HRD_pos_BRCA12_somatic_LoF_or_HomDel']} 例）——WES 突变数少、无胚系 BRCA 信息，信号弱于 WGS/GIS。",
        f"吸烟签名 SBS4：LUAD 平均 {val['SBS4_mean_LUAD_vs_other'][0]} vs 其他 {val['SBS4_mean_LUAD_vs_other'][1]}（AUROC {val['SBS4_AUROC_LUAD_vs_other']}），且与 LUAD TMB 正相关 ρ={val['SBS4_vs_TMB_spearman_LUAD']}。",
    ]
    for r in reps:
        b = r["bio"] if "bio" in r else r["biomarkers"]
        t1 = [f"{x['gene']} {x['protein']}({x['tier']})" for x in r["tier_I_II"][:4]]
        th = [f"{x['therapy']}[{x['level']}]" for x in r["therapies_top"][:3]]
        kr.append(f"客户样本 {r['label']}（{r['sample']}）：TMB {b['TMB_WES']}，{b['MSI_call_ours']}（MANTIS {b['MANTIS_reference']}），SBS3 {b['SBS3_fraction']}（{b['HRD_call_ours']}, n_SNV={b['n_SNV_for_signatures']}）；"
                  f"Tier I/II：{', '.join(t1) or '无'}；治疗证据：{'; '.join(th) or '无'}；匹配招募中试验 {len(r['trials'])} 项。")
    files = sorted(p.name for p in OUT.iterdir()
                   if p.suffix in (".csv", ".png", ".json") and p.name != "summary.json")
    write_summary(
        DEMO,
        title="D4 · 肿瘤 CGP 分子画像与体细胞 Tier I–IV 三级解读（TSO500 + Connected Insights 开源平替）",
        business_line="④ 肿瘤全基因组特征分析（CGP）与体细胞临床解读 — TSO500 v2 / ctDNA · Connected Insights",
        client_sample="; ".join(f"{r['label']}={r['sample']}" for r in reps) + "（TCGA PanCancer Atlas 公开 WES 体细胞突变，作为‘客户单样本’）",
        inputs="单个肿瘤样本的体细胞突变列表（MAF 字段：chr/pos/ref/alt/gene/protein/VAF，GRCh37）+ 癌种标签",
        pretrained_assets=[
            "F0/F1 TCGA PanCancer Atlas 参照队列（cBioPortal API：突变 + TMB/MANTIS/MSIsensor）",
            "F1 COSMIC SBS v3.4 参考签名（GRCh37；用 hg19 全基因组/外显子三核苷酸频率重归一化到外显子）",
            "F1 Cancer Hotspots v2；OncoKB 策展癌基因列表（ONCOGENE/TSG 角色）",
            "F1 CIViC 证据库（GraphQL：证据等级 A–E、疗法、疾病）",
            "F2 Ensembl VEP GRCh37 + AlphaMissense / CADD（癌基因内 VUS 致病性）",
            "F1 ClinicalTrials.gov API v2（RECRUITING 试验匹配）",
            "MSK-IMPACT468 基因列表 + hg19 refGene CDS（in-silico panel-TMB 足迹）",
        ],
        methods=[
            "TMB = 非同义体细胞突变数 / 38 Mb；panel-TMB = IMPACT468 基因 CDS 内编码突变（含同义）/ panel CDS Mb",
            "MSI 代理 = 位于≥5 bp 单核苷酸重复的 indel 数 / Mb（hg19 2bit 取参考序列），Youden 切点；对照 MANTIS≥0.4",
            "突变签名：SBS96 三核苷酸上下文 → 限定 18 个常见签名 NNLS 拟合；SBS3=HRD、SBS4=吸烟、SBS6/15/20/26/44=MMR",
            "AMP/ASCO/CAP 2017 简化 Tier：I=同癌种 A/B 级；II=他癌种 A/B 或 C/D 级；III=癌基因 VUS（热点/TSG 截短/AlphaMissense≥0.564 升级为致癌候选）；IV=非癌基因乘客/良性",
            "生物标志物规则层：MSI-H/dMMR、TMB≥10 → 抗 PD-1（FDA 泛瘤种）；BRCA/HRD → PARP 抑制剂；试验检索按癌种+基因/标志物",
        ],
        key_results=kr,
        validation=val,
        deliverables=files,
        limitations=[
            "TCGA 为 WES 肿瘤-正常配对体细胞调用；TSO500 为 ~1.9 Mb 靶向 panel、常为 tumor-only，需额外胚系过滤（gnomAD/PON），本 demo 未模拟该误差源",
            "无胚系 BRCA1/2、无 BRCA1 启动子甲基化、无 LOH/GIS 拷贝数瘢痕，SBS3 仅为弱 HRD 代理；临床 HRD 需 GIS/scarHRD/CHORD（WGS）",
            "MSI 切点在同一队列上调参（Youden），未做独立外部验证，AUROC 可能偏乐观",
            "CIViC 匹配为字符串规则（精确蛋白变化或基因级 LoF/Mutation 档案），未处理组合档案、融合、CNV 扩增与表达标志物",
            "OncoKB 仅使用公开基因列表（未调用需授权的变异级注释）；COSMIC 签名商用需核许可",
            "研究用途（RUO）演示，不构成临床报告或用药建议",
        ],
        honesty=[
            ["WES-TMB 复算与 cBioPortal 一致（数据同源，属于流程正确性检查）", "rigorous"],
            ["in-silico panel-TMB 在 10 mut/Mb 切点附近的一致率", "rigorous"],
            ["同聚物 indel 代理区分 MSI-H 的 AUROC（同队列调切点）", "rigorous"],
            ["外显子 SBS3 作为 HRD 代理的区分能力", "hypothesis"],
            ["Tier I–IV 分级与治疗/试验匹配为规则化演示，非经认证的临床解读", "demo-only"],
        ],
    )


if __name__ == "__main__":
    main()
