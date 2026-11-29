"""D3 · 罕见病/遗传病 可解释 AI 变异优先级 (Illumina ③ Emedgene XAI -> open
Exomiser/LIRICAL-style phenotype x variant ranking + traceable ACMG-lite evidence cards).

Pretrained / pre-computed assets:
  HPO ontology + disease/gene annotations (Resnik IC, best-match-average similarity)
  gnomAD AF (via VEP colocated frequencies), gnomAD v2.1.1 LOEUF constraint
  AlphaMissense / REVEL / CADD / SpliceAI (VEP REST plugins)
  MANE Select exon models (GRCh38)
Background genome: GIAB HG002 (NIST v4.2.1, GRCh38, real healthy individual, truth-grade)
Benchmark: N simulated probands = HG002 exome-panel variants + 1 spiked ClinVar >=2-star
pathogenic genotype + noisy HPO profile.  ClinVar status is NEVER used for ranking.

Run: python3 -m illumina_cro.d3_rare_disease
"""
from __future__ import annotations

import gzip
import json
import math
import re
from collections import defaultdict

import numpy as np
import pandas as pd

from ._clinvar import clinvar_table
from .common import CACHE, download, outdir, pick_tx, vep_region, write_summary

DEMO = "d3"
SEED = 11
N_PANEL = 1500
N_CASES = 30
GIAB = ("https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/"
        "HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz")
HPO_REL = "https://github.com/obophenotype/human-phenotype-ontology/releases/latest/download/"
MANE = "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz"
GNOMAD_LOF = ("https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1.1/constraint/"
              "gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz")
LOF = {"stop_gained", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant",
       "start_lost", "stop_lost"}
INH = {"HP:0000006": "AD", "HP:0000007": "AR"}
PHENO_ROOT = "HP:0000118"


# =========================================================================== HPO
class HPO:
    def __init__(self):
        p = download(HPO_REL + "hp.obo")
        self.parents, self.name, self.alt = defaultdict(set), {}, {}
        cur = None
        for line in open(p):
            line = line.strip()
            if line == "[Term]":
                cur = {"is_a": []}
            elif line.startswith("[") and line != "[Term]":
                cur = None
            elif cur is not None and line == "":
                if "id" in cur and not cur.get("obsolete"):
                    self.name[cur["id"]] = cur.get("name", "")
                    self.parents[cur["id"]] = set(cur["is_a"])
                    for a in cur.get("alt", []):
                        self.alt[a] = cur["id"]
                cur = None
            elif cur is not None and ": " in line:
                k, v = line.split(": ", 1)
                if k == "id":
                    cur["id"] = v
                elif k == "name":
                    cur["name"] = v
                elif k == "is_a":
                    cur["is_a"].append(v.split(" ! ")[0])
                elif k == "alt_id":
                    cur.setdefault("alt", []).append(v)
                elif k == "is_obsolete" and v == "true":
                    cur["obsolete"] = True
        self._anc = {}

    def norm(self, t):
        return self.alt.get(t, t)

    def anc(self, t):
        if t in self._anc:
            return self._anc[t]
        s = {t}
        for p in self.parents.get(t, ()):
            s |= self.anc(p)
        self._anc[t] = frozenset(s)
        return self._anc[t]


def load_annotations(h: HPO):
    hp = pd.read_csv(download(HPO_REL + "phenotype.hpoa"), sep="\t", comment="#", dtype=str)
    hp = hp[hp.database_id.str.startswith("OMIM:")]
    hp["hpo_id"] = hp.hpo_id.map(h.norm)
    inh = hp[hp.aspect == "I"].groupby("database_id").hpo_id.apply(
        lambda s: {INH[x] for x in s if x in INH})
    ph = hp[(hp.aspect == "P") & (hp.qualifier.fillna("") != "NOT") & hp.hpo_id.isin(h.name)]
    dis_terms = ph.groupby("database_id").hpo_id.apply(set).to_dict()
    dis_name = hp.drop_duplicates("database_id").set_index("database_id").disease_name.to_dict()
    g2p = pd.read_csv(download(HPO_REL + "genes_to_phenotype.txt"), sep="\t", dtype=str)
    g2d = g2p[g2p.disease_id.str.startswith("OMIM:")].groupby("gene_symbol").disease_id.apply(set).to_dict()
    return dis_terms, dis_name, inh.to_dict(), g2d


def information_content(h: HPO, dis_terms):
    cnt = defaultdict(int)
    for terms in dis_terms.values():
        for t in set().union(*[h.anc(x) for x in terms]):
            cnt[t] += 1
    n = len(dis_terms)
    return {t: -math.log(c / n) for t, c in cnt.items()}


def bma(query, disease_union, h, ic):
    """query->disease best-match average of Resnik MICA (union-of-ancestors trick)."""
    s = 0.0
    for q in query:
        best = 0.0
        for a in h.anc(q):
            if a in disease_union:
                v = ic.get(a, 0.0)
                if v > best:
                    best = v
        s += best
    return s / len(query)


# =========================================================================== genome
def mane_exons(genes):
    rows = []
    with gzip.open(download(MANE), "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            c = line.split("\t")
            if c[2] != "exon":
                continue
            g = re.search(r'gene_name "([^"]+)"', c[8])
            if g and g.group(1) in genes and "MANE_Select" in c[8]:
                rows.append((g.group(1), c[0].replace("chr", ""), int(c[3]), int(c[4])))
    return pd.DataFrame(rows, columns=["gene", "chrom", "start", "end"])


def hg002_variants(exons):
    import pysam
    vcf_p = download(GIAB)
    download(GIAB + ".tbi")
    v = pysam.VariantFile(str(vcf_p))
    seen, rows = set(), []
    for e in exons.itertuples():
        for r in v.fetch("chr" + e.chrom, max(0, e.start - 11), e.end + 10):
            gt = r.samples[0]["GT"]
            for ai, alt in enumerate(r.alts or [], 1):
                if alt == "*" or ai not in gt:
                    continue
                k = (e.chrom, r.pos, r.ref, alt)
                if k in seen:
                    continue
                seen.add(k)
                rows.append(dict(chrom=e.chrom, pos=r.pos, ref=r.ref, alt=alt,
                                 zyg="hom" if gt.count(ai) == 2 else "het", gene_panel=e.gene,
                                 source="HG002"))
    return pd.DataFrame(rows)


FLANK = {"upstream_gene_variant", "downstream_gene_variant", "intergenic_variant"}


def pick_gene_tx(rec, gene=None):
    """Prefer MANE/canonical transcript of the expected gene, else any non-flanking one."""
    tcs = rec.get("transcript_consequences") or []
    if gene:
        g = [t for t in tcs if t.get("gene_symbol") == gene]
        if g:
            rec = dict(rec, transcript_consequences=g)
            return pick_tx(rec)
    core = [t for t in tcs if not set(t.get("consequence_terms", [])) <= FLANK]
    return pick_tx(dict(rec, transcript_consequences=core or tcs))


def vep_annotate(df):
    """Return per-variant gene/consequence/frequency/pathogenicity scores."""
    df = df.reset_index(drop=True).copy()
    df["vid"] = [f"v{i}" for i in range(len(df))]
    inp = [f"{r.chrom} {r.pos} {r.vid} {r.ref} {r.alt} . . ." for r in df.itertuples()]
    want = dict(zip(df.vid, df.get("gene_panel", pd.Series([None] * len(df)))))
    ann = {}
    for rec in vep_region(inp):
        t = pick_gene_tx(rec, want.get(rec["id"]))
        af = 0.0
        va = t.get("variant_allele")
        for cvar in rec.get("colocated_variants") or []:
            for allele, fr in (cvar.get("frequencies") or {}).items():
                if va is not None and allele != va:  # only the client's ALT allele
                    continue
                for k, val in fr.items():
                    if k.startswith("gnomad") and isinstance(val, (int, float)):
                        af = max(af, val)
        sp = t.get("spliceai") or {}
        am = t.get("alphamissense") or {}
        rv = t.get("revel_score")
        try:
            rv = float(str(rv).split(",")[0]) if rv not in (None, ".") else None
        except ValueError:
            rv = None
        ann[rec["id"]] = dict(
            gene=t.get("gene_symbol"), consequence=",".join(t.get("consequence_terms", [])),
            hgvsc=t.get("hgvsc"), hgvsp=t.get("hgvsp"), gnomad_af=af,
            alphamissense=am.get("am_pathogenicity"), revel=rv, cadd_phred=t.get("cadd_phred"),
            spliceai=max([sp.get(k, 0) or 0 for k in ("DS_AG", "DS_AL", "DS_DG", "DS_DL")]) if sp else None)
    a = pd.DataFrame.from_dict(ann, orient="index")
    return df.merge(a, left_on="vid", right_index=True, how="left")


# =========================================================================== scoring
def freq_score(af):
    if af is None or (isinstance(af, float) and np.isnan(af)) or af <= 1e-4:
        return 1.0
    if af >= 1e-2:
        return 0.0
    return float(1 - (math.log10(af) + 4) / 2)  # 1e-4 ->1 , 1e-2 ->0


def path_score(r):
    cons = set(str(r.consequence).split(","))
    if cons & LOF:
        return 1.0, "LoF"
    sp = r.spliceai if pd.notna(r.spliceai) else 0
    if "missense_variant" in cons:
        for k, f in (("alphamissense", 1.0), ("revel", 1.0)):
            v = getattr(r, k)
            if pd.notna(v):
                return max(float(v) * f, sp), f"missense:{k}"
        if pd.notna(r.cadd_phred):
            return max(min(float(r.cadd_phred) / 35, 1), sp), "missense:CADD"
        return 0.5, "missense:none"
    if cons & {"inframe_deletion", "inframe_insertion", "protein_altering_variant"}:
        return 0.6, "inframe"
    if sp >= 0.2:
        return float(sp), "splice:SpliceAI"
    return 0.05, "other"


def gene_variant_scores(var, modes):
    """Per gene: best inheritance-compatible genotype score."""
    out = {}
    for g, gv in var.groupby("gene"):
        vs = sorted(gv.vscore.tolist(), reverse=True)
        hom = gv[gv.zyg == "hom"].vscore.max() if (gv.zyg == "hom").any() else 0.0
        ad = vs[0]
        ar = max(hom, (vs[0] + vs[1]) / 2 if len(vs) >= 2 else 0.0)
        m = modes.get(g, {"AD", "AR"}) or {"AD", "AR"}
        best = max(ad if "AD" in m else 0, ar if "AR" in m else 0)
        if not best:  # inheritance-incompatible (e.g. single het in AR gene)
            best = 0.5 * ad
        out[g] = best
    return out


# =========================================================================== ACMG-lite
def acmg_card(r, loeuf, lof_genes, pheno_rel, rank):
    """Research ACMG-lite (Richards 2015 criteria, Tavtigian 2020 point system)."""
    ev = []
    cons = set(str(r.consequence).split(","))
    af = r.gnomad_af if pd.notna(r.gnomad_af) else 0.0
    if cons & LOF and ("NMD" not in str(r.consequence)):
        lo = loeuf.get(r.gene)
        if (lo is not None and lo < 0.35) or r.gene in lof_genes:
            ev.append(("PVS1", 8, f"{','.join(cons & LOF)}; LoF 为已知机制 (LOEUF={lo if lo is None else round(lo,2)}, "
                                  f"ClinVar P LoF 计数≥5={r.gene in lof_genes})"))
        else:
            ev.append(("PVS1_Moderate", 2, f"LoF 但基因 LoF 机制证据不足 (LOEUF={lo})"))
    if af <= 1e-4:
        ev.append(("PM2_Supporting", 1, f"gnomAD AF={af:.2e} ≤1e-4 (ClinGen SVI 2020: PM2 降为 Supporting)"))
    elif af >= 0.05:
        ev.append(("BA1", -16, f"gnomAD AF={af:.3f} ≥5%"))
    elif af >= 0.01:
        ev.append(("BS1", -4, f"gnomAD AF={af:.3f} ≥1% (通用阈值，未做疾病特异 max credible AF)"))
    if "missense_variant" in cons and pd.notna(r.revel):
        v = r.revel
        if v >= 0.932:
            ev.append(("PP3_Strong", 4, f"REVEL={v:.3f} ≥0.932 (Pejaver 2022)"))
        elif v >= 0.773:
            ev.append(("PP3_Moderate", 2, f"REVEL={v:.3f} ≥0.773"))
        elif v >= 0.644:
            ev.append(("PP3_Supporting", 1, f"REVEL={v:.3f} ≥0.644"))
        elif v <= 0.183:
            ev.append(("BP4_Moderate", -2, f"REVEL={v:.3f} ≤0.183"))
        elif v <= 0.290:
            ev.append(("BP4_Supporting", -1, f"REVEL={v:.3f} ≤0.290"))
    elif not (cons & LOF) and pd.notna(r.spliceai):
        if r.spliceai >= 0.2:
            ev.append(("PP3_Supporting", 1, f"SpliceAI Δ={r.spliceai:.2f} ≥0.2 (Walker 2023)"))
        elif r.spliceai <= 0.1 and "missense_variant" not in cons:
            ev.append(("BP4_Supporting", -1, f"SpliceAI Δ={r.spliceai:.2f} ≤0.1"))
    if pheno_rel >= 0.8 and rank == 1:
        ev.append(("PP4", 1, f"患者 HPO 与该基因疾病谱高度特异匹配 (相对 BMA={pheno_rel:.2f}, 排名第 1)"))
    if getattr(r, "genotype", None) == "comphet":
        ev.append(("PM3_flag", 0, "候选复合杂合，需家系/长读长定相确认 in trans 后才可计 PM3"))
    pts = sum(p for _, p, _ in ev)
    cls = ("Pathogenic" if pts >= 10 else "Likely pathogenic" if pts >= 6 else
           "VUS" if pts >= 0 else "Likely benign" if pts >= -6 else "Benign")
    return ev, pts, cls


# =========================================================================== cases
def pick_cases(cv, dis_terms, inh, g2d, panel_ok, h, rng):
    cv = cv[(cv.sig == "P") & (cv.stars >= 2) & cv.chrom.isin([str(i) for i in range(1, 23)])
            & ((pd.to_numeric(cv.origin, errors="coerce").fillna(0).astype(int) & 1) == 1)].copy()
    cv["omim"] = cv.clndisdb.str.findall(r"OMIM:(\d{6})").apply(lambda x: sorted(set(x)) if isinstance(x, list) else [])
    cv = cv[cv.omim.str.len() > 0]
    cv["cls"] = np.select(
        [cv.mc.str.contains("nonsense|frameshift"), cv.mc.str.contains("splice_donor|splice_acceptor"),
         cv.mc.str.contains("missense")], ["LoF", "splice", "missense"], "other")
    cv = cv[cv.cls != "other"]
    want = {"missense": 13, "LoF": 12, "splice": 5}
    cases, used = [], set()
    for cls, n in want.items():
        pool = cv[cv.cls == cls].sample(frac=1, random_state=int(rng.integers(10**9)))
        k = 0
        for r in pool.itertuples():
            if k >= n:
                break
            if r.gene in used or r.gene not in panel_ok:
                continue
            dis = [f"OMIM:{o}" for o in r.omim if f"OMIM:{o}" in dis_terms
                   and len(dis_terms[f"OMIM:{o}"]) >= 8 and f"OMIM:{o}" in g2d.get(r.gene, ())]
            if not dis:
                continue
            d = dis[0]
            mode = inh.get(d, set())
            if mode not in ({"AD"}, {"AR"}):
                continue
            mode = next(iter(mode))
            second = None
            if mode == "AR":
                oth = cv[(cv.gene == r.gene) & (cv.id != r.id)]
                if len(oth) and rng.random() < 0.5:
                    second = oth.sample(1, random_state=int(rng.integers(10**9))).iloc[0]
            cases.append(dict(gene=r.gene, disease=d, mode=mode, var=r, second=second, cls=cls))
            used.add(r.gene)
            k += 1
    return cases


def noisy_profile(d, dis_terms, h, all_terms, rng):
    terms = sorted(dis_terms[d])
    k = int(rng.integers(3, 7))
    chosen = list(rng.choice(terms, size=min(k, len(terms)), replace=False))
    out = []
    for t in chosen:
        if rng.random() < 0.5 and h.parents.get(t):  # imprecision: generalise 1-2 levels up
            p = t
            for _ in range(int(rng.integers(1, 3))):
                par = sorted(x for x in h.parents.get(p, ()) if PHENO_ROOT in h.anc(x) and x != PHENO_ROOT)
                if par:
                    p = par[int(rng.integers(len(par)))]
            out.append(p)
        else:
            out.append(t)
    out += list(rng.choice(all_terms, size=3, replace=False))  # noise terms
    return sorted(set(out))


# =========================================================================== main
def main():
    od = outdir(DEMO)
    rng = np.random.default_rng(SEED)
    print("[D3] HPO ontology + annotations ...", flush=True)
    h = HPO()
    dis_terms, dis_name, inh, g2d = load_annotations(h)
    ic = information_content(h, dis_terms)
    dis_union = {d: set().union(*[h.anc(t) for t in ts]) for d, ts in dis_terms.items()}
    gene_modes = {g: set().union(*[inh.get(d, set()) for d in ds]) for g, ds in g2d.items()}
    all_terms = sorted({t for ts in dis_terms.values() for t in ts})
    print(f"  {len(h.name)} HPO terms, {len(dis_terms)} OMIM diseases, {len(g2d)} genes", flush=True)

    lof = pd.read_csv(download(GNOMAD_LOF), sep="\t", compression="gzip", usecols=["gene", "oe_lof_upper"])
    loeuf = lof.dropna().groupby("gene").oe_lof_upper.min().to_dict()
    cv = clinvar_table()
    lofcv = cv[(cv.sig == "P") & cv.mc.str.contains("nonsense|frameshift", na=False)].gene.value_counts()
    lof_genes = set(lofcv[lofcv >= 5].index)

    # ---- panel: Mendelian genes with MANE exons; cases drawn from it
    mane_all = mane_exons(set(g2d))
    mane_all = mane_all[mane_all.chrom.isin([str(i) for i in range(1, 23)])]
    panel_ok = set(mane_all.gene)
    cases = pick_cases(cv, dis_terms, inh, g2d, panel_ok, h, rng)
    case_genes = {c["gene"] for c in cases}
    others = sorted(panel_ok - case_genes)
    panel = case_genes | set(rng.choice(others, size=N_PANEL - len(case_genes), replace=False))
    exons = mane_all[mane_all.gene.isin(panel)]
    print(f"  panel={len(panel)} genes, {len(exons)} MANE exons, cases={len(cases)}", flush=True)

    # ---- background HG002
    bg_f = CACHE / "d3_hg002_bg_annot.tsv"
    if bg_f.exists():
        bg = pd.read_csv(bg_f, sep="\t", dtype={"chrom": str})
    else:
        raw = hg002_variants(exons)
        print(f"  HG002 variants in exons±10bp: {len(raw)} -> VEP", flush=True)
        bg = vep_annotate(raw)
        bg.to_csv(bg_f, sep="\t", index=False)
    bg = bg[bg.gene.isin(panel)].copy()

    # ---- spiked variants
    spk = []
    for i, c in enumerate(cases):
        v = c["var"]
        z = "hom" if c["mode"] == "AR" and c["second"] is None else ("comphet" if c["second"] is not None else "het")
        spk.append(dict(case=i, chrom=v.chrom, pos=v.pos, ref=v.ref, alt=v.alt, zyg=z, source="spike",
                        clinvar=v.id, gene_panel=c["gene"]))
        if c["second"] is not None:
            s = c["second"]
            spk.append(dict(case=i, chrom=s.chrom, pos=s.pos, ref=s.ref, alt=s.alt, zyg="comphet",
                            source="spike", clinvar=s.id, gene_panel=c["gene"]))
    spk = vep_annotate(pd.DataFrame(spk))

    def add_scores(d):
        d = d.copy()
        d["fscore"] = d.gnomad_af.map(freq_score)
        ps = d.apply(path_score, axis=1)
        d["pscore"] = [p for p, _ in ps]
        d["pbasis"] = [b for _, b in ps]
        d["vscore"] = d.fscore * d.pscore
        return d

    bg = add_scores(bg)
    spk = add_scores(spk)
    bg_gene_v = gene_variant_scores(bg, gene_modes)

    # ---- run cases
    rows, details = [], []
    for i, c in enumerate(cases):
        query = noisy_profile(c["disease"], dis_terms, h, all_terms, rng)
        sv = spk[spk.case == i].copy()
        sv["gene"] = sv.gene.fillna(c["gene"])
        sv["genotype"] = sv.zyg
        sv.loc[sv.zyg == "comphet", "zyg"] = "het"
        var = pd.concat([bg[bg.gene != c["gene"]], bg[bg.gene == c["gene"]], sv])
        gv = dict(bg_gene_v)
        gv.update(gene_variant_scores(var[var.gene == c["gene"]], gene_modes))
        ph = {}
        for g in panel:
            ds = g2d.get(g, ())
            ph[g] = max([bma(query, dis_union[d], h, ic) for d in ds if d in dis_union] or [0.0])
        mx = max(ph.values()) or 1.0
        df = pd.DataFrame({"gene": sorted(panel)})
        df["variant"] = df.gene.map(gv).fillna(0.0)
        df["pheno"] = df.gene.map(ph) / mx
        df["combined"] = df.variant * df.pheno
        rk = {}
        for col in ("combined", "variant", "pheno"):
            # pessimistic tie handling: rank = number of genes scoring >= the true gene
            tv = float(df.loc[df.gene == c["gene"], col].iloc[0])
            rk[col] = int((df[col] >= tv).sum()) if tv > 0 else len(df)
        top = df.sort_values("combined", ascending=False).head(10)
        rows.append(dict(case=i, gene=c["gene"], disease=c["disease"], disease_name=dis_name.get(c["disease"]),
                         mode=c["mode"], variant_class=c["cls"], genotype=sv.genotype.iloc[0],
                         n_hpo=len(query), rank_combined=rk["combined"], rank_variant_only=rk["variant"],
                         rank_pheno_only=rk["pheno"], top3=";".join(top.gene.head(3))))
        details.append(dict(case=i, query=query, top=top, var=var, sv=sv, ph_rel=df.set_index("gene").pheno))
        print(f"  case {i:2d} {c['gene']:8s} {c['mode']} {c['cls']:8s} rank comb={rk['combined']:4d} "
              f"var={rk['variant']:4d} phen={rk['pheno']:4d}", flush=True)

    res = pd.DataFrame(rows)
    res.to_csv(od / "benchmark_case_ranks.csv", index=False)

    def recall(col, k):
        return float((res[col] <= k).mean())
    rec = {m: {f"top{k}": round(recall(f"rank_{m}", k), 3) for k in (1, 5, 10)}
           for m in ("combined", "variant_only", "pheno_only")}
    print(json.dumps(rec, indent=1), flush=True)

    # ---- figure
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    x = np.arange(3)
    for j, m in enumerate(rec):
        axes[0].bar(x + j * 0.27, [rec[m][f"top{k}"] for k in (1, 5, 10)], 0.27, label=m)
    axes[0].set_xticks(x + 0.27, ["Top-1", "Top-5", "Top-10"])
    axes[0].set_ylabel(f"Recall (n={len(res)} simulated probands)")
    axes[0].set_ylim(0, 1.05)
    axes[0].legend(loc="lower right")
    axes[0].set_title(f"Causal-gene recall, panel={len(panel)} genes, background=GIAB HG002")
    for m, col in (("combined", "rank_combined"), ("variant_only", "rank_variant_only"), ("pheno_only", "rank_pheno_only")):
        s = np.sort(res[col].values)
        axes[1].step(s, np.arange(1, len(s) + 1) / len(s), where="post", label=m)
    axes[1].set_xscale("log")
    axes[1].set_xlabel("rank of causal gene (log)")
    axes[1].set_ylabel("cumulative fraction of cases")
    axes[1].legend()
    fig.tight_layout()
    fig.savefig(od / "ablation_recall.png", dpi=150)
    plt.close(fig)

    # ---- client case report: first AR compound-het case if any, else case 0
    ci = next((r["case"] for r in rows if r["genotype"] == "comphet"), 0)
    d = details[ci]
    cards = []
    for rank, g in enumerate(d["top"].gene.head(5), 1):
        gvars = d["var"][d["var"].gene == g].sort_values("vscore", ascending=False).head(2)
        for r in gvars.itertuples():
            ev, pts, cls = acmg_card(r, loeuf, lof_genes, float(d["ph_rel"].get(g, 0)), rank)
            zg = r.genotype if isinstance(getattr(r, "genotype", None), str) else r.zyg
            cards.append(dict(rank=rank, gene=g, hgvsc=r.hgvsc, hgvsp=r.hgvsp, zygosity=zg,
                              consequence=r.consequence, gnomad_af=r.gnomad_af,
                              alphamissense=r.alphamissense, revel=r.revel, spliceai=r.spliceai,
                              variant_score=round(r.vscore, 3), pheno_rel=round(float(d["ph_rel"].get(g, 0)), 3),
                              source=r.source, acmg_points=pts, acmg_lite_class=cls,
                              evidence=[f"{a} ({p:+d}): {t}" for a, p, t in ev]))
    case_meta = rows[ci] | {"patient_hpo": [f"{t} {h.name.get(t, '')}" for t in d["query"]],
                            "disclaimer": "Research ACMG-lite; ClinVar labels not used in ranking; not for clinical use."}
    (od / "client_case_report.json").write_text(json.dumps({"case": case_meta, "evidence_cards": cards},
                                                           ensure_ascii=False, indent=2, default=str))
    pd.DataFrame([{k: (" | ".join(v) if k == "evidence" else v) for k, v in c.items()} for c in cards]).to_csv(
        od / "client_case_evidence_cards.csv", index=False)
    print(f"  client case = {rows[ci]['gene']} ({rows[ci]['disease_name']}), rank={rows[ci]['rank_combined']}", flush=True)

    n_bg = len(bg)
    n_decoy = int(sum(1 for g, x in bg_gene_v.items() if x >= 0.5))
    exome_decoy = n_decoy * 19000 / len(panel)
    n_rare = int((bg.fscore > 0.5).sum())
    write_summary(
        DEMO,
        title="D3 · 罕见病表型×变异联合可解释优先级（Emedgene XAI 开源平替：HPO 语义 + AI 变异分 + ACMG-lite 证据卡）",
        business_line="Illumina ③ Emedgene XAI 三级解读",
        client_sample=(f"模拟先证者 = 真实健康基因组 GIAB HG002 ({len(panel)} 个孟德尔基因外显子±10bp，{n_bg} 个真实变异，"
                       f"其中稀有 {n_rare} 个) + 1 个 ClinVar ≥2 星致病基因型 + 含噪 HPO 表型"),
        inputs="VCF (GRCh38) + 患者 HPO 术语 (+ 遗传模式由 HPO 注释推断)",
        pretrained_assets=["HPO 本体 + phenotype.hpoa / genes_to_phenotype (OMIM)", "Resnik IC 语义相似度",
                           "gnomAD AF (VEP colocated)", "gnomAD v2.1.1 LOEUF", "AlphaMissense / REVEL / CADD / SpliceAI",
                           "MANE Select v1.5 外显子", "GIAB HG002 NIST v4.2.1 真值背景基因组"],
        methods=["每例：从疾病 HPO 注释抽 3–6 条，50% 向上泛化 1–2 级（不精确表型），再加 3 条随机噪声术语（来自其它疾病）",
                 "AR 疾病：50% 复合杂合（同基因第 2 个 ClinVar P 变异），否则纯合；AD：杂合",
                 "变异分 = 频率分 (gnomAD AF 1e-4→1e-2 对数衰减) × 致病分 (LoF=1 / AlphaMissense / REVEL / CADD / SpliceAI)",
                 "基因分 = 遗传模式兼容的最佳基因型分（AR 单杂合惩罚 ×0.5）× 表型 BMA 相对分",
                 "排名采用悲观并列处理（与真基因同分者全部排在其前）；ClinVar 标签不进入任何打分",
                 "ACMG-lite：PVS1/PM2_Supporting/BA1/BS1/PP3/BP4/PP4/PM3-flag，Tavtigian 2020 点数制"],
        key_results=[
            f"{len(res)} 例模拟先证者（{(res['mode']=='AD').sum()} AD / {(res['mode']=='AR').sum()} AR；"
            f"{(res.variant_class=='missense').sum()} 错义 / {(res.variant_class=='LoF').sum()} LoF / {(res.variant_class=='splice').sum()} 剪接）",
            f"表型×变异联合：Top-1={rec['combined']['top1']:.0%}，Top-5={rec['combined']['top5']:.0%}，Top-10={rec['combined']['top10']:.0%}",
            f"消融-仅变异：Top-1={rec['variant_only']['top1']:.0%}，Top-10={rec['variant_only']['top10']:.0%}；"
            f"仅表型：Top-1={rec['pheno_only']['top1']:.0%}，Top-10={rec['pheno_only']['top10']:.0%}",
            f"联合中位排名={int(res.rank_combined.median())}（仅变异 {int(res.rank_variant_only.median())}，"
            f"仅表型 {int(res.rank_pheno_only.median())}）/ {len(panel)} 基因",
            f"背景诱饵：HG002 在 {len(panel)} 基因面板内仅 {n_rare} 个稀有变异、{n_decoy} 个基因变异分≥0.5，故本面板下仅变异分已很强；"
            f"按密度线性外推到 ~19k 基因全外显子组约 {exome_decoy:.0f} 个诱饵基因（估计），表型分的增益会显著放大",
            f"客户案例：{rows[ci]['gene']}（{rows[ci]['disease_name']}，{rows[ci]['genotype']}），联合排名第 {rows[ci]['rank_combined']}，"
            f"已生成 Top-5 基因可追溯 ACMG-lite 证据卡",
        ],
        validation={"recall": rec, "n_cases": len(res), "panel_genes": len(panel),
                    "background_variants": n_bg, "background_rare_variants": n_rare,
                    "background_decoy_genes_vscore_ge_0.5": n_decoy,
                    "median_rank": {"combined": float(res.rank_combined.median()),
                                    "variant_only": float(res.rank_variant_only.median()),
                                    "pheno_only": float(res.rank_pheno_only.median())}},
        deliverables=["benchmark_case_ranks.csv", "ablation_recall.png", "client_case_report.json",
                      "client_case_evidence_cards.csv"],
        limitations=[
            "模拟先证者：表型取自 HPO 注释本身（即使加了噪声/泛化），真实临床表型更稀疏且有误差；指标是乐观上界，需在真实已解病例上复核",
            f"基因面板 {len(panel)} 个（非全外显子组 ~19k）；全外显子组下背景候选更多，排名会变差",
            "背景基因组为健康 HG002（Ashkenazi），未覆盖结构变异/拷贝数/线粒体/X 连锁/重复扩增",
            "AlphaMissense/REVEL 可能见过 ClinVar 类数据，致病分对 ClinVar 抽取的 spike 变异存在潜在乐观偏差",
            "ACMG-lite 未实现 PS3/PS4/PM1/PP1/PS2 等需实验、病例或家系的证据，结论仅供研究",
        ],
        honesty=[
            ["HPO 语义相似度 + 预训练变异分的联合排序优于任一单信号（消融对比）", "rigorous"],
            ["Top-k 召回率绝对值（模拟表型、有限面板）", "hypothesis"],
            ["ACMG-lite 证据卡格式/可追溯性展示", "demo-only"],
        ],
    )
    print("[D3] done ->", od)


if __name__ == "__main__":
    main()
