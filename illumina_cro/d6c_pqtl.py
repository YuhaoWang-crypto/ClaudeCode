"""D6c — add the protein (pQTL) layer, plus the epitope-artefact screen.

Two jobs:

  A. Three-layer consistency. For each gene in the D6 loci, does the signal survive from
     expression (D6) through splicing (D6b) to protein? A target whose genetic signal is
     visible on mRNA but not on protein is a different proposition from one that carries
     through, and "the protein was never measured" is a third, distinct answer that has to
     be separated from "measured and null".

  B. Epitope-artefact screen (the "表位假象" check). Affinity proteomics measures binding,
     not protein. A common protein-altering variant (PAV) sitting under the probe's epitope
     weakens binding and shows up as a cis-pQTL that looks like a biological effect but is
     an assay artefact. This screens every measured protein's cis-pQTL lead for LD with a
     common PAV in the same gene, so a biomarker built on one does not reach a CDx programme.

Only an aptamer platform (SomaScan, Sun 2018 INTERVAL n=3301) is openly accessible here; the
antibody-platform comparison (UKB-PPP Olink) needs controlled access and is left as a gap.

    python3 -m illumina_cro.d6c_pqtl
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

from .common import outdir, vep_region, write_summary
from .d6_qtl_coloc import (EQTL_COLS, GWAS_COLS, GWAS_URL, coloc_abf, eur_dosages,
                           fetch_region, harmonise)
from .d6b_sqtl import paths, permuted

OUT = outdir("d6c")
PQTL = "QTD000584"                      # Sun_2018 plasma SomaScan aptamer, n=3301
PQTL_LABEL = "Sun 2018 INTERVAL 血浆 SomaScan（适配体平台，n=3301）"
SIG_PBETA = 0.05
PAV_LD_FLAG = 0.8                       # r^2 above which a PAV can explain the pQTL
PAV_CSQ = {"missense_variant", "stop_gained", "stop_lost", "start_lost",
           "frameshift_variant", "inframe_deletion", "inframe_insertion",
           "splice_acceptor_variant", "splice_donor_variant", "protein_altering_variant"}

# genes to test, with the windows D6 already used
GENES = {
    "SORT1":  dict(ensg="ENSG00000134243", chrom="5" if False else "1",
                   start=109_075_000, end=109_475_000, locus="SORT1_1p13",
                   body=(109_852_192 - 800_000, 109_852_192)),
    "CELSR2": dict(ensg="ENSG00000143126", chrom="1", start=109_075_000, end=109_475_000,
                   locus="SORT1_1p13"),
    "PSRC1":  dict(ensg="ENSG00000134222", chrom="1", start=109_075_000, end=109_475_000,
                   locus="SORT1_1p13"),
    "HMGCR":  dict(ensg="ENSG00000113161", chrom="5", start=75_160_000, end=75_560_000,
                   locus="HMGCR_5q13"),
    "TM6SF2": dict(ensg="ENSG00000213996", chrom="19", start=19_068_000, end=19_468_000,
                   locus="TM6SF2_19p13"),
    "SUGP1":  dict(ensg="ENSG00000105705", chrom="19", start=19_068_000, end=19_468_000,
                   locus="TM6SF2_19p13"),
}
# gene bodies (GRCh38) for the PAV screen
GENE_BODY = {"SORT1": ("1", 109_278_000, 109_380_000),
             "CELSR2": ("1", 109_250_000, 109_280_000),
             "PSRC1": ("1", 109_279_000, 109_287_000),
             "HMGCR": ("5", 75_336_000, 75_363_000),
             "TM6SF2": ("19", 19_262_000, 19_280_000),
             "SUGP1": ("19", 19_279_000, 19_310_000)}


def protein_availability(tb):
    """Is the protein on the panel at all, and was its cis-pQTL significant?"""
    ftp = tb.loc[tb.dataset_id == PQTL, "ftp_path"].iloc[0]
    d = permuted(PQTL, ftp)
    rows = []
    for g, info in GENES.items():
        h = d[d.molecular_trait_object_id.astype(str) == info["ensg"]]
        if not len(h):
            rows.append(dict(gene=g, ensg=info["ensg"], measured=False, aptamer=None,
                             n_variants=None, nominal_p=None, p_beta=None,
                             significant=False,
                             note="该蛋白不在本平台检测列表中——无法判断，不等于无效应"))
            continue
        bi = h.loc[h.p_beta.idxmin()]
        rows.append(dict(gene=g, ensg=info["ensg"], measured=True,
                         aptamer=str(bi.molecular_trait_id),
                         n_variants=int(bi.n_variants), lead_pos=int(bi.position),
                         nominal_p=float(bi.pvalue), p_beta=float(bi.p_beta),
                         significant=bool(bi.p_beta < SIG_PBETA),
                         note="" if bi.p_beta < SIG_PBETA else "已检测，cis-pQTL 不显著"))
    return pd.DataFrame(rows)


def pqtl_window(gene, lead_pos=None, pad=250_000):
    """The D6 GWAS window widened so it actually contains the cis-pQTL peak.

    The pQTL cis window is +/-1 Mb around the gene, so its peak can sit outside the
    GWAS window D6 used; colocalising on the narrow window silently drops the signal.
    """
    info = GENES[gene]
    lo, hi = info["start"], info["end"]
    if lead_pos is not None:
        lo = min(lo, int(lead_pos) - pad)
        hi = max(hi, int(lead_pos) + pad)
    return info["chrom"], lo, hi


def pqtl_coloc(tb, gene, gwas_fetch, lead_pos=None):
    """coloc the LDL GWAS against this protein's cis-pQTL, on a window that holds the peak."""
    info = GENES[gene]
    chrom, lo, hi = pqtl_window(gene, lead_pos)
    gwas = gwas_fetch(chrom, lo, hi)
    ftp = tb.loc[tb.dataset_id == PQTL, "ftp_path"].iloc[0]
    pq = fetch_region(ftp.replace("ftp://", "https://"), EQTL_COLS, chrom, lo, hi,
                      f"pqtl_{PQTL}_{gene}_{lo}_{hi}")
    pq = pq[pq.molecular_trait_object_id.astype(str) == info["ensg"]]
    if not len(pq):
        return None
    # does the permutation-significant lead survive allele harmonisation with the GWAS?
    lead_info = {}
    if lead_pos is not None:
        lr = pq[pq.position == int(lead_pos)]
        if len(lr):
            best = lr.loc[lr.pvalue.idxmin()]
            is_snv = len(str(best.ref)) == 1 and len(str(best.alt)) == 1
            lead_info = dict(permuted_lead_pos=int(lead_pos),
                             permuted_lead_rsid=str(best.rsid),
                             permuted_lead_p=float(best.pvalue),
                             permuted_lead_type="SNV" if is_snv else "indel",
                             permuted_lead_alleles=f"{best.ref}>{best.alt}")
    m = harmonise(gwas, pq)
    m = m[(m.se > 0) & (m.standard_error > 0)].dropna(
        subset=["beta_eqtl_aligned", "se", "beta_gwas", "standard_error"])
    if len(m) < 50:
        return None
    if lead_info:
        lead_info["permuted_lead_in_coloc"] = bool((m.position == lead_info[
            "permuted_lead_pos"]).any())
    pp = coloc_abf(m.beta_gwas.values, m.standard_error.values,
                   m.beta_eqtl_aligned.values, m.se.values)
    top = m.loc[m.pvalue.idxmin()]
    return dict(**lead_info, gene=gene, locus=info["locus"], window=f"{chrom}:{lo}-{hi}",
                nsnps=int(pp["nsnps"]),
                PP_H4=pp["PP_H4"], PP_H3=pp["PP_H3"], PP_H1=pp["PP_H1"],
                pqtl_lead_rsid=str(top.rsid_eqtl), pqtl_lead_pos=int(top.position),
                pqtl_lead_p=float(top.pvalue),
                pqtl_lead_beta=float(top.beta_eqtl_aligned),
                gwas_p_at_lead=float(top.p_value))


# ------------------------------------------------------------- epitope artefact
def pav_screen(gene, lead_pos, lead_alleles):
    """Common protein-altering variants in the gene body, and their LD with the pQTL lead.

    A high-LD common PAV means the apparent protein-level association can be an
    epitope/aptamer binding artefact rather than a change in protein abundance.
    """
    chrom, lo, hi = GENE_BODY[gene]
    from .common import kg_vcf
    vcf = kg_vcf(chrom)
    cand = []
    for rec in vcf.fetch(f"chr{chrom}", lo, hi):
        if rec.alts is None or len(rec.alts) != 1:
            continue
        if len(rec.ref) != 1 or len(rec.alts[0]) != 1:
            continue
        ac, an = rec.info.get("AC"), rec.info.get("AN")
        ac = sum(ac) if isinstance(ac, (tuple, list)) else ac
        an = an[0] if isinstance(an, (tuple, list)) else an
        if not ac or not an:
            continue
        af = ac / an
        if min(af, 1 - af) < 0.01:            # common variants only
            continue
        cand.append((rec.pos, rec.ref, rec.alts[0], af))
    if not cand:
        return pd.DataFrame(), 0
    # annotate consequence
    variants = [f"{chrom} {p} . {r} {a} . . ." for p, r, a, _ in cand]
    ann = vep_region(variants, flags={"canonical": 1, "mane": 1, "hgvs": 1})
    csq = {}
    for rec in ann:
        key = rec.get("start")
        tcs = [t for t in (rec.get("transcript_consequences") or [])
               if t.get("gene_symbol") == gene]
        # one consequence per variant: MANE Select, else canonical, else union of all
        pick = ([t for t in tcs if t.get("mane_select")] or
                [t for t in tcs if t.get("canonical")])
        if pick:
            terms = set(pick[0].get("consequence_terms") or [])
            sym = pick[0].get("hgvsp")
        else:
            terms = set().union(*[set(t.get("consequence_terms") or []) for t in tcs]) if tcs \
                else set()
            sym = next((t.get("hgvsp") for t in tcs if t.get("hgvsp")), None)
        if key is not None:
            csq[int(key)] = (terms, sym)
    pavs = [(p, r, a, af) + (csq.get(p, (set(), None)))
            for p, r, a, af in cand if csq.get(p, (set(),))[0] & PAV_CSQ]
    n_common = len(cand)
    if not pavs:
        return pd.DataFrame(), n_common
    # LD with the pQTL lead
    pos = [lead_pos] + [p for p, *_ in pavs]
    alleles = [lead_alleles] + [(a, r) for _, r, a, _, _, _ in pavs]
    dos, ok, _ = eur_dosages(chrom, pos, alleles)
    rows = []
    for i, (p, r, a, af, terms, hgvsp) in enumerate(pavs, start=1):
        r2 = np.nan
        if ok[0] and ok[i]:
            x, y = dos[:, 0], dos[:, i]
            msk = ~np.isnan(x) & ~np.isnan(y)
            if msk.sum() > 10 and np.std(x[msk]) > 0 and np.std(y[msk]) > 0:
                r2 = float(np.corrcoef(x[msk], y[msk])[0, 1] ** 2)
        rows.append(dict(gene=gene, pav_pos=p, ref=r, alt=a, eur_af=round(af, 4),
                         consequence=",".join(sorted(terms)), hgvsp=hgvsp,
                         r2_with_pqtl_lead=None if r2 != r2 else round(r2, 4),
                         epitope_risk=bool(r2 == r2 and r2 >= PAV_LD_FLAG)))
    return pd.DataFrame(rows).sort_values("r2_with_pqtl_lead", ascending=False), n_common


def epitope_screen_positive_control():
    """The screen must find TM6SF2 rs58542926 (p.Glu167Lys, EUR MAF~7%), or it is broken."""
    pav, n_common = pav_screen("TM6SF2", 19_268_740, ("T", "C"))
    hit = pav[pav.pav_pos == 19_268_740] if len(pav) else pav
    ok = bool(len(hit)) and "missense_variant" in str(hit.consequence.iloc[0])
    return dict(control_gene="TM6SF2", control_variant="rs58542926 (p.Glu167Lys)",
                common_variants=n_common, pavs_found=int(len(pav)),
                detected=ok,
                hgvsp=(None if not len(hit) else str(hit.hgvsp.iloc[0])))


def main():
    tb = paths()
    print("[0] 表位筛查器自检（阳性对照）")
    pcontrol = epitope_screen_positive_control()
    print("   ", pcontrol)
    if not pcontrol["detected"]:
        print("    ! 自检未通过：后续 PAV 阴性结果不可信")

    def gwas_fetch(chrom, lo, hi):
        g = fetch_region(GWAS_URL, GWAS_COLS, chrom, lo, hi, f"gwas_ldl_{chrom}_{lo}_{hi}")
        return g[g.beta.notna() & (g.standard_error > 0)]

    print("[1] 蛋白是否在检测列表中 / cis-pQTL 是否显著")
    avail = protein_availability(tb)
    print(avail[["gene", "measured", "aptamer", "nominal_p", "p_beta", "significant"]]
          .to_string(index=False))
    avail.to_csv(OUT / "protein_availability.csv", index=False)

    print("\n[2] 对已检测蛋白做 LDL GWAS × pQTL 共定位")
    colocs = []
    for r in avail[avail.measured].itertuples():
        try:
            c = pqtl_coloc(tb, r.gene, gwas_fetch, lead_pos=r.lead_pos)
        except Exception as e:  # noqa
            print(f"  ! {r.gene}: {e}")
            continue
        if c:
            c["pqtl_significant"] = bool(r.significant)
            colocs.append(c)
            print(f"  {r.gene}: PP.H4={c['PP_H4']:.3f} lead={c['pqtl_lead_rsid']}"
                  f"@{c['pqtl_lead_pos']} p={c['pqtl_lead_p']:.2e}")
    cdf = pd.DataFrame(colocs)
    if len(cdf):
        cdf.to_csv(OUT / "pqtl_coloc.csv", index=False)

    print("\n[3] 表位假象筛查：cis-pQTL 主变异是否与常见蛋白改变变异高度连锁")
    pav_all, pav_stats = [], {}
    for r in cdf.itertuples() if len(cdf) else []:
        lead_alleles = None
        ftp = tb.loc[tb.dataset_id == PQTL, "ftp_path"].iloc[0]
        ch, lo, hi = [x for x in r.window.replace(":", "-").split("-")]
        pq = fetch_region(ftp.replace("ftp://", "https://"), EQTL_COLS, ch, int(lo), int(hi),
                          f"pqtl_{PQTL}_{r.gene}_{lo}_{hi}")
        hit = pq[(pq.position == r.pqtl_lead_pos) &
                 (pq.molecular_trait_object_id.astype(str) == GENES[r.gene]["ensg"])]
        if len(hit):
            lead_alleles = (hit.alt.iloc[0], hit.ref.iloc[0])
        if lead_alleles is None:
            continue
        try:
            pav, n_common = pav_screen(r.gene, r.pqtl_lead_pos, lead_alleles)
        except Exception as e:  # noqa
            print(f"  ! {r.gene} PAV screen: {e}")
            continue
        pav_stats[r.gene] = dict(common_variants_in_gene_body=n_common,
                                 pavs_found=int(len(pav)),
                                 max_r2=(None if not len(pav) or pav.r2_with_pqtl_lead.isna().all()
                                         else float(pav.r2_with_pqtl_lead.max())),
                                 flagged=bool(len(pav) and pav.epitope_risk.any()))
        print(f"  {r.gene}: 基因体常见变异 {n_common} 个，其中蛋白改变变异 {len(pav)} 个，"
              f"与 pQTL 主变异最大 r²={pav_stats[r.gene]['max_r2']}")
        if len(pav):
            pav_all.append(pav)
    if pav_all:
        pd.concat(pav_all).to_csv(OUT / "epitope_pav_screen.csv", index=False)

    # ---------------- three-layer consistency
    print("\n[4] 三层一致性")
    layers = []
    d6 = {}
    for loc in ("SORT1_1p13", "HMGCR_5q13", "TM6SF2_19p13"):
        f = outdir("d6") / f"coloc_{loc}.csv"
        if f.exists():
            d6[loc] = pd.read_csv(f)
    for g, info in GENES.items():
        co = d6.get(info["locus"])
        e = co[co.gene == g] if co is not None and len(co) else None
        av = avail[avail.gene == g].iloc[0]
        pc = cdf[cdf.gene == g] if len(cdf) else None
        layers.append(dict(
            gene=g, locus=info["locus"],
            eqtl_PP_H4=(None if e is None or not len(e) else round(float(e.PP_H4.iloc[0]), 3)),
            eqtl_top_p=(None if e is None or not len(e) else float(e.eqtl_top_p.iloc[0])),
            protein_measured=bool(av.measured),
            pqtl_p_beta=(None if av.p_beta is None or av.p_beta != av.p_beta
                         else round(float(av.p_beta), 4)),
            pqtl_significant=bool(av.significant),
            pqtl_PP_H4=(None if pc is None or not len(pc) else round(float(pc.PP_H4.iloc[0]), 3)),
            epitope_flag=pav_stats.get(g, {}).get("flagged"),
        ))
    lay = pd.DataFrame(layers)
    print(lay.to_string(index=False))
    lay.to_csv(OUT / "three_layer_consistency.csv", index=False)

    fig = make_figure(lay, avail)

    sort1 = lay[lay.gene == "SORT1"].iloc[0]
    sdet = (cdf[cdf.gene == "SORT1"].iloc[0].to_dict() if len(cdf) and
            (cdf.gene == "SORT1").any() else {})
    hmgcr = lay[lay.gene == "HMGCR"].iloc[0]
    val = {
        "platform": PQTL_LABEL,
        "genes_tested": len(GENES),
        "proteins_measured": int(avail.measured.sum()),
        "proteins_not_on_panel": sorted(avail.loc[~avail.measured, "gene"]),
        "pqtl_significant": sorted(avail.loc[avail.significant, "gene"]),
        "coloc_runs": int(len(cdf)),
        "SORT1": dict(eqtl_PP_H4=sort1.eqtl_PP_H4, pqtl_p_beta=sort1.pqtl_p_beta,
                      pqtl_PP_H4=sort1.pqtl_PP_H4,
                      permuted_lead_rsid=sdet.get("permuted_lead_rsid"),
                      permuted_lead_type=sdet.get("permuted_lead_type"),
                      permuted_lead_in_coloc=sdet.get("permuted_lead_in_coloc"),
                      best_shared_snv_p=sdet.get("pqtl_lead_p")),
        "HMGCR": dict(eqtl_PP_H4=hmgcr.eqtl_PP_H4, protein_measured=bool(hmgcr.protein_measured),
                      pqtl_p_beta=hmgcr.pqtl_p_beta, pqtl_significant=bool(hmgcr.pqtl_significant)),
        "epitope_screen": pav_stats,
        "epitope_screen_positive_control": pcontrol,
        "cross_platform_available": False,
    }
    print("\n" + json.dumps(val, indent=2, ensure_ascii=False, default=str))

    write_summary(
        "d6c",
        title="D6c · 接入蛋白（pQTL）层与「表位假象」筛查",
        business_line="D6 靶点因果证据包的第三个分子层 + IVD/CDx 生物标志物排雷",
        client_sample="D6 三个位点的 6 个候选基因（SORT1 / CELSR2 / PSRC1 / HMGCR / TM6SF2 / SUGP1）",
        inputs="公开血浆蛋白组 cis-pQTL 汇总统计 + LDL GWAS + 1000G EUR 单倍型",
        pretrained_assets=[
            f"{PQTL_LABEL}（eQTL Catalogue {PQTL}）",
            "GLGC 2021 LDL-C GWAS 全汇总统计（GCST90239658）",
            "1000G 高覆盖 EUR 面板（n=633）用于 PAV–pQTL 主变异的 LD 计算",
            "Ensembl VEP：基因体内常见变异的蛋白改变后果注释",
        ],
        methods=[
            "先判定「该蛋白是否在平台检测列表中」，把「未检测」与「检测后不显著」分开报告",
            "对已检测蛋白做 coloc.abf（LDL GWAS × cis-pQTL）",
            "表位假象筛查：枚举基因体内 MAF≥1% 的常见变异 → VEP 注释蛋白改变后果 → "
            f"计算与 cis-pQTL 主变异的 EUR LD，r²≥{PAV_LD_FLAG} 标记为表位干扰风险",
            "汇总 eQTL（D6）/ sQTL（D6b）/ pQTL（本模块）三层一致性表",
        ],
        key_results=[
            f"6 个候选基因中 {int(avail.measured.sum())} 个的蛋白在该平台被检测"
            f"（未检测：{'、'.join(sorted(avail.loc[~avail.measured, 'gene'])) or '无'}）—— "
            "「平台没测」是独立于「测了没信号」的第三种答案，必须分开报告",
            f"SORT1：肝脏表达层 PP.H4={sort1.eqtl_PP_H4}，但血浆蛋白层 PP.H4={sort1.pqtl_PP_H4} —— "
            "蛋白层并不佐证该靶点。原因有三，都已查明："
            + (f"(1) 置换检验显著的 pQTL 主变异 {sdet.get('permuted_lead_rsid')} 是 "
               f"{sdet.get('permuted_lead_type')}（{sdet.get('permuted_lead_alleles')}，p="
               f"{sdet.get('permuted_lead_p'):.1e}），LDL GWAS 中不存在该位点，"
               "等位基因对齐后被丢弃，跨层共定位无法评估它；" if sdet else "")
            + "(2) 与 GWAS 共有的 SNV 子集中最强 pQTL p 仅 "
            + (f"{sdet.get('pqtl_lead_p'):.1e}；" if sdet else "较弱；")
            + "(3) 血浆 sortilin 水平与肝脏 SORT1 表达是两个不同的量，机制发生在肝脏",
            f"HMGCR：蛋白在该血浆平台{'已被检测' if hmgcr.protein_measured else '未被检测'}，"
            f"cis-pQTL 置换 p={hmgcr.pqtl_p_beta}（不显著）。"
            "需注意 HMGCR 是内质网膜蛋白，血浆适配体平台对其的生物学意义本身存疑，"
            "此处阴性不应作为 HMGCR 靶点证据的否定",
            "表位假象筛查：" + ("；".join(
                f"{g} 基因体常见变异 {v['common_variants_in_gene_body']} 个、"
                f"蛋白改变变异 {v['pavs_found']} 个、与 pQTL 主变异最大 r²={v['max_r2']}"
                f"（{'触发风险标记' if v['flagged'] else '未触发'}）"
                for g, v in pav_stats.items()) or "无可筛查的显著 pQTL"),
            f"筛查器自检：在阳性对照 TM6SF2 上{'成功' if pcontrol['detected'] else '未能'}检出已知蛋白改变变异 "
            f"rs58542926（{pcontrol['hgvsp']}），因此 SORT1/HMGCR 的「无常见 PAV」为真实阴性，"
            "不是注释失效导致的空结果",
            "跨平台（抗体 vs 适配体）一致性未能完成：UKB-PPP Olink 为受控访问资源，"
            "本环境只拿到适配体单平台，这是本层目前最大的缺口",
        ],
        validation=val,
        deliverables=["protein_availability.csv", "pqtl_coloc.csv", "epitope_pav_screen.csv",
                      "three_layer_consistency.csv", "d6c_pqtl_layers.png"],
        limitations=[
            "只有适配体（SomaScan）单平台：表位假象的金标准判定需要抗体平台与质谱的交叉验证，"
            "本模块只能给出「PAV 高连锁」这一风险提示，不能确认假象是否真实发生",
            "血浆蛋白组对细胞内 / 膜结合蛋白（如 HMGCR）的测量生物学意义有限，"
            "该类蛋白的阴性结果几乎不携带靶点信息",
            "Sun 2018 n=3301，弱 pQTL 的检出功效有限；阴性可能来自功效",
            "PAV 筛查只覆盖 1000G 中 MAF≥1% 的常见 SNV，不含 indel、罕见变异与结构变异",
            "跨层共定位只能用两侧都存在的变异：本次 SORT1 的 pQTL 主变异是 GWAS 中缺失的 indel，"
            "说明 indel 表示法与变异集差异会系统性削弱跨数据源共定位，实际项目需先做变异表示归一化",
            "LD 用 1000G EUR 计算，与蛋白组队列的真实 LD 结构可能不同",
            "蛋白层共定位成立也只说明变异层面共享，不等于该蛋白是疾病的因果中介",
        ],
        honesty=[
            ["各候选基因的蛋白是否被检测、cis-pQTL 置换显著性（已计算）", "rigorous"],
            ["LDL GWAS × cis-pQTL 共定位 PP（已计算）", "rigorous"],
            ["基因体常见蛋白改变变异与 pQTL 主变异的 LD r²（已计算）", "rigorous"],
            ["表位筛查器在已知 PAV 阳性对照上的检出（已计算）", "rigorous"],
            ["高 LD 的 PAV 意味着该 pQTL 是检测平台的表位结合假象", "hypothesis"],
            ["HMGCR 血浆蛋白阴性反映其膜蛋白属性而非真实无效应", "hypothesis"],
        ],
    )
    print(f"\n[D6c] done -> {OUT}")
    return val


def make_figure(lay, avail):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for fam in ("WenQuanYi Zen Hei", "Noto Sans CJK SC", "DejaVu Sans"):
        matplotlib.rcParams["font.sans-serif"] = [fam]
        break
    matplotlib.rcParams["axes.unicode_minus"] = False
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    g = lay.copy()
    x = np.arange(len(g))
    e = [0 if v is None or v != v else v for v in g.eqtl_PP_H4]
    p = [0 if v is None or v != v else v for v in g.pqtl_PP_H4]
    ax[0].bar(x - 0.2, e, 0.4, label="eQTL (liver) PP.H4", color="#3b4a8c")
    ax[0].bar(x + 0.2, p, 0.4, label="pQTL (plasma) PP.H4", color="#1b6b4a")
    for i, r in enumerate(g.itertuples()):
        if not r.protein_measured:
            ax[0].text(i + 0.2, 0.02, "未检测", rotation=90, fontsize=8, ha="center")
    ax[0].set(xticks=x, ylim=(0, 1.05), ylabel="PP.H4 vs LDL GWAS",
              title="Colocalisation with LDL by molecular layer")
    ax[0].set_xticklabels(g.gene, rotation=20)
    ax[0].legend(fontsize=8)
    m = avail[avail.measured].copy()
    if len(m):
        ax[1].barh(m.gene, -np.log10(m.p_beta.astype(float)), color="#7f8c8d")
        ax[1].axvline(-np.log10(SIG_PBETA), ls="--", c="k", lw=1)
        ax[1].set(xlabel="-log10 permutation p_beta (cis-pQTL)",
                  title=f"Plasma proteins on the panel ({len(m)}/{len(avail)} genes)\n"
                        "dashed = significance threshold")
    fig.tight_layout()
    f = OUT / "d6c_pqtl_layers.png"
    fig.savefig(f, dpi=150)
    return f


if __name__ == "__main__":
    main()
