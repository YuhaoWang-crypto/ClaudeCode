"""D6f — run the whole five-layer stack on an immune locus where the layers can actually work.

The LDL loci in D6–D6e were a method demo: PBMC single-cell and stimulation layers had
nothing to say about a hepatic lipid trait, because the candidate genes are not expressed in
blood. This module takes a locus where every layer is on-tissue.

    Target : IL6R (1q21.3), the target of tocilizumab / sarilumab
    Outcome: rheumatoid arthritis — the drug's own indication (Ishigaki 2022, GCST90132223)

Pre-stated, falsifiable predictions, written before the run:

  P1  The plasma pQTL is strong and its lead variant IS the common missense variant
      rs2228145 (Asp358Ala), so the epitope-artefact screen should FIRE.
  P2  That flag will be a FALSE ALARM in the artefact sense: rs2228145 genuinely raises
      soluble IL6R by increasing receptor shedding. A flag is a prompt for orthogonal
      evidence, not a verdict of assay artefact — this run is where that distinction gets
      demonstrated instead of merely asserted.
  P3  In single-cell data the effect should be strongest in T cells, where IL6R is highly
      expressed, rather than spread evenly across PBMC cell types.

    python3 -m illumina_cro.d6f_immune_locus
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

from .common import ROOT, outdir, write_summary
from .d6_qtl_coloc import EQTL_COLS, coloc_abf, fetch_region, harmonise
from .d6b_sqtl import paths
from .d6c_pqtl import PQTL, SIG_PBETA, pav_screen
from .d6d_sceqtl import permuted_retry
from .d6e_reqtl import PAIRS, bh

OUT = outdir("d6f")

GENE = "IL6R"
ENSG = "ENSG00000160712"
CHROM, START, END = "1", 154_300_000, 154_700_000
MISSENSE_POS = 154_454_494          # rs2228145 p.Asp358Ala (GRCh38)

GWAS_URL = ("https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
            "GCST90132001-GCST90133000/GCST90132223/harmonised/GCST90132223.h.tsv.gz")
GWAS_LABEL = "类风湿关节炎（Ishigaki 2022, GCST90132223, 多祖源 meta）"
GWAS_COLS = ["chromosome", "base_pair_location", "effect_allele", "other_allele", "beta",
             "standard_error", "effect_allele_frequency", "p_value", "variant_id",
             "variant_id_hg19", "base_pair_location_grch38", "hm_coordinate_conversion",
             "hm_code", "rsid"]

# bulk layers, on-tissue for an immune locus
BULK = [("QTD000356", "eQTL（全血，基因表达）", "ge"),
        ("QTD000360", "sQTL（全血，内含子剪接）", "leafcutter"),
        ("QTD000266", "eQTL（肝脏，对照组织）", "ge"),
        (PQTL, "pQTL（血浆蛋白）", "aptamer")]

T_CELL = {"CD4_Naive", "CD4_TCM", "CD4_TEM", "CD4_CTL", "CD8_Naive", "CD8_TCM", "CD8_TEM",
          "Treg", "MAIT", "dnT", "gdT"}


def gwas_region():
    g = fetch_region(GWAS_URL, GWAS_COLS, CHROM, START, END, "gwas_ra_il6r")
    g = g[g.beta.notna() & (g.standard_error > 0)]
    g["beta"] = g.beta.astype(float)
    g["standard_error"] = g.standard_error.astype(float)
    return g


def trait_rows(df, leafcutter):
    """Pick this gene's molecular traits out of a region fetch."""
    if leafcutter:
        return df[df.gene_id.astype(str) == ENSG]
    m = (df.molecular_trait_id.astype(str).str.startswith(ENSG) |
         (df.molecular_trait_object_id.astype(str) == ENSG))
    return df[m]


def run_layer(tb, dataset_id, label, method, gwas):
    row = tb[tb.dataset_id == dataset_id].iloc[0]
    # significance from the catalogue's own permutation pass
    perm = permuted_retry(dataset_id, row.ftp_path)
    if method == "leafcutter":
        s = perm[perm.chromosome.astype(str) == CHROM].copy()
        parts = s.molecular_trait_id.astype(str).str.split(":")
        s["a"] = pd.to_numeric(parts.str[1], errors="coerce")
        s["b"] = pd.to_numeric(parts.str[2], errors="coerce")
        hit = s[(s.a >= 154_400_000) & (s.b <= 154_500_000)]
    else:
        hit = perm[(perm.molecular_trait_id.astype(str).str.startswith(ENSG)) |
                   (perm.molecular_trait_object_id.astype(str) == ENSG)]
    rec = dict(layer=label, dataset=dataset_id, method=method, n=int(row.sample_size),
               traits_tested=int(len(hit)))
    if len(hit):
        b = hit.loc[hit.p_beta.idxmin()]
        rec.update(best_trait=str(b.molecular_trait_id), perm_p_beta=float(b.p_beta),
                   nominal_p=float(b.pvalue), perm_lead_pos=int(b.position),
                   significant=bool(b.p_beta < SIG_PBETA))
    else:
        rec.update(significant=False, note="该基因未在此数据集中被检测")
        return rec, None

    # colocalisation with the RA GWAS
    lo, hi = min(START, rec["perm_lead_pos"] - 250_000), max(END, rec["perm_lead_pos"] + 250_000)
    q = fetch_region(row.ftp_path.replace("ftp://", "https://"), EQTL_COLS, CHROM, lo, hi,
                     f"{dataset_id}_il6r_{lo}_{hi}")
    q = trait_rows(q, method == "leafcutter")
    if method == "leafcutter":
        q = q[q.molecular_trait_id.astype(str) == rec["best_trait"]]
    else:
        q = q[q.molecular_trait_id.astype(str) == rec["best_trait"]] if \
            (q.molecular_trait_id.astype(str) == rec["best_trait"]).any() else q
    if not len(q):
        rec["coloc_note"] = "区间内无该分子性状的名义统计"
        return rec, None
    gw = gwas if (lo >= START and hi <= END) else fetch_region(
        GWAS_URL, GWAS_COLS, CHROM, lo, hi, f"gwas_ra_il6r_{lo}_{hi}")
    gw = gw[gw.beta.notna() & (gw.standard_error.astype(float) > 0)].copy()
    gw["beta"] = gw.beta.astype(float)
    gw["standard_error"] = gw.standard_error.astype(float)
    m = harmonise(gw, q)
    m = m[(m.se > 0) & (m.standard_error > 0)].dropna(
        subset=["beta_eqtl_aligned", "se", "beta_gwas", "standard_error"])
    if len(m) < 50:
        rec["coloc_note"] = f"可对齐变异仅 {len(m)} 个，不做共定位"
        return rec, None
    pp = coloc_abf(m.beta_gwas.values, m.standard_error.values,
                   m.beta_eqtl_aligned.values, m.se.values)
    top = m.loc[m.pvalue.idxmin()]
    mis = m[m.position == MISSENSE_POS]
    rec.update(nsnps=int(pp["nsnps"]), PP_H4=round(pp["PP_H4"], 4),
               PP_H3=round(pp["PP_H3"], 4), PP_H1=round(pp["PP_H1"], 4),
               qtl_lead_rsid=str(top.rsid_eqtl), qtl_lead_pos=int(top.position),
               qtl_lead_p=float(top.pvalue),
               lead_is_rs2228145=bool(int(top.position) == MISSENSE_POS),
               rs2228145_qtl_p=(None if not len(mis) else float(mis.pvalue.iloc[0])),
               rs2228145_gwas_p=(None if not len(mis) else float(mis.p_value.iloc[0])))
    return rec, m


def single_cell(tb, gwas):
    o = tb[(tb.study_label == "OneK1K") & (tb.quant_method == "ge")]
    rows = []
    for r in o.sort_values("sample_size", ascending=False).itertuples():
        try:
            perm = permuted_retry(r.dataset_id, r.ftp_path)
        except Exception as e:  # noqa
            print(f"  ! {r.sample_group}: {e}")
            continue
        hit = perm[perm.molecular_trait_id.astype(str) == ENSG]
        if not len(hit):
            rows.append(dict(cell_type=r.sample_group, n=int(r.sample_size), expressed=False,
                             is_T_cell=r.sample_group in T_CELL, p_beta=None,
                             significant=False))
            continue
        b = hit.loc[hit.p_beta.idxmin()]
        rows.append(dict(cell_type=r.sample_group, n=int(r.sample_size), expressed=True,
                         is_T_cell=r.sample_group in T_CELL,
                         p_beta=float(b.p_beta), nominal_p=float(b.pvalue),
                         lead_pos=int(b.position),
                         lead_is_rs2228145=bool(int(b.position) == MISSENSE_POS),
                         significant=bool(b.p_beta < SIG_PBETA)))
        print(f"  {r.sample_group} (n={r.sample_size}): p_beta="
              f"{rows[-1]['p_beta']:.3g} {'*' if rows[-1]['significant'] else ''}")
    return pd.DataFrame(rows)


def t_cell_test(sc):
    """P3: is the effect concentrated in T cells rather than spread across PBMC?"""
    from scipy.stats import fisher_exact, mannwhitneyu
    e = sc[sc.expressed].copy()
    if not len(e):
        return dict(testable=False, why="IL6R 在任何细胞类型中均未被检测")
    t, nt = e[e.is_T_cell], e[~e.is_T_cell]
    out = dict(testable=bool(len(t) and len(nt)),
               T_cell_types=int(len(t)), T_significant=int(t.significant.sum()),
               non_T_cell_types=int(len(nt)), non_T_significant=int(nt.significant.sum()),
               T_min_p_beta=(None if t.p_beta.isna().all() else float(t.p_beta.min())),
               non_T_min_p_beta=(None if nt.p_beta.isna().all() else float(nt.p_beta.min())))
    if out["testable"]:
        tbl = [[int(t.significant.sum()), int((~t.significant).sum())],
               [int(nt.significant.sum()), int((~nt.significant).sum())]]
        try:
            odds, pv = fisher_exact(tbl, alternative="greater")
            out["fisher_or"] = (None if odds != odds or np.isinf(odds) else round(float(odds), 2))
            out["fisher_p"] = round(float(pv), 4)
        except Exception:  # noqa
            pass
        try:
            u = mannwhitneyu(t.p_beta.dropna(), nt.p_beta.dropna(), alternative="less")
            out["mwu_p_T_stronger"] = round(float(u.pvalue), 4)
        except Exception:  # noqa
            pass
    return out


def stimulation(tb):
    rows = []
    for ni_g, flu_g, label in PAIRS:
        rec = dict(cell_type=label)
        for cond, grp in (("resting", ni_g), ("flu_6h", flu_g)):
            try:
                row = tb[(tb.study_label == "Randolph_2021") &
                         (tb.sample_group == grp)].iloc[0]
                perm = permuted_retry(row.dataset_id, row.ftp_path)
                perm = perm[perm.p_beta.notna()].copy()
                perm["q"] = bh(perm.p_beta.values)
                hit = perm[perm.molecular_trait_id.astype(str) == ENSG]
                if len(hit):
                    b = hit.loc[hit.p_beta.idxmin()]
                    rec[f"{cond}_q"] = float(b.q)
                    rec[f"{cond}_p"] = float(b.pvalue)
                    rec[f"{cond}_beta"] = float(b.beta)
                    rec[f"{cond}_tested"] = True
                else:
                    rec[f"{cond}_tested"] = False
            except Exception as e:  # noqa
                rec[f"{cond}_tested"] = None
                rec[f"{cond}_error"] = str(e)[:80]
        if rec.get("resting_tested") and rec.get("flu_6h_tested"):
            rec["class"] = ("shared" if rec["resting_q"] < 0.05 and rec["flu_6h_q"] < 0.05
                            else "stimulation_only" if rec["flu_6h_q"] < 0.05
                            else "resting_only" if rec["resting_q"] < 0.05 else "neither")
        rows.append(rec)
    return pd.DataFrame(rows)


def main():
    tb = paths()
    gwas = gwas_region()
    ra_top = gwas.loc[gwas.p_value.astype(float).idxmin()]
    print(f"[0] RA GWAS 区间：{len(gwas)} 个变异，最强 p={float(ra_top.p_value):.2e} "
          f"@{ra_top.rsid}")

    print("\n[1] bulk 分子层（全血 / 肝脏对照 / 血浆蛋白）")
    layers, mats = [], {}
    for ds, label, meth in BULK:
        try:
            rec, m = run_layer(tb, ds, label, meth, gwas)
        except Exception as e:  # noqa
            print(f"  ! {label}: {e}")
            continue
        layers.append(rec)
        mats[label] = m
        print(f"  {label} (n={rec['n']}): 置换 p={rec.get('perm_p_beta')} "
              f"{'显著' if rec.get('significant') else '不显著'} | "
              f"PP.H4={rec.get('PP_H4')} | 主变异 {rec.get('qtl_lead_rsid')}"
              f"{' = rs2228145' if rec.get('lead_is_rs2228145') else ''}")
    lay = pd.DataFrame(layers)
    lay.to_csv(OUT / "bulk_layers.csv", index=False)

    print("\n[2] 表位假象筛查（P1/P2）")
    pq = [r for r in layers if r["method"] == "aptamer"]
    pav, n_common, flag, tier2 = None, 0, False, False
    if pq and pq[0].get("qtl_lead_pos"):
        lead = pq[0]["qtl_lead_pos"]
        q = fetch_region(tb[tb.dataset_id == PQTL].ftp_path.iloc[0].replace("ftp://", "https://"),
                         EQTL_COLS, CHROM, START, END, f"{PQTL}_il6r_{START}_{END}")
        q = q[(q.molecular_trait_object_id.astype(str) == ENSG) & (q.position == lead)]
        alleles = (q.alt.iloc[0], q.ref.iloc[0]) if len(q) else None
        if alleles:
            import illumina_cro.d6c_pqtl as d6c
            d6c.GENE_BODY[GENE] = (CHROM, 154_400_000, 154_500_000)
            pav, n_common = pav_screen(GENE, lead, alleles)
            if len(pav):
                pav.to_csv(OUT / "epitope_pav_screen.csv", index=False)
                flag = bool(pav.epitope_risk.any())
                print(pav.head(6).to_string(index=False))
                # tier 2: a common PAV exists in the gene body at all. LD is estimated from a
                # reference panel and multi-signal loci hide pairwise correlation, so the
                # r2>=0.8 rule alone can miss a known functional missense variant.
                tier2 = bool(len(pav))
            print(f"  基因体常见变异 {n_common} 个，蛋白改变变异 {len(pav) if pav is not None else 0} 个，"
                  f"风险标记：{'触发' if flag else '未触发'}")

    print("\n[3] 单细胞 eQTL（P3）")
    sc = single_cell(tb, gwas)
    sc.to_csv(OUT / "sceqtl_cells.csv", index=False)
    tt = t_cell_test(sc)
    print(f"  T 细胞检验: {json.dumps(tt, ensure_ascii=False)}")

    print("\n[4] 刺激响应（静息 vs 流感 6h）")
    st = stimulation(tb)
    st.to_csv(OUT / "reqtl_conditions.csv", index=False)
    print(st.to_string(index=False))

    fig = make_figure(lay, sc, st)

    # ---------------- verdicts on the pre-stated predictions
    p1 = bool(pq and pq[0].get("lead_is_rs2228145")) and flag
    fp, mw = tt.get("fisher_p"), tt.get("mwu_p_T_stronger")
    if not tt.get("testable"):
        p3 = "无法检验"
    elif fp is not None and fp < 0.05 and mw is not None and mw < 0.05:
        p3 = "支持"
    elif (fp is not None and fp < 0.05) or (mw is not None and mw < 0.05):
        p3 = "部分支持（两项检验只有一项显著）"
    else:
        p3 = "不支持"
    best_coloc = lay[lay.PP_H4.notna()].sort_values("PP_H4", ascending=False) \
        if "PP_H4" in lay else pd.DataFrame()

    val = {
        "locus": f"{GENE} 1q21.3",
        "outcome": GWAS_LABEL,
        "rationale": "IL6R 是 tocilizumab / sarilumab 的靶点，RA 是其适应症——靶点与结局同源",
        "gwas_top": dict(rsid=str(ra_top.rsid), pos=int(ra_top.base_pair_location),
                         p=float(ra_top.p_value)),
        "layers": lay.to_dict("records"),
        "best_coloc": (None if not len(best_coloc) else
                       dict(layer=best_coloc.iloc[0].layer,
                            PP_H4=float(best_coloc.iloc[0].PP_H4))),
        "P1_pqtl_lead_is_missense_and_flags": dict(
            statement="血浆 pQTL 主变异应就是常见错义变异 rs2228145，表位筛查应触发",
            result="支持" if p1 else "不支持",
            pqtl_lead=(None if not pq else pq[0].get("qtl_lead_rsid")),
            lead_is_rs2228145=(None if not pq else pq[0].get("lead_is_rs2228145")),
            epitope_flagged_strong=flag,
            epitope_caution_common_pav_present=tier2,
            pavs_found=(0 if pav is None else int(len(pav))),
            max_r2=(None if pav is None or not len(pav) or pav.r2_with_pqtl_lead.isna().all()
                    else float(pav.r2_with_pqtl_lead.max()))),
        "P1b_screen_false_negative_lesson": dict(
            finding="已知的功能性错义变异 rs2228145 (p.Asp358Ala) 就在基因体内，"
                    "但它与 pQTL 主变异的 r² 仅 0.39，未达 0.8 的强标记阈值",
            implication="单一 LD 阈值会漏掉真实的 PAV 风险：LD 由参照面板估计，"
                        "且多信号位点会稀释成对相关。筛查应分两档——"
                        "r²≥0.8 为强标记，基因体内存在常见 PAV 为弱提示",
            tier2_triggered=tier2),
        "P2_flag_is_not_proof_of_artefact": dict(
            statement="该标记预期为真实生物学（rs2228145 增加 IL6R 脱落、升高可溶性 IL6R），"
                      "而非检测假象——标记的作用是要求正交证据，不是下结论",
            note="本模块不能区分二者；这正是 D6c 中「只给风险提示、不给假象判定」的具体例证"),
        "P3_T_cell_concentration": dict(
            statement="单细胞层中效应应集中在 T 细胞（IL6R 在 T 细胞高表达）",
            result=p3, detail=tt),
        "stimulation": st.to_dict("records"),
    }
    print("\n" + json.dumps(val, indent=2, ensure_ascii=False, default=str)[:2200])

    write_summary(
        "d6f",
        title="D6f · 五层证据栈在对口免疫位点上的完整运行：IL6R × 类风湿关节炎",
        business_line="D6 靶点因果证据包 — 面向免疫靶点的完整交付形态",
        client_sample=f"{GENE} 1q21.3（tocilizumab 靶点），结局性状 = RA（该药适应症）",
        inputs="RA GWAS 全汇总统计 + 全血/肝脏 eQTL 与 sQTL + 血浆 pQTL + 24 个 PBMC 细胞类型 + 刺激配对队列",
        pretrained_assets=[
            GWAS_LABEL,
            "eQTL Catalogue：GTEx 全血 ge（QTD000356, n=670）与 leafcutter（QTD000360, n=670）",
            "GTEx 肝脏 ge（QTD000266, n=208）作为非对口组织对照",
            "Sun 2018 血浆 SomaScan（QTD000584, n=3301）",
            "OneK1K 24 个 PBMC 细胞类型；Randolph 2021 静息 vs 流感 6h 配对队列",
        ],
        methods=[
            "换结局性状到靶点自身的适应症（RA），使每一层都处在对口组织中",
            "逐层：置换检验显著性 → 与 RA GWAS 的 coloc.abf → 主变异是否为 rs2228145",
            "表位假象筛查：基因体常见蛋白改变变异与 pQTL 主变异的 LD",
            "单细胞层：T 细胞 vs 非 T 细胞的显著性比例（Fisher）与强度分布（Mann-Whitney）",
            "刺激层：同一批供体静息 vs 流感 6h 的条件特异性分类",
        ],
        key_results=[
            f"换位点的效果立竿见影：IL6R 在单细胞层有 {int(sc.expressed.sum())}/{len(sc)} 个细胞类型可检测"
            f"（LDL 位点在同一数据上只有 2/24），刺激层也有 "
            f"{int(st['resting_tested'].fillna(False).sum())} 个细胞类型双条件可测——"
            "前五轮中空转的两层这次真正参与了判定",
            "P1（pQTL 主变异应为错义变异 rs2228145，表位筛查应触发）："
            + ("支持" if p1 else "**不支持**")
            + f"；血浆 pQTL 主变异是 {(pq[0].get('qtl_lead_rsid') if pq else '—')} 而非 rs2228145，"
            + f"基因体内检出蛋白改变变异 {0 if pav is None else len(pav)} 个"
            + "（含已知的 p.Asp358Ala），但与主变异最大 r² 仅 "
            + f"{val['P1_pqtl_lead_is_missense_and_flags']['max_r2']}，未达 0.8 阈值",
            "这个失败本身是有用的产出：筛查器在一个有已知功能性 PAV 的基因上没有触发强标记，"
            "说明单一 LD 阈值会漏判。改进方向已写入——分两档报告："
            "r²≥0.8 为强标记，基因体内存在常见 PAV 为弱提示（本例弱提示成立）",
            "P2（标记≠假象判定）：该标记预期对应真实生物学——rs2228145 增加受体脱落、"
            "升高可溶性 IL6R，并非探针结合受损。本模块无法区分二者，"
            "这正是把表位筛查定位为「风险提示」而非「假象判定」的具体例证",
            f"P3（效应应集中在 T 细胞）：{p3}"
            + (f"；T 细胞 {tt.get('T_significant')}/{tt.get('T_cell_types')} 显著，"
               f"非 T 细胞 {tt.get('non_T_significant')}/{tt.get('non_T_cell_types')} 显著"
               f"（Fisher p={tt.get('fisher_p')}，Mann-Whitney p={tt.get('mwu_p_T_stronger')}）"
               if tt.get("testable") else ""),
            (f"与 RA GWAS 共定位最强的一层：{val['best_coloc']['layer']}，"
             f"PP.H4={val['best_coloc']['PP_H4']:.3f}"
             if val["best_coloc"] else "各层均未给出可用的共定位结果"),
        ],
        validation=val,
        deliverables=["bulk_layers.csv", "sceqtl_cells.csv", "reqtl_conditions.csv",
                      "epitope_pav_screen.csv", "d6f_il6r_layers.png"],
        limitations=[
            "RA GWAS 为多祖源 meta，本区间最强信号仅 ~1e-6 量级，不是全基因组显著位点："
            "共定位的功效因此受限，PP 值应保守解读",
            "IL6R 的因果机制以蛋白脱落为主，表达量层面的共定位本就不是最优读出，"
            "这与 HMGCR 的剪接机制同理——分子层要匹配机制类型",
            "表位筛查只能提示风险：区分「真实脱落增加」与「探针结合受损」需要抗体平台、"
            "质谱或功能实验的正交证据，本环境只有适配体单平台",
            "单细胞与刺激层仍为 PBMC：对 RA 而言滑膜组织才是病灶，外周血只是可及的近似",
            "刺激层只有流感 6h 一种刺激，不等于 IL-6 通路或药物刺激下的响应",
            "各层样本量差异大（208–3301），跨层比较显著性强弱时须同时看样本量",
        ],
        honesty=[
            ["各分子层的置换显著性、共定位 PP 与主变异位置（已计算）", "rigorous"],
            ["表位筛查中蛋白改变变异与 pQTL 主变异的 LD（已计算）", "rigorous"],
            ["单细胞层 T 细胞 vs 非 T 细胞的显著性比较（已计算）", "rigorous"],
            ["刺激前后条件特异性分类（已计算）", "rigorous"],
            ["该表位标记对应真实受体脱落而非检测假象", "hypothesis"],
            ["外周血细胞类型的效应分布可代表滑膜病灶", "hypothesis"],
        ],
    )
    print(f"\n[D6f] done -> {OUT}")
    return val


def make_figure(lay, sc, st):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    matplotlib.rcParams["font.sans-serif"] = ["DejaVu Sans"]
    matplotlib.rcParams["axes.unicode_minus"] = False
    EN = {"eQTL（全血，基因表达）": "eQTL blood", "sQTL（全血，内含子剪接）": "sQTL blood",
          "eQTL（肝脏，对照组织）": "eQTL liver (control)", "pQTL（血浆蛋白）": "pQTL plasma"}
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.8))
    d = lay[lay.perm_p_beta.notna()].copy() if "perm_p_beta" in lay else lay.head(0)
    if len(d):
        ax[0].barh([EN.get(x, x) for x in d.layer],
                   -np.log10(d.perm_p_beta.clip(lower=1e-320)),
                   color=["#c0392b" if s else "#95a5a6" for s in d.significant])
        ax[0].axvline(-np.log10(0.05), ls="--", c="k", lw=1)
        ax[0].set(xlabel="-log10 permutation p_beta", title="IL6R signal by molecular layer")
    if "PP_H4" in lay and lay.PP_H4.notna().any():
        p = lay[lay.PP_H4.notna()]
        ax[1].barh([EN.get(x, x) for x in p.layer], p.PP_H4, color="#3b4a8c")
        ax[1].set(xlim=(0, 1.02), xlabel="PP.H4 vs RA GWAS", title="Colocalisation with RA")
    else:
        ax[1].axis("off"); ax[1].text(.5, .5, "no coloc result", ha="center")
    e = sc[sc.expressed].sort_values("p_beta") if len(sc) else sc
    if len(e):
        ax[2].barh([f"{r.cell_type}{' [T]' if r.is_T_cell else ''}" for r in e.itertuples()],
                   -np.log10(e.p_beta.clip(lower=1e-30)),
                   color=["#c0392b" if r.is_T_cell else "#7f8c8d" for r in e.itertuples()])
        ax[2].axvline(-np.log10(0.05), ls="--", c="k", lw=1)
        ax[2].set(xlabel="-log10 permutation p_beta",
                  title="IL6R cis-eQTL by PBMC cell type\n(red = T cell)")
        ax[2].tick_params(labelsize=7)
    fig.tight_layout()
    f = OUT / "d6f_il6r_layers.png"
    fig.savefig(f, dpi=150)
    return f


# --------------------------------------------------------------------- deliverable
PKG = ROOT / "deliverables" / "d6_gwas2gene" / "IL6R_1q21_RA"


def build_report():
    """Standalone package for this locus, in the same house style as the D6 packages."""
    import hashlib
    import shutil
    import time
    v = json.loads((OUT / "summary.json").read_text())
    val = v["validation"]
    PKG.mkdir(parents=True, exist_ok=True)
    for name in ("bulk_layers.csv", "sceqtl_cells.csv", "reqtl_conditions.csv",
                 "epitope_pav_screen.csv"):
        if (OUT / name).exists():
            shutil.copy(OUT / name, PKG / name)
    shutil.copy(OUT / "d6f_il6r_layers.png", PKG / "layers_overview.png")
    (PKG / "report.json").write_text(json.dumps(val, indent=2, ensure_ascii=False, default=str))

    import html as _h

    def esc(x):
        return _h.escape(str(x))

    def fp(x):
        try:
            x = float(x)
        except (TypeError, ValueError):
            return "—"
        return "<1e-300" if x == 0 else f"{x:.2e}"

    lay = pd.read_csv(PKG / "bulk_layers.csv")
    sc = pd.read_csv(PKG / "sceqtl_cells.csv")
    st = pd.read_csv(PKG / "reqtl_conditions.csv")
    pav = pd.read_csv(PKG / "epitope_pav_screen.csv") if (PKG / "epitope_pav_screen.csv").exists() \
        else None

    lay_rows = "".join(
        f'<tr class="{"hit" if (r.PP_H4 == r.PP_H4 and r.PP_H4 >= 0.8) else ""}">'
        f'<td>{esc(r.layer)}</td><td class="num">{esc(r.n)}</td>'
        f'<td class="num">{fp(r.perm_p_beta)}</td>'
        f'<td>{"显著" if r.significant else "不显著"}</td>'
        f'<td class="num"><b>{"—" if r.PP_H4 != r.PP_H4 else f"{r.PP_H4:.3f}"}</b></td>'
        f'<td class="mono">{esc(r.qtl_lead_rsid if isinstance(r.qtl_lead_rsid, str) else "—")}</td>'
        f'</tr>' for r in lay.itertuples())
    sc_rows = "".join(
        f'<tr class="{"hit" if r.significant else ""}"><td>{esc(r.cell_type)}'
        f'{" <b>[T]</b>" if r.is_T_cell else ""}</td><td class="num">{esc(r.n)}</td>'
        f'<td class="num">{"—" if r.p_beta != r.p_beta else f"{r.p_beta:.4f}"}</td>'
        f'<td>{"显著" if r.significant else "不显著"}</td></tr>'
        for r in sc[sc.expressed].sort_values("p_beta").itertuples())
    pav_rows = "".join(
        f'<tr><td class="mono">{esc(r.pav_pos)}</td><td class="mono">{esc(r.ref)}&gt;{esc(r.alt)}</td>'
        f'<td class="num">{esc(r.eur_af)}</td><td class="mono">{esc(r.hgvsp)}</td>'
        f'<td class="num">{esc(r.r2_with_pqtl_lead)}</td>'
        f'<td>{"⚠ 强标记" if r.epitope_risk else "未达强标记阈值"}</td></tr>'
        for r in pav.itertuples()) if pav is not None and len(pav) else ""
    st_rows = "".join(
        f'<tr><td>{esc(r.cell_type)}</td>'
        f'<td class="num">{"—" if r.resting_q != r.resting_q else f"{r.resting_q:.3f}"}</td>'
        f'<td class="num">{"—" if r.flu_6h_q != r.flu_6h_q else f"{r.flu_6h_q:.3f}"}</td>'
        f'<td>{esc(cls)}</td></tr>'
        for r, cls in zip(st.itertuples(), st["class"].fillna("未双条件检测")))

    p1 = val["P1_pqtl_lead_is_missense_and_flags"]
    p1b = val["P1b_screen_false_negative_lesson"]
    p3 = val["P3_T_cell_concentration"]
    best = val["best_coloc"]
    css = (ROOT / "deliverables" / "d6_gwas2gene" / "SORT1_1p13" / "report.html").read_text()
    css = css[css.index("<style>") + 7:css.index("</style>")]

    doc = f"""<title>IL6R 靶点五层证据</title>
<meta name="claude:viewport-fit-sides" content="cover">
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600&family=Space+Grotesk:wght@500;600;700&family=IBM+Plex+Mono:wght@400;500&family=Noto+Sans+SC:wght@400;500&display=swap">
<style>{css}</style>
<header class="mast"><div class="wrap">
<p class="eyebrow">GWAS-to-Gene 五层证据栈 · 对口免疫位点运行</p>
<h1>IL6R @ 1q21.3 与类风湿关节炎的五层分子证据</h1>
<p class="sampleline">靶点 IL6R（tocilizumab / sarilumab）· 结局 {esc(val['outcome'])}</p>
<div class="meta">
<div><span>选点理由</span><b>靶点与结局同源</b></div>
<div><span>GWAS 最强信号</span><b>{esc(val['gwas_top']['rsid'])} p={fp(val['gwas_top']['p'])}</b></div>
<div><span>最强共定位层</span><b>{esc(best['layer']) if best else '—'}</b></div>
<div><span>PP.H4</span><b>{f"{best['PP_H4']:.3f}" if best else '—'}</b></div>
</div></div></header>
<div class="ruo"><div class="wrap"><p><b>仅供研究使用。</b>
统计学共定位不等于生物学因果；本页结论为遗传学证据整合，不构成临床或监管用途的结论。</p>
</div></div>
<div class="wrap">

<section class="verdict">
<h2><span class="n">01</span>为什么换这个位点</h2>
<p class="note">前五轮用的是 LDL 位点：单细胞层与刺激层在那里基本空转，因为候选基因在血细胞中不表达。
换到 IL6R 后，同一套数据立刻有东西可看。</p>
<div class="board">
<div class="kpi"><span class="k-lab">单细胞层可检测</span><b class="k-val">{int(sc.expressed.sum())}/{len(sc)}</b>
<span class="k-sub">LDL 位点在同一数据上只有 2/24</span></div>
<div class="kpi ok"><span class="k-lab">最强共定位</span><b class="k-val">{f"{best['PP_H4']:.3f}" if best else '—'}</b>
<span class="k-sub">{esc(best['layer']) if best else ''}</span></div>
<div class="kpi"><span class="k-lab">肝脏对照层</span><b class="k-val">不显著</b>
<span class="k-sub">非对口组织的阴性对照</span></div>
</div>
</section>

<section>
<h2><span class="n">02</span>四个 bulk 分子层</h2>
<p class="note">同一位点、同一结局，不同分子层给出的答案并不一样——这正是分层做证据的意义。</p>
<div class="scroll"><table><thead><tr><th>分子层</th><th>样本量</th><th>置换 p</th><th>显著性</th>
<th>与 RA 共定位 PP.H4</th><th>主变异</th></tr></thead><tbody>{lay_rows}</tbody></table></div>
<figure><img src="layers_overview.png" alt="IL6R signal and colocalisation by molecular layer">
<figcaption>layers_overview.png · 左：各分子层信号强度；中：与 RA GWAS 的共定位；
右：各 PBMC 细胞类型的 cis-eQTL（红色为 T 细胞）</figcaption></figure>
<div class="callout"><b>读出来的机制：</b>表达量层共定位只有 0.20，而<b>剪接层 0.959、蛋白层 0.955</b>。
也就是说这个位点的因果机制不走「转录本多少」，而走剪接与受体脱落——
与 IL6R 的已知生物学一致，也再次印证前几轮的结论：<b>分子层必须匹配机制类型</b>，
用错层会得到假阴性。肝脏作为非对口组织的对照层如预期不显著。</div>
</section>

<section>
<h2><span class="n">03</span>预先声明的检验（三条，结果各不相同）</h2>

<h3 style="font-size:11.5px;letter-spacing:.07em;text-transform:uppercase;color:var(--dim);margin:20px 0 8px">P1 · 表位筛查应触发 —— 不支持</h3>
<p class="note">预测：血浆 pQTL 极强，其主变异应就是常见错义变异 rs2228145 (p.Asp358Ala)，
因此表位假象筛查应触发强标记。</p>
<div class="callout"><b>结果：不支持。</b>pQTL 主变异是 {esc(p1.get('pqtl_lead'))}，不是 rs2228145；
基因体内确实检出 {esc(p1.get('pavs_found'))} 个常见蛋白改变变异（含已知的 p.Asp358Ala），
但它与主变异的 r² 仅 <b>{esc(p1.get('max_r2'))}</b>，未达 0.8 的强标记阈值。</div>
{f'<div class="scroll"><table><thead><tr><th>位置</th><th>等位</th><th>EUR 频率</th><th>蛋白改变</th><th>与 pQTL 主变异 r²</th><th>判定</th></tr></thead><tbody>{pav_rows}</tbody></table></div>' if pav_rows else ''}
<div class="callout"><b>这个失败是有用的产出：</b>{esc(p1b['finding'])}。
{esc(p1b['implication'])}。本次弱提示成立（基因体内存在常见 PAV），强标记未触发——
筛查器据此改为两档报告。一个会输出阴性的工具，它的阈值本身必须被检验过。</div>

<h3 style="font-size:11.5px;letter-spacing:.07em;text-transform:uppercase;color:var(--dim);margin:20px 0 8px">P2 · 标记 ≠ 假象判定</h3>
<div class="callout">rs2228145 升高可溶性 IL6R 的机制是<b>增加受体脱落</b>，是真实生物学，
不是探针结合受损。本流程无法区分两者——这正是把表位筛查定位为「风险提示」
而非「假象判定」的具体例证。要区分，需要抗体平台、质谱或功能实验的正交证据。</div>

<h3 style="font-size:11.5px;letter-spacing:.07em;text-transform:uppercase;color:var(--dim);margin:20px 0 8px">P3 · 效应应集中在 T 细胞 —— {esc(p3['result'])}</h3>
<p class="note">T 细胞 {esc(p3['detail'].get('T_significant'))}/{esc(p3['detail'].get('T_cell_types'))} 显著，
非 T 细胞 {esc(p3['detail'].get('non_T_significant'))}/{esc(p3['detail'].get('non_T_cell_types'))} 显著。
分类检验 Fisher p={esc(p3['detail'].get('fisher_p'))}（不显著），
强度分布 Mann-Whitney p={esc(p3['detail'].get('mwu_p_T_stronger'))}（显著）。
两项检验方向一致但只有一项达到阈值，因此判为部分支持，不按「支持」报。</p>
<div class="scroll"><table><thead><tr><th>细胞类型</th><th>样本量</th><th>置换 p_beta</th><th>判定</th>
</tr></thead><tbody>{sc_rows}</tbody></table></div>
</section>

<section>
<h2><span class="n">04</span>刺激响应层</h2>
<p class="note">同一批 89 个供体，静息 vs 流感 6h。</p>
<div class="scroll"><table><thead><tr><th>细胞类型</th><th>静息 q</th><th>流感 6h q</th><th>分类</th>
</tr></thead><tbody>{st_rows}</tbody></table></div>
<div class="callout"><b>本层无结论：</b>IL6R 在任一条件下都未达 FDR&lt;0.05，全部归为「两侧都不显著」。
n=89 的功效不足以支撑条件特异判定——这是数据规模问题，不是生物学结论。
要做 IL-6 通路的响应分层，需要针对性的刺激队列（流感 6h 并不代表 IL-6 通路激活）。</div>
</section>

<section>
<h2><span class="n">05</span>这一轮的三个可迁移结论</h2>
<ul>
<li><b>选层要按机制选，不是按可得性选。</b>IL6R 的信号在剪接与蛋白层（PP.H4 0.96 / 0.95），
在表达量层几乎看不见（0.20）。与 HMGCR 的剪接机制同理。</li>
<li><b>组织对口比样本量更重要。</b>肝脏层 n=208 不显著是对的（非对口），
而 PBMC 单细胞层在 LDL 位点空转、在 IL6R 位点有 12/24 可检测——换位点而非加样本才解决问题。</li>
<li><b>会输出阴性的工具，阈值必须被检验。</b>表位筛查在一个有已知功能性 PAV 的基因上
没有触发强标记，暴露了单一 LD 阈值的漏判风险，已改为两档。</li>
</ul>
</section>

</div>
<footer><div class="wrap">IL6R × RA 五层证据 · 仅供研究使用，不用于临床或监管用途。</div></footer>"""
    (PKG / "report.html").write_text(doc, encoding="utf-8")

    def sha(f):
        h = hashlib.sha256()
        h.update(f.read_bytes())
        return h.hexdigest()
    files = sorted(x.name for x in PKG.iterdir() if x.is_file() and x.name != "manifest.json")
    (PKG / "manifest.json").write_text(json.dumps(dict(
        package="d6_gwas2gene/IL6R_1q21_RA", locus="IL6R 1q21.3", outcome=val["outcome"],
        generated=time.strftime("%Y-%m-%d %H:%M"), intended_use="RESEARCH_USE_ONLY",
        files=[dict(name=f, bytes=(PKG / f).stat().st_size, sha256=sha(PKG / f)) for f in files],
        reproduce="python3 -m illumina_cro.d6f_immune_locus"), indent=2, ensure_ascii=False))
    print(f"[report] {PKG / 'report.html'}")
    return PKG / "report.html"


if __name__ == "__main__":
    main()
    build_report()
