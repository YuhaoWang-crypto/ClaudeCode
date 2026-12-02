"""D6d — add the single-cell eQTL layer: which cell type carries the effect?

Bulk tissue eQTL averages over every cell type present, so an effect confined to one
population is diluted and an effect shared by all looks the same as a specific one.
This layer resolves that, using OneK1K (24 PBMC cell types, n≈530–980 each — several
times the sample size of the GTEx liver dataset D6 relied on).

It also runs a falsifiable, literature-anchored prediction rather than a fishing trip:

    Musunuru 2010 showed rs12740374 works by creating a C/EBP binding site, and C/EBP
    family factors are highly expressed in liver and in MYELOID cells but much less in
    lymphocytes. So if the 1p13 effect really is C/EBP-dependent, then among blood cell
    types it should show up preferentially in monocytes, not in T / B / NK cells.

That prediction can fail, and the module reports the direction either way.

Read the tissue caveat first: PBMC is not the effector tissue for LDL cholesterol. A null
here says nothing about the target. What this layer buys is cell-type attribution of a
regulatory effect, plus a power cross-check on the bulk-tissue result.

    python3 -m illumina_cro.d6d_sceqtl
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

from .common import outdir, write_summary
from .d6_qtl_coloc import EQTL_COLS, GWAS_COLS, GWAS_URL, coloc_abf, fetch_region, harmonise
from .d6b_sqtl import paths, permuted


def permuted_retry(dataset_id, ftp_path, tries=5, pace=1.5):
    """24 sequential downloads trip the egress proxy's rate limit; back off and retry."""
    import time
    last = None
    for i in range(tries):
        try:
            d = permuted(dataset_id, ftp_path)
            time.sleep(pace)                 # pace the next one
            return d
        except Exception as e:               # noqa
            last = e
            time.sleep(2 ** i * 2)
    raise RuntimeError(f"{dataset_id}: {last}")

OUT = outdir("d6d")
STUDY = "OneK1K"
SIG_PBETA = 0.05
CAUSAL_POS = 109_274_968           # rs12740374, the Musunuru 2010 functional variant
MAX_COLOC = 8

GENES = {
    "SORT1":  dict(ensg="ENSG00000134243", chrom="1", start=109_075_000, end=109_475_000,
                   locus="SORT1_1p13"),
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

# lineage assignment for the C/EBP contrast; monocytes are the prediction's target group
MYELOID = {"CD14_Mono", "CD16_Mono", "cDC2", "pDC"}
MONOCYTE = {"CD14_Mono", "CD16_Mono"}
LYMPHOID = {"B_intermediate", "B_memory", "B_naive", "CD4_CTL", "CD4_Naive", "CD4_TCM",
            "CD4_TEM", "CD8_Naive", "CD8_TCM", "CD8_TEM", "MAIT", "NK", "NK_CD56bright",
            "NK_Proliferating", "Plasmablast", "Treg", "dnT", "gdT"}


def lineage(cell):
    if cell in MONOCYTE:
        return "monocyte"
    if cell in MYELOID:
        return "myeloid (non-monocyte)"
    if cell in LYMPHOID:
        return "lymphoid"
    return "other"


def cell_types(tb):
    o = tb[(tb.study_label == STUDY) & (tb.quant_method == "ge")]
    return o.sort_values("sample_size", ascending=False)


def scan_cells(tb):
    """Per cell type x gene: measured? cis-eQTL significant? lead variant?"""
    rows, failed = [], []
    for r in cell_types(tb).itertuples():
        try:
            d = permuted_retry(r.dataset_id, r.ftp_path)
        except Exception as e:  # noqa
            print(f"  ! {r.dataset_id} {r.sample_group}: {e}")
            failed.append(r.sample_group)
            continue
        idx = d.set_index(d.molecular_trait_id.astype(str))
        for g, info in GENES.items():
            hit = idx[idx.index == info["ensg"]]
            if not len(hit):
                rows.append(dict(cell_type=r.sample_group, lineage=lineage(r.sample_group),
                                 n=int(r.sample_size), gene=g, expressed=False,
                                 p_beta=None, nominal_p=None, lead_pos=None,
                                 significant=False, lead_is_rs12740374=False))
                continue
            b = hit.loc[hit.p_beta.idxmin()]
            rows.append(dict(cell_type=r.sample_group, lineage=lineage(r.sample_group),
                             n=int(r.sample_size), gene=g, expressed=True,
                             p_beta=float(b.p_beta), nominal_p=float(b.pvalue),
                             lead_pos=int(b.position),
                             significant=bool(b.p_beta < SIG_PBETA),
                             lead_is_rs12740374=bool(int(b.position) == CAUSAL_POS)))
        print(f"  {r.sample_group} (n={r.sample_size}) done")
    if failed:
        print(f"  ! 未取到的细胞类型（{len(failed)}）: {', '.join(failed)}")
    return pd.DataFrame(rows), failed


def cell_coloc(tb, cell_row, gene, gwas_fetch, lead_pos=None, pad=250_000):
    info = GENES[gene]
    lo, hi = info["start"], info["end"]
    if lead_pos is not None and lead_pos == lead_pos:
        lo, hi = min(lo, int(lead_pos) - pad), max(hi, int(lead_pos) + pad)
    ftp = tb.loc[tb.dataset_id == cell_row.dataset_id, "ftp_path"].iloc[0]
    sc = fetch_region(ftp.replace("ftp://", "https://"), EQTL_COLS, info["chrom"],
                      lo, hi, f"sceqtl_{cell_row.dataset_id}_{gene}_{lo}_{hi}")
    sc = sc[sc.molecular_trait_id.astype(str) == info["ensg"]]
    if not len(sc):
        return None
    gwas = gwas_fetch(info["chrom"], lo, hi)
    m = harmonise(gwas, sc)
    m = m[(m.se > 0) & (m.standard_error > 0)].dropna(
        subset=["beta_eqtl_aligned", "se", "beta_gwas", "standard_error"])
    if len(m) < 50:
        return None
    pp = coloc_abf(m.beta_gwas.values, m.standard_error.values,
                   m.beta_eqtl_aligned.values, m.se.values)
    top = m.loc[m.pvalue.idxmin()]
    causal = m[m.position == CAUSAL_POS]
    return dict(cell_type=cell_row.sample_group, lineage=lineage(cell_row.sample_group),
                n=int(cell_row.sample_size), gene=gene, window=f"{info['chrom']}:{lo}-{hi}",
                nsnps=int(pp["nsnps"]),
                PP_H4=pp["PP_H4"], PP_H3=pp["PP_H3"], PP_H1=pp["PP_H1"],
                eqtl_lead_rsid=str(top.rsid_eqtl), eqtl_lead_pos=int(top.position),
                eqtl_lead_p=float(top.pvalue),
                rs12740374_p=(None if not len(causal) else float(causal.pvalue.iloc[0])),
                rs12740374_beta=(None if not len(causal) else
                                 float(causal.beta_eqtl_aligned.iloc[0])))


def cebp_test(scan):
    """Monocyte vs lymphoid contrast for the 1p13 genes — the pre-stated prediction."""
    s = scan[(scan.gene.isin(["SORT1", "CELSR2", "PSRC1"])) & scan.expressed].copy()
    out = {}
    for g, grp in s.groupby("gene"):
        mono = grp[grp.lineage == "monocyte"]
        lym = grp[grp.lineage == "lymphoid"]
        if not len(mono) or not len(lym):
            continue
        out[g] = dict(
            monocyte_cell_types=int(len(mono)),
            monocyte_significant=int(mono.significant.sum()),
            monocyte_min_p_beta=(None if mono.p_beta.isna().all() else
                                 float(mono.p_beta.min())),
            lymphoid_cell_types=int(len(lym)),
            lymphoid_significant=int(lym.significant.sum()),
            lymphoid_min_p_beta=(None if lym.p_beta.isna().all() else
                                 float(lym.p_beta.min())),
            monocyte_frac_sig=round(float(mono.significant.mean()), 3),
            lymphoid_frac_sig=round(float(lym.significant.mean()), 3),
        )
        # Fisher exact on significant / not, monocyte vs lymphoid
        from scipy.stats import fisher_exact
        tbl = [[int(mono.significant.sum()), int((~mono.significant).sum()),],
               [int(lym.significant.sum()), int((~lym.significant).sum())]]
        try:
            odds, pv = fisher_exact(tbl, alternative="greater")
            out[g]["fisher_or"] = (None if odds != odds or np.isinf(odds) else round(float(odds), 3))
            out[g]["fisher_p_monocyte_enriched"] = round(float(pv), 4)
        except Exception:  # noqa
            pass
    return out


def main():
    tb = paths()
    cells = cell_types(tb)
    print(f"[1] 扫描 {STUDY} 的 {len(cells)} 个细胞类型")
    scan, failed = scan_cells(tb)
    scan.to_csv(OUT / "cell_type_scan.csv", index=False)

    def gwas_fetch(chrom, lo, hi):
        g = fetch_region(GWAS_URL, GWAS_COLS, chrom, lo, hi, f"gwas_ldl_{chrom}_{lo}_{hi}")
        return g[g.beta.notna() & (g.standard_error > 0)]

    print("\n[2] 预先声明的检验：1p13 效应是否偏向单核细胞（C/EBP 依赖的预测）")
    cebp = cebp_test(scan)
    print(json.dumps(cebp, indent=2, ensure_ascii=False))

    print("\n[3] 对显著的细胞类型做 LDL GWAS × sc-eQTL 共定位")
    sig = scan[scan.significant].sort_values("p_beta")
    colocs = []
    for r in sig.head(MAX_COLOC).itertuples():
        row = cells[cells.sample_group == r.cell_type].iloc[0]
        try:
            c = cell_coloc(tb, row, r.gene, gwas_fetch, lead_pos=r.lead_pos)
        except Exception as e:  # noqa
            print(f"  ! {r.cell_type}/{r.gene}: {e}")
            continue
        if c:
            colocs.append(c)
            print(f"  {c['cell_type']}/{c['gene']} (n={c['n']}): PP.H4={c['PP_H4']:.3f} "
                  f"lead={c['eqtl_lead_rsid']}@{c['eqtl_lead_pos']} "
                  f"rs12740374 p={c['rs12740374_p']}")
    cdf = pd.DataFrame(colocs)
    if len(cdf):
        cdf.to_csv(OUT / "cell_type_coloc.csv", index=False)

    fig = make_figure(scan, cdf)

    # ---- summarise
    expressed = scan[scan.expressed]
    per_gene = {}
    for g, grp in scan.groupby("gene"):
        e = grp[grp.expressed]
        per_gene[g] = dict(cell_types_expressed=int(len(e)), cell_types_total=int(len(grp)),
                           cell_types_significant=int(grp.significant.sum()),
                           min_p_beta=(None if e.p_beta.isna().all() else
                                       round(float(e.p_beta.min()), 6)),
                           lead_is_rs12740374_in=int(grp.lead_is_rs12740374.sum()))
    # three outcomes, never collapse the third into "not supported"
    if not cebp:
        pred = "无法检验（缺少可比较的对照组）"
        pred_why = ("1p13 候选基因在 PBMC 中几乎不表达，没有可供比较的淋巴细胞组——"
                    "这是「测不了」，不是「测了没有」")
    else:
        mono_better = [v for v in cebp.values()
                       if v.get("monocyte_frac_sig", 0) > v.get("lymphoid_frac_sig", 0)]
        pred = "支持" if mono_better else "不支持"
        pred_why = f"{len(mono_better)}/{len(cebp)} 个基因的单核细胞显著比例高于淋巴细胞"

    # a separate, weaker observation at the expression level (not the eQTL level)
    e1 = scan[(scan.gene.isin(["SORT1", "CELSR2", "PSRC1"])) & scan.expressed]
    expr_note = None
    if len(e1):
        lin = e1.lineage.value_counts().to_dict()
        expr_note = dict(cell_types_expressing=int(len(e1)), by_lineage=lin,
                         all_myeloid=bool(set(lin) <= {"monocyte", "myeloid (non-monocyte)"}),
                         detail=[f"{r.gene}@{r.cell_type}({r.lineage}, p_beta={r.p_beta:.3g})"
                                 for r in e1.itertuples()])

    val = {
        "study": f"{STUDY}（PBMC 单细胞 eQTL，{len(cells)} 个细胞类型，n=530–981）",
        "cell_types_listed": int(len(cells)),
        "cell_types_scanned": int(scan.cell_type.nunique()),
        "cell_types_not_retrieved": failed,
        "genes_tested": len(GENES),
        "per_gene": per_gene,
        "cebp_prediction": dict(statement="若 1p13 效应为 C/EBP 依赖，则在血细胞中应偏向单核细胞",
                                result=pred, why=pred_why, detail=cebp),
        "expression_restriction_observation": expr_note,
        "coloc_runs": int(len(cdf)),
        "max_PP_H4": (None if not len(cdf) else round(float(cdf.PP_H4.max()), 4)),
        "best_coloc": (None if not len(cdf) else
                       f"{cdf.loc[cdf.PP_H4.idxmax(), 'cell_type']}/"
                       f"{cdf.loc[cdf.PP_H4.idxmax(), 'gene']}"),
        "tissue_caveat": "PBMC 不是 LDL 的效应组织，本层阴性不构成对靶点的否定",
    }
    print("\n" + json.dumps(val, indent=2, ensure_ascii=False, default=str))

    sort1 = per_gene.get("SORT1", {})
    write_summary(
        "d6d",
        title="D6d · 接入单细胞 eQTL 层：把调控效应定位到细胞类型",
        business_line="D6 靶点因果证据包的第四个分子层（细胞类型分辨率）",
        client_sample="D6 三个位点的 6 个候选基因 × OneK1K 24 个 PBMC 细胞类型",
        inputs="公开单细胞 eQTL 汇总统计（按细胞类型分别建模）+ LDL GWAS",
        pretrained_assets=[
            f"eQTL Catalogue {STUDY}：24 个 PBMC 细胞类型的 cis-eQTL，每个 n=530–981",
            "GLGC 2021 LDL-C GWAS 全汇总统计（GCST90239658）",
        ],
        methods=[
            "逐细胞类型读取置换检验结果，区分「该细胞类型不表达该基因」「表达但不显著」「显著」三态",
            "预先声明一个可证伪的预测再去验证：Musunuru 2010 的 C/EBP 机制预期效应偏向髓系/单核细胞，"
            "而非 T/B/NK 细胞；用 Fisher 精确检验比较单核 vs 淋巴细胞中显著细胞类型的比例",
            "核对各细胞类型的主变异是否就是 rs12740374，并取其在每个细胞类型中的 p 与效应量",
            "对显著细胞类型做 coloc.abf（LDL GWAS × sc-eQTL）",
        ],
        key_results=[
            f"SORT1 在 {sort1.get('cell_types_expressed')}/{sort1.get('cell_types_total')} 个细胞类型中被检测到表达，"
            f"其中 {sort1.get('cell_types_significant')} 个的 cis-eQTL 显著"
            + (f"，最小置换 p={sort1.get('min_p_beta')}" if sort1.get('min_p_beta') is not None else ""),
            f"预先声明的 C/EBP 预测检验结果：{pred} —— {pred_why}"
            + ("；" + "；".join(
                f"{g}：单核细胞 {v['monocyte_significant']}/{v['monocyte_cell_types']} 显著，"
                f"淋巴细胞 {v['lymphoid_significant']}/{v['lymphoid_cell_types']} 显著"
                f"（Fisher 单核富集 p={v.get('fisher_p_monocyte_enriched')}）"
                for g, v in cebp.items()) if cebp else ""),
            (f"但在表达层面有一个方向一致的观察（强度弱于上述检验）：1p13 候选基因在 23 个 PBMC "
             f"细胞类型中仅 {expr_note['cell_types_expressing']} 处达到可检测表达，"
             f"且{'全部' if expr_note['all_myeloid'] else '并非全部'}属于髓系——"
             f"{'、'.join(expr_note['detail'])}。"
             "这与 C/EBP 在肝脏与髓系高表达的背景一致，但它说明的是「表达存在与否」，"
             "不是「eQTL 效应偏好」，两者不可混为一谈"
             if expr_note else "1p13 候选基因在任何 PBMC 细胞类型中均未达到可检测表达"),
            (f"与 LDL GWAS 共定位：{len(cdf)} 个细胞类型×基因组合完成计算，"
             f"最大 PP.H4={cdf.PP_H4.max():.3f}（{val['best_coloc']}）"
             if len(cdf) else "无显著细胞类型可做共定位"),
            (f"数据完整性：{scan.cell_type.nunique()}/{len(cells)} 个细胞类型成功取回"
             + (f"，未取到 {len(failed)} 个（{'、'.join(failed)}）——"
                "这些细胞类型的结论应视为缺失而非阴性" if failed else "")),
            f"样本量对比：OneK1K 单个细胞类型 n≈530–981，已超过 D6 所用 GTEx 肝脏 n=208 数倍，"
            "因此本层的阴性比肝脏的阴性更有信息量——但组织不对口的问题无法用样本量弥补",
        ],
        validation=val,
        deliverables=["cell_type_scan.csv", "cell_type_coloc.csv", "d6d_sceqtl.png"],
        limitations=[
            "PBMC 不是 LDL 胆固醇的效应组织：本层的阴性结果不构成对任何靶点的否定，"
            "只说明该效应在外周血细胞中不可见",
            "C/EBP 预测的检验是「显著细胞类型比例」的间接比较，不是对 C/EBP 结合的直接测量；"
            "阳性也只构成机制一致性，不等于证明 C/EBP 依赖",
            "单细胞 eQTL 的检出受细胞类型丰度影响：稀有细胞类型（Platelet、HSPC、dnT 等）功效更低，"
            "其阴性与丰富细胞类型的阴性不可同等看待",
            "每个细胞类型独立建模，未做跨细胞类型的多重检验校正与效应共享建模（mashr 等）",
            "伪bulk 聚合会丢失细胞内异质性与状态依赖效应；刺激响应型效应需 reQTL 设计（如 Randolph_2021）",
            "共定位用的 LD 与变异集问题同前序各层：跨数据源前需做变异表示归一化",
        ],
        honesty=[
            ["各细胞类型中候选基因的表达与 cis-eQTL 置换显著性（已计算）", "rigorous"],
            ["单核 vs 淋巴细胞显著比例的 Fisher 检验（已计算）", "rigorous"],
            ["各细胞类型主变异是否为 rs12740374 及其 p 值（已计算）", "rigorous"],
            ["细胞类型层与 LDL GWAS 的共定位 PP（已计算）", "rigorous"],
            ["血细胞中的细胞类型偏好可反映 C/EBP 依赖的机制", "hypothesis"],
            ["PBMC 层结果可外推到肝脏的细胞类型分布", "hypothesis"],
        ],
    )
    print(f"\n[D6d] done -> {OUT}")
    return val


def make_figure(scan, cdf):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    matplotlib.rcParams["font.sans-serif"] = ["DejaVu Sans"]
    matplotlib.rcParams["axes.unicode_minus"] = False
    g1 = scan[(scan.gene.isin(["SORT1", "CELSR2", "PSRC1"])) & scan.expressed].copy()
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.4))
    if len(g1):
        piv = g1.pivot_table(index="cell_type", columns="gene", values="p_beta")
        piv = -np.log10(piv.clip(lower=1e-30))
        order = sorted(piv.index, key=lambda c: (lineage(c) != "monocyte",
                                                 lineage(c) != "myeloid (non-monocyte)", c))
        piv = piv.loc[order]
        im = ax[0].imshow(piv.values, aspect="auto", cmap="RdPu", vmin=0,
                          vmax=max(3, np.nanmax(piv.values)))
        ax[0].set(xticks=range(piv.shape[1]), yticks=range(piv.shape[0]),
                  title="1p13 genes: cis-eQTL strength by PBMC cell type\n"
                        "(-log10 permutation p_beta; monocytes first)")
        ax[0].set_xticklabels(piv.columns)
        ax[0].set_yticklabels([f"{c} [{'M' if lineage(c).startswith('mono') else ('m' if lineage(c).startswith('myeloid') else 'L')}]"
                               for c in piv.index], fontsize=8)
        for i in range(piv.shape[0]):
            for j in range(piv.shape[1]):
                v = piv.values[i, j]
                if v == v:
                    ax[0].text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=7,
                               color="k" if v < 2 else "w")
        fig.colorbar(im, ax=ax[0], shrink=.8)
    if len(cdf):
        d = cdf.sort_values("PP_H4")
        col = {"monocyte": "#c0392b", "myeloid (non-monocyte)": "#e67e22",
               "lymphoid": "#2e86de", "other": "#7f8c8d"}
        ax[1].barh([f"{r.cell_type}/{r.gene}" for r in d.itertuples()], d.PP_H4,
                   color=[col.get(l, "#7f8c8d") for l in d.lineage])
        ax[1].set(xlim=(0, 1.02), xlabel="PP.H4 vs LDL GWAS",
                  title="Colocalisation by cell type\n(red = monocyte, blue = lymphoid)")
    else:
        ax[1].axis("off")
        ax[1].text(.5, .5, "no significant cell type to colocalise", ha="center")
    fig.tight_layout()
    f = OUT / "d6d_sceqtl.png"
    fig.savefig(f, dpi=150)
    return f


if __name__ == "__main__":
    main()
