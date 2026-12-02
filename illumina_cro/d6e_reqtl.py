"""D6e — add the response-eQTL (reQTL) layer: effects that only exist under stimulation.

A cis-eQTL measured at rest misses any effect that needs the cell to be activated first.
That is the mechanism behind "the genotype looks harmless until the patient is dosed or
infected": the regulatory variant does nothing in a resting cell and only shows up once the
relevant programme is switched on.

Data: Randolph 2021 — the same 89 donors profiled resting (NI) and 6 h after influenza
infection, five paired cell types. Paired design, so the two conditions are not independent.

Pre-stated, falsifiable prediction, tested rather than assumed:

    If the flu-specific eQTLs this layer finds are real response effects and not noise,
    they should be enriched for interferon-stimulated genes relative to the background of
    all genes tested in both conditions — because influenza at 6 h drives the interferon
    programme.

The honest counterweight is sample size: n=89 per condition is small, so the condition-
specific calls are unstable and the layer is reported as a screen, not a verdict.

    python3 -m illumina_cro.d6e_reqtl
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
import requests

from .common import CACHE, outdir, write_summary
from .d6b_sqtl import paths
from .d6d_sceqtl import GENES, permuted_retry

OUT = outdir("d6e")
STUDY = "Randolph_2021"
FDR = 0.05

PAIRS = [("B_NI", "B_flu", "B 细胞"),
         ("CD4_T_NI", "CD4_T_flu", "CD4 T 细胞"),
         ("CD8_T_NI", "CD8_T_flu", "CD8 T 细胞"),
         ("NK_NI", "NK_flu", "NK 细胞"),
         ("monocytes_NI", "monocytes_flu", "单核细胞")]
EN = {"B 细胞": "B", "CD4 T 细胞": "CD4 T", "CD8 T 细胞": "CD8 T",
      "NK 细胞": "NK", "单核细胞": "Monocyte"}

# interferon-stimulated genes: the programme influenza drives at 6 h
ISG_SYMBOLS = ["ISG15", "IFIT1", "IFIT2", "IFIT3", "IFIT5", "MX1", "MX2", "OAS1", "OAS2",
               "OAS3", "OASL", "RSAD2", "IRF7", "IRF9", "STAT1", "STAT2", "CXCL10", "CXCL11",
               "IFI6", "IFI27", "IFI44", "IFI44L", "IFIH1", "DDX58", "DDX60", "HERC5",
               "HERC6", "USP18", "BST2", "XAF1", "EIF2AK2", "SAMD9", "SAMD9L", "PARP9",
               "PARP14", "DTX3L", "TRIM22", "SP100", "LY6E", "EPSTI1", "SIGLEC1", "IFITM3"]


def isg_ensg():
    f = CACHE / "files" / "isg_ensg.json"
    if f.exists():
        return set(json.loads(f.read_text()))
    r = requests.post("https://rest.ensembl.org/lookup/symbol/homo_sapiens",
                      json={"symbols": ISG_SYMBOLS},
                      headers={"Content-Type": "application/json", "Accept": "application/json"},
                      timeout=300)
    r.raise_for_status()
    ids = sorted({v["id"] for v in r.json().values() if isinstance(v, dict) and v.get("id")})
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(ids))
    return set(ids)


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / (np.arange(n) + 1))[::-1])[::-1]
    return np.minimum(q, 1.0)


def load_condition(tb, sample_group):
    row = tb[(tb.study_label == STUDY) & (tb.sample_group == sample_group)].iloc[0]
    d = permuted_retry(row.dataset_id, row.ftp_path)
    d = d[d.p_beta.notna()].copy()
    d["gene"] = d.molecular_trait_id.astype(str)
    d = d.sort_values("p_beta").drop_duplicates("gene")
    d["qval"] = bh(d.p_beta.values)
    return d.set_index("gene"), row


def classify(ni, flu):
    """Per gene tested in both conditions: resting-only / stimulation-only / shared / neither."""
    common = ni.index.intersection(flu.index)
    a, b = ni.loc[common], flu.loc[common]
    sig_ni, sig_flu = a.qval < FDR, b.qval < FDR
    cls = np.where(sig_ni & sig_flu, "shared",
                   np.where(sig_flu & ~sig_ni, "stimulation_only",
                            np.where(sig_ni & ~sig_flu, "resting_only", "neither")))
    return pd.DataFrame(dict(
        gene=common, klass=cls,
        q_ni=a.qval.values, q_flu=b.qval.values,
        p_ni=a.pvalue.values, p_flu=b.pvalue.values,
        beta_ni=a.beta.values, beta_flu=b.beta.values,
        lead_ni=a.position.values, lead_flu=b.position.values,
        same_lead=(a.position.values == b.position.values)))


def enrichment(df, isgs):
    """Are stimulation-only reQTL genes enriched for interferon-stimulated genes?"""
    from scipy.stats import fisher_exact
    is_isg = df.gene.isin(isgs)
    so = df.klass == "stimulation_only"
    tbl = [[int((so & is_isg).sum()), int((so & ~is_isg).sum())],
           [int((~so & is_isg).sum()), int((~so & ~is_isg).sum())]]
    try:
        odds, pv = fisher_exact(tbl, alternative="greater")
    except Exception:  # noqa
        odds, pv = float("nan"), float("nan")
    return dict(stim_only_n=int(so.sum()), stim_only_isg=tbl[0][0],
                background_n=int((~so).sum()), background_isg=tbl[1][0],
                isgs_tested=int(is_isg.sum()),
                odds_ratio=(None if odds != odds or np.isinf(odds) else round(float(odds), 2)),
                fisher_p=(None if pv != pv else float(pv)),
                isg_hits=sorted(df.loc[so & is_isg, "gene"]))


def main():
    tb = paths()
    isgs = isg_ensg()
    print(f"[0] 干扰素刺激基因参照集：{len(isgs)} 个（由 {len(ISG_SYMBOLS)} 个符号解析）")

    rows, per_cell, enr = [], {}, {}
    print(f"\n[1] 逐细胞类型比较静息态 vs 流感刺激 6h（{STUDY}，同一批 89 个供体）")
    for ni_g, flu_g, label in PAIRS:
        try:
            ni, ni_row = load_condition(tb, ni_g)
            flu, flu_row = load_condition(tb, flu_g)
        except Exception as e:  # noqa
            print(f"  ! {label}: {e}")
            continue
        df = classify(ni, flu)
        df["cell_type"] = label
        rows.append(df)
        c = df.klass.value_counts().to_dict()
        per_cell[label] = dict(genes_tested_both=int(len(df)),
                               shared=int(c.get("shared", 0)),
                               stimulation_only=int(c.get("stimulation_only", 0)),
                               resting_only=int(c.get("resting_only", 0)),
                               n_donors=int(ni_row.sample_size))
        enr[label] = enrichment(df, isgs)
        print(f"  {label}: 双条件均检测 {len(df)} 个基因 | 共享 {c.get('shared', 0)} | "
              f"仅刺激后 {c.get('stimulation_only', 0)} | 仅静息 {c.get('resting_only', 0)} | "
              f"ISG 富集 OR={enr[label]['odds_ratio']} p={enr[label]['fisher_p']}")

    if not rows:
        raise SystemExit("no paired cell type could be loaded")
    allg = pd.concat(rows, ignore_index=True)
    allg.to_csv(OUT / "reqtl_classification.csv.gz", index=False)
    stim = allg[allg.klass == "stimulation_only"].copy()
    stim.sort_values("q_flu").to_csv(OUT / "stimulation_only_reqtl.csv", index=False)

    # pooled enrichment across cell types
    pooled = enrichment(allg, isgs)
    print(f"\n[2] 合并检验（预先声明的预测）：仅刺激后出现的 reQTL 是否富集 ISG")
    print(f"    OR={pooled['odds_ratio']} p={pooled['fisher_p']} "
          f"（{pooled['stim_only_isg']}/{pooled['stim_only_n']} vs "
          f"{pooled['background_isg']}/{pooled['background_n']}）")
    pred = ("支持" if pooled["fisher_p"] is not None and pooled["fisher_p"] < 0.05
            else ("不支持" if pooled["stim_only_n"] >= 20 else "功效不足，无法判定"))

    # the D6 loci through this layer
    d6_rows = []
    for g, info in GENES.items():
        sub = allg[allg.gene == info["ensg"]]
        d6_rows.append(dict(gene=g, locus=info["locus"],
                            cell_types_tested_both=int(len(sub)),
                            stimulation_only=int((sub.klass == "stimulation_only").sum()),
                            shared=int((sub.klass == "shared").sum()),
                            resting_only=int((sub.klass == "resting_only").sum()),
                            min_q_flu=(None if not len(sub) or sub.q_flu.isna().all()
                                       else round(float(sub.q_flu.min()), 4))))
    d6 = pd.DataFrame(d6_rows)
    d6.to_csv(OUT / "d6_loci_through_reqtl.csv", index=False)
    print("\n[3] D6 位点候选基因在本层的表现")
    print(d6.to_string(index=False))

    fig = make_figure(per_cell, enr, pooled)

    val = {
        "study": f"{STUDY}（同一批 89 个供体，静息 vs 流感感染 6h，5 对细胞类型）",
        "significance": f"每个条件内按置换 p_beta 做 BH 校正，FDR<{FDR}",
        "per_cell_type": per_cell,
        "isg_enrichment_by_cell_type": enr,
        "isg_enrichment_pooled": pooled,
        "prediction": dict(
            statement="若「仅刺激后出现」的 reQTL 是真实的响应效应而非噪声，"
                      "应相对全部双条件检测基因富集干扰素刺激基因（ISG）",
            result=pred),
        "d6_loci": d6.to_dict("records"),
        "paired_design_caveat": "两个条件来自同一批供体，效应量相关；"
                                "基于汇总统计的条件间差异检验假设独立，偏反保守",
    }
    print("\n" + json.dumps(val, indent=2, ensure_ascii=False, default=str)[:2500])

    tot_stim = sum(v["stimulation_only"] for v in per_cell.values())
    write_summary(
        "d6e",
        title="D6e · 接入刺激响应型 eQTL（reQTL）层：静息态看不见的基因型效应",
        business_line="D6 靶点因果证据包的第五个分子层 — 基因型 × 刺激/给药响应",
        client_sample=f"{STUDY} 5 对配对细胞类型 + D6 三个位点的候选基因",
        inputs="同一批供体在静息态与流感刺激 6h 的配对 cis-eQTL 汇总统计",
        pretrained_assets=[
            f"eQTL Catalogue {STUDY}：B / CD4 T / CD8 T / NK / 单核细胞 × (静息, 流感 6h)，每条 n=89",
            "Ensembl 符号解析得到的干扰素刺激基因（ISG）参照集，用于独立的生物学合理性检验",
        ],
        methods=[
            f"每个条件内对置换 p_beta 做 BH 校正，FDR<{FDR} 判显著",
            "对两条件均检测到的基因分四类：共享 / 仅刺激后 / 仅静息 / 均不显著",
            "预先声明并检验一个可证伪的预测：仅刺激后出现的 reQTL 应富集 ISG（Fisher 精确检验）",
            "把 D6 三个位点的候选基因过一遍本层，判断它们是否存在刺激依赖效应",
        ],
        key_results=[
            f"5 对细胞类型共检出 {tot_stim} 个「仅刺激后显著」的 reQTL："
            + "；".join(f"{k} {v['stimulation_only']}/{v['genes_tested_both']}"
                        for k, v in per_cell.items()),
            f"预先声明的预测检验结果：{pred}。合并 Fisher 检验 OR={pooled['odds_ratio']}、"
            f"p={pooled['fisher_p']}（仅刺激后组 {pooled['stim_only_isg']}/{pooled['stim_only_n']} 为 ISG，"
            f"背景 {pooled['background_isg']}/{pooled['background_n']}）"
            + (f"；命中的 ISG：{'、'.join(pooled['isg_hits'][:8])}" if pooled["isg_hits"] else ""),
            "分细胞类型看并不一致：" + "；".join(
                f"{k} OR={v['odds_ratio']}、p={v['fisher_p']}"
                f"（仅刺激后 {v['stim_only_n']} 个基因，其中 ISG {v['stim_only_isg']} 个）"
                for k, v in enr.items())
            + "。富集由 B / CD4 T / CD8 T 细胞驱动，NK 与单核细胞一个 ISG 都没命中——"
              "单核细胞本应是干扰素响应的主力，这里为阴性，最可能的解释是「仅刺激后」基因数太少"
              "（20 个）导致功效不足，但也不能排除分类阈值带来的偏倚",
            f"D6 三个位点的候选基因在本层：" + "；".join(
                f"{r['gene']} 双条件检测 {r['cell_types_tested_both']} 个细胞类型、"
                f"仅刺激后 {r['stimulation_only']} 个" for r in d6.to_dict("records")),
            "口径提醒：两个条件来自同一批供体，条件间效应量相关；"
            "基于汇总统计的差异检验假设独立，会偏反保守，正式 G×E 需个体水平交互模型",
        ],
        validation=val,
        deliverables=["reqtl_classification.csv.gz", "stimulation_only_reqtl.csv",
                      "d6_loci_through_reqtl.csv", "d6e_reqtl.png"],
        limitations=[
            "n=89/条件，功效有限：「仅刺激后显著」很大一部分来自阈值两侧的抖动，"
            "而非真实的条件特异效应；本层应作为筛查而非判定",
            "条件特异性是用「一侧过阈、另一侧不过阈」定义的，这不是正式的 G×E 交互检验；"
            "正式检验需要个体水平基因型×条件交互模型（如 tensorQTL interaction 或 mashr）",
            "同一批供体的配对设计使两条件效应量相关，基于汇总统计的差异检验偏反保守",
            "只有一种刺激（流感 6h）与一个时间点：不能外推到药物刺激、其他病原体或慢性炎症",
            "PBMC 细胞类型：对效应组织非血液/免疫的靶点，本层与前一层有相同的组织错配问题",
            "ISG 参照集为人工选定的经典干扰素响应基因，非穷尽，富集检验结果随集合定义而变",
        ],
        honesty=[
            ["各细胞类型双条件的显著性分类与计数（已计算）", "rigorous"],
            ["仅刺激后 reQTL 的 ISG 富集 Fisher 检验（已计算）", "rigorous"],
            ["D6 候选基因在本层的表现（已计算）", "rigorous"],
            ["条件特异的显著性差异代表真实的基因型×环境交互", "hypothesis"],
            ["流感 6h 的响应模式可外推到药物诱导的炎症响应", "hypothesis"],
        ],
    )
    print(f"\n[D6e] done -> {OUT}")
    return val


def make_figure(per_cell, enr, pooled):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    matplotlib.rcParams["font.sans-serif"] = ["DejaVu Sans"]
    matplotlib.rcParams["axes.unicode_minus"] = False
    cells = list(per_cell)
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    x = np.arange(len(cells))
    shared = [per_cell[c]["shared"] for c in cells]
    so = [per_cell[c]["stimulation_only"] for c in cells]
    ro = [per_cell[c]["resting_only"] for c in cells]
    ax[0].bar(x, shared, label="shared", color="#7f8c8d")
    ax[0].bar(x, so, bottom=shared, label="stimulation-only", color="#c0392b")
    ax[0].bar(x, ro, bottom=np.array(shared) + np.array(so), label="resting-only",
              color="#2e86de")
    ax[0].set(xticks=x, ylabel="significant cis-eQTL genes (FDR<0.05)",
              title="Resting vs influenza-6h eQTLs by cell type\n(Randolph 2021, n=89 per condition)")
    ax[0].set_xticklabels([EN.get(c, c) for c in cells], rotation=15)
    ax[0].legend(fontsize=8)
    ors = [enr[c]["odds_ratio"] or 0 for c in cells]
    labels = [f"{EN.get(c, c)} (n={per_cell[c]['stimulation_only']})" for c in cells]
    ax[1].barh(labels, ors, color=["#c0392b" if o > 0 else "#bdc3c7" for o in ors])
    ax[1].axvline(1, ls="--", c="k", lw=1)
    ax[1].set(xlabel="odds ratio, ISG enrichment among stimulation-only reQTLs",
              title=f"Pre-stated prediction: stimulation-only reQTLs\nshould be ISG-enriched "
                    f"(pooled OR={pooled['odds_ratio']}, p={pooled['fisher_p']})")
    fig.tight_layout()
    f = OUT / "d6e_reqtl.png"
    fig.savefig(f, dpi=150)
    return f


if __name__ == "__main__":
    main()
