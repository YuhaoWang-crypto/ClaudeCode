"""D2 · 编码/非编码变异 AI 致病性重注释 (Illumina ② PrimateAI-3D / SpliceAI / PromoterAI
+ Connected Annotations  ->  open "multi-model consensus" replacement).

Pretrained assets used (no training on client data):
  AlphaMissense, CADD, REVEL, ESM1b, SpliceAI (all via Ensembl VEP REST plugins),
  ESM2-650M (run locally, wt-marginal LLR), GERP conservation.
Benchmark: ClinVar (>=1 star) P/LP vs B/LB missense in 11 genes; ensemble with
leave-one-GENE-out CV. Client: ClinVar VUS missense list -> reclassification priority.

Run: python3 -m illumina_cro.d2_variant_ai
"""
from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd

from ._clinvar import clinvar_table
from .common import CACHE, first_num, http_get, outdir, pick_tx, vep_region, write_summary

DEMO = "d2"
GENES = ["TP53", "MSH2", "BRCA1", "MECP2", "VHL", "GRIN2B", "FOXG1", "TSC2", "CDKL5", "ENG", "KCNB1"]
N_PER_CLASS = 110       # cap per gene per class (P / B)
N_VUS = 220
N_SPLICE_PER_CLASS = 150
SEED = 7

# ClinGen SVI calibrated thresholds (Pejaver et al., AJHG 2022, PMID 36413997)
REVEL_T = {"PP3_Strong": 0.932, "PP3_Moderate": 0.773, "PP3_Supporting": 0.644,
           "BP4_Supporting": 0.290, "BP4_Moderate": 0.183, "BP4_Strong": 0.016}
CADD_T = {"PP3_Moderate": 28.1, "PP3_Supporting": 25.3, "BP4_Supporting": 22.7, "BP4_Moderate": 17.3}
SCORES = ["alphamissense", "revel", "cadd_phred", "esm1b", "esm2_llr", "conservation", "sift", "polyphen"]
# direction: +1 higher = more pathogenic
DIRECTION = {"alphamissense": 1, "revel": 1, "cadd_phred": 1, "esm1b": -1, "esm2_llr": -1,
             "conservation": 1, "sift": -1, "polyphen": 1, "spliceai_max": 1, "consensus_logo": 1, "consensus_withREVEL_logo": 1, "consensus_rankavg": 1}


# --------------------------------------------------------------------------- data
def select_variants():
    cv = clinvar_table()
    snv = cv[(cv.vclass == "single_nucleotide_variant") & cv.gene.isin(GENES)]
    mis = snv[snv.mc.str.contains("missense_variant", na=False)
              & ~snv.mc.str.contains("splice", na=False)]
    rng = np.random.default_rng(SEED)
    parts = []
    for g in GENES:
        for s in ("P", "B"):
            x = mis[(mis.gene == g) & (mis.sig == s)]
            parts.append(x.sample(min(len(x), N_PER_CLASS), random_state=SEED))
    bench = pd.concat(parts)
    vus = mis[(mis.sig == "VUS") & (mis.stars >= 1)]
    vus = vus.sample(min(len(vus), N_VUS), random_state=SEED)
    # splice benchmark: intronic / splice-region SNVs, not missense
    # NON-canonical only (exclude +/-1,2 donor/acceptor, which are trivially separable)
    spl = snv[snv.mc.str.contains("intron_variant|splice_region", na=False)
              & ~snv.mc.str.contains("missense|nonsense|synonymous|splice_donor_variant|splice_acceptor_variant", na=False)]
    sp = []
    for s in ("P", "B"):
        x = spl[spl.sig == s]
        sp.append(x.sample(min(len(x), N_SPLICE_PER_CLASS), random_state=SEED))
    splice = pd.concat(sp)
    del rng
    return bench, vus, splice


def annotate(df: pd.DataFrame) -> pd.DataFrame:
    inp = [f"{r.chrom} {r.pos} {r.id} {r.ref} {r.alt} . . ." for r in df.itertuples()]
    recs = vep_region(inp)
    rows = {}
    for rec in recs:
        t = pick_tx(rec)
        sp = t.get("spliceai") or {}
        am = t.get("alphamissense") or {}
        hgvsp = t.get("hgvsp") or ""
        rows[str(rec.get("id"))] = dict(
            vep_gene=t.get("gene_symbol"), consequence=",".join(t.get("consequence_terms", [])),
            transcript=t.get("transcript_id"), mane=bool(t.get("mane_select")),
            hgvsc=t.get("hgvsc"), hgvsp=hgvsp, ensp=hgvsp.split(":")[0] if hgvsp else None,
            protein_start=t.get("protein_start"), amino_acids=t.get("amino_acids"),
            alphamissense=am.get("am_pathogenicity"), am_class=am.get("am_class"),
            revel=first_num(t.get("revel_score")), cadd_phred=t.get("cadd_phred"),
            esm1b=first_num(t.get("esm1b_score")), conservation=t.get("conservation"),
            sift=t.get("sift_score"), polyphen=t.get("polyphen_score"),
            spliceai_max=max([sp.get(k, 0) or 0 for k in ("DS_AG", "DS_AL", "DS_DG", "DS_DL")]) if sp else None,
        )
    ann = pd.DataFrame.from_dict(rows, orient="index")
    ann.index.name = "id"
    out = df.copy()
    out["id"] = out["id"].astype(str)
    return out.merge(ann, left_on="id", right_index=True, how="left")


# --------------------------------------------------------------------------- ESM2
def protein_seq(ensp: str) -> str:
    ensp = ensp.split(".")[0]
    j = http_get(f"https://rest.ensembl.org/sequence/id/{ensp}", params={"type": "protein"})
    return j["seq"]


def esm2_llr(df: pd.DataFrame) -> pd.Series:
    """wt-marginal log-likelihood ratio log p(mut) - log p(wt) (Meier et al. 2021)."""
    import torch
    import esm
    torch.set_num_threads(2)
    os.environ.setdefault("TORCH_HOME", str(CACHE / "torch"))
    torch.hub.set_dir(str(CACHE / "torch" / "hub"))
    cache_f = CACHE / "esm2_logp.json"
    cache = json.loads(cache_f.read_text()) if cache_f.exists() else {}
    model = alphabet = None
    out = pd.Series(np.nan, index=df.index)
    aa3 = {}
    for ensp, sub in df.dropna(subset=["ensp"]).groupby("ensp"):
        seq = protein_seq(ensp)
        if ensp not in cache:
            if model is None:
                model, alphabet = esm.pretrained.esm2_t33_650M_UR50D()
                model.eval()
                bc = alphabet.get_batch_converter()
            L, W = len(seq), 1022
            logp = np.zeros((L, 33), dtype=np.float32)
            starts = [0] if L <= W else list(range(0, L - W, W // 2)) + [L - W]
            best = np.full(L, -1.0)
            for s in starts:
                _, _, tok = bc([("p", seq[s:s + W])])
                with torch.no_grad():
                    lg = torch.log_softmax(model(tok)["logits"][0, 1:-1], -1).numpy()
                for i in range(lg.shape[0]):
                    centr = min(i, lg.shape[0] - 1 - i)  # distance to window edge
                    if centr > best[s + i]:
                        best[s + i] = centr
                        logp[s + i] = lg[i]
            cache[ensp] = {"seq": seq, "logp": logp.round(4).tolist()}
            cache_f.write_text(json.dumps(cache))
            print(f"  ESM2 scored {ensp} L={L} windows={len(starts)}", flush=True)
        if alphabet is None:
            import esm as _e
            alphabet = _e.data.Alphabet.from_architecture("ESM-1b")
        lp = np.array(cache[ensp]["logp"])
        for idx, r in sub.iterrows():
            try:
                wt, mt = r.amino_acids.split("/")
                p = int(r.protein_start) - 1
            except Exception:
                continue
            if p >= len(seq) or seq[p] != wt or len(mt) != 1:
                aa3[idx] = "ref_mismatch"
                continue
            out[idx] = lp[p, alphabet.get_idx(mt)] - lp[p, alphabet.get_idx(wt)]
    n_bad = sum(1 for v in aa3.values() if v == "ref_mismatch")
    print(f"  ESM2: {out.notna().sum()} scored, {n_bad} reference-AA mismatches", flush=True)
    return out


# --------------------------------------------------------------------------- metrics
def auc_table(df, cols, label="y"):
    from sklearn.metrics import average_precision_score, roc_auc_score
    rows = []
    for c in cols:
        x = df[[c, label, "gene"]].dropna()
        if x[label].nunique() < 2:
            continue
        s = x[c] * DIRECTION.get(c, 1)
        r = {"score": c, "n": len(x), "coverage": len(x) / len(df),
             "AUROC": roc_auc_score(x[label], s), "AUPRC": average_precision_score(x[label], s)}
        per = []
        for g, gx in x.groupby("gene"):
            if gx[label].nunique() == 2 and gx[label].value_counts().min() >= 5:
                per.append(roc_auc_score(gx[label], gx[c] * DIRECTION.get(c, 1)))
        r["median_per_gene_AUROC"] = float(np.median(per)) if per else np.nan
        rows.append(r)
    return pd.DataFrame(rows).sort_values("AUROC", ascending=False)


def ensemble_logo(df, feats):
    """Logistic regression, leave-one-gene-out; missing -> train median + indicator."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler

    def design(d, med):
        X = d[feats].astype(float).copy()
        for f in feats:
            X[f + "_na"] = X[f].isna().astype(float)
            X[f] = X[f].fillna(med[f])
        return X.values

    pred = pd.Series(np.nan, index=df.index)
    for g in df.gene.unique():
        tr, te = df[df.gene != g], df[df.gene == g]
        med = tr[feats].astype(float).median()
        sc = StandardScaler().fit(design(tr, med))
        m = LogisticRegression(C=1.0, max_iter=2000).fit(sc.transform(design(tr, med)), tr.y)
        pred[te.index] = m.predict_proba(sc.transform(design(te, med)))[:, 1]
    med = df[feats].astype(float).median()
    sc = StandardScaler().fit(design(df, med))
    full = LogisticRegression(C=1.0, max_iter=2000).fit(sc.transform(design(df, med)), df.y)
    return pred, (full, sc, med)


def acmg_pp3(r):
    """ClinGen-calibrated computational evidence (REVEL primary, CADD fallback)."""
    if pd.notna(r.revel):
        v = r.revel
        for k in ("PP3_Strong", "PP3_Moderate", "PP3_Supporting"):
            if v >= REVEL_T[k]:
                return k + f" (REVEL={v:.3f})"
        for k in ("BP4_Strong", "BP4_Moderate", "BP4_Supporting"):
            if v <= REVEL_T[k]:
                return k + f" (REVEL={v:.3f})"
        return f"indeterminate (REVEL={v:.3f})"
    if pd.notna(r.cadd_phred):
        v = r.cadd_phred
        for k in ("PP3_Moderate", "PP3_Supporting"):
            if v >= CADD_T[k]:
                return k + f" (CADD={v:.1f})"
        for k in ("BP4_Moderate", "BP4_Supporting"):
            if v <= CADD_T[k]:
                return k + f" (CADD={v:.1f})"
        return f"indeterminate (CADD={v:.1f})"
    return "no score"


# --------------------------------------------------------------------------- figure
def roc_figure(df, cols, pred_col, path, splice=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from sklearn.metrics import roc_auc_score, roc_curve
    n = 2 if splice is not None else 1
    fig, axes = plt.subplots(1, n, figsize=(6.2 * n, 5.4))
    axes = np.atleast_1d(axes)
    ax = axes[0]
    for c in cols + [pred_col]:
        x = df[[c, "y"]].dropna()
        s = x[c] * DIRECTION.get(c, 1)
        fpr, tpr, _ = roc_curve(x.y, s)
        lw = 3 if c == pred_col else 1.4
        ax.plot(fpr, tpr, lw=lw, label=f"{c} AUROC={roc_auc_score(x.y, s):.3f} (n={len(x)})")
    ax.plot([0, 1], [0, 1], "k:", lw=0.8)
    ax.set(xlabel="False positive rate", ylabel="True positive rate",
           title="ClinVar missense P/LP vs B/LB (11 genes)")
    ax.legend(fontsize=7.5, loc="lower right")
    if splice is not None:
        ax = axes[1]
        for c in ["spliceai_max", "cadd_phred", "conservation"]:
            x = splice[[c, "y"]].dropna()
            if x.y.nunique() < 2:
                continue
            fpr, tpr, _ = roc_curve(x.y, x[c])
            ax.plot(fpr, tpr, label=f"{c} AUROC={roc_auc_score(x.y, x[c]):.3f} (n={len(x)})")
        ax.plot([0, 1], [0, 1], "k:", lw=0.8)
        ax.set(xlabel="False positive rate", title="ClinVar non-canonical intronic/splice-region SNVs")
        ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# --------------------------------------------------------------------------- main
def main():
    od = outdir(DEMO)
    print("[D2] selecting ClinVar variants ...", flush=True)
    bench, vus, splice = select_variants()
    print(f"  bench={len(bench)} vus={len(vus)} splice={len(splice)}", flush=True)
    print("[D2] VEP REST annotation (AlphaMissense/CADD/REVEL/ESM1b/SpliceAI) ...", flush=True)
    allv = annotate(pd.concat([bench.assign(set="bench"), vus.assign(set="vus")]).reset_index(drop=True))
    allv = allv[allv.consequence.str.contains("missense", na=False)].copy()
    print("[D2] ESM2-650M local inference ...", flush=True)
    allv["esm2_llr"] = esm2_llr(allv)
    allv["y"] = (allv.sig == "P").astype(int)
    b = allv[allv.set == "bench"].copy()
    v = allv[allv.set == "vus"].copy()

    feats = ["alphamissense", "revel", "cadd_phred", "esm1b", "esm2_llr", "conservation"]
    b["consensus_withREVEL_logo"], _ = ensemble_logo(b, feats)
    # primary consensus drops REVEL (ClinVar-adjacent training labels, 10% missing)
    feats = ["alphamissense", "cadd_phred", "esm1b", "esm2_llr", "conservation"]
    b["consensus_logo"], (model, sc, med) = ensemble_logo(b, feats)
    # label-free consensus: mean percentile rank of 5 pretrained scores (no fitting at all)
    rank_feats = ["alphamissense", "cadd_phred", "esm1b", "esm2_llr", "revel"]
    ref = pd.concat([b, v])
    def rank_avg(d):
        pr = [d[f].astype(float).map(lambda x, f=f: np.nan if pd.isna(x) else
              (ref[f].dropna().astype(float) * DIRECTION[f] <= x * DIRECTION[f]).mean()) for f in rank_feats]
        return pd.concat(pr, axis=1).mean(axis=1)
    b["consensus_rankavg"] = rank_avg(b)
    v["consensus_rankavg"] = rank_avg(v)
    tab = auc_table(b, SCORES + ["consensus_logo", "consensus_withREVEL_logo", "consensus_rankavg"])
    tab.to_csv(od / "benchmark_auc.csv", index=False)
    b.to_csv(od / "benchmark_variants_scored.csv", index=False)
    print(tab.to_string(index=False), flush=True)

    # per-gene AUROC table
    from sklearn.metrics import roc_auc_score
    pg = []
    for g, gx in b.groupby("gene"):
        r = {"gene": g, "n_P": int(gx.y.sum()), "n_B": int((1 - gx.y).sum())}
        for c in ["alphamissense", "revel", "esm2_llr", "consensus_logo"]:
            x = gx[[c, "y"]].dropna()
            r[c] = roc_auc_score(x.y, x[c] * DIRECTION.get(c, 1)) if x.y.nunique() == 2 else np.nan
        pg.append(r)
    pg = pd.DataFrame(pg)
    pg.to_csv(od / "per_gene_auroc.csv", index=False)

    # splice benchmark
    print("[D2] splice benchmark ...", flush=True)
    sp = annotate(splice.reset_index(drop=True))
    sp["y"] = (sp.sig == "P").astype(int)
    sp_tab = auc_table(sp.assign(gene=sp.gene.fillna("NA")), ["spliceai_max", "cadd_phred", "conservation"])
    sp_tab.to_csv(od / "splice_benchmark_auc.csv", index=False)
    sp.to_csv(od / "splice_variants_scored.csv", index=False)
    print(sp_tab.to_string(index=False), flush=True)

    roc_figure(b, ["alphamissense", "revel", "cadd_phred", "esm1b", "esm2_llr", "conservation"],
               "consensus_logo", od / "roc_benchmark.png", splice=sp)

    # client VUS report: final model trained on all benchmark genes
    def design(d):
        X = d[feats].astype(float).copy()
        for f in feats:
            X[f + "_na"] = X[f].isna().astype(float)
            X[f] = X[f].fillna(med[f])
        return X.values
    v["consensus_prob"] = model.predict_proba(sc.transform(design(v)))[:, 1]
    v["acmg_computational"] = v.apply(acmg_pp3, axis=1)
    v["model_agreement"] = (
        (v.alphamissense >= 0.564).astype(int) + (v.revel >= 0.644).astype(int)
        + (v.cadd_phred >= 25.3).astype(int) + (v.esm2_llr <= -7).astype(int))
    v["priority"] = np.select(
        [(v.consensus_prob >= 0.8) & (v.model_agreement >= 3),
         (v.consensus_prob <= 0.2) & (v.model_agreement <= 1)],
        ["高优先: 倾向致病, 建议功能验证/家系共分离", "倾向良性: 可降级复核"], "保持VUS: 模型分歧")
    cols = ["gene", "chrom", "pos", "ref", "alt", "id", "hgvsc", "hgvsp", "stars", "clndn",
            "alphamissense", "am_class", "revel", "cadd_phred", "esm1b", "esm2_llr", "conservation",
            "spliceai_max", "consensus_prob", "consensus_rankavg", "model_agreement", "acmg_computational", "priority"]
    vr = v.sort_values("consensus_prob", ascending=False)[cols]
    vr.to_csv(od / "client_vus_priority.csv", index=False)
    pc = vr.priority.value_counts().to_dict()
    print(pc, flush=True)

    # calibration of consensus on benchmark (LOGO predictions)
    bins = pd.cut(b.consensus_logo, [0, .2, .5, .8, 1.0], include_lowest=True)
    calib = b.groupby(bins, observed=True).y.agg(["mean", "size"]).reset_index()
    calib.to_csv(od / "consensus_calibration.csv", index=False)
    hi = b[b.consensus_logo >= 0.8]
    lo = b[b.consensus_logo <= 0.2]

    def g(c, k="AUROC"):
        x = tab[tab.score == c]
        return round(float(x[k].iloc[0]), 3) if len(x) else None

    sp_auc = sp_tab[sp_tab.score == "spliceai_max"].AUROC
    write_summary(
        DEMO,
        title="D2 · 编码/非编码变异 AI 致病性多模型共识重注释（PrimateAI-3D/SpliceAI 开源平替）",
        business_line="Illumina ② PrimateAI-3D / SpliceAI / PromoterAI + Connected Annotations",
        client_sample=f"客户 VCF = {len(vr)} 个 ClinVar VUS 错义变异（{len(GENES)} 个基因，≥1 星），模拟 ICL 疑难病例重分析",
        inputs="VCF (GRCh38) → Ensembl VEP REST + 本地 ESM2-650M",
        pretrained_assets=["AlphaMissense (VEP plugin)", "CADD v1.7 (VEP plugin)", "REVEL (dbNSFP)",
                           "ESM1b (dbNSFP)", "ESM2-650M 本地推理 (wt-marginal LLR)", "SpliceAI (VEP plugin)",
                           "GERP conservation", "ClinVar GRCh38 VCF (benchmark labels)",
                           "ClinGen SVI 校准阈值 (Pejaver 2022)"],
        methods=["ClinVar ≥1 星 P/LP vs B/LB 错义变异分层抽样（每基因每类 ≤110）",
                 "VEP REST 批量注释 6 个预训练分数；ESM2 一次前向 wt-marginal LLR，窗口化 >1022 aa，校验参考氨基酸",
                 "主共识 = 逻辑回归（AlphaMissense/CADD/ESM1b/ESM2/GERP）+ 缺失指示，leave-one-GENE-out 交叉验证；去掉 REVEL（训练标签与 ClinVar 重叠风险）",
                 "对照：含 REVEL 的 LR；零拟合秩平均共识（无任何标签拟合）",
                 "剪接基准：ClinVar 非经典内含子/剪接区 SNV（排除 ±1/2 经典位点），SpliceAI Δmax vs CADD/保守性",
                 "客户 VUS：共识概率 + 4 模型一致票数 + ClinGen 校准 PP3/BP4 证据强度 → 优先级"],
        key_results=[
            f"错义基准 n={len(b)}（P={int(b.y.sum())}, B={int((1-b.y).sum())}）：AlphaMissense AUROC={g('alphamissense')}，"
            f"REVEL={g('revel')}，CADD={g('cadd_phred')}，ESM1b={g('esm1b')}，本地 ESM2-650M={g('esm2_llr')}",
            f"多模型共识 LR（去 REVEL，LOGO CV）AUROC={g('consensus_logo')}，各基因中位 AUROC={g('consensus_logo', 'median_per_gene_AUROC')}；"
            f"含 REVEL 版本={g('consensus_withREVEL_logo')}；零拟合秩平均共识={g('consensus_rankavg')}",
            f"单模型最佳为 AlphaMissense（各基因中位 AUROC={g('alphamissense', 'median_per_gene_AUROC')}）；共识的增益主要体现在基因内排序与模型分歧检出，而非池化 AUROC",
            f"共识≥0.8 区间实际致病比例 {hi.y.mean():.2%}（n={len(hi)}）；≤0.2 区间致病比例 {lo.y.mean():.2%}（n={len(lo)}）",
            f"非经典剪接位点基准（排除 ±1/2 供体/受体）n={len(sp)}：SpliceAI Δmax AUROC={round(float(sp_auc.iloc[0]),3) if len(sp_auc) else 'NA'}",
            f"客户 {len(vr)} 个 VUS 分层：" + "；".join(f"{k} {n}" for k, n in pc.items()),
        ],
        validation={"missense_bench_n": len(b), "AUROC": tab.set_index("score").AUROC.round(3).to_dict(),
                    "AUPRC": tab.set_index("score").AUPRC.round(3).to_dict(),
                    "splice_AUROC": sp_tab.set_index("score").AUROC.round(3).to_dict(),
                    "per_gene": pg.round(3).to_dict(orient="records"),
                    "consensus_calibration": calib.astype(str).to_dict(orient="records")},
        deliverables=["benchmark_auc.csv", "per_gene_auroc.csv", "benchmark_variants_scored.csv",
                      "splice_benchmark_auc.csv", "roc_benchmark.png", "client_vus_priority.csv",
                      "consensus_calibration.csv"],
        limitations=[
            "标签循环性：REVEL 训练集（HGMD/EVS）与 ClinVar 有重叠；AlphaMissense 阈值在 ClinVar 上校准；CADD/ESM 较干净（ESM2 完全无监督）——REVEL 与共识的 AUROC 可能偏乐观",
            "ClinVar 抽样偏倚：P/B 在基因内不平衡、良性多为常见变异，人群频率本身即强信号；per-gene AUROC 更可靠",
            "共识模型只在 11 个基因上训练，跨基因族外推需重新验证；结论为研究级优先级，不构成临床分类",
            "非编码启动子/增强子（PromoterAI/AlphaGenome 平替）未纳入本 demo：AlphaGenome 需 API key，Borzoi/Enformer 需 GPU",
            "VUS 重分类需结合 PS3 功能实验、PS4/PM2 人群证据与家系共分离，计算证据最多到 PP3_Strong",
        ],
        honesty=[
            ["开源预训练模型（AlphaMissense/ESM2/CADD）在 ClinVar 错义基准上 AUROC 可量化复现", "rigorous"],
            ["共识模型 LOGO CV 指标（基因外推）", "rigorous"],
            ["REVEL/共识 AUROC 可能受 ClinVar 标签循环性抬高", "hypothesis"],
            ["客户 VUS 优先级排序可用于实验资源分配，但不是 ACMG 最终分类", "demo-only"],
        ],
    )
    print("[D2] done ->", od)


if __name__ == "__main__":
    main()
