"""D7 — ancestry-calibrated PRS + genotype imputation on a single client sample.

Open analogue of Illumina line (7): PRS Predict module (Allelica) + Imputation engine.

RESEARCH-USE DEMO ONLY: a PRS computed this way is not a clinical risk assessment.

  F0/F1 assets : PGS Catalog harmonised scoring files (published, locked weights),
                 1000G 30x phased panel (3202 samples) as both ancestry reference and
                 imputation haplotype reference.
  F2/F3        : the published PRS weights themselves are the "pretrained model";
                 a kNN ancestry classifier trained on reference PCs.
  Methods      : allele-aware dosage scoring, PCA + kNN ancestry, per-ancestry percentile
                 calibration, Li-Stephens HMM imputation with concordance benchmarking.
  Client       : HG00403 (CHS).
"""
from __future__ import annotations

import gzip
import json

import numpy as np
import pandas as pd

from .common import CACHE, KG_HC, download, http_get, kg_samples, outdir, write_summary

CLIENT = "HG00403"
SCORES = ["PGS000004", "PGS000011", "PGS000031", "PGS000065"]
# breast cancer 313 (Mavaddat 2019), CAD 50, T2D 62, LDL-C 103 — published locked weights
MAX_VARIANTS = 2500
IMP_REGION = ("chr20", 32_000_000, 34_000_000)
PCA_REGIONS = [("chr2", 30_000_000, 36_000_000), ("chr8", 60_000_000, 66_000_000),
               ("chr15", 50_000_000, 56_000_000)]
OUT = outdir("d7")
RNG = np.random.default_rng(7)


# --------------------------------------------------------------------- PRS
def load_pgs(pgs_id):
    meta = http_get(f"https://www.pgscatalog.org/rest/score/{pgs_id}")
    url = meta["ftp_harmonized_scoring_files"]["GRCh38"]["positions"]
    p = download(url, f"{pgs_id}_hmPOS_GRCh38.txt.gz")
    rows, hdr = [], None
    with gzip.open(p, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            if hdr is None:
                hdr = line.rstrip("\n").split("\t")
                continue
            rows.append(line.rstrip("\n").split("\t"))
    df = pd.DataFrame(rows, columns=hdr)
    df = df[df.hm_chr.notna() & (df.hm_chr != "") & (df.hm_pos != "")]
    df["chrom"] = "chr" + df.hm_chr.astype(str)
    df["pos"] = df.hm_pos.astype(int)
    df["effect_allele"] = df.effect_allele.str.upper()
    oa = "other_allele" if "other_allele" in df else "hm_inferOtherAllele"
    df["other_allele"] = df[oa].astype(str).str.upper() if oa in df else ""
    df["weight"] = df.effect_weight.astype(float)
    df = df[df.chrom.str.match(r"chr(\d+|X)$")]
    return meta, df[["chrom", "pos", "effect_allele", "other_allele", "weight"]].reset_index(drop=True)


def _windows(positions, gap=15_000):
    """Merge sorted positions into fetch windows so we never scan a whole chromosome."""
    w, start, prev = [], positions[0], positions[0]
    for p in positions[1:]:
        if p - prev > gap:
            w.append((start, prev))
            start = p
        prev = p
    w.append((start, prev))
    return w


_TBX = {}


def tabix(chrom):
    """Raw bgzip/tabix reader: ~1000x faster than pysam per-sample genotype decoding."""
    import os
    import pysam
    if chrom not in _TBX:
        cwd = os.getcwd()
        os.chdir(CACHE)
        try:
            _TBX[chrom] = pysam.TabixFile(KG_HC.format(chrom=chrom))
        finally:
            os.chdir(cwd)
    return _TBX[chrom]


def panel_samples():
    t = tabix("chr20")
    for h in t.header:
        if h.startswith("#CHROM"):
            return h.rstrip().split("\t")[9:]
    raise RuntimeError("no #CHROM header")


def line_pos(line):
    """Position only, without touching the 3202 genotype columns."""
    t1 = line.index("\t")
    return int(line[t1 + 1:line.index("\t", t1 + 1)])


def parse_line(line, n):
    """-> (pos, ref, alts, info, hap0, hap1) with haplotype allele-index arrays."""
    f = line.split("\t", 9)
    b = np.frombuffer(f[9].encode(), dtype=np.uint8)
    if len(b) == 4 * n - 1:                       # single-digit allele indices, fixed stride
        h0, h1 = b[0::4] - 48, b[2::4] - 48
    else:                                         # multiallelic >9 alts: slow but rare
        cols = f[9].split("\t")
        h0 = np.array([int(c.split("|")[0].replace(".", "0")) for c in cols], np.int16)
        h1 = np.array([int(c.split("|")[1].replace(".", "0")) for c in cols], np.int16)
    return int(f[1]), f[3], f[4].split(","), f[7], h0, h1


def info_af(info):
    ac = an = None
    for kv in info.split(";"):
        if kv.startswith("AC="):
            ac = sum(float(x) for x in kv[3:].split(","))
        elif kv.startswith("AN="):
            an = float(kv[3:].split(",")[0])
    return (ac / an) if (ac and an) else None


def score_cohort(w, samples):
    """Dosage x weight over all samples; returns (scores, n_matched, n_total)."""
    n = len(samples)
    score = np.zeros(n)
    matched = 0
    for chrom, grp in w.groupby("chrom"):
        try:
            t = tabix(chrom)
        except Exception:
            continue
        want = {}
        for _, r in grp.iterrows():
            want.setdefault(int(r.pos), []).append(r)
        done = set()
        for lo, hi in _windows(sorted(want)):
            for line in t.fetch(chrom, lo - 1, hi + 1):
                pos = line_pos(line)
                if pos not in want or pos in done:
                    continue
                _, ref, alts, info, h0, h1 = parse_line(line, n)
                for r in want[pos]:
                    ea, oa = r.effect_allele, r.other_allele
                    if ea in alts and (ref == oa or oa in ("", "nan", "NA", "None")):
                        ai, sign = alts.index(ea) + 1, 1.0
                    elif ea == ref and oa in alts:
                        ai, sign = alts.index(oa) + 1, -1.0
                    else:
                        continue
                    done.add(pos)
                    matched += 1
                    dos = (h0 == ai).astype(float) + (h1 == ai)
                    score += r.weight * (dos if sign > 0 else (2.0 - dos))
                    break
    return score, matched, len(w)


# --------------------------------------------------------------------- PCA / ancestry
def common_genotype_matrix(regions, maf=0.05, thin=8):
    samples = panel_samples()
    n = len(samples)
    blocks = []
    for chrom, lo, hi in regions:
        t = tabix(chrom)
        rows, k = [], 0
        for line in t.fetch(chrom, lo, hi):
            f = line.split("\t", 8)
            if len(f[3]) != 1 or len(f[4]) != 1:
                continue
            af = info_af(f[7])
            if af is None or min(af, 1 - af) < maf:
                continue
            k += 1
            if k % thin:
                continue
            _, _, _, _, h0, h1 = parse_line(line, n)
            rows.append((h0 == 1).astype(np.float32) + (h1 == 1))
        blocks.append(np.array(rows, np.float32))
        print(f"  PCA block {chrom}:{lo//10**6}-{hi//10**6}Mb -> {len(rows)} SNPs")
    return samples, np.vstack(blocks)


def pca_knn(samples, G, meta, k=10):
    p = G.mean(1) / 2
    keep = (p > 0.01) & (p < 0.99)
    X = ((G[keep] - 2 * p[keep, None]) / np.sqrt(2 * p[keep, None] * (1 - p[keep, None]))).T
    X -= X.mean(0)
    U, S, _ = np.linalg.svd(X, full_matrices=False)
    PC = U[:, :10] * S[:10]
    lab = meta.set_index("sample").superpop.reindex(samples).values
    # leave-one-out kNN on PC1-6
    Z = PC[:, :6]
    d2 = ((Z[:, None, :] - Z[None, :, :]) ** 2).sum(-1)
    np.fill_diagonal(d2, np.inf)
    nn = np.argsort(d2, 1)[:, :k]
    pred = np.array([pd.Series(lab[row]).mode()[0] for row in nn])
    acc = float((pred == lab).mean())
    return PC, lab, pred, acc, int(keep.sum())


# --------------------------------------------------------------------- imputation
def li_stephens_impute(H_ref, obs_idx, obs_hap, Ne=20000.0, cm_per_mb=1.0, positions=None,
                       mu=1e-3):
    """Forward-backward over reference haplotypes (Li & Stephens 2003 copying model).

    H_ref  [n_ref, n_sites] 0/1 reference haplotypes
    obs_idx indices of observed (array-like) sites; obs_hap their 0/1 values
    returns posterior alt-allele probability at every site
    """
    n_ref, n_sites = H_ref.shape
    pos = positions if positions is not None else np.arange(n_sites)
    # emission only at observed sites
    obs = np.full(n_sites, -1)
    obs[obs_idx] = obs_hap
    # transition: recombination prob between consecutive sites
    d = np.diff(pos) / 1e6 * cm_per_mb / 100.0          # Morgans
    rho = 1.0 - np.exp(-4 * Ne * np.maximum(d, 1e-9) / n_ref)
    alpha = np.full(n_ref, 1.0 / n_ref)
    A = np.zeros((n_sites, n_ref))
    for j in range(n_sites):
        if j > 0:
            r = rho[j - 1]
            alpha = alpha * (1 - r) + r / n_ref * alpha.sum()
        if obs[j] >= 0:
            e = np.where(H_ref[:, j] == obs[j], 1 - mu, mu)
            alpha = alpha * e
        s = alpha.sum()
        alpha = alpha / s if s > 0 else np.full(n_ref, 1.0 / n_ref)
        A[j] = alpha
    beta = np.full(n_ref, 1.0)
    B = np.zeros((n_sites, n_ref))
    B[-1] = beta
    for j in range(n_sites - 2, -1, -1):
        r = rho[j]
        b = beta
        if obs[j + 1] >= 0:
            e = np.where(H_ref[:, j + 1] == obs[j + 1], 1 - mu, mu)
            b = b * e
        beta = b * (1 - r) + r / n_ref * b.sum()
        beta = beta / max(beta.sum(), 1e-300) * n_ref
        B[j] = beta
    P = A * B
    P /= P.sum(1, keepdims=True)
    return (P * H_ref.T).sum(1)        # P[site, ref] x H_ref[ref, site]


def imputation_benchmark(test_samples, meta, every=10, n_sites_max=1500):
    chrom, lo, hi = IMP_REGION
    samples = panel_samples()
    n = len(samples)
    sidx = {s: i for i, s in enumerate(samples)}
    H, afs, pos = [], [], []
    for line in tabix(chrom).fetch(chrom, lo, hi):
        f = line.split("\t", 8)
        if len(f[3]) != 1 or len(f[4]) != 1:
            continue
        af = info_af(f[7])
        if af is None or min(af, 1 - af) < 0.005:
            continue
        p, ref, alts, info, h0, h1 = parse_line(line, n)
        H.append(np.stack([(h0 == 1).astype(np.int8), (h1 == 1).astype(np.int8)], 1))
        afs.append(af)
        pos.append(p)
    H = np.stack(H, 1)                       # [sample, site, 2]
    afs, pos = np.array(afs), np.array(pos)
    if len(pos) > n_sites_max:
        sel = np.linspace(0, len(pos) - 1, n_sites_max).astype(int)
        H, afs, pos = H[:, sel], afs[sel], pos[sel]
    print(f"  imputation panel: {H.shape[1]} sites, {H.shape[0]} samples")
    obs_idx = np.arange(0, H.shape[1], every)
    mask = np.ones(H.shape[1], bool)
    mask[obs_idx] = False
    rows = []
    rel = meta.set_index("sample")
    for s in test_samples:
        i = sidx[s]
        fam = rel.loc[s, "FamilyID"] if "FamilyID" in rel.columns else None
        drop = {j for u, j in sidx.items()
                if u == s or (fam is not None and u in rel.index and rel.loc[u, "FamilyID"] == fam)}
        ref_rows = np.array([j for j in range(n) if j not in drop])
        Href = H[ref_rows].transpose(0, 2, 1).reshape(-1, H.shape[1])     # [2*nref, sites]
        d0 = li_stephens_impute(Href, obs_idx, H[i, obs_idx, 0], positions=pos)
        d1 = li_stephens_impute(Href, obs_idx, H[i, obs_idx, 1], positions=pos)
        dos_imp = d0 + d1
        truth = H[i].sum(1)
        major = np.where(afs > 0.5, 2.0, 0.0)
        for name, pred in (("li_stephens_hmm", dos_imp), ("major_allele_baseline", major)):
            for b0, b1 in ((0.005, 0.05), (0.05, 0.2), (0.2, 0.5)):
                m = mask & (np.minimum(afs, 1 - afs) >= b0) & (np.minimum(afs, 1 - afs) < b1)
                if m.sum() == 0:
                    continue
                hard = np.rint(pred[m])
                rows.append(dict(sample=s, superpop=rel.loc[s, "superpop"], method=name,
                                 maf_bin=f"{b0}-{b1}", n_sites=int(m.sum()),
                                 concordance=float((hard == truth[m]).mean()),
                                 dosage_r2=float(np.corrcoef(pred[m], truth[m])[0, 1] ** 2)
                                 if np.std(pred[m]) > 0 else np.nan,
                                 mean_abs_dosage_err=float(np.abs(pred[m] - truth[m]).mean())))
    return pd.DataFrame(rows), int(H.shape[1]), int(len(obs_idx))


# --------------------------------------------------------------------- main
def main():
    meta = kg_samples()
    samples = panel_samples()
    sp = meta.set_index("sample").superpop.reindex(samples)

    # ---- PRS (each score takes minutes of remote tabix; reuse a finished run)
    prs_cache, meta_cache = OUT / "prs_3202.csv", OUT / "prs_meta.json"
    if prs_cache.exists() and meta_cache.exists():
        prs = pd.read_csv(prs_cache)
        prs_meta = json.loads(meta_cache.read_text())
        if list(prs["sample"]) == samples and all(k in prs.columns for k in SCORES):
            print(f"[PRS] reusing cached scores for {', '.join(SCORES)}")
        else:
            prs = None
    else:
        prs = None
    if prs is None:
        prs_tbl, prs_meta = {}, {}
        for pgs in SCORES:
            m, w = load_pgs(pgs)
            sc, matched, tot = score_cohort(w, samples)
            prs_tbl[pgs] = sc
            prs_meta[pgs] = dict(trait=m["trait_reported"], n_variants=tot, n_matched=matched,
                                 coverage=round(matched / tot, 3),
                                 pgp=m.get("publication", {}).get("id"),
                                 ancestry_of_development=m.get("ancestry_distribution", {}))
            print(f"[{pgs}] {m['trait_reported']}: {matched}/{tot} variants matched")
        prs = pd.DataFrame(prs_tbl)
        prs.insert(0, "sample", samples)
        prs["superpop"] = sp.values
        prs.to_csv(prs_cache, index=False)
        meta_cache.write_text(json.dumps(prs_meta, indent=1, ensure_ascii=False))

    # ancestry calibration of the client's percentile
    client_rows = []
    for pgs in SCORES:
        v = prs[pgs].values
        c = float(prs.loc[prs["sample"] == CLIENT, pgs].iloc[0])
        glob = float((v < c).mean() * 100)
        eas = float((prs.loc[prs.superpop == "EAS", pgs].values < c).mean() * 100)
        z_glob = (c - v.mean()) / v.std()
        e = prs.loc[prs.superpop == "EAS", pgs].values
        z_eas = (c - e.mean()) / e.std()
        client_rows.append(dict(pgs_id=pgs, trait=prs_meta[pgs]["trait"], raw_score=c,
                                percentile_all_ancestries=round(glob, 1),
                                percentile_EAS_matched=round(eas, 1),
                                z_all=round(float(z_glob), 2), z_EAS=round(float(z_eas), 2),
                                percentile_shift=round(eas - glob, 1),
                                variant_coverage=prs_meta[pgs]["coverage"]))
    client = pd.DataFrame(client_rows)
    client.to_csv(OUT / f"client_{CLIENT}_prs.csv", index=False)

    # how badly does ancestry shift the raw distribution?
    shifts = {}
    for pgs in SCORES:
        g = prs.groupby("superpop")[pgs]
        shifts[pgs] = dict(mean_by_superpop={k: round(float(v), 4) for k, v in g.mean().items()},
                           spread_in_sd_units=round(float((g.mean().max() - g.mean().min())
                                                          / prs[pgs].std()), 2))

    # ---- PCA + kNN ancestry
    pca_cache = CACHE / "d7_pca_genotypes.npz"
    if pca_cache.exists():
        z = np.load(pca_cache, allow_pickle=True)
        psamples, G = list(z["samples"]), z["G"]
        print(f"[PCA] reusing cached genotype matrix {G.shape}")
    else:
        psamples, G = common_genotype_matrix(PCA_REGIONS)
        np.savez_compressed(pca_cache, samples=np.array(psamples), G=G)
    PC, lab, pred, acc, nsnp = pca_knn(psamples, G, meta)
    ci = psamples.index(CLIENT)
    pcdf = pd.DataFrame(PC[:, :4], columns=[f"PC{i+1}" for i in range(4)])
    pcdf.insert(0, "sample", psamples)
    pcdf["superpop"] = lab
    pcdf["knn_pred"] = pred
    pcdf.to_csv(OUT / "pca_ancestry.csv", index=False)

    # ---- imputation
    test = [CLIENT] + [meta.loc[meta.superpop == sp, "sample"].iloc[0]
                       for sp in ("EUR", "AFR", "SAS", "AMR")]
    imp, n_sites, n_obs = imputation_benchmark(test, meta)
    imp.to_csv(OUT / "imputation_concordance.csv", index=False)
    piv = imp.pivot_table(index="maf_bin", columns="method", values="concordance")
    r2 = imp.pivot_table(index="maf_bin", columns="method", values="dosage_r2")

    # ---- figures
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cols = {"EAS": "#d1495b", "EUR": "#2e8b8b", "AFR": "#edae49", "SAS": "#66a182", "AMR": "#8b5fbf"}
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
    pgs0 = SCORES[0]
    for s, g in prs.groupby("superpop"):
        ax[0].hist(g[pgs0], bins=40, alpha=.5, label=s, color=cols.get(s, "k"), density=True)
    ax[0].axvline(client.raw_score.iloc[0], color="k", lw=2, ls="--")
    ax[0].set(xlabel=f"{pgs0} raw PRS", ylabel="density",
              title=f"{prs_meta[pgs0]['trait']} PRS by ancestry\nclient {CLIENT}: "
                    f"{client.percentile_all_ancestries.iloc[0]:.0f}th (all) vs "
                    f"{client.percentile_EAS_matched.iloc[0]:.0f}th (EAS)")
    ax[0].legend(fontsize=8)
    for s in cols:
        m = lab == s
        ax[1].scatter(PC[m, 0], PC[m, 1], s=5, alpha=.5, color=cols[s], label=s)
    ax[1].scatter(PC[ci, 0], PC[ci, 1], s=150, marker="*", color="k")
    ax[1].set(xlabel="PC1", ylabel="PC2",
              title=f"Ancestry PCA ({nsnp} SNPs)\nleave-one-out kNN superpop acc = {acc:.3f}")
    ax[1].legend(fontsize=8)
    piv.plot(kind="bar", ax=ax[2], color=["#2e8b8b", "#bbbbbb"])
    ax[2].set(ylim=(0, 1.02), ylabel="genotype concordance", xlabel="MAF bin",
              title=f"Imputation at masked sites\n{n_obs}/{n_sites} sites kept as 'array' backbone")
    ax[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "d7_prs_imputation.png", dpi=150)

    hmm = imp[imp.method == "li_stephens_hmm"]
    base = imp[imp.method == "major_allele_baseline"]
    val = {"PRS_scores": prs_meta,
           "variant_coverage_per_score": {k: v["coverage"] for k, v in prs_meta.items()},
           "ancestry_shift_in_sd_units": {k: v["spread_in_sd_units"] for k, v in shifts.items()},
           "pca_knn_superpop_accuracy_LOO": round(acc, 3), "pca_snps": nsnp,
           "imputation_sites": n_sites, "imputation_array_backbone_sites": n_obs,
           "imputation_concordance_overall": round(float(hmm.concordance.mean()), 4),
           "imputation_dosage_r2_overall": round(float(hmm.dosage_r2.mean()), 4),
           "baseline_concordance_overall": round(float(base.concordance.mean()), 4),
           "imputation_concordance_by_maf": {k: round(float(v), 4)
                                             for k, v in piv["li_stephens_hmm"].items()},
           "imputation_r2_by_maf": {k: round(float(v), 4) for k, v in r2["li_stephens_hmm"].items()},
           }
    print(json.dumps(val, indent=2, ensure_ascii=False, default=str)[:3000])
    print(client.to_string(index=False))

    write_summary(
        "d7",
        title="D7 祖源校正多基因风险评分（PRS）与基因型填充 — 单样本交付 + 3202 例可验证基准",
        business_line="对标 Illumina 业务线 ⑦ PRS Predict Module + Imputation Engine（开源平替）",
        client_sample=f"{CLIENT}（1000G 高深度面板，CHS / 东亚）",
        inputs="客户单份基因型（此处取 1000G 样本的 VCF 位点）；无需客户额外测序",
        pretrained_assets=[
            f"PGS Catalog 已发表锁定权重：{', '.join(SCORES)}（{', '.join(prs_meta[s]['trait'] for s in SCORES)}）",
            "1000G 高深度 3202 例相位化面板（兼作祖源参考与填充单倍型参考）",
            "由参考面板 PCA 训练的 kNN 祖源判别器（留一交叉验证）",
        ],
        methods=[
            "PGS Catalog harmonized GRCh38 权重 → 等位基因方向校正（effect/other allele 翻转处理）→ 剂量加权求和",
            "全 3202 例同一打分 → 分超人群分布；客户分位数在“全人群”与“祖源匹配（EAS）”两种参照下分别计算",
            "常见 SNP PCA（三条染色体区段、MAF>5%、稀疏化）+ kNN 超人群判别，留一法评估准确率",
            "Li–Stephens 单倍型拷贝 HMM 前后向算法做基因型填充；参考面板剔除本人及同家系样本，防泄漏",
            "填充性能按 MAF 分层评估（硬基因型一致率、dosage r²、平均剂量误差），并与“主要等位基因”朴素基线对比",
        ],
        key_results=[
            f"{len(SCORES)} 个已发表 PRS 的位点匹配覆盖率："
            + "，".join(f"{k} {prs_meta[k]['trait']} {prs_meta[k]['coverage']:.1%}"
                        f"（{prs_meta[k]['n_matched']}/{prs_meta[k]['n_variants']}）" for k in SCORES),
            f"祖源偏移显著：各 PRS 的超人群均值跨度达 {min(v['spread_in_sd_units'] for v in shifts.values()):.1f}–{max(v['spread_in_sd_units'] for v in shifts.values()):.1f} 个标准差，"
            f"客户分位数在全人群参照 vs 东亚参照下相差 {client.percentile_shift.abs().max():.0f} 个百分位 → 不做祖源校正会系统性误判",
            f"PCA+kNN 超人群判别留一准确率 {acc:.1%}（{nsnp} 个常见 SNP），可自动为客户选择祖源匹配参照分布",
            f"HMM 填充在 {n_obs}/{n_sites} 稀疏“芯片骨架”下总体硬基因型一致率 {hmm.concordance.mean():.3f}、dosage r²={hmm.dosage_r2.mean():.3f}，"
            f"显著优于朴素基线 {base.concordance.mean():.3f}",
            "注意指标口径：稀有位点（MAF 0.5–5%）的硬一致率最高（"
            f"{piv['li_stephens_hmm'].get('0.005-0.05', float('nan')):.3f}），但这主要因为该区间绝大多数真值为纯合参考，"
            f"一致率会系统性高估性能；dosage r² 在各 MAF 区间基本持平（"
            + "、".join(f"{k}: {v:.3f}" for k, v in r2['li_stephens_hmm'].items())
            + "），是更公平的评价口径",
        ],
        validation=val,
        deliverables=[f"client_{CLIENT}_prs.csv", "prs_3202.csv", "pca_ancestry.csv",
                      "imputation_concordance.csv", "d7_prs_imputation.png"],
        limitations=[
            "研究用途：PRS 数值与分位数不等于临床风险，不能用于诊断或干预决策；绝对风险需队列校准（incidence + 协变量）",
            "PGS Catalog 多数评分在欧洲人群中开发，跨祖源迁移性能下降；本演示只做分布校正，未做 PRS-CSx 级别的跨祖源权重重估",
            "填充演示规模有限（单区段、≤1500 位点、5 个测试样本），不等于 GLIMPSE2/Minimac4 全基因组性能",
            "1000G 参考面板对东亚人群（CHS/CHB/JPT/CDX/KHV）覆盖仍远小于 ChinaMAP/WBBC 等本土资源",
            "未做 PRS 的效应量重新估计、也未纳入年龄/性别/家族史等临床协变量",
        ],
        honesty=[
            ["PRS 变异覆盖率、分祖源分布与分位数差异（已计算）", "rigorous"],
            ["PCA+kNN 祖源判别留一准确率（已计算）", "rigorous"],
            ["HMM 填充按 MAF 分层的一致率/r² 与基线对比（已计算）", "rigorous"],
            ["客户单样本 PRS 分位数报告", "demo-only"],
            ["该流程可作为临床风险分层或消费级健康报告依据", "hypothesis"],
        ],
    )
    return val


if __name__ == "__main__":
    main()
