"""D9 — CRISPR 脱靶评估 (对标 Illumina 业务线 ⑨ CRISPR 基因编辑 / Perturb-Seq)

范式: 公共参考基因组 (F1) + 公开发表的脱靶打分矩阵 (F2/F3)  ->  客户单条 sgRNA (n=1)

真实计算内容:
  * 全基因组 NGG-PAM 脱靶搜索: hg38 (chr1-22,X) 双链, ≤4 个错配, 自写向量化 uint8 引擎
  * CFD 打分: Doench 2016 官方 mismatch_score.pkl / pam_scores.pkl (crisporPaper 仓库原始 pickle)
  * MIT 打分: Hsu 2013 位置权重
  * 验证: Tsai et al. 2015 (Nat Biotechnol, GUIDE-seq) 10 条 sgRNA 的实验验证脱靶位点
          -> 计算 CFD / MIT / 错配数 三种排序的 AUROC 与 recall@k
  * 客户 n=1: 在 TTR (ATTR 淀粉样变靶基因) CDS 上自行设计候选 sgRNA, 跑同一引擎
              -> IND 申报前“体外预测级”脱靶风险表 (含基因/外显子注释)

注意: 本模块不做 bulge (DNA/RNA 凸起) 搜索, 也不预测真实切割效率; 结果为计算预测, 不能替代
      GUIDE-seq / CIRCLE-seq / Digenome-seq 等实测。
"""
from __future__ import annotations

import gzip
import pickle
import time
from pathlib import Path

import numpy as np
import pandas as pd

from .common import CACHE, http_get, outdir, write_summary

GENOME_DIR = CACHE / "genome"
CRISPOR = CACHE / "git" / "crisporPaper"
CHROMS = [str(i) for i in range(1, 23)] + ["X"]
MAX_MM = 4
BLOCK = 20_000_000

CODE = np.full(256, 4, np.uint8)
for i, b in enumerate("ACGT"):
    CODE[ord(b)] = i
    CODE[ord(b.lower())] = i
COMP = np.array([3, 2, 1, 0, 4], np.uint8)   # A<->T, C<->G, N->N
LET = np.array(list("ACGTN"))

# Hsu 2013 MIT 位置权重 (位置 1 = PAM 远端)
MIT_W = np.array([0, 0, 0.014, 0, 0, 0.395, 0.317, 0, 0.389, 0.079,
                  0.445, 0.508, 0.613, 0.851, 0.732, 0.828, 0.615, 0.804, 0.685, 0.583])

# Tsai et al. 2015 GUIDE-seq 的 10 条标准 20 nt sgRNA (原文 Supplementary Table 2)
TSAI_GUIDES = {
    "VEGFA_site1": "GGGTGGGGGGAGTTTGCTCC",
    "VEGFA_site2": "GACCCCCTCCACCCCGCCTC",
    "VEGFA_site3": "GGTGAGTGAGTGTGTGCGTG",
    "EMX1": "GAGTCCGAGCAGAAGAAGAA",
    "FANCF": "GGAATCCCTTCTGCAGCACC",
    "RNF2": "GTCATCTTAGTCATTACCTG",
    "HEK293_sgRNA1": "GGGAAAGACCCAGCATCCGT",
    "HEK293_sgRNA2": "GAACACAAAGCATAGACTGC",
    "HEK293_sgRNA3": "GGCCCAGACTGAGCACGTGA",
    "HEK293_sgRNA4": "GGCACTGCGGCTGGAGGTGG",
}
TSAI_TABLE = CRISPOR / "origData" / "Tsai2015" / "nbt.3117-S2.txt"

# 客户 n=1 场景: TTR (转甲状腺素蛋白) — ATTR 淀粉样变体内编辑靶基因
CLIENT_TARGET = dict(gene="TTR", ensembl="ENSG00000118271",
                     region="18:31591877-31599023",   # GRCh38 TTR 基因体
                     note="客户送检靶基因 (对标体内 CRISPR 敲低 ATTR 的研发场景); "
                          "候选 sgRNA 由本流程从 hg38 TTR CDS 序列自行设计, "
                          "并非任何已上市/在研药物的实际 guide 序列")


# ------------------------------------------------------------------ 基因组编码
def encode_chrom(c: str) -> np.ndarray:
    """chrN.fa.gz -> uint8 (0..3 碱基, 4=N), 缓存为 .npy."""
    npy = GENOME_DIR / f"chr{c}.u8.npy"
    if npy.exists():
        return np.load(npy, mmap_mode="r")
    fa = GENOME_DIR / f"chr{c}.fa.gz"
    chunks = []
    with gzip.open(fa, "rb") as fh:
        for line in fh:
            if line[:1] == b">":
                continue
            chunks.append(np.frombuffer(line.rstrip(), np.uint8))
    arr = CODE[np.concatenate(chunks)]
    np.save(npy, arr)
    return np.load(npy, mmap_mode="r")


# ------------------------------------------------------------- 脱靶搜索引擎
def _scan_block(seq: np.ndarray, guides_u8: np.ndarray, max_mm=MAX_MM):
    """在一个序列块里找所有 ≤max_mm 的 NGG 位点 (双链).

    seq: uint8 块; guides_u8: (G,20)
    返回 list[(gi, offset_in_block, strand, mm, window_u8(23))]
    """
    L = len(seq)
    if L < 23:
        return []
    hits = []
    nG = len(guides_u8)
    for strand in "+-":
        if strand == "+":
            # 窗口 [i, i+23): protospacer i..i+19, PAM i+20..i+22, 需要 seq[i+21]==G, seq[i+22]==G
            starts = np.flatnonzero((seq[21:L - 1] == 2) & (seq[22:L] == 2))
            cmp_off = np.arange(20)                       # 窗口内比较位置
            tgt = guides_u8                               # 直接比较
        else:
            # 负链: 窗口 [i, i+23), 需要 seq[i]==C, seq[i+1]==C;
            # protospacer 位置 k 对应窗口 offset 22-k, 比较 comp(guide[k])
            starts = np.flatnonzero((seq[:L - 22] == 1) & (seq[1:L - 21] == 1))
            cmp_off = 22 - np.arange(20)
            tgt = COMP[guides_u8]
        if len(starts) == 0:
            continue
        for gi in range(nG):
            cand = starts
            mm = np.zeros(len(cand), np.uint8)
            for grp in (range(0, 6), range(6, 12), range(12, 20)):
                for k in grp:
                    mm += (seq[cand + cmp_off[k]] != tgt[gi, k])
                keep = mm <= max_mm
                cand, mm = cand[keep], mm[keep]
                if len(cand) == 0:
                    break
            if len(cand) == 0:
                continue
            win = np.stack([seq[cand + j] for j in range(23)], 1)
            for s, m, w in zip(cand, mm, win):
                hits.append((gi, int(s), strand, int(m), w))
    return hits


def scan_genome(guides: dict, chroms=CHROMS, max_mm=MAX_MM, verbose=True):
    names = list(guides)
    gu8 = np.stack([CODE[np.frombuffer(guides[n].encode(), np.uint8)] for n in names])
    rows = []
    for c in chroms:
        t0 = time.time()
        seq = np.asarray(encode_chrom(c))
        n0 = len(rows)
        for off in range(0, len(seq), BLOCK):
            blk = seq[off:off + BLOCK + 22]
            for gi, s, strand, mm, w in _scan_block(blk, gu8, max_mm):
                start = off + s
                if strand == "+":
                    proto = "".join(LET[w[:20]])
                    pam = "".join(LET[w[20:23]])
                else:
                    rc = LET[COMP[w[::-1]]]
                    proto, pam = "".join(rc[:20]), "".join(rc[20:23])
                rows.append((names[gi], f"chr{c}", start + 1, strand, mm, proto, pam,
                             proto + pam))
        if verbose:
            print(f"  chr{c}: {len(seq)/1e6:.0f} Mb, +{len(rows)-n0} 候选位点, "
                  f"{time.time()-t0:.0f}s", flush=True)
        del seq
    df = pd.DataFrame(rows, columns=["guide", "chrom", "pos", "strand", "mismatches",
                                     "protospacer", "pam", "seq23"])
    return df


# --------------------------------------------------------------------- 打分
def load_cfd():
    mm = pickle.load(open(CRISPOR / "CFD_Scoring" / "mismatch_score.pkl", "rb"),
                     encoding="latin1")
    pam = pickle.load(open(CRISPOR / "CFD_Scoring" / "pam_scores.pkl", "rb"),
                      encoding="latin1")
    return mm, pam


_CMPB = {"A": "T", "U": "A", "T": "A", "G": "C", "C": "G"}


def cfd_score(wt20, off20, pam3, mm_scores, pam_scores):
    """Doench 2016 CFD —— 与官方 cfd-score-calculator.py 逐步一致.

    key = 'r' + sgRNA(RNA)碱基 + ':d' + 互补(off-target碱基) + ',' + 位置(1-based)
    最后乘以 PAM 后两位的权重.
    """
    score = 1.0
    wt = wt20.replace("T", "U")
    sg = off20.replace("T", "U")
    for i, (w, o) in enumerate(zip(wt, sg)):
        if w == o:
            continue
        score *= mm_scores.get(f"r{w}:d{_CMPB[o]},{i+1}", 0.0)
    score *= pam_scores.get(pam3[1:], 0.0)
    return score


def mit_score(wt20, off20):
    """Hsu 2013 单位点 MIT 打分 (0-100 量纲取 0-1)."""
    d = [i for i in range(20) if wt20[i] != off20[i]]
    n = len(d)
    if n == 0:
        return 1.0
    t1 = np.prod([1 - MIT_W[i] for i in d])
    if n > 1:
        dmean = (max(d) - min(d)) / (n - 1)
        t2 = 1.0 / (((19 - dmean) / 19) * 4 + 1)
    else:
        t2 = 1.0
    t3 = 1.0 / (n ** 2)
    return float(t1 * t2 * t3)


def score_table(df, guides):
    mm_scores, pam_scores = load_cfd()
    cfd, mit = [], []
    for g, off, pam in zip(df.guide, df.protospacer, df.pam):
        wt = guides[g]
        cfd.append(cfd_score(wt, off, pam, mm_scores, pam_scores))
        mit.append(mit_score(wt, off))
    df = df.copy()
    df["cfd"] = cfd
    df["mit"] = mit
    return df


# --------------------------------------------------------------------- 验证
def tsai_truth():
    d = pd.read_csv(TSAI_TABLE, sep="\t")
    d = d[~d.Targetsite.str.startswith("tru_")].copy()
    d = d.rename(columns={"#Chromosome": "chrom", "GUIDE-Seq Reads": "reads",
                          "Targetsite": "guide", "Offtarget_Sequence": "seq23",
                          "20 bp protospacer # mismatches": "mm",
                          "3 bp PAM # mismatches": "pam_mm"})
    d["seq23"] = d.seq23.str.upper()
    return d[["guide", "chrom", "Start", "reads", "seq23", "mm", "pam_mm"]]


def validate(cands, truth, od):
    from sklearn.metrics import roc_auc_score
    rows, roc_data = [], {}
    for g in sorted(set(truth.guide) & set(cands.guide)):
        c = cands[cands.guide == g].copy()
        tv = truth[truth.guide == g]
        pos_seqs = set(tv.seq23)
        searchable = tv[(tv.mm <= MAX_MM) & (tv.pam_mm == 0)]
        c["validated"] = c.seq23.isin(pos_seqs).astype(int)
        # 去掉在靶位点 (0 错配) 本身; GUIDE-seq 表里 mm=0 的那条也是在靶
        searchable = searchable[searchable.mm > 0]
        c = c[c.mismatches > 0]
        n_pos = int(c.validated.sum())
        if n_pos == 0:
            rows.append(dict(guide=g, n_candidates=len(c), n_validated_total=len(tv),
                             n_validated_searchable=len(searchable), n_recovered=0))
            continue
        auc_cfd = roc_auc_score(c.validated, c.cfd)
        auc_mit = roc_auc_score(c.validated, c.mit)
        auc_mm = roc_auc_score(c.validated, -c.mismatches.astype(float))
        rk = {}
        for k in (10, 50, 100):
            for nm, col in (("cfd", "cfd"), ("mit", "mit")):
                top = c.nlargest(k, col)
                rk[f"recall@{k}_{nm}"] = top.validated.sum() / n_pos
        rows.append(dict(guide=g, n_candidates=len(c), n_validated_total=len(tv),
                         n_validated_searchable=len(searchable), n_recovered=n_pos,
                         auroc_cfd=auc_cfd, auroc_mit=auc_mit, auroc_mismatch=auc_mm, **rk))
        roc_data[g] = c[["validated", "cfd", "mit", "mismatches"]]
    v = pd.DataFrame(rows)
    v.to_csv(od / "validation_per_guide.csv", index=False)
    # 汇总 (所有 guide 合并)
    allc = pd.concat([d.assign(guide=g) for g, d in roc_data.items()])
    pooled = dict(n_candidates=len(allc), n_validated=int(allc.validated.sum()),
                  auroc_cfd=roc_auc_score(allc.validated, allc.cfd),
                  auroc_mit=roc_auc_score(allc.validated, allc.mit),
                  auroc_mismatch=roc_auc_score(allc.validated, -allc.mismatches.astype(float)))
    return v, pooled, allc


def figure(v, pooled, allc, client, od):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from sklearn.metrics import roc_curve
    plt.rcParams["font.sans-serif"] = ["WenQuanYi Zen Hei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    fig, ax = plt.subplots(2, 2, figsize=(12.5, 9.5))

    a = ax[0][0]
    for nm, col, c in (("CFD (Doench 2016)", "cfd", "#c44e52"),
                       ("MIT (Hsu 2013)", "mit", "#4c72b0"),
                       ("仅错配数", "mismatches", "#8172b2")):
        s = allc[col] if col != "mismatches" else -allc[col].astype(float)
        fpr, tpr, _ = roc_curve(allc.validated, s)
        a.plot(fpr, tpr, color=c, lw=2,
               label=f"{nm}  AUROC={pooled['auroc_'+('mismatch' if col=='mismatches' else col)]:.3f}")
    a.plot([0, 1], [0, 1], "k--", lw=.8)
    a.set_xlabel("假阳性率"); a.set_ylabel("真阳性率")
    a.set_title(f"合并 ROC: 预测脱靶 vs GUIDE-seq 实测\n"
                f"{pooled['n_candidates']:,} 个候选位点, {pooled['n_validated']} 个实测阳性")
    a.legend(fontsize=9); a.grid(alpha=.3)

    a = ax[0][1]
    w = 0.38
    x = np.arange(len(v))
    a.bar(x - w / 2, v.auroc_cfd, w, color="#c44e52", label="CFD")
    a.bar(x + w / 2, v.auroc_mit, w, color="#4c72b0", label="MIT")
    a.axhline(0.5, color="k", ls="--", lw=.8)
    a.set_xticks(x); a.set_xticklabels(v.guide, rotation=55, ha="right", fontsize=8)
    a.set_ylabel("AUROC"); a.set_ylim(0, 1)
    a.set_title("每条 sgRNA 的排序性能 (10 条 Tsai 2015 guide)")
    a.legend(fontsize=9); a.grid(alpha=.3, axis="y")

    a = ax[1][0]
    for lab, sub, c in (("GUIDE-seq 实测阳性", allc[allc.validated == 1], "#c44e52"),
                        ("未验证候选", allc[allc.validated == 0], "#aaaaaa")):
        a.hist(np.log10(np.clip(sub.cfd, 1e-6, None)), bins=40, alpha=.65, density=True,
               color=c, label=f"{lab} (n={len(sub)})")
    a.set_xlabel("log10 CFD"); a.set_ylabel("密度")
    a.set_title("CFD 分数分布: 实测阳性 vs 全部在silico候选")
    a.legend(fontsize=9); a.grid(alpha=.3)

    a = ax[1][1]
    cl = client.sort_values("offtarget_risk_sum_cfd")
    a.barh(cl.guide_name, cl.offtarget_risk_sum_cfd, color="#55a868")
    for i, (n, mm0, mm1) in enumerate(zip(cl.guide_name, cl.n_mm1_2, cl.n_mm3_4)):
        a.text(cl.offtarget_risk_sum_cfd.iloc[i], i,
               f"  1–2mm:{mm0} / 3–4mm:{mm1}", va="center", fontsize=8)
    a.set_xlabel("Σ CFD (脱靶总风险, 越小越好)")
    a.set_title(f"客户 n=1 交付: {CLIENT_TARGET['gene']} 候选 sgRNA 脱靶风险排序")
    a.grid(alpha=.3, axis="x")

    fig.suptitle("D9  全基因组脱靶搜索 (hg38, ≤4 mm, 双链) × CFD/MIT 预训练打分矩阵 × GUIDE-seq 实测验证",
                 fontsize=12)
    fig.tight_layout()
    p = od / "d9_offtarget.png"
    fig.savefig(p, dpi=135)
    print("figure ->", p)


# --------------------------------------------------- 客户 guide 设计与注释
def design_client_guides(n=4):
    """从 hg38 的 TTR CDS 序列中设计候选 sgRNA (NGG PAM, GC 40-75%, 无 TTTT)."""
    seq = http_get(f"https://rest.ensembl.org/sequence/region/human/{CLIENT_TARGET['region']}",
                   params={"content-type": "application/json"}).get("seq", "").upper()
    # 只在编码外显子内设计: 取 TTR 的 CDS 外显子坐标
    tr = http_get(f"https://rest.ensembl.org/lookup/id/{CLIENT_TARGET['ensembl']}",
                  params={"content-type": "application/json", "expand": "1"})
    txs = [t for t in tr.get("Transcript", []) if t.get("is_canonical")]
    tx = txs[0] if txs else tr["Transcript"][0]
    gstart = int(CLIENT_TARGET["region"].split(":")[1].split("-")[0])
    cds = [(e["start"], e["end"]) for e in tx.get("Exon", [])]
    out = []
    for s, e in cds:
        a, b = s - gstart, e - gstart + 1
        sub = seq[max(a, 0):b]
        for i in range(len(sub) - 23):
            w = sub[i:i + 23]
            if len(w) < 23 or "N" in w or w[21:23] != "GG":
                continue
            p = w[:20]
            gc = (p.count("G") + p.count("C")) / 20
            if 0.4 <= gc <= 0.75 and "TTTT" not in p:
                out.append(dict(guide=p, pam=w[20:23], exon_start=s, gc=gc,
                                pos=max(s, gstart + a) + i))
    seen, uniq = set(), []
    for g in out:
        if g["guide"] in seen:
            continue
        seen.add(g["guide"])
        uniq.append(g)
    # 简单多样化: 取分布在不同外显子、GC 接近 0.55 的前 n 条
    uniq.sort(key=lambda d: abs(d["gc"] - 0.55))
    picked, used_ex = [], set()
    for g in uniq:
        if g["exon_start"] in used_ex and len(picked) < n:
            continue
        picked.append(g)
        used_ex.add(g["exon_start"])
        if len(picked) >= n:
            break
    return {f"{CLIENT_TARGET['gene']}_g{i+1}": g["guide"] for i, g in enumerate(picked)}, picked


def annotate(df, max_rows=40):
    """Ensembl REST overlap: 给 top 脱靶位点加基因/外显子注释."""
    ann = []
    for _, r in df.head(max_rows).iterrows():
        reg = f"{r.chrom.replace('chr','')}:{int(r.pos)}-{int(r.pos)+22}"
        try:
            ov = http_get(f"https://rest.ensembl.org/overlap/region/human/{reg}",
                          params={"content-type": "application/json",
                                  "feature": "gene"})
            genes = [g.get("external_name") or g["id"] for g in ov
                     if g.get("biotype") == "protein_coding"]
            ov_e = http_get(f"https://rest.ensembl.org/overlap/region/human/{reg}",
                            params={"content-type": "application/json", "feature": "exon"})
            in_exon = len(ov_e) > 0
        except Exception:
            genes, in_exon = ["?"], None
        ann.append(dict(genes=";".join(sorted(set(genes))[:3]) or "intergenic",
                        in_exon=in_exon))
    out = df.head(max_rows).copy()
    out["genes"] = [a["genes"] for a in ann]
    out["overlaps_exon"] = [a["in_exon"] for a in ann]
    return out


# ----------------------------------------------------------------------- 主流程
def main():
    od = outdir("d9")
    t0 = time.time()
    client_guides, picked = design_client_guides(4)
    print("客户候选 sgRNA (TTR CDS, 自行设计):")
    for k, v in client_guides.items():
        print(f"  {k}: {v} (GC={(v.count('G')+v.count('C'))/20:.0%})")
    guides = {**TSAI_GUIDES, **client_guides}

    cache = od / "offtarget_candidates_all.csv.gz"
    if cache.exists():
        print(f"\n[缓存] 读取已完成的全基因组搜索结果 {cache.name}")
        cands = pd.read_csv(cache)
    else:
        print(f"\n全基因组脱靶搜索: {len(guides)} 条 guide x (chr1-22,X) 双链, ≤{MAX_MM} mm")
        cands = scan_genome(guides)
        print(f"搜索完成: {len(cands):,} 个候选位点, {time.time()-t0:.0f}s")
        cands = score_table(cands, guides)
        cands.to_csv(cache, index=False)

    truth = tsai_truth()
    v, pooled, allc = validate(cands, truth, od)
    print("\n== 验证 (GUIDE-seq) ==")
    print(v[["guide", "n_candidates", "n_validated_total", "n_validated_searchable",
             "n_recovered", "auroc_cfd", "auroc_mit", "auroc_mismatch",
             "recall@100_cfd"]].to_string(index=False))
    print(f"合并: AUROC CFD={pooled['auroc_cfd']:.3f}  MIT={pooled['auroc_mit']:.3f}  "
          f"仅错配数={pooled['auroc_mismatch']:.3f}")

    # ---- 客户交付
    rows = []
    for name, gseq in client_guides.items():
        c = cands[(cands.guide == name) & (cands.mismatches > 0)]
        rows.append(dict(guide_name=name, guide_seq=gseq,
                         n_candidates=len(c),
                         n_mm1_2=int((c.mismatches <= 2).sum()),
                         n_mm3_4=int((c.mismatches >= 3).sum()),
                         n_cfd_gt_0p2=int((c.cfd > 0.2).sum()),
                         max_cfd=float(c.cfd.max()) if len(c) else 0.0,
                         offtarget_risk_sum_cfd=float(c.cfd.sum()),
                         on_target_found=int((cands[(cands.guide == name)].mismatches == 0).sum())))
    client = pd.DataFrame(rows).sort_values("offtarget_risk_sum_cfd")
    client.to_csv(od / "client_guide_ranking.csv", index=False)
    print("\n== 客户 n=1 guide 排序 ==")
    print(client.to_string(index=False))

    best = client.iloc[0]
    risk = cands[(cands.guide == best.guide_name) & (cands.mismatches > 0)] \
        .sort_values("cfd", ascending=False)
    risk = annotate(risk, 40)
    risk.to_csv(od / "client_offtarget_risk_table.csv", index=False)
    print(f"\n推荐 guide = {best.guide_name}; top 脱靶风险 (CFD):")
    print(risk.head(8)[["chrom", "pos", "strand", "mismatches", "protospacer", "pam",
                        "cfd", "mit", "genes", "overlaps_exon"]].to_string(index=False))

    figure(v, pooled, allc, client, od)

    kr = [
        f"全基因组搜索 (hg38 chr1-22,X 双链, ≤{MAX_MM} 错配, NGG PAM): {len(guides)} 条 sgRNA 共得到 "
        f"{len(cands):,} 个候选脱靶位点 (自写向量化 uint8 引擎, 单次全基因组扫描)",
        f"CFD (Doench 2016 官方矩阵) 排序 GUIDE-seq 实测脱靶的合并 AUROC = {pooled['auroc_cfd']:.3f}; "
        f"MIT (Hsu 2013) = {pooled['auroc_mit']:.3f}; 只用错配数 = {pooled['auroc_mismatch']:.3f} "
        f"→ CFD 明显优于只看错配数" if pooled['auroc_cfd'] > pooled['auroc_mismatch'] else
        f"CFD AUROC={pooled['auroc_cfd']:.3f} 并未优于错配数基线 {pooled['auroc_mismatch']:.3f}",
        f"验证集规模: {pooled['n_candidates']:,} 个在-silico 候选中有 {pooled['n_validated']} 个被 GUIDE-seq 实测验证 "
        f"(Tsai 2015, 10 条 sgRNA)",
        f"recall@100 (CFD 排序) 中位数 = {v['recall@100_cfd'].median():.2f}, "
        f"即按 CFD 取前 100 个预测位点可覆盖约 {v['recall@100_cfd'].median()*100:.0f}% 的实测脱靶",
        f"客户 n=1 交付: 在 {CLIENT_TARGET['gene']} CDS 自行设计 {len(client_guides)} 条候选 sgRNA, "
        f"按 Σ CFD 脱靶总风险排序, 推荐 {best.guide_name} ({best.guide_seq}; "
        f"1–2 错配位点 {int(best.n_mm1_2)} 个, CFD>0.2 的高危位点 {int(best.n_cfd_gt_0p2)} 个)",
        f"最差候选的脱靶总风险是推荐 guide 的 "
        f"{client.offtarget_risk_sum_cfd.max()/max(client.offtarget_risk_sum_cfd.min(),1e-9):.1f} 倍 "
        f"→ 单纯换一条 guide 即可大幅降低预测脱靶负荷",
    ]

    write_summary(
        "d9",
        title="D9 · 全基因组 CRISPR 脱靶搜索 + CFD/MIT 预训练打分 → 单条客户 sgRNA 风险表 (对标 Illumina CRISPR/Perturb-Seq)",
        business_line="⑨ CRISPR 基因编辑脱靶评估与 Perturb-Seq 功能扰动",
        client_sample=f"客户单条/单批 sgRNA 设计 (本例: {CLIENT_TARGET['gene']} CDS 的 {len(client_guides)} 条候选, n=1 场景)",
        inputs=dict(
            genome="UCSC hg38 chr1-22,X (per-chromosome FASTA, 本地编码为 uint8)",
            benchmark="Tsai et al. 2015 Nat Biotechnol GUIDE-seq 实验验证脱靶表 (10 条 sgRNA, 413 条记录)",
            scoring_matrices="Doench 2016 CFD mismatch_score.pkl / pam_scores.pkl (crisporPaper 原始 pickle)",
            client_target=CLIENT_TARGET,
        ),
        pretrained_assets=[
            "F1 参考基因组: hg38 全基因组序列 (预处理为 uint8 索引, 一次编码反复复用)",
            "F2 预训练/已发表打分矩阵: CFD (Doench 2016, 240 条错配权重 + 16 条 PAM 权重)",
            "F2 MIT 位置权重 (Hsu 2013, 20 维)",
            "F3 公共实测基准: GUIDE-seq 验证脱靶位点 (Tsai 2015)",
        ],
        methods=[
            f"自写向量化全基因组搜索: 双链 NGG PAM 位点索引 + 分组剪枝 (6/6/8 位) 的 uint8 错配累加, ≤{MAX_MM} 错配",
            "CFD 打分 (与官方 cfd-score-calculator.py 同逻辑, 直接加载原始 pickle)",
            "MIT 单位点打分 (Hsu 2013 位置权重 + 平均间距项 + 1/n² 项)",
            "验证: 以 23-mer 序列匹配 GUIDE-seq 实测阳性, 计算 AUROC 与 recall@k (CFD / MIT / 错配数三种排序)",
            "客户 guide 设计: 从 Ensembl REST 取 hg38 CDS 序列, NGG + GC 40–75% + 无 polyT 过滤",
            "Top 脱靶位点基因/外显子注释: Ensembl REST overlap",
        ],
        key_results=kr,
        validation={
            "合并 AUROC (CFD)": round(pooled["auroc_cfd"], 4),
            "合并 AUROC (MIT)": round(pooled["auroc_mit"], 4),
            "合并 AUROC (仅错配数基线)": round(pooled["auroc_mismatch"], 4),
            "候选位点数 / 实测阳性数": f"{pooled['n_candidates']:,} / {pooled['n_validated']}",
            "每 guide AUROC (CFD) 中位数": round(float(v.auroc_cfd.median()), 4),
            "可搜索阳性比例": f"{int(v.n_validated_searchable.sum())}/{int(v.n_validated_total.sum())} "
                              f"的实测脱靶在 ≤4 错配+NGG 范围内 (其余含 bulge 或 >4 错配, 本引擎结构性无法召回)",
        },
        deliverables=["offtarget_candidates_all.csv.gz", "validation_per_guide.csv",
                      "client_guide_ranking.csv", "client_offtarget_risk_table.csv",
                      "d9_offtarget.png", "summary.json"],
        limitations=[
            "不搜索 DNA/RNA bulge (凸起) 型脱靶, 也不搜索 >4 错配; 这部分实测阳性无法召回 (已在 validation 中量化)",
            "只用 chr1-22,X (未含 chrY 与未定位 scaffold/alt contig)",
            "CFD/MIT 是序列层面的预测分, 不含染色质可及性、细胞类型与递送方式信息; 预测高分 ≠ 实际切割",
            "GUIDE-seq 基准来自 U2OS/HEK293 细胞与特定递送条件, 迁移到客户细胞系的敏感度会变化",
            "阳性标签按 23-mer 序列匹配 (Tsai 2015 为 hg19 坐标, 本搜索为 hg38), 因此重复序列可能让同一条实测阳性"
            "对应到多个基因组位置 (个别 guide 的 n_recovered 会略大于 n_validated_searchable)",
            "RNF2 在该数据集中只有在靶位点、没有实测脱靶, 故无法计算 AUROC (已在表中显示为空)",
            "客户 sgRNA 为本流程自行设计的示例序列, 不代表任何已上市/在研药物的实际 guide",
            "IND 申报仍需 GUIDE-seq / CIRCLE-seq / Digenome-seq 等无偏实测与大片段缺失/易位评估",
        ],
        honesty=[
            ["全基因组 ≤4 错配脱靶候选位点 (真实 hg38 序列扫描)", "rigorous"],
            ["CFD / MIT 分数 (官方矩阵, 公式与原始实现一致)", "rigorous"],
            ["CFD vs MIT vs 错配数的 AUROC / recall@k (对 GUIDE-seq 实测的真实验证)", "rigorous"],
            ["客户候选 sgRNA 的脱靶风险排序 (基于预测分数的相对排序)", "hypothesis"],
            ["Perturb-Seq 扰动预测 (本 demo 未实现, 规划用 GEARS/scGPT + scPerturb)", "demo-only"],
        ],
    )
    print(f"\nD9 完成 ({time.time()-t0:.0f}s) ->", od)


if __name__ == "__main__":
    main()
