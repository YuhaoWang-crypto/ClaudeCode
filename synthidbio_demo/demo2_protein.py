# Copyright 2026.  Apache-2.0.
"""Demo 2：真实 ProteinMPNN 上的 SynthID-Bio —— 检测力、质量代价、鲁棒性。

调用官方 protein_mpnn_run.py（含真实权重）在真实 PDB 结构上做逆折叠设计，
对比"加水印" vs "不加水印"，回答三个问题：

  1. 检测力：单条设计序列能否被可靠判定为 AI 生成？（AUC / σ / 经验 p 值）
  2. 质量代价：水印让设计的 NLL 分数和原生序列回复率(seq_recovery)掉多少？
     —— 这是论文标题 "function-preserving" 的可计算代理指标。
  3. 鲁棒性：序列被随机点突变 / 截断后，水印还在不在？

用法：
    python demo2_protein.py --mpnn-dir <ProteinMPNN目录> [--n-seq 60]
"""

from __future__ import annotations

import argparse
import json
import math
import os
import pathlib
import re
import subprocess
import sys

import numpy as np

from synthid_bio_min import SynthIDBio, encode_protein

sys.path.insert(0, str(pathlib.Path(__file__).parent))
from demo1_toy import auc  # noqa: E402

OUT = pathlib.Path(__file__).parent / "results"
KEYS_DISTINCT = tuple(range(25))
KEYS_REPEATED = tuple([0] * 25)


# ----------------------------------------------------------------------------
# 跑 ProteinMPNN
# ----------------------------------------------------------------------------
def run_mpnn(mpnn_dir: pathlib.Path, pdb: pathlib.Path, out_dir: pathlib.Path,
             n_seq: int, temp: float, seed: int, watermark: bool,
             keys=KEYS_DISTINCT, num_leaves: int = 2, ngram_len: int = 4) -> pathlib.Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    cached = out_dir / "seqs" / f"{pdb.stem}.fa"
    if cached.exists() and len(parse_designs(cached)) == n_seq:
        return cached  # 复用已生成的结果，便于反复分析
    cmd = [
        sys.executable, str(mpnn_dir / "protein_mpnn_run.py"),
        "--pdb_path", str(pdb),
        "--out_folder", str(out_dir),
        "--num_seq_per_target", str(n_seq),
        "--sampling_temp", str(temp),
        "--seed", str(seed),
        "--batch_size", "1",
    ]
    if watermark:
        cmd += ["--watermark", "--ngram_len", str(ngram_len),
                "--watermark_keys", ",".join(str(k) for k in keys),
                "--num_leaves", str(num_leaves)]
    r = subprocess.run(cmd, cwd=mpnn_dir, capture_output=True, text=True,
                       env={**os.environ, "OMP_NUM_THREADS": "2"})
    if r.returncode != 0:
        raise RuntimeError(f"ProteinMPNN 失败:\n{r.stderr[-3000:]}")
    fa = out_dir / "seqs" / f"{pdb.stem}.fa"
    if not fa.exists():
        raise RuntimeError(f"未找到输出 {fa}")
    return fa


def parse_designs(fa: pathlib.Path) -> list[dict]:
    """解析 ProteinMPNN 的 FASTA。第一条是原生序列，其后是设计序列。"""
    headers, seqs, cur = [], [], []
    for line in fa.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
                cur = []
            headers.append(line)
        else:
            cur.append(line)
    if cur:
        seqs.append("".join(cur))

    out = []
    for h, s in list(zip(headers, seqs))[1:]:  # 跳过原生序列行
        rec = {"seq": s.replace("/", "")}  # 去掉链分隔符，与官方检测脚本一致
        for key in ("score", "global_score", "seq_recovery", "mean_g_value"):
            m = re.search(rf"{key}=([0-9.]+)", h)
            if m:
                rec[key] = float(m.group(1))
        out.append(rec)
    return out


def native_seq(fa: pathlib.Path) -> str:
    lines = [l.strip() for l in fa.read_text().splitlines() if l.strip()]
    return lines[1].replace("/", "")


# ----------------------------------------------------------------------------
# 评分
# ----------------------------------------------------------------------------
def score_all(seqs: list[str], wm: SynthIDBio) -> np.ndarray:
    return np.array([wm.mean_score(encode_protein(s)) for s in seqs])


def summarize(name: str, designs: list[dict], scores: np.ndarray,
              null_scores: np.ndarray | None) -> dict:
    d = {
        "condition": name,
        "n": len(designs),
        "mean_g": float(scores.mean()),
        "std_g": float(scores.std(ddof=1)),
        "mpnn_score": float(np.mean([x["score"] for x in designs])),
        "seq_recovery": float(np.mean([x["seq_recovery"] for x in designs])),
    }
    if null_scores is not None:
        d["sigma_separation"] = float(
            (scores.mean() - null_scores.mean()) / null_scores.std(ddof=1)
        )
        d["auc"] = auc(scores, null_scores)
        thr = float(np.quantile(null_scores, 0.99))
        d["threshold_fpr1pct"] = thr
        d["tpr_at_fpr1pct"] = float((scores > thr).mean())
        d["detected_individually"] = int((scores > thr).sum())
    return d


def mutate(seq: str, rate: float, rng: np.random.Generator) -> str:
    aa = "ACDEFGHIKLMNPQRSTVWY"
    s = list(seq)
    idx = rng.random(len(s)) < rate
    for i in np.flatnonzero(idx):
        s[i] = aa[rng.integers(0, 20)]
    return "".join(s)


# ----------------------------------------------------------------------------
# 主流程
# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mpnn-dir", required=True, type=pathlib.Path)
    ap.add_argument("--n-seq", type=int, default=60)
    ap.add_argument("--work", type=pathlib.Path,
                    default=pathlib.Path("/tmp/claude-0/s/160072429615/scratchpad/demo2"))
    args = ap.parse_args()
    OUT.mkdir(exist_ok=True)

    pdbs = sorted((args.mpnn_dir / "inputs" / "PDB_monomers" / "pdbs").glob("*.pdb"))
    if not pdbs:
        sys.exit("未找到输入 PDB")
    print(f"输入结构: {[p.stem for p in pdbs]}   每组 {args.n_seq} 条设计序列\n")

    # 条件：(标签, 温度, 是否水印, keys, num_leaves)
    conditions = [
        ("vanilla_T0.1",     0.1, False, KEYS_DISTINCT, 2),
        ("vanilla_T0.5",     0.5, False, KEYS_DISTINCT, 2),
        ("wm_T0.5_N2_distinct", 0.5, True, KEYS_DISTINCT, 2),
        ("wm_T0.1_N2_distinct", 0.1, True, KEYS_DISTINCT, 2),
        ("wm_T0.1_N25_repeat",  0.1, True, KEYS_REPEATED, 25),
        ("wm_T0.5_N25_repeat",  0.5, True, KEYS_REPEATED, 25),
    ]

    designs: dict[str, list[dict]] = {c[0]: [] for c in conditions}
    natives: list[str] = []
    for pdb in pdbs:
        for label, temp, wmk, keys, nl in conditions:
            fa = run_mpnn(args.mpnn_dir, pdb, args.work / label / pdb.stem,
                          args.n_seq, temp, seed=37, watermark=wmk,
                          keys=keys, num_leaves=nl)
            designs[label].extend(parse_designs(fa))
            print(f"  [{pdb.stem}] {label:<22} 完成 {len(parse_designs(fa))} 条")
        natives.append(native_seq(
            args.work / "vanilla_T0.1" / pdb.stem / "seqs" / f"{pdb.stem}.fa"))

    results: dict = {"n_seq_per_target": args.n_seq,
                     "targets": [p.stem for p in pdbs], "blocks": {}}

    # ---- 1. 检测力：每种密钥方案用自己的检测器 ----------------------------
    print("\n" + "=" * 92)
    print("1. 检测力（负样本 = 同温度下的非水印设计序列，即最难的对照）")
    print("=" * 92)
    print(f"   {'条件':<22}{'n':>4}{'mean_g':>9}{'std':>8}{'σ间距':>8}"
          f"{'AUC':>8}{'TPR@1%FPR':>11}{'单条可判定':>11}")

    detectors = {
        "distinct": SynthIDBio(keys=KEYS_DISTINCT, ngram_len=4),
        "repeat": SynthIDBio(keys=KEYS_REPEATED, ngram_len=4),
    }
    rows = []
    for label, temp, wmk, keys, nl in conditions:
        det = detectors["repeat" if keys == KEYS_REPEATED else "distinct"]
        null_label = f"vanilla_T{temp}"
        s = score_all([d["seq"] for d in designs[label]], det)
        s_null = score_all([d["seq"] for d in designs[null_label]], det)
        row = summarize(label, designs[label], s,
                        None if label == null_label else s_null)
        rows.append(row)
        if "auc" in row:
            print(f"   {label:<22}{row['n']:>4}{row['mean_g']:>9.4f}{row['std_g']:>8.4f}"
                  f"{row['sigma_separation']:>8.1f}{row['auc']:>8.4f}"
                  f"{row['tpr_at_fpr1pct']:>11.3f}"
                  f"{row['detected_individually']:>7}/{row['n']}")
        else:
            print(f"   {label:<22}{row['n']:>4}{row['mean_g']:>9.4f}{row['std_g']:>8.4f}"
                  f"{'(零分布基线)':>28}")
    results["blocks"]["detection"] = rows

    # ---- 2. 质量代价 ------------------------------------------------------
    print("\n" + "=" * 92)
    print("2. 质量代价（function-preserving 的可计算代理：NLL 分数 + 原生序列回复率）")
    print("=" * 92)
    print(f"   {'条件':<22}{'MPNN score↓':>13}{'Δscore':>9}"
          f"{'seq_recovery↑':>15}{'Δrecovery':>11}")
    qual = []
    for label, temp, wmk, keys, nl in conditions:
        base = next(r for r in rows if r["condition"] == f"vanilla_T{temp}")
        r = next(x for x in rows if x["condition"] == label)
        q = {"condition": label, "temperature": temp,
             "score": r["mpnn_score"], "d_score": r["mpnn_score"] - base["mpnn_score"],
             "seq_recovery": r["seq_recovery"],
             "d_recovery": r["seq_recovery"] - base["seq_recovery"]}
        qual.append(q)
        print(f"   {label:<22}{q['score']:>13.4f}{q['d_score']:>+9.4f}"
              f"{q['seq_recovery']:>15.4f}{q['d_recovery']:>+11.4f}")
    print("\n   注：score 是模型对自己设计序列的负对数似然，越低表示越像一个好设计；")
    print("       seq_recovery 是与原生序列的一致率，是折叠/功能可行性的粗代理。")
    results["blocks"]["quality"] = qual

    # ---- 3. 鲁棒性 --------------------------------------------------------
    print("\n" + "=" * 92)
    print("3. 鲁棒性：随机点突变后水印是否还在（以 T=0.1/N=25/重复密钥 为例）")
    print("=" * 92)
    det = detectors["repeat"]
    wm_seqs = [d["seq"] for d in designs["wm_T0.1_N25_repeat"]]
    null_seqs = [d["seq"] for d in designs["vanilla_T0.1"]]
    s_null = score_all(null_seqs, det)
    thr = float(np.quantile(s_null, 0.99))
    print(f"   阈值（非水印序列 99 分位，FPR≈1%）= {thr:.4f}")
    print(f"   {'突变率':<9}{'mean_g':>9}{'σ间距':>8}{'AUC':>8}{'TPR@1%FPR':>11}")
    rob = []
    rng = np.random.default_rng(0)
    for rate in [0.0, 0.02, 0.05, 0.10, 0.20, 0.30, 0.50]:
        mut = [mutate(s, rate, rng) for s in wm_seqs]
        sm = score_all(mut, det)
        sep = (sm.mean() - s_null.mean()) / s_null.std(ddof=1)
        rob.append({"mutation_rate": rate, "mean_g": float(sm.mean()),
                    "sigma": float(sep), "auc": auc(sm, s_null),
                    "tpr": float((sm > thr).mean())})
        print(f"   {rate:<9.2f}{sm.mean():>9.4f}{sep:>8.1f}"
              f"{auc(sm, s_null):>8.4f}{(sm > thr).mean():>11.3f}")
    results["blocks"]["robustness_mutation"] = rob

    # 截断鲁棒性
    print(f"\n   {'保留长度':<11}{'mean_g':>9}{'σ间距':>8}{'AUC':>8}{'TPR@1%FPR':>11}")
    trunc = []
    for frac in [1.0, 0.75, 0.5, 0.25]:
        cut = [s[: max(5, int(len(s) * frac))] for s in wm_seqs]
        cut_null = [s[: max(5, int(len(s) * frac))] for s in null_seqs]
        sm, sn = score_all(cut, det), score_all(cut_null, det)
        sep = (sm.mean() - sn.mean()) / sn.std(ddof=1)
        t = float(np.quantile(sn, 0.99))
        trunc.append({"keep_frac": frac, "mean_g": float(sm.mean()),
                      "sigma": float(sep), "auc": auc(sm, sn),
                      "tpr": float((sm > t).mean())})
        print(f"   {f'{frac:.0%}':<11}{sm.mean():>9.4f}{sep:>8.1f}"
              f"{auc(sm, sn):>8.4f}{(sm > t).mean():>11.3f}")
    results["blocks"]["robustness_truncation"] = trunc

    # ---- 4. 与官方 header 自洽性核对 --------------------------------------
    print("\n" + "=" * 92)
    print("4. 自洽性核对：本实现的分数 vs 官方 protein_mpnn_run.py 写进 header 的 mean_g_value")
    print("=" * 92)
    checks = []
    for label, temp, wmk, keys, nl in conditions:
        det = detectors["repeat" if keys == KEYS_REPEATED else "distinct"]
        have = [d for d in designs[label] if "mean_g_value" in d]
        if not have:
            continue
        mine = score_all([d["seq"] for d in have], det)
        theirs = np.array([d["mean_g_value"] for d in have])
        md = float(np.abs(mine - theirs).max())
        checks.append({"condition": label, "max_abs_diff": md})
        print(f"   {label:<22} 最大绝对偏差 = {md:.2e}"
              f"   {'一致' if md < 1e-3 else '不一致'}")
    results["blocks"]["selfcheck_vs_official"] = checks

    # ---- 5. 错误密钥对照 --------------------------------------------------
    print("\n" + "=" * 92)
    print("5. 错误密钥对照")
    print("=" * 92)
    wrong = SynthIDBio(keys=tuple(range(1000, 1025)), ngram_len=4)
    for label in ["wm_T0.5_N2_distinct", "wm_T0.1_N25_repeat"]:
        seqs = [d["seq"] for d in designs[label]]
        right_det = detectors["repeat" if "repeat" in label else "distinct"]
        print(f"   {label:<22} 正确密钥 {score_all(seqs, right_det).mean():.4f}"
              f"   错误密钥 {score_all(seqs, wrong).mean():.4f}")
    results["blocks"]["wrong_key"] = {
        label: {
            "right": float(score_all([d["seq"] for d in designs[label]],
                                     detectors["repeat" if "repeat" in label else "distinct"]).mean()),
            "wrong": float(score_all([d["seq"] for d in designs[label]], wrong).mean()),
        }
        for label in ["wm_T0.5_N2_distinct", "wm_T0.1_N25_repeat"]
    }

    # ---- 6. g 值过滤：TPR 与通过率的取舍（论文 Fig.3b 的机制） -------------
    print("\n" + "=" * 92)
    print("6. g 值过滤：论文 near-perfect detection 的真正机制")
    print("=" * 92)
    print("   做法：用非水印设计标定一个目标 FPR 的阈值，在生成阶段丢掉低于阈值的设计。")
    print("   于是留下的设计 100% 可检出（TPR=100%），代价是通过率下降、需多生成候选。")
    print(f"   {'条件':<22}{'目标FPR':>9}{'阈值':>9}{'未过滤TPR':>11}"
          f"{'过滤后通过率':>13}{'需多生成候选':>13}")
    passrows = []
    for label, temp, wmk, keys, nl in conditions:
        if not wmk:
            continue
        det = detectors["repeat" if keys == KEYS_REPEATED else "distinct"]
        s = score_all([d["seq"] for d in designs[label]], det)
        s_null = score_all([d["seq"] for d in designs[f"vanilla_T{temp}"]], det)
        for fpr in (0.10, 0.01):
            thr = float(np.quantile(s_null, 1 - fpr))
            pr = float((s > thr).mean())
            passrows.append({"condition": label, "target_fpr": fpr,
                             "threshold": thr, "tpr_unfiltered": pr,
                             "pass_rate": pr,
                             "candidate_multiplier": (1 / pr) if pr > 0 else None})
            mult = f"{1 / pr:.2f}x" if pr > 0 else "n/a"
            print(f"   {label:<22}{f'{fpr:.0%}':>9}{thr:>9.4f}{pr:>11.3f}"
                  f"{pr:>13.3f}{mult:>13}")
    print("\n   注：未过滤 TPR 与过滤后通过率是同一个数 —— 过滤器就是把未通过的设计扔掉，")
    print("       所以通过率 = 原本就能被检出的比例，而过滤后的 TPR 恒为 100%。")
    print("       样本量只有本实验这么多时阈值分辨率有限；论文用约 350 万条非水印序列")
    print("       校准到 0.01%/0.1%/1% FPR。")
    results["blocks"]["gvalue_filtering"] = passrows

    (OUT / "demo2_protein.json").write_text(
        json.dumps(results, indent=2, ensure_ascii=False))
    print(f"\n结果 JSON: {OUT / 'demo2_protein.json'}")


if __name__ == "__main__":
    main()
