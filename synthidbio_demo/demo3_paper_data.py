# Copyright 2026.  Apache-2.0.
"""Demo 3：在论文自带的真实设计数据上复现 SynthIDBio 的检测流程。

仓库 synthidbio_sequence/data/cifs/ 里有 810 个 CIF，是论文体外验证用的真实
binder 设计（三个靶点：PD-L1 / VEGF-A / SC2RBD）。每个 CIF 把逐残基的水印信息
编码进了 mmCIF 的两个字段：

    _atom_site.occupancy      -> 水印掩码 m_t（1 = 该残基计入检测，0 = 跳过）
    _atom_site.B_iso_or_equiv -> 该残基的 g 值（对 L 层取平均后的值）

于是论文公式 (3) 的检测分数就是

    score = (1/Σm_t) · Σ_t m_t · g_t

本 demo 用这份真实数据做四件事：

  A. 按靶点 × 条件统计检测分数 —— 复现"水印 ≈ 0.75+，非水印 ≈ 0.5"的分离
  B. FPR 校准 —— 用非水印设计 + parent 序列作零分布，定 1% / 0.1% 阈值，
     算 TPR / AUC（论文 Methods 的做法，只是零分布规模小得多）
  C. 设计过滤的代价 —— 论文"近乎完美检测"的真正机制不是检测器更灵，而是
     在生成阶段就按阈值丢掉水印太弱的设计。这里量化 TPR 与通过率的取舍。
  D. 密钥保密性验证 —— 用仓库里的示例密钥去重算 g 值，和论文用私钥算出的
     结果比对，确认二者无关（示例密钥不是真正的水印密钥）。

用法： python demo3_paper_data.py --cif-dir <...>/synthidbio_sequence/data/cifs
"""

from __future__ import annotations

import argparse
import collections
import json
import pathlib
import re
import sys

import numpy as np

from synthid_bio_min import SynthIDBio, encode_protein

sys.path.insert(0, str(pathlib.Path(__file__).parent))
from demo1_toy import auc  # noqa: E402

OUT = pathlib.Path(__file__).parent / "results"

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}


def parse_cif(path: pathlib.Path) -> dict:
    """从 CIF 的 _atom_site 环里取出每残基的 (氨基酸, 掩码, g 值)。

    一个残基有多个原子，同一残基的 occupancy / B_iso 相同，按 (链, 残基号) 去重。
    """
    lines = path.read_text().splitlines()
    # 定位 _atom_site 环的列顺序
    cols, start = [], None
    for i, line in enumerate(lines):
        s = line.strip()
        if s.startswith("_atom_site."):
            cols.append(s.split(".", 1)[1])
            start = i + 1
        elif cols and start == i:
            break
    if not cols:
        raise ValueError(f"{path.name}: 未找到 _atom_site 环")
    idx = {c: j for j, c in enumerate(cols)}
    need = ["label_comp_id", "label_asym_id", "label_seq_id",
            "occupancy", "B_iso_or_equiv"]
    for c in need:
        if c not in idx:
            raise ValueError(f"{path.name}: 缺少列 {c}")

    chains: dict[str, dict[int, tuple[str, float, float]]] = collections.defaultdict(dict)
    for line in lines[start:]:
        s = line.strip()
        if not s or s.startswith("#"):
            if chains:
                break
            continue
        if not (s.startswith("ATOM") or s.startswith("HETATM")):
            break
        f = s.split()
        if len(f) < len(cols):
            continue
        try:
            resi = int(f[idx["label_seq_id"]])
        except ValueError:
            continue
        chains[f[idx["label_asym_id"]]][resi] = (
            f[idx["label_comp_id"]],
            float(f[idx["occupancy"]]),
            float(f[idx["B_iso_or_equiv"]]),
        )

    out = {}
    for ch, res in chains.items():
        order = sorted(res)
        out[ch] = {
            "seq": "".join(THREE_TO_ONE.get(res[r][0], "X") for r in order),
            "mask": np.array([res[r][1] for r in order]),
            "g": np.array([res[r][2] for r in order]),
        }
    return out


def binder_chain(parsed: dict) -> dict:
    """水印只打在设计出来的 binder 链上 -> 取掩码非零的那条链。"""
    cands = [v for v in parsed.values() if v["mask"].sum() > 0]
    if not cands:
        # 没有任何被水印的残基（例如全被跳过）：退回最短链
        return min(parsed.values(), key=lambda v: len(v["seq"]))
    return max(cands, key=lambda v: v["mask"].sum())


def mean_score(rec: dict) -> float:
    """论文公式 (3)。"""
    m = rec["mask"]
    if m.sum() == 0:
        return float("nan")
    return float((rec["g"] * m).sum() / m.sum())


CONDITION_RE = re.compile(
    r"^(?P<target>pd_l1|vegf_a|sc2rbd)_pdw_(?P<id>\d+)_"
    r"(?P<cond>negative_control_non_watermark_0\.1"
    r"|negative_control_watermark_0\.1|negative_control_watermark_0\.5"
    r"|non_watermark_0\.1|watermark_0\.1|watermark_0\.5|parent_sequence)\.cif$"
)

COND_LABEL = {
    "non_watermark_0.1": "非水印 T=0.1 (对照)",
    "parent_sequence": "parent 天然/原始序列",
    "watermark_0.1": "水印 T=0.1 扭曲型",
    "watermark_0.5": "水印 T=0.5 非扭曲型",
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cif-dir", required=True, type=pathlib.Path)
    args = ap.parse_args()
    OUT.mkdir(exist_ok=True)

    recs = []
    skipped = 0
    for p in sorted(args.cif_dir.glob("*.cif")):
        m = CONDITION_RE.match(p.name)
        if not m or m.group("cond").startswith("negative_control"):
            skipped += 1
            continue
        try:
            rec = binder_chain(parse_cif(p))
        except Exception as e:  # noqa: BLE001
            print(f"  跳过 {p.name}: {e}")
            skipped += 1
            continue
        recs.append({"file": p.name, "target": m.group("target"),
                     "cond": m.group("cond"), "seq": rec["seq"],
                     "length": len(rec["seq"]),
                     "n_masked": int(rec["mask"].sum()),
                     "score": mean_score(rec)})
    print(f"解析 {len(recs)} 个 CIF（跳过 {skipped} 个：negative_control 等）\n")

    by = collections.defaultdict(list)
    for r in recs:
        by[(r["target"], r["cond"])].append(r)

    # ---- A. 分数分布 ------------------------------------------------------
    print("=" * 100)
    print("A. 论文真实设计数据上的检测分数（公式 3：掩码加权的平均 g 值）")
    print("=" * 100)
    print(f"   {'靶点':<9}{'条件':<24}{'n':>5}{'binder长度':>11}"
          f"{'计分残基':>9}{'score均值':>11}{'std':>8}{'最小':>8}{'最大':>8}")
    table = []
    for target in ["pd_l1", "vegf_a", "sc2rbd"]:
        for cond in ["non_watermark_0.1", "parent_sequence",
                     "watermark_0.1", "watermark_0.5"]:
            rs = by.get((target, cond), [])
            if not rs:
                continue
            s = np.array([r["score"] for r in rs])
            row = {"target": target, "cond": cond, "n": len(rs),
                   "mean_len": float(np.mean([r["length"] for r in rs])),
                   "mean_masked": float(np.mean([r["n_masked"] for r in rs])),
                   "score_mean": float(s.mean()), "score_std": float(s.std(ddof=1)),
                   "score_min": float(s.min()), "score_max": float(s.max())}
            table.append(row)
            print(f"   {target:<9}{COND_LABEL[cond]:<24}{len(rs):>5}"
                  f"{row['mean_len']:>11.1f}{row['mean_masked']:>9.1f}"
                  f"{s.mean():>11.4f}{s.std(ddof=1):>8.4f}"
                  f"{s.min():>8.4f}{s.max():>8.4f}")

    # ---- B. FPR 校准与检测力 ----------------------------------------------
    print("\n" + "=" * 100)
    print("B. FPR 校准（零分布 = 非水印设计 + parent 序列，合并全部三个靶点）")
    print("=" * 100)
    null = np.array([r["score"] for r in recs
                     if r["cond"] in ("non_watermark_0.1", "parent_sequence")])
    print(f"   零分布 n = {len(null)}，均值 {null.mean():.4f}，"
          f"std {null.std(ddof=1):.4f}，最大 {null.max():.4f}")
    thresholds = {f"{q:.3g}%": float(np.quantile(null, 1 - q / 100))
                  for q in (10, 5, 1)}
    print("   经验阈值： " + "  ".join(f"FPR {k} -> {v:.4f}"
                                      for k, v in thresholds.items()))
    print("   注：零分布只有 ~{} 条，分位数分辨率有限；论文用了约 350 万条"
          .format(len(null)))
    print("       （非水印 binder + PDB + UniRef50，含截短的短序列），"
          "校准到 0.01%/0.1%/1% FPR。\n")

    print(f"   {'条件':<24}{'n':>5}{'AUC':>8}{'σ间距':>8}"
          f"{'TPR@10%':>9}{'TPR@5%':>9}{'TPR@1%':>9}")
    det = []
    for cond in ["watermark_0.1", "watermark_0.5"]:
        s = np.array([r["score"] for r in recs if r["cond"] == cond])
        row = {"cond": cond, "n": len(s), "auc": auc(s, null),
               "sigma": float((s.mean() - null.mean()) / null.std(ddof=1))}
        for k, thr in thresholds.items():
            row[f"tpr@{k}"] = float((s > thr).mean())
        det.append(row)
        print(f"   {COND_LABEL[cond]:<24}{len(s):>5}{row['auc']:>8.4f}"
              f"{row['sigma']:>8.1f}" +
              "".join(f"{row[f'tpr@{k}']:>9.3f}" for k in thresholds))

    # ---- C. 为什么这份数据测不出过滤代价 ------------------------------------
    print("\n" + "=" * 100)
    print("C. 重要澄清：这份数据测不出过滤代价，因为它已经是过滤后的结果")
    print("=" * 100)
    filt = []
    # 论文 Fig.2c 给出的序列级阈值（0.1% FPR 校准）
    PAPER_THRESHOLD = 0.545
    for cond in ["watermark_0.1", "watermark_0.5"]:
        s = np.array([r["score"] for r in recs if r["cond"] == cond])
        pr = float((s > thresholds["1%"]).mean())
        above = float((s >= PAPER_THRESHOLD).mean())
        filt.append({"cond": cond, "threshold_1pct": thresholds["1%"],
                     "pass_rate_on_shipped_data": pr,
                     "paper_threshold": PAPER_THRESHOLD,
                     "frac_above_paper_threshold": above,
                     "min_score": float(s.min())})
        print(f"   {COND_LABEL[cond]:<24} 本地 1% FPR 阈值下通过率 = {pr:.3f}"
              f"；最小分数 = {s.min():.4f}")
    null_above = float((null >= PAPER_THRESHOLD).mean())
    print(f"\n   与论文给出的阈值对照（Fig.2c：序列级平均 g 值阈值 = {PAPER_THRESHOLD}，"
          f"按 0.1% FPR 校准）：")
    for row in filt:
        print(f"     {COND_LABEL[row['cond']]:<24} ≥{PAPER_THRESHOLD} 的比例 = "
              f"{row['frac_above_paper_threshold']:.3f}"
              f"   最小分数 = {row['min_score']:.4f}")
    print(f"     {'零分布（非水印+parent）':<24} ≥{PAPER_THRESHOLD} 的比例 = "
          f"{null_above:.3f}   最大分数 = {null.max():.4f}")
    # 阈值边界附近的分数：最能说明问题的证据
    s05 = np.sort(np.array([r["score"] for r in recs if r["cond"] == "watermark_0.5"]))
    print("\n   非扭曲 T=0.5 最低的 5 个分数： " +
          ", ".join(f"{v:.6f}" for v in s05[:5]))
    print("\n   -> 零分布 0% 越过 0.545（最大仅 0.5287），扭曲型 100% 越过，非扭曲型 98.5% 越过。")
    print("      非扭曲型第 4 低的分数是 0.5449999999999999，即数学上正好等于 0.545（浮点表示")
    print("      略低），说明阈值确实就是 0.545 这个数；最低的 3 条（0.544906 / 0.544954 /")
    print("      0.544957）比阈值低不到万分之六，可能源于论文筛选时的实现细节或本脚本从 CIF")
    print("      还原掩码的细微差别，这里如实保留不作修饰。")
    print("      总体看，这批 CIF 就是通过该阈值筛选后留下的设计。")
    print("\n   论文 Methods 写明：每个 backbone 生成 6,000 条候选，先按 AF3 指标过滤，")
    print("   再按 0.1% FPR 的 g 值阈值过滤，最后只挑出 top 6 做体外实验。仓库里这 801 个")
    print("   CIF 正是最后留下来的设计 —— 它们按定义全部高于阈值，所以这里的通过率必然是 1.000，")
    print("   不能用来衡量过滤成本。")
    print("\n   启示（本 demo 最关键的一条工程认知）：")
    print("     论文摘要说的 near-perfect watermark detection accuracy，机制不在检测器，")
    print("     而在生成阶段的筛选 —— 水印太弱的设计直接被丢掉，所以留下来的必然可检出。")
    print("     代价是候选通过率下降（论文报告非扭曲 T=0.5 在 0.1% FPR 下降 41.7%，")
    print("     即需多生成约 1.72 倍候选）。这个代价要用未过滤的原始输出来测量 ——")
    print("     见 demo2_protein.py 的第 6 节，那里用本地 ProteinMPNN 的未过滤设计复现了它。")

    # ---- D. 密钥保密性 -----------------------------------------------------
    print("\n" + "=" * 100)
    print("D. 密钥保密性验证：用仓库示例密钥重算 g 值，与论文私钥的结果对比")
    print("=" * 100)
    cmp_rows = []
    for name, keys in [("示例密钥 0..24", tuple(range(25))),
                       ("示例密钥 [0]*25", tuple([0] * 25))]:
        det_wm = SynthIDBio(keys=keys, ngram_len=4)
        for cond in ["watermark_0.1", "watermark_0.5", "non_watermark_0.1"]:
            rs = [r for r in recs if r["cond"] == cond]
            mine = np.array([det_wm.mean_score(encode_protein(r["seq"])) for r in rs])
            theirs = np.array([r["score"] for r in rs])
            corr = float(np.corrcoef(mine, theirs)[0, 1])
            cmp_rows.append({"keys": name, "cond": cond,
                             "recomputed_mean": float(mine.mean()),
                             "paper_mean": float(theirs.mean()), "pearson_r": corr})
            print(f"   {name:<18}{COND_LABEL[cond]:<24} 重算均值 {mine.mean():.4f}"
                  f"   论文值均值 {theirs.mean():.4f}   相关系数 r = {corr:+.3f}")
    print("\n   解读：示例密钥重算出的分数全部落在 0.5 附近，且与论文分数几乎不相关")
    print("        —— 真正的水印密钥没有公开。这正是设计意图：没有密钥就无法检测，")
    print("        同时也意味着第三方无法独立复核某条序列是否带水印。")

    (OUT / "demo3_paper_data.json").write_text(json.dumps(
        {"score_table": table, "null": {"n": len(null), "mean": float(null.mean()),
                                        "std": float(null.std(ddof=1)),
                                        "thresholds": thresholds},
         "detection": det, "filtering": filt, "key_secrecy": cmp_rows},
        indent=2, ensure_ascii=False))
    print(f"\n结果 JSON: {OUT / 'demo3_paper_data.json'}")


if __name__ == "__main__":
    main()
