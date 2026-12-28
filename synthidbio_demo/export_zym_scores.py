# Copyright 2026.  Apache-2.0.
"""把 demo4 缓存的 ZymCTRL 序列导出成绘图用的逐条数据。

产出两个文件（都提交进仓库，这样 make_figures.py 不需要模型就能重画）：

  results/zym_scores.csv    每条序列一行：条件、分数、长度
  results/zym_entropy.json  真实序列上的逐位置熵（top_k=0 / top_k=9 两档）

熵那份要跑模型前向，所以单独导出；它用来解释为什么 top_k=9 会削弱水印。

用法：
    HF_HOME=<cache> python export_zym_scores.py --cache <demo4 的 --cache 目录>
"""

from __future__ import annotations

import argparse
import csv
import json
import pathlib
import sys
import warnings

warnings.filterwarnings("ignore")

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))
from synthid_bio_min import SynthIDBio  # noqa: E402

HERE = pathlib.Path(__file__).parent
RESULTS = HERE / "results"
EC = "4.2.1.1"
KEYS_DISTINCT = tuple(range(25))
KEYS_REPEATED = tuple([0] * 25)

# 缓存文件 -> (检测用密钥, 该条件对应的 top_k, 是否水印)
GROUPS = {
    "null_topk0":  (KEYS_DISTINCT, 0, False),
    "null_topk9":  (KEYS_DISTINCT, 9, False),
    "wm_full_N2":  (KEYS_DISTINCT, 0, True),
    "wm_topk9_N2": (KEYS_DISTINCT, 9, True),
    "wm_topk9_N25": (KEYS_REPEATED, 9, True),
}
# 重复密钥条件的零分布也必须用重复密钥重算（零分布依赖密钥设计）
NULL_FOR = {"wm_full_N2": "null_topk0", "wm_topk9_N2": "null_topk9",
            "wm_topk9_N25": "null_topk9"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", type=pathlib.Path,
                    default=pathlib.Path("/tmp/claude-0/s/160072429615/scratchpad/zym_cache"))
    ap.add_argument("--skip-entropy", action="store_true")
    ap.add_argument("--n-entropy", type=int, default=24,
                    help="算逐位置熵用多少条序列（要跑前向，慢）")
    args = ap.parse_args()

    from transformers import AutoTokenizer

    tok = AutoTokenizer.from_pretrained("AI4PD/ZymCTRL")
    V = 458

    seqs = {}
    for g in GROUPS:
        f = args.cache / f"{g}.json"
        if not f.exists():
            sys.exit(f"缺少 {f}，先跑 demo4_zymctrl.py")
        seqs[g] = json.loads(f.read_text())["seqs"]

    # --- 逐条分数 ----------------------------------------------------------
    # 每条序列都重新 tokenize：证明检测只需要裸氨基酸序列
    rows = []
    for g, (keys, tk, is_wm) in GROUPS.items():
        wm = SynthIDBio(ngram_len=4, keys=keys, vocab_size=V)
        wrong = SynthIDBio(ngram_len=4, keys=tuple(range(100, 125)), vocab_size=V)
        for s in seqs[g]:
            ids = np.array(tok(s).input_ids, dtype=np.int64)
            rows.append({
                "group": g, "top_k": tk, "watermarked": int(is_wm),
                "keys": "repeated" if keys == KEYS_REPEATED else "distinct",
                "score": wm.mean_score(ids),
                "score_wrong_key": wrong.mean_score(ids),
                "length": len(s),
            })
    # 重复密钥的零分布：用同一批 null_topk9 序列、换成重复密钥重算
    wm_rep = SynthIDBio(ngram_len=4, keys=KEYS_REPEATED, vocab_size=V)
    for s in seqs["null_topk9"]:
        ids = np.array(tok(s).input_ids, dtype=np.int64)
        rows.append({"group": "null_topk9_repeatkey", "top_k": 9, "watermarked": 0,
                     "keys": "repeated", "score": wm_rep.mean_score(ids),
                     "score_wrong_key": float("nan"), "length": len(s)})

    RESULTS.mkdir(exist_ok=True)
    out = RESULTS / "zym_scores.csv"
    with out.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"写入 {out}  ({len(rows)} 行)")
    for g in list(GROUPS) + ["null_topk9_repeatkey"]:
        v = np.array([r["score"] for r in rows if r["group"] == g])
        print(f"  {g:22s} n={len(v):3d}  {v.mean():.4f}±{v.std(ddof=1):.4f}")

    if args.skip_entropy:
        return

    # --- 真实序列上的逐位置熵 ---------------------------------------------
    # 解释 top_k=9 为什么把水印从 10.6σ 压到 5.4σ：可操作的熵少了多少
    import torch
    from transformers import AutoModelForCausalLM

    print("\n算真实序列上的逐位置熵（需要模型前向）…")
    mdl = AutoModelForCausalLM.from_pretrained("AI4PD/ZymCTRL").eval()
    prompt = tok(f"{EC}<sep><start>", return_tensors="pt").input_ids
    P = prompt.shape[1]

    ent_out = {}
    for g, tk in [("null_topk0", 0), ("null_topk9", 9)]:
        ents, gains = [], []
        rng = np.random.default_rng(0)
        for s in seqs[g][: args.n_entropy]:
            r = torch.as_tensor(tok(s).input_ids, dtype=torch.long)
            full = torch.cat([prompt[0], r])[None]
            with torch.no_grad():
                lg = mdl(full).logits[0, P - 1 : -1].double()
            if tk:
                kth = torch.topk(lg, tk, dim=-1).values[..., -1:]
                lg = lg.masked_fill(lg < kth, float("-inf"))
            p = torch.softmax(lg, dim=-1).numpy()
            ents.append(-(p * np.log2(np.where(p > 0, p, 1.0))).sum(-1))
            g_ = rng.integers(0, 2, size=p.shape).astype(float)
            m = (g_ * p).sum(-1)
            gains.append(m * (1.0 - m))
        e, gg = np.concatenate(ents), np.concatenate(gains)
        ent_out[g] = {
            "top_k": tk, "n_seq": args.n_entropy, "n_positions": int(len(e)),
            "entropy_bits": e.round(4).tolist(),
            "mean_entropy_bits": float(e.mean()),
            "frac_below_0.1bit": float((e < 0.1).mean()),
            "mean_single_layer_gain": float(gg.mean()),
            "implied_score": float(0.5 + 0.85 * gg.mean()),
        }
        print(f"  {g}: 平均熵 {e.mean():.3f} bit, <0.1bit 的位置占 "
              f"{(e < 0.1).mean():.0%}, 推得分数 {0.5 + 0.85 * gg.mean():.4f}")

    out2 = RESULTS / "zym_entropy.json"
    out2.write_text(json.dumps(ent_out))
    print(f"写入 {out2}")


if __name__ == "__main__":
    main()
