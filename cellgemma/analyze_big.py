"""Evaluate the 71-gene screen: does CellGemma group genes that work together?

Builds a gene x gene cosine-similarity matrix from the Stage-1 residual vectors, then scores how
well known functional groups are recovered (AUROC of within-group vs between-group pairs) and
checks whether each knocked-down gene shows up as down-regulated in its own prediction.
"""
import glob
import json
import math
import os
import random

BIG = "/home/user/cellgemma/results/big"
runs = {}
for f in sorted(glob.glob(f"{BIG}/*.json")):
    d = json.load(open(f))
    runs[d["gene"]] = d
genes = sorted(runs)
group = {g: runs[g]["group"] for g in genes}
vec = {g: {e["gene"]: e["residual"] for e in runs[g]["state"]["all_genes"]} for g in genes}


def cos(a, b):
    num = sum(v * b[k] for k, v in a.items() if k in b)
    na = math.sqrt(sum(v * v for v in a.values()))
    nb = math.sqrt(sum(v * v for v in b.values()))
    return num / (na * nb) if na and nb else 0.0


M = {a: {b: round(cos(vec[a], vec[b]), 4) for b in genes} for a in genes}

# AUROC: chance a within-group pair scores above a between-group pair
within, between = [], []
for i, a in enumerate(genes):
    for b in genes[i + 1:]:
        (within if group[a] == group[b] else between).append(M[a][b])
wins = sum(1 for w in within for t in between if w > t) + 0.5 * sum(1 for w in within for t in between if w == t)
auroc = wins / (len(within) * len(between)) if within and between else float("nan")

# Null: same statistic after shuffling the group labels, to show the panel size supports the number
rng = random.Random(0)
null = []
for _ in range(200):
    lab = genes[:]
    rng.shuffle(lab)
    sh = dict(zip(genes, [group[g] for g in lab]))
    w2, b2 = [], []
    for i, a in enumerate(genes):
        for b in genes[i + 1:]:
            (w2 if sh[a] == sh[b] else b2).append(M[a][b])
    null.append((sum(1 for w in w2 for t in b2 if w > t) / (len(w2) * len(b2))) if w2 and b2 else .5)
null.sort()
p = sum(1 for v in null if v >= auroc) / len(null)


def auroc_of(lab):
    w, t = [], []
    for i, a in enumerate(genes):
        for b in genes[i + 1:]:
            (w if lab[a] == lab[b] else t).append(M[a][b])
    if not w or not t:
        return float("nan")
    return (sum(1 for x in w for y in t if x > y) + 0.5 * sum(1 for x in w for y in t if x == y)) / (len(w) * len(t))


# Sensitivity: the panel splits the ribosome by subunit and files CDKN1A (p21) under tumour
# suppressors, but p21 inhibits CDKs. Merging those boundaries is a fairer grouping.
merged = dict(group)
for g in genes:
    if merged[g] in ("核糖体大亚基", "核糖体小亚基"):
        merged[g] = "核糖体"
if "CDKN1A" in merged:
    merged["CDKN1A"] = "细胞周期"
auroc_merged = auroc_of(merged)

# Per-group cohesion and self-knockdown check
groups = sorted({group[g] for g in genes})
rows = []
for grp in groups:
    gs = [g for g in genes if group[g] == grp]
    w = [M[a][b] for i, a in enumerate(gs) for b in gs[i + 1:]]
    o = [M[a][b] for a in gs for b in genes if group[b] != grp]
    rows.append(dict(group=grp, n=len(gs), genes=gs,
                     within=round(sum(w) / len(w), 3) if w else None,
                     between=round(sum(o) / len(o), 3) if o else None))
rows.sort(key=lambda r: -((r["within"] or 0) - (r["between"] or 0)))

self_rank = {}
for g in genes:
    dn = [e["gene"] for e in sorted(runs[g]["state"]["all_genes"], key=lambda e: e["residual"]) if e["residual"] < 0]
    self_rank[g] = dn.index(g) + 1 if g in dn else None
hits = [g for g in genes if self_rank[g] and self_rank[g] <= 10]

# Nearest neighbour of each gene, for the page
nn = {g: max((b for b in genes if b != g), key=lambda b: M[g][b]) for g in genes}

out = dict(genes=genes, group=group, matrix=[[M[a][b] for b in genes] for a in genes],
           auroc=round(auroc, 3), auroc_merged=round(auroc_merged, 3),
           null_median=round(null[len(null) // 2], 3), p=p,
           self_rank_hist=dict(top1=sum(1 for g in genes if self_rank[g] == 1),
                               top3=sum(1 for g in genes if self_rank[g] and self_rank[g] <= 3),
                               present=sum(1 for g in genes if self_rank[g])),
           groups=rows, self_rank=self_rank, self_top10=len(hits), n=len(genes),
           nn={g: dict(gene=nn[g], sim=M[g][nn[g]], same=group[nn[g]] == group[g]) for g in genes},
           top_pairs=sorted([(M[a][b], a, b, group[a] == group[b])
                             for i, a in enumerate(genes) for b in genes[i + 1:]], reverse=True)[:12],
           tops={g: dict(up=[e["gene"] for e in runs[g]["state"]["top_up"][:6]],
                         dn=[e["gene"] for e in runs[g]["state"]["top_down"][:6]],
                         secs=runs[g].get("elapsed_s")) for g in genes})
json.dump(out, open("/home/user/cellgemma/site/screen.json", "w"), ensure_ascii=False, separators=(",", ":"))

print(f"{len(genes)} genes, {len(groups)} groups")
print(f"AUROC within vs between = {auroc:.3f}  (shuffled median {null[len(null)//2]:.3f}, p={p:.3f})")
print(f"self-knockdown in top-10 down: {len(hits)}/{len(genes)}")
for r in rows:
    print(f"  {r['group']:14s} n={r['n']:2d} within {r['within']} vs between {r['between']}")
print("top pairs:", [(round(s, 2), a, b, "same" if m else "diff") for s, a, b, m in out["top_pairs"][:8]])
