"""Variance across control cells: how reproducible is a CellGemma knockdown prediction?

Cell 0 comes from results/big/, cells 1..N from results/rep/cellN/. Reports, per gene, how similar
its own replicates are to each other (across different control cells) against the between-gene
baseline, and recomputes the functional-group AUROC per replicate and on replicate-averaged profiles.
"""
import glob
import json
import math
import os
import random
import statistics as st

BIG = "/home/user/cellgemma/results/big"
REP = "/home/user/cellgemma/results/rep"

res = {}  # (gene, cell) -> {gene: residual}
tops = {}  # (gene, cell) -> (up12, dn12)
group = {}
for f in glob.glob(f"{BIG}/*.json"):
    d = json.load(open(f))
    g = d["gene"]
    group[g] = d["group"]
    res[(g, 0)] = {e["gene"]: e["residual"] for e in d["state"]["all_genes"]}
    tops[(g, 0)] = ([e["gene"] for e in d["state"]["top_up"][:12]], [e["gene"] for e in d["state"]["top_down"][:12]])
for f in glob.glob(f"{REP}/cell*/*.json"):
    d = json.load(open(f))
    res[(d["gene"], d["cell"])] = d["residual"]
    tops[(d["gene"], d["cell"])] = (d["top_up"], d["top_dn"])
    group.setdefault(d["gene"], d["group"])

cells = sorted({c for _, c in res})
genes = sorted({g for g, _ in res})
full = [c for c in cells if sum(1 for g in genes if (g, c) in res) == len(genes)]
print(f"{len(genes)} genes x cells {cells}; complete replicates: {full}")


def cos(a, b):
    n = sum(v * b[k] for k, v in a.items() if k in b)
    na = math.sqrt(sum(v * v for v in a.values()))
    nb = math.sqrt(sum(v * v for v in b.values()))
    return n / (na * nb) if na and nb else 0.0


def jac(a, b):
    sa, sb = set(a), set(b)
    return len(sa & sb) / len(sa | sb) if sa | sb else 0.0


def cos_shared(a, b):
    """Cosine over only the genes both runs emitted: agreement on magnitude, given the same genes.

    The full cosine treats a gene missing from one run as zero, so it mixes 'picked different genes'
    with 'disagreed on direction'. This isolates the second.
    """
    ks = [k for k in a if k in b]
    if len(ks) < 3:
        return float("nan")
    na = math.sqrt(sum(a[k] ** 2 for k in ks))
    nb = math.sqrt(sum(b[k] ** 2 for k in ks))
    return sum(a[k] * b[k] for k in ks) / (na * nb) if na and nb else 0.0


def sign_agree(a, b, q=0.0):
    """Fraction of commonly emitted genes keeping direction; q restricts to the largest |residual|.

    Near-zero residuals flip sign on noise alone, so q=0.5 asks whether the genes the model is
    actually confident about are stable.
    """
    ks = [k for k in a if k in b]
    if q > 0 and ks:
        cut = sorted((min(abs(a[k]), abs(b[k])) for k in ks), reverse=True)[max(0, int(len(ks) * q) - 1)]
        ks = [k for k in ks if min(abs(a[k]), abs(b[k])) >= cut]
    return st.mean(1.0 if (a[k] > 0) == (b[k] > 0) else 0.0 for k in ks) if ks else float("nan")


# 1. Within-gene reproducibility across control cells
within, jup, jdn, shared, signs, nshared, signs_big = {}, {}, {}, {}, {}, {}, {}
for g in genes:
    cs = [c for c in cells if (g, c) in res]
    pairs = [(x, y) for i, x in enumerate(cs) for y in cs[i + 1:]]
    if pairs:
        within[g] = st.mean(cos(res[(g, x)], res[(g, y)]) for x, y in pairs)
        jup[g] = st.mean(jac(tops[(g, x)][0], tops[(g, y)][0]) for x, y in pairs)
        jdn[g] = st.mean(jac(tops[(g, x)][1], tops[(g, y)][1]) for x, y in pairs)
        sh = [cos_shared(res[(g, x)], res[(g, y)]) for x, y in pairs]
        sh = [v for v in sh if v == v]
        if sh:
            shared[g] = st.mean(sh)
        signs[g] = st.mean(sign_agree(res[(g, x)], res[(g, y)]) for x, y in pairs)
        sb = [sign_agree(res[(g, x)], res[(g, y)], q=0.5) for x, y in pairs]
        sb = [v for v in sb if v == v]
        if sb:
            signs_big[g] = st.mean(sb)
        nshared[g] = st.mean(len(set(res[(g, x)]) & set(res[(g, y)])) for x, y in pairs)

# 2. Between-gene baseline, within each replicate (different genes, same control cell)
between = []
for c in full or cells:
    gs = [g for g in genes if (g, c) in res]
    for i, a in enumerate(gs):
        for b in gs[i + 1:]:
            between.append(cos(res[(a, c)], res[(b, c)]))
base = st.mean(between) if between else float("nan")


def auroc_from(M, lab, keys):
    w, t = [], []
    for i, a in enumerate(keys):
        for b in keys[i + 1:]:
            (w if lab[a] == lab[b] else t).append(M[a][b])
    if not w or not t:
        return float("nan")
    return (sum(1 for x in w for y in t if x > y) + .5 * sum(1 for x in w for y in t if x == y)) / (len(w) * len(t))


# 3. AUROC per complete replicate, and on replicate-averaged profiles
per_cell = {}
for c in full:
    gs = [g for g in genes if (g, c) in res]
    M = {a: {b: cos(res[(a, c)], res[(b, c)]) for b in gs} for a in gs}
    per_cell[c] = round(auroc_from(M, group, gs), 3)

avg = {}
for g in genes:
    cs = [c for c in cells if (g, c) in res]
    acc = {}
    for c in cs:
        for k, v in res[(g, c)].items():
            acc[k] = acc.get(k, 0.0) + v / len(cs)
    avg[g] = acc
Mavg = {a: {b: cos(avg[a], avg[b]) for b in genes} for a in genes}
auroc_avg = round(auroc_from(Mavg, group, genes), 3)

rng = random.Random(0)
null = []
for _ in range(200):
    sh = genes[:]
    rng.shuffle(sh)
    null.append(auroc_from(Mavg, dict(zip(genes, [group[g] for g in sh])), genes))
null.sort()
p_avg = sum(1 for v in null if v >= auroc_avg) / len(null)

# 4. Per-group stability
grp_rows = []
for grp in sorted({group[g] for g in genes}):
    gs = [g for g in genes if group[g] == grp and g in within]
    if gs:
        grp_rows.append(dict(group=grp, n=len(gs), within=round(st.mean(within[g] for g in gs), 3),
                             jdn=round(st.mean(jdn[g] for g in gs), 2)))
grp_rows.sort(key=lambda r: -r["within"])

ranked = sorted(within, key=lambda g: -within[g])
out = dict(cells=cells, full=full, n_genes=len(genes), n_runs=len(res),
           within_mean=round(st.mean(within.values()), 3) if within else None,
           within_sd=round(st.pstdev(within.values()), 3) if len(within) > 1 else None,
           between_mean=round(base, 3), ratio=round(st.mean(within.values()) / base, 1) if within and base else None,
           jac_up=round(st.mean(jup.values()), 2) if jup else None,
           jac_dn=round(st.mean(jdn.values()), 2) if jdn else None,
           shared_mean=round(st.mean(shared.values()), 3) if shared else None,
           sign_mean=round(st.mean(signs.values()), 3) if signs else None,
           sign_big=round(st.mean(signs_big.values()), 3) if signs_big else None,
           n_shared=round(st.mean(nshared.values()), 1) if nshared else None,
           per_cell_auroc=per_cell, auroc_avg=auroc_avg, p_avg=p_avg,
           null_median=round(null[len(null) // 2], 3),
           groups=grp_rows, within={g: round(v, 3) for g, v in within.items()},
           jdn_gene={g: round(v, 2) for g, v in jdn.items()},
           most_stable=[(g, round(within[g], 2)) for g in ranked[:8]],
           least_stable=[(g, round(within[g], 2)) for g in ranked[-8:]])
json.dump(out, open("/home/user/cellgemma/site/rep.json", "w"), ensure_ascii=False, separators=(",", ":"))

print(f"runs: {len(res)}  ({len(genes)} genes x {len(cells)} cells)")
print(f"within-gene across cells : {out['within_mean']} ± {out['within_sd']}")
print(f"between-gene baseline    : {out['between_mean']}   ratio {out['ratio']}x")
print(f"top-12 overlap (Jaccard) : up {out['jac_up']}  down {out['jac_dn']}")
print(f"shared genes per pair    : {out['n_shared']} of ~200; cosine on those {out['shared_mean']}; "
      f"same direction {out['sign_mean']} (top-half by magnitude: {out['sign_big']})")
print(f"AUROC per replicate      : {per_cell}")
print(f"AUROC on averaged profile: {auroc_avg} (null {out['null_median']}, p={p_avg:.3f})")
print("most stable :", out["most_stable"])
print("least stable:", out["least_stable"])
for r in grp_rows:
    print(f"  {r['group']:14s} n={r['n']:2d} 复现 {r['within']}  下调前12重合 {r['jdn']}")
