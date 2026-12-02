"""Replicate the 71-gene screen across several control cells, to measure run-to-run variance.

Runs cell-by-cell (all genes for cell 1, then cell 2, ...) so that an interrupted run still leaves
whole replicate sets, each giving an independent AUROC estimate. Resumable; stores slim records.
"""
import json
import os
import sys
import time

sys.path.insert(0, "/home/user/cellgemma")
from batched import generate_batch, get_engine  # noqa: E402

OUT = "/home/user/cellgemma/results/rep"
TOKENS = 400
BATCH = int(os.environ.get("CG_BATCH", "8"))
CELLS = [int(c) for c in os.environ.get("CG_CELLS", "1,2,3").split(",")]

panel = json.load(open("/home/user/cellgemma/panel.json"))
group_of = {g: grp for grp, gs in panel.items() for g in gs}
genes = sorted(group_of)
eng = get_engine()
t_start = time.time()


def run_chunk(chunk, cell):
    """Generate for a chunk, halving the batch if it fails (most likely on memory)."""
    try:
        return generate_batch(eng, chunk, cell_idx=cell, max_new_tokens=TOKENS)
    except Exception as exc:
        if len(chunk) == 1:
            print(f"  {chunk[0]} cell{cell} failed: {repr(exc)[:120]}", flush=True)
            return {}
        print(f"  batch of {len(chunk)} failed ({repr(exc)[:80]}), splitting", flush=True)
        mid = len(chunk) // 2
        out = run_chunk(chunk[:mid], cell)
        out.update(run_chunk(chunk[mid:], cell))
        return out


for cell in CELLS:
    d = f"{OUT}/cell{cell}"
    os.makedirs(d, exist_ok=True)
    todo = [g for g in genes if not os.path.exists(f"{d}/{g}.json")]
    print(f"=== cell {cell}: {len(todo)}/{len(genes)} to run (batch {BATCH}) ===", flush=True)
    for i in range(0, len(todo), BATCH):
        chunk = todo[i:i + BATCH]
        t0 = time.time()
        res = run_chunk(chunk, cell)
        for g, (raw, ctrl, base) in res.items():
            st = eng.reconstruct_and_summarize(dataset="k562", cell_idx=cell, raw_text=raw,
                                               ctrl_expr=ctrl, baseline=base, include_all_genes=True)
            json.dump(dict(gene=g, group=group_of[g], cell=cell, raw_text=raw,
                           residual={e["gene"]: round(e["residual"], 5) for e in st["all_genes"]},
                           top_up=[e["gene"] for e in st["top_up"][:12]],
                           top_dn=[e["gene"] for e in st["top_down"][:12]],
                           n_up=st["count_up"], n_dn=st["count_down"]),
                      open(f"{d}/{g}.json", "w"))
        dt = time.time() - t0
        print(f"  cell{cell} [{min(i + BATCH, len(todo))}/{len(todo)}] {len(res)} genes in {dt:.0f}s "
              f"({dt / max(1, len(res)):.0f}s/gene), elapsed {(time.time() - t_start) / 60:.0f} min", flush=True)
    print(f"=== cell {cell} COMPLETE ===", flush=True)
print(f"REPLICATES DONE in {(time.time() - t_start) / 60:.1f} min", flush=True)
