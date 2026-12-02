"""Large in-silico CRISPR screen in K562, batched on CPU. Resumable: one JSON per gene."""
import json
import os
import sys
import time

sys.path.insert(0, "/home/user/cellgemma")
from batched import generate_batch, get_engine  # noqa: E402

OUT = "/home/user/cellgemma/results/big"
TOKENS = 400
BATCH = int(os.environ.get("CG_BATCH", "6"))
os.makedirs(OUT, exist_ok=True)

panel = json.load(open("/home/user/cellgemma/panel.json"))
group_of = {g: grp for grp, gs in panel.items() for g in gs}
todo = [g for g in group_of if not os.path.exists(f"{OUT}/{g}.json")]
print(f"panel {len(group_of)} genes, {len(todo)} to run, {TOKENS} tokens, batch {BATCH}", flush=True)

eng = get_engine()
t_start = time.time()
done = 0
for i in range(0, len(todo), BATCH):
    chunk = todo[i:i + BATCH]
    t0 = time.time()
    try:
        res = generate_batch(eng, chunk, max_new_tokens=TOKENS)
    except Exception as exc:  # most likely memory: retry this chunk one gene at a time
        print(f"  batch failed ({repr(exc)[:120]}), retrying singly", flush=True)
        res = {}
        for g in chunk:
            try:
                res.update(generate_batch(eng, [g], max_new_tokens=TOKENS))
            except Exception as e2:
                print(f"  {g} failed: {repr(e2)[:120]}", flush=True)
    dt = time.time() - t0
    for g, (raw, ctrl, base) in res.items():
        state = eng.reconstruct_and_summarize(dataset="k562", cell_idx=0, raw_text=raw,
                                              ctrl_expr=ctrl, baseline=base, include_all_genes=True)
        json.dump(dict(gene=g, group=group_of[g], raw_text=raw, state=state, elapsed_s=round(dt / len(res), 1),
                       source="本地 CPU · bf16（批量）", tokens=TOKENS),
                  open(f"{OUT}/{g}.json", "w"), indent=1)
        dn = [e["sym"][1:] for e in state["top_down"]]
        done += 1
        print(f"[{done}/{len(todo)}] {g:8s} {group_of[g]:12s} self_rank={dn.index(g) + 1 if g in dn else '-':>3} "
              f"up {[e['sym'] for e in state['top_up'][:3]]} dn {[e['sym'] for e in state['top_down'][:3]]}", flush=True)
    print(f"  -- batch of {len(chunk)} in {dt:.0f}s ({dt / max(1, len(res)):.0f}s/gene), "
          f"elapsed {(time.time() - t_start) / 60:.0f} min", flush=True)
print(f"BIG SCREEN DONE in {(time.time() - t_start) / 60:.1f} min", flush=True)
