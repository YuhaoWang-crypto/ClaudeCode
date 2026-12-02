"""Run CellGemma locally on CPU (bf16) by reusing the official Space's engine.py.

Usage: python local_run.py <dataset tahoe|k562> <drug|crispr> <name-or-gene> [smiles] [conc_uM] [max_new_tokens]
"""
import json
import os
import resource
import sys
import time

sys.path.insert(0, "/home/user/cellgemma/space_src")
LOCAL = "/home/user/cellgemma/model"

import torch  # noqa: E402

import engine  # noqa: E402

# Serve all helper files from the local download instead of the Hub.
engine.hf_hub_download = lambda repo, fn, token=None: os.path.join(LOCAL, fn)
# CPU in bf16 (the Space defaults to fp32 on CPU, which would need ~32 GB RAM).
engine.CellGemmaEngine._select_device = staticmethod(lambda: ("cpu", torch.bfloat16))
torch.set_num_threads(os.cpu_count() or 4)

ds, kind, name = sys.argv[1], sys.argv[2], sys.argv[3]
smiles = sys.argv[4] if len(sys.argv) > 4 else ""
conc = float(sys.argv[5]) if len(sys.argv) > 5 else 0.5
max_new = int(sys.argv[6]) if len(sys.argv) > 6 else 120

t0 = time.time()
eng = engine.CellGemmaEngine(model_id=LOCAL)
eng.ensure_model_loaded()
print(f"loaded in {time.time() - t0:.0f}s, maxrss {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.1f} GB", flush=True)

final = None
for ev in eng.stream_predict(dataset=ds, cell_idx=0, kind=kind, drug_name=name, smiles=smiles,
                             concentration_um=conc, gene=name, max_new_tokens=max_new, temperature=0.0):
    if ev["type"] == "started":
        print("prompt tokens:", ev["prompt_tokens"], flush=True)
    elif ev["type"] == "partial":
        print(f"[{ev['elapsed_s']:.0f}s] {ev['gene_count']} genes, latest {ev['latest_gene']['sym']}", flush=True)
    elif ev["type"] == "complete":
        final = ev

out = f"/home/user/cellgemma/results/local_{ds}_{name}.json"
json.dump(final, open(out, "w"), indent=1)
st = final["state"]
print(f"done in {final['elapsed_s']}s; up {st['count_up']} down {st['count_down']}")
print("raw:", final["raw_text"][:400])
print("top up  :", [(e["sym"], e["lfc"]) for e in st["top_up"][:8]])
print("top down:", [(e["sym"], e["lfc"]) for e in st["top_down"][:8]])
