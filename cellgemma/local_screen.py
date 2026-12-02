"""Mini in-silico screen on CPU: many perturbations, one model load. Saves one JSON per run."""
import json
import os
import sys
import time

sys.path.insert(0, "/home/user/cellgemma")
sys.argv = [sys.argv[0], "k562", "crispr", "MYC"]  # placate local_run's argv parsing on import
import importlib.util  # noqa: E402

sys.path.insert(0, "/home/user/cellgemma/space_src")
import torch  # noqa: E402

import engine  # noqa: E402

LOCAL = "/home/user/cellgemma/model"
engine.hf_hub_download = lambda repo, fn, token=None: os.path.join(LOCAL, fn)
engine.CellGemmaEngine._select_device = staticmethod(lambda: ("cpu", torch.bfloat16))
torch.set_num_threads(os.cpu_count() or 4)

MAXTOK = 200
JOBS = [("k562", "crispr", g, "", 0.0) for g in
        ["GATA1", "TAL1", "MYC", "MAX", "DNMT1", "EZH2", "TP53", "HDAC1", "CDK4", "RPL5"]]
JOBS += [
    ("tahoe", "drug", "Bortezomib", "CC(C)C[C@H](NC(=O)[C@H](Cc1ccccc1)NC(=O)c1cnccn1)B(O)O", 0.5),
    ("tahoe", "drug", "Vorinostat", "ONC(=O)CCCCCCC(=O)Nc1ccccc1", 5.0),
]

eng = engine.CellGemmaEngine(model_id=LOCAL)
eng.ensure_model_loaded()
os.makedirs("/home/user/cellgemma/results/screen", exist_ok=True)
for ds, kind, name, smi, conc in JOBS:
    out = f"/home/user/cellgemma/results/screen/{ds}_{name}.json"
    if os.path.exists(out):
        continue
    t0 = time.time()
    final = None
    for ev in eng.stream_predict(dataset=ds, cell_idx=0, kind=kind, drug_name=name, smiles=smi,
                                 concentration_um=conc or 0.5, gene=name, max_new_tokens=MAXTOK, temperature=0.0):
        if ev["type"] == "complete":
            final = ev
    json.dump(final, open(out, "w"), indent=1)
    st = final["state"]
    print(f"{ds} {name}: {time.time() - t0:.0f}s up {st['count_up']} down {st['count_down']} | "
          f"{[e['sym'] for e in st['top_up'][:5]]} {[e['sym'] for e in st['top_down'][:5]]}", flush=True)
print("SCREEN DONE", flush=True)
