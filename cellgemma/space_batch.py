import json, sys, traceback
sys.path.insert(0, "/home/user/cellgemma")
from space_client import run, PRESETS
PRESETS["gata1_kd"] = dict(dataset="k562", kind="crispr", gene="GATA1")
PRESETS["tp53_kd"] = dict(dataset="k562", kind="crispr", gene="TP53")
jobs = [("myc_kd", {}), ("dnmt1_kd", {}), ("gata1_kd", {}), ("trametinib", {}), ("dasatinib", {}),
        ("panobinostat_0.05uM", dict(base="panobinostat", concentration_um=0.05)),
        ("panobinostat_5uM", dict(base="panobinostat", concentration_um=5.0))]
for name, ov in jobs:
    base = ov.pop("base", name)
    try:
        res = run(base, max_new_tokens=400, **ov)
        json.dump(res, open(f"results/space_{name}.json", "w"), indent=1)
        st = res["state"]
        print(name, res["wall_s"], "s up", st["count_up"], "down", st["count_down"], flush=True)
        print("  up  :", [e["sym"] for e in st["top_up"][:10]], flush=True)
        print("  down:", [e["sym"] for e in st["top_down"][:10]], flush=True)
    except Exception as e:
        print(name, "FAILED:", repr(e)[:300], flush=True)
