"""Collect CellGemma run outputs into one compact data.json for the demo page."""
import glob
import json
import math
import os

R = "/home/user/cellgemma/results"
CELL = {"tahoe": "A549 肺癌细胞 (Tahoe-100M)", "k562": "K562 白血病细胞 (Replogle Perturb-seq)"}


def slim(path, label, kind, source, conc=None):
    d = json.load(open(path))
    st = d["state"]

    def g(e):
        return dict(g=e["gene"], lfc=e["lfc"], res=e["residual"], c=e["ctrl_expr"], p=e["pred_expr"],
                    nick=e.get("nick", ""), desc=e.get("desc", "") if e.get("annotated") else "")

    up = sorted(st["top_up"], key=lambda e: -e["lfc"])[:12]
    dn = sorted(st["top_down"], key=lambda e: e["lfc"])[:12]
    return dict(id=os.path.basename(path)[:-5], label=label, kind=kind, ds=st["dataset"], cell=CELL[st["dataset"]],
                source=source, conc=conc, n_up=st["count_up"], n_dn=st["count_down"],
                secs=d.get("wall_s") or d.get("elapsed_s"), prompt_tokens=d.get("prompt_tokens"),
                raw=d["raw_text"][:600], up=[g(e) for e in up], dn=[g(e) for e in dn],
                res={e["gene"]: e["residual"] for e in st.get("all_genes", [])},
                order=d["raw_text"].split())


def cos(a, b):
    keys = set(a) | set(b)
    num = sum(a.get(k, 0) * b.get(k, 0) for k in keys)
    na = math.sqrt(sum(v * v for v in a.values()))
    nb = math.sqrt(sum(v * v for v in b.values()))
    return round(num / (na * nb), 3) if na and nb else 0.0


space = [
    ("space_panobinostat", "Panobinostat 0.5 µM", "drug", 0.5),
    ("space_dasatinib", "Dasatinib 0.5 µM", "drug", 0.5),
    ("space_trametinib", "Trametinib 0.5 µM", "drug", 0.5),
    ("space_myc_kd", "MYC 敲低", "crispr", None),
    ("space_dnmt1_kd", "DNMT1 敲低", "crispr", None),
    ("space_gata1_kd", "GATA1 敲低", "crispr", None),
]
items = [slim(f"{R}/{f}.json", lab, k, "HF Space · ZeroGPU A10G", c) for f, lab, k, c in space]

screen = []
for f in sorted(glob.glob(f"{R}/screen/*.json")):
    base = os.path.basename(f)[:-5]
    ds, name = base.split("_", 1)
    if ds == "k562":
        it = slim(f, f"{name} 敲低", "crispr", "本地 CPU · bf16")
        dn_order = [t[1:] for t in it["order"] if t.startswith("-")]
        it["self_rank"] = dn_order.index(name) + 1 if name in dn_order else None
        screen.append(it)
    else:
        conc = {"Bortezomib": 0.5, "Vorinostat": 5.0}.get(name)
        items.append(slim(f, f"{name} {conc} µM", "drug", "本地 CPU · bf16", conc))

genes = [s["label"].split()[0] for s in screen]
matrix = [[cos(a["res"], b["res"]) for b in screen] for a in screen]

dose = []
for c in ("0.05uM", None, "5uM"):
    f = f"{R}/space_panobinostat{'_' + c if c else ''}.json"
    s = slim(f, "", "drug", "")
    dose.append(dict(conc={"0.05uM": 0.05, "5uM": 5.0}.get(c, 0.5), n=len(s["res"]),
                     mean_abs=round(sum(abs(v) for v in s["res"].values()) / max(1, len(s["res"])), 3),
                     up=[e["g"] for e in s["up"][:8]], dn=[e["g"] for e in s["dn"][:8]], set=set(s["res"])))
for d in dose:
    d["jacc_to_mid"] = round(len(d["set"] & dose[1]["set"]) / len(d["set"] | dose[1]["set"]), 2)
for d in dose:
    del d["set"]

# CPU vs GPU agreement: local 64-token MYC run vs Space 400-token MYC run (greedy decoding)
loc = json.load(open(f"{R}/local_k562_MYC.json"))["raw_text"].split()
gpu = json.load(open(f"{R}/space_myc_kd.json"))["raw_text"].split()
agree = next((k for k, (a, b) in enumerate(zip(loc, gpu)) if a != b), len(loc))
check = dict(local_tokens=len(loc), identical_prefix=agree, set_overlap=len(set(loc) & set(gpu[:len(loc)])), local_secs=json.load(open(f"{R}/local_k562_MYC.json"))["elapsed_s"])

for it in items + screen:
    it.pop("res")
    it["order"] = it["order"][:40]
print([(s["label"], s.get("self_rank")) for s in screen])
out = dict(items=items, screen=dict(genes=genes, matrix=matrix, items=screen), dose=dose, check=check)
json.dump(out, open("/home/user/cellgemma/site/data.json", "w"), ensure_ascii=False, separators=(",", ":"))
print("items", len(items), "screen", len(screen), "check", check)
for g, row in zip(genes, matrix):
    print(f"{g:6s}", " ".join(f"{v:5.2f}" for v in row))
print(dose)
