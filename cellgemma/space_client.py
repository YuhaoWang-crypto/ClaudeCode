"""Call the official google/cellgemma HF Space (ZeroGPU A10G) and save the final result JSON."""
import json
import sys
import time

from gradio_client import Client

PRESETS = {
    "panobinostat": dict(dataset="tahoe", kind="drug", drug_name="Panobinostat",
                         smiles="Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1", concentration_um=0.5),
    "dasatinib": dict(dataset="tahoe", kind="drug", drug_name="Dasatinib",
                      smiles="Cc1nc(Nc2ncc(C(=O)Nc3c(C)cccc3Cl)s2)cc(N2CCN(CCO)CC2)n1", concentration_um=0.5),
    "trametinib": dict(dataset="tahoe", kind="drug", drug_name="Trametinib",
                       smiles="CC1=C2C(=C(N(C1=O)C)NC3=C(C=C(C=C3)I)F)C(=O)N(C(=O)N2C4=CC=CC(=C4)NC(=O)C)C5CC5",
                       concentration_um=0.5),
    "myc_kd": dict(dataset="k562", kind="crispr", gene="MYC"),
    "dnmt1_kd": dict(dataset="k562", kind="crispr", gene="DNMT1"),
}


def run(name: str, max_new_tokens: int = 400, cell_idx: int = 0, **overrides) -> dict:
    req = dict(PRESETS[name], cell_idx=cell_idx, max_new_tokens=max_new_tokens, temperature=0.0)
    req.update(overrides)
    client = Client("google/cellgemma", verbose=False)
    t0 = time.time()
    job = client.submit(json.dumps(req), api_name="/predict")
    final = None
    for out in job:  # streamed JSON events
        try:
            ev = json.loads(out)
        except Exception:
            continue
        if ev.get("type") == "error":
            raise RuntimeError(ev.get("message"))
        if ev.get("type") == "complete":
            final = ev
    if final is None:  # fall back to the job's last output
        final = json.loads(job.outputs()[-1])
    final["request"] = req
    final["wall_s"] = round(time.time() - t0, 1)
    return final


if __name__ == "__main__":
    name = sys.argv[1]
    toks = int(sys.argv[2]) if len(sys.argv) > 2 else 400
    res = run(name, max_new_tokens=toks)
    out = f"/home/user/cellgemma/results/space_{name}.json"
    with open(out, "w") as f:
        json.dump(res, f, indent=1)
    st = res["state"]
    print(name, "wall", res["wall_s"], "s | up", st["count_up"], "down", st["count_down"])
    print("verdict:", st["verdict"]["headline"])
    print("top up  :", [(e["sym"], e["lfc"]) for e in st["top_up"][:8]])
    print("top down:", [(e["sym"], e["lfc"]) for e in st["top_down"][:8]])
