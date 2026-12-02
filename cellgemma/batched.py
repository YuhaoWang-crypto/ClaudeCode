"""Batched CellGemma Stage-1 generation on CPU, reusing the official engine for prompts and Stage 2."""
import os
import sys

sys.path.insert(0, "/home/user/cellgemma/space_src")
import torch  # noqa: E402

import engine as E  # noqa: E402

LOCAL = "/home/user/cellgemma/model"
E.hf_hub_download = lambda repo, fn, token=None: os.path.join(LOCAL, fn)
E.CellGemmaEngine._select_device = staticmethod(lambda: ("cpu", torch.bfloat16))


def get_engine(threads=None):
    torch.set_num_threads(threads or os.cpu_count() or 4)
    eng = E.CellGemmaEngine(model_id=LOCAL)
    eng.ensure_model_loaded()
    return eng


def generate_batch(eng, genes, dataset="k562", max_new_tokens=400, cell_idx=0):
    """Greedy-generate for several knockdowns at once; returns {gene: (raw_text, ctrl, baseline)}."""
    tok, model = eng._tokenizer, eng._model
    prepared, prompts = {}, []
    for g in genes:
        ctrl, base, prompt, _ = eng.prepare_cell_and_prompt(dataset=dataset, cell_idx=cell_idx,
                                                            kind="crispr", gene=g)
        prepared[g] = (ctrl, base)
        prompts.append(f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n")

    tok.padding_side = "left"
    if tok.pad_token_id is None:
        tok.pad_token = tok.eos_token
    enc = tok(prompts, return_tensors="pt", add_special_tokens=False, padding=True)
    eot = tok.convert_tokens_to_ids("<turn|>")
    with torch.no_grad():
        out = model.generate(**enc, max_new_tokens=max_new_tokens, do_sample=False,
                             pad_token_id=tok.pad_token_id, eos_token_id=[tok.eos_token_id, eot])
    new = out[:, enc["input_ids"].shape[1]:]
    texts = tok.batch_decode(new, skip_special_tokens=True)
    return {g: (texts[i].strip(),) + prepared[g] for i, g in enumerate(genes)}


if __name__ == "__main__":
    import time
    eng = get_engine()
    for bs in (1, 4):
        genes = ["MYC", "GATA1", "RPL5", "HDAC1"][:bs]
        t0 = time.time()
        r = generate_batch(eng, genes, max_new_tokens=100)
        dt = time.time() - t0
        ntok = sum(len(v[0].split()) for v in r.values())
        print(f"batch={bs}: {dt:.0f}s total, {dt / bs:.0f}s per gene, {ntok} gene-tokens", flush=True)
        print("   ", {g: v[0].split()[:4] for g, v in r.items()}, flush=True)
