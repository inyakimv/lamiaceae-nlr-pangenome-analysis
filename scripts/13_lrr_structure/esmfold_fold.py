#!/usr/bin/env python3
"""
Fold protein sequences with ESMFold (HuggingFace facebook/esmfold_v1) on one GPU.
Resumable: proteins whose PDB already exists are skipped, so the run can be
stopped (kill) and relaunched with the same command.

Writes OUT_DIR/pdb/<id>.pdb (or .pdb.gz with --gz) and appends one line per
protein to OUT_DIR/esmfold_log.tsv (id, length, seconds, peak GPU GB, mean
pLDDT, status). Sequences longer than --max-len are skipped and logged.

Usage:
  CUDA_VISIBLE_DEVICES=2 python esmfold_fold.py IN.faa OUT_DIR [--max-len 2000] [--chunk 64] [--gz]
"""
import argparse, os, time, gzip

def read_fasta(path):
    seqs, name, buf = [], None, []
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    seqs.append((name, "".join(buf).replace("*", "")))
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line)
    if name:
        seqs.append((name, "".join(buf).replace("*", "")))
    return seqs

def safe(name):
    return name.replace("|", "__").replace("/", "_")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fasta"); ap.add_argument("outdir")
    ap.add_argument("--max-len", type=int, default=2000)
    ap.add_argument("--chunk", type=int, default=64)
    ap.add_argument("--gz", action="store_true")
    a = ap.parse_args()

    import torch
    from transformers import AutoTokenizer, EsmForProteinFolding

    pdbdir = os.path.join(a.outdir, "pdb"); os.makedirs(pdbdir, exist_ok=True)
    ext = ".pdb.gz" if a.gz else ".pdb"
    log = os.path.join(a.outdir, "esmfold_log.tsv")
    new_log = not os.path.exists(log)
    seqs = sorted(read_fasta(a.fasta), key=lambda kv: len(kv[1]))  # short first
    todo = [(n, s) for n, s in seqs if not os.path.exists(os.path.join(pdbdir, safe(n) + ext))]
    print(f"{len(seqs)} sequences, {len(seqs) - len(todo)} already done, {len(todo)} to fold", flush=True)

    dev = torch.device("cuda")
    tok = AutoTokenizer.from_pretrained("facebook/esmfold_v1")
    model = EsmForProteinFolding.from_pretrained("facebook/esmfold_v1", low_cpu_mem_usage=True).to(dev).eval()
    model.esm = model.esm.half()
    torch.backends.cuda.matmul.allow_tf32 = True
    model.trunk.set_chunk_size(a.chunk)

    with open(log, "a") as fo:
        if new_log:
            fo.write("protein\tlength\tseconds\tpeak_gpu_gb\tmean_plddt\tstatus\n")
        for i, (name, seq) in enumerate(todo, 1):
            if len(seq) > a.max_len:
                fo.write(f"{name}\t{len(seq)}\t0\t0\tnan\tskipped_length\n"); fo.flush(); continue
            torch.cuda.empty_cache(); torch.cuda.reset_peak_memory_stats()
            t0 = time.time()
            try:
                x = tok([seq], return_tensors="pt", add_special_tokens=False)["input_ids"].to(dev)
                with torch.no_grad():
                    out = model(x)
                plddt = out["plddt"][0, :, 1].float().mean().item() * 100
                pdb = model.output_to_pdb(out)[0]
                path = os.path.join(pdbdir, safe(name) + ext)
                tmp = path + ".tmp"
                with (gzip.open(tmp, "wt") if a.gz else open(tmp, "w")) as fp:
                    fp.write(pdb)
                os.replace(tmp, path)  # only complete files count as done
                status = "ok"
            except torch.cuda.OutOfMemoryError:
                plddt, status = float("nan"), "OOM"
            dt = time.time() - t0
            peak = torch.cuda.max_memory_allocated() / 1e9
            fo.write(f"{name}\t{len(seq)}\t{dt:.1f}\t{peak:.2f}\t{plddt:.1f}\t{status}\n"); fo.flush()
            if i % 25 == 0 or status != "ok":
                print(f"[{i}/{len(todo)}] {name} L={len(seq)} {dt:.1f}s pLDDT {plddt:.1f} {status}", flush=True)
    print("done", flush=True)

if __name__ == "__main__":
    main()
