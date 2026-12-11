#!/usr/bin/env python3
"""
Benchmark ESMFold (HuggingFace facebook/esmfold_v1) on a length-stratified
sample of NLR proteins, to estimate GPU time and memory for the full set
before the structure-based LRR annotation (Xu et al. 2024, PLOS Comput Biol,
doi:10.1371/journal.pcbi.1012526).

For each protein: wall time, peak GPU memory, mean pLDDT; OOM is recorded,
not fatal. Then fits log(time) ~ log(length) and projects the total time for
every sequence in the FASTA (full length).

Usage:
  CUDA_VISIBLE_DEVICES=0 python esmfold_benchmark.py NLR.faa OUT_DIR [--n 60] [--chunk 64] [--seed 1]
"""
import argparse, os, sys, time, math, random, gzip

def read_fasta(path):
    seqs, name, buf = {}, None, []
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf).replace("*", "")
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line)
    if name:
        seqs[name] = "".join(buf).replace("*", "")
    return seqs

def stratified_sample(seqs, n, seed):
    rng = random.Random(seed)
    items = sorted(seqs.items(), key=lambda kv: len(kv[1]))
    k = len(items)
    picks = []
    for i in range(n):  # one protein from each of n length quantile bins
        lo, hi = int(i * k / n), max(int((i + 1) * k / n), int(i * k / n) + 1)
        picks.append(items[rng.randrange(lo, hi)])
    return picks

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fasta")
    ap.add_argument("outdir")
    ap.add_argument("--n", type=int, default=60)
    ap.add_argument("--chunk", type=int, default=64)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()

    import torch
    from transformers import AutoTokenizer, EsmForProteinFolding

    os.makedirs(os.path.join(a.outdir, "pdb"), exist_ok=True)
    seqs = read_fasta(a.fasta)
    lens = [len(s) for s in seqs.values()]
    print(f"{len(seqs)} sequences; length median {sorted(lens)[len(lens)//2]}, max {max(lens)}", flush=True)

    dev = torch.device("cuda")
    print("GPU:", torch.cuda.get_device_name(0), flush=True)
    tok = AutoTokenizer.from_pretrained("facebook/esmfold_v1")
    model = EsmForProteinFolding.from_pretrained("facebook/esmfold_v1", low_cpu_mem_usage=True)
    model = model.to(dev).eval()
    model.esm = model.esm.half()               # language model in fp16 (T4)
    torch.backends.cuda.matmul.allow_tf32 = True
    model.trunk.set_chunk_size(a.chunk)        # lower memory, slower

    sample = stratified_sample(seqs, a.n, a.seed)
    out_tsv = os.path.join(a.outdir, "esmfold_benchmark.tsv")
    rows = []
    with open(out_tsv, "w") as fo:
        fo.write("protein\tlength\tseconds\tpeak_gpu_gb\tmean_plddt\tstatus\n")
        for name, seq in sample:
            torch.cuda.empty_cache()
            torch.cuda.reset_peak_memory_stats()
            t0 = time.time()
            try:
                x = tok([seq], return_tensors="pt", add_special_tokens=False)["input_ids"].to(dev)
                with torch.no_grad():
                    out = model(x)
                torch.cuda.synchronize()
                dt = time.time() - t0
                plddt = out["plddt"][0, :, 1].float().mean().item() * 100  # CA atom
                pdb = model.output_to_pdb(out)[0]
                with gzip.open(os.path.join(a.outdir, "pdb", f"{name}.pdb.gz"), "wt") as fp:
                    fp.write(pdb)
                status = "ok"
            except torch.cuda.OutOfMemoryError:
                dt, plddt, status = time.time() - t0, float("nan"), "OOM"
            peak = torch.cuda.max_memory_allocated() / 1e9
            rows.append((len(seq), dt, status))
            fo.write(f"{name}\t{len(seq)}\t{dt:.1f}\t{peak:.2f}\t{plddt:.1f}\t{status}\n")
            fo.flush()
            print(f"{name}\tL={len(seq)}\t{dt:.1f}s\t{peak:.1f} GB\tpLDDT {plddt:.1f}\t{status}", flush=True)

    ok = [(L, t) for L, t, s in rows if s == "ok" and t > 0]
    oom = [L for L, t, s in rows if s == "OOM"]
    if len(ok) < 5:
        sys.exit("Too few successful runs to fit a time model.")
    xs = [math.log(L) for L, _ in ok]; ys = [math.log(t) for _, t in ok]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    c = my - b * mx
    pred = lambda L: math.exp(c + b * math.log(L))
    min_oom = min(oom) if oom else None
    fit_lens = [L for L in lens if (min_oom is None or L < min_oom)]
    total_h = sum(pred(L) for L in fit_lens) / 3600
    with open(os.path.join(a.outdir, "esmfold_benchmark_summary.txt"), "w") as fs:
        msg = (f"successful {len(ok)}/{len(rows)}; OOM at lengths {sorted(oom) or 'none'}\n"
               f"time ~ L^{b:.2f}; predicted {pred(500):.1f} s at 500 aa, {pred(1000):.1f} s at 1000 aa, {pred(1500):.1f} s at 1500 aa\n"
               f"projected full-length total for {len(fit_lens)}/{len(lens)} sequences below the shortest OOM: {total_h:.1f} GPU-hours "
               f"({total_h/24:.1f} days on one GPU)\n")
        fs.write(msg)
    print(msg)

if __name__ == "__main__":
    main()
