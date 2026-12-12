#!/usr/bin/env python3
"""
Prepare outgroup NB-ARC domains for phylogenetic placement on the NB-ARC
family tree, aligned exactly like the reference alignment (one column per
match state of nbarc.hmm, 248 columns).

1. For each protein keep its best NB-ARC domain (highest domain score,
   i-Evalue <= --max-ievalue) from an hmmsearch --domtblout, envelope coords.
2. Align the domains with hmmalign (A2M) and keep only match columns.
3. Keep domains covering >= --min-cov of the 248 columns (the reference
   alignment uses the same 70 % criterion).

Outputs:
  OUT_domains.faa        unaligned best domains
  OUT_aligned.fasta      aligned queries that pass coverage (input to EPA-ng)
  OUT_queries.tsv        protein, species, domain start/end, coverage, placed (yes/no)

Usage: python3 prep_queries.py nbarc_proteins.faa nbarc_og.domtbl nbarc.hmm OUT [--min-cov 0.7] [--max-ievalue 1e-5]
"""
import argparse, subprocess, tempfile, os

def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fasta"); ap.add_argument("domtbl"); ap.add_argument("hmm"); ap.add_argument("out")
    ap.add_argument("--min-cov", type=float, default=0.7)
    ap.add_argument("--max-ievalue", type=float, default=1e-5)
    a = ap.parse_args()

    seqs = read_fasta(a.fasta)
    best = {}
    with open(a.domtbl) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split()
            p, iev, score, s, e = f[0], float(f[12]), float(f[13]), int(f[19]), int(f[20])
            if iev <= a.max_ievalue and (p not in best or score > best[p][0]):
                best[p] = (score, s, e)

    with open(a.out + "_domains.faa", "w") as fo:
        for p, (_, s, e) in best.items():
            fo.write(f">{p}\n{seqs[p][s - 1:e]}\n")

    a2m = subprocess.run(["hmmalign", "--outformat", "A2M", a.hmm, a.out + "_domains.faa"],
                         capture_output=True, text=True, check=True).stdout
    aln, name = {}, None
    for line in a2m.splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]; aln[name] = []
        elif name:
            aln[name].append(line.strip())
    L = None
    with open(a.out + "_aligned.fasta", "w") as fa, open(a.out + "_queries.tsv", "w") as ft:
        ft.write("protein\tspecies\tdomain_start\tdomain_end\tcoverage\tplaced\n")
        n_ok = 0
        for p, parts in aln.items():
            match = "".join(c for c in "".join(parts) if c == "-" or c.isupper())   # match states only
            L = L or len(match)
            assert len(match) == L, f"{p}: {len(match)} match columns, expected {L}"
            cov = sum(c != "-" for c in match) / L
            ok = cov >= a.min_cov
            _, s, e = best[p]
            ft.write(f"{p}\t{p.split('|')[0]}\t{s}\t{e}\t{cov:.3f}\t{'yes' if ok else 'no'}\n")
            if ok:
                fa.write(f">{p}\n{match}\n"); n_ok += 1
    print(f"{len(seqs)} NB-ARC proteins; {len(best)} with a domain at i-E <= {a.max_ievalue:g}; "
          f"alignment length {L}; {n_ok} pass coverage >= {a.min_cov:.0%}")

if __name__ == "__main__":
    main()
