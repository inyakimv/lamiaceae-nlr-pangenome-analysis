#!/usr/bin/env python3
"""
Crop NLR proteins to the C-terminal region that follows the NB-ARC domain
(where the LRR lies), so that ESMFold fits on a 16 GB GPU.

The crop starts PAD residues before the end of the last NB-ARC envelope
(hmmsearch --domtblout, i-Evalue <= --max-ievalue) and runs to the C-terminus.
Proteins with no NB-ARC hit are written full length (offset 0) and flagged.

Outputs:
  OUT_crop.faa          cropped sequences (same IDs)
  OUT_crop_offsets.tsv  id, full length, NB-ARC end, crop start (1-based), offset, crop length, note
  OUT_full_le<N>.faa    full-length sequences no longer than --max-full (for a full-length check)

Usage: python3 crop_after_nbarc.py IN.faa NBARC.domtbl OUT [--pad 30] [--max-ievalue 1e-5] [--max-full 800]
"""
import argparse

def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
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

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fasta"); ap.add_argument("domtbl"); ap.add_argument("out")
    ap.add_argument("--pad", type=int, default=30)
    ap.add_argument("--max-ievalue", type=float, default=1e-5)
    ap.add_argument("--max-full", type=int, default=800)
    a = ap.parse_args()

    seqs = read_fasta(a.fasta)
    nb_end = {}
    with open(a.domtbl) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split()
            tid, iev, env_to = f[0], float(f[12]), int(f[20])
            if iev <= a.max_ievalue:
                nb_end[tid] = max(nb_end.get(tid, 0), env_to)

    n_crop = n_none = 0
    with open(a.out + "_crop.faa", "w") as fc, open(a.out + "_crop_offsets.tsv", "w") as fo, \
         open(f"{a.out}_full_le{a.max_full}.faa", "w") as ff:
        fo.write("protein\tfull_length\tnbarc_end\tcrop_start\toffset\tcrop_length\tnote\n")
        for name, s in seqs.items():
            if name in nb_end:
                start = max(1, nb_end[name] - a.pad)
                note = "cropped"; n_crop += 1
            else:
                start = 1; note = "no_NBARC_hit_full_length"; n_none += 1
            sub = s[start - 1:]
            fc.write(f">{name}\n{sub}\n")
            fo.write(f"{name}\t{len(s)}\t{nb_end.get(name, 'NA')}\t{start}\t{start - 1}\t{len(sub)}\t{note}\n")
            if len(s) <= a.max_full:
                ff.write(f">{name}\n{s}\n")
    lens = sorted(len(s[(max(1, nb_end[n] - a.pad) if n in nb_end else 1) - 1:]) for n, s in seqs.items())
    print(f"{len(seqs)} proteins: {n_crop} cropped after NB-ARC, {n_none} without NB-ARC hit (kept full length)")
    print(f"crop length median {lens[len(lens)//2]}, max {lens[-1]}")

if __name__ == "__main__":
    main()
