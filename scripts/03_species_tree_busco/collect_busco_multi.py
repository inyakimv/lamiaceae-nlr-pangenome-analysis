#!/usr/bin/env python3
"""
Collect complete BUSCO proteins (single-copy AND duplicated) into one FASTA per
BUSCO gene, for gene-tree inference and ASTRAL-Pro (which accepts several copies
per species). Headers are <species>__c<k>; strip the "__c<k>" from the gene-tree
leaves before ASTRAL-Pro.

A BUSCO gene is kept if it is complete (single or duplicated) in at least
--min-frac of the species. Species with more than --max-copies copies of a gene
contribute their first --max-copies copies (BUSCO order).

Usage: python3 collect_busco_multi.py BUSCO_RUNS_DIR LINEAGE OUT_DIR [--min-frac 0.8] [--max-copies 4]
  BUSCO_RUNS_DIR/<species>/run_<LINEAGE>/busco_sequences/{single,multi}_copy_busco_sequences/*.faa
Writes OUT_DIR/genes_multi/<busco_id>.faa and OUT_DIR/busco_occupancy_multi.tsv
"""
import argparse, glob, os
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument("runs"); ap.add_argument("lineage"); ap.add_argument("out")
ap.add_argument("--min-frac", type=float, default=0.8)
ap.add_argument("--max-copies", type=int, default=4)
a = ap.parse_args()

def read_fasta(path):
    out, name, buf = [], None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name is not None:
                out.append("".join(buf).replace("*", ""))
            name, buf = line, []
        elif line:
            buf.append(line)
    if name is not None:
        out.append("".join(buf).replace("*", ""))
    return out

seqs = defaultdict(dict)              # busco_id -> species -> [sequences]
stats = {}
for d in sorted(glob.glob(os.path.join(a.runs, "*"))):
    if not os.path.isdir(d):
        continue
    sp = os.path.basename(d)
    base = os.path.join(d, f"run_{a.lineage}", "busco_sequences")
    n_s = n_m = 0
    for kind in ("single_copy_busco_sequences", "multi_copy_busco_sequences"):
        for f in glob.glob(os.path.join(base, kind, "*.faa")):
            bid = os.path.basename(f)[:-4]
            ss = read_fasta(f)
            if ss:
                seqs[bid][sp] = ss[: a.max_copies]
                if kind.startswith("single"): n_s += 1
                else: n_m += 1
    if n_s + n_m == 0:
        print(f"WARNING: no BUSCO sequences for {sp}"); continue
    stats[sp] = (n_s, n_m)

n_sp = len(stats); need = a.min_frac * n_sp
keep = sorted(b for b, d in seqs.items() if len(d) >= need)
os.makedirs(os.path.join(a.out, "genes_multi"), exist_ok=True)
for b in keep:
    with open(os.path.join(a.out, "genes_multi", b + ".faa"), "w") as fo:
        for sp, ss in sorted(seqs[b].items()):
            for k, s in enumerate(ss, 1):
                fo.write(f">{sp}__c{k}\n{s}\n")
with open(os.path.join(a.out, "busco_occupancy_multi.tsv"), "w") as fo:
    fo.write("species\tsingle_copy\tduplicated\tkept_genes_present\n")
    for sp in sorted(stats):
        fo.write(f"{sp}\t{stats[sp][0]}\t{stats[sp][1]}\t{sum(1 for b in keep if sp in seqs[b])}\n")
print(f"{n_sp} species; {len(seqs)} complete BUSCOs in >=1 species; "
      f"{len(keep)} kept (complete in >= {a.min_frac:.0%} of species = {need:.0f})")
low = sorted(stats, key=lambda s: sum(1 for b in keep if s in seqs[b]))[:3]
print("species with fewest kept genes: " + ", ".join(f"{s} {sum(1 for b in keep if s in seqs[b])}" for s in low))
