#!/usr/bin/env python3
"""
Collect single-copy BUSCO proteins (BUSCO 5, protein mode) into one FASTA per
BUSCO gene, with the species name as header, keeping genes found as complete
single-copy in at least --min-frac of the species.

Usage: python3 collect_busco.py BUSCO_RUNS_DIR LINEAGE OUT_DIR [--min-frac 0.8]
  BUSCO_RUNS_DIR/<species>/run_<LINEAGE>/busco_sequences/single_copy_busco_sequences/*.faa
Writes OUT_DIR/genes/<busco_id>.faa and OUT_DIR/busco_occupancy.tsv (species, single-copy BUSCOs, kept genes present)
"""
import argparse, glob, os
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument("runs"); ap.add_argument("lineage"); ap.add_argument("out")
ap.add_argument("--min-frac", type=float, default=0.8)
a = ap.parse_args()

seqs = defaultdict(dict)        # busco_id -> species -> sequence
per_sp = {}
for d in sorted(glob.glob(os.path.join(a.runs, "*"))):
    sp = os.path.basename(d)
    sc = os.path.join(d, f"run_{a.lineage}", "busco_sequences", "single_copy_busco_sequences")
    files = glob.glob(os.path.join(sc, "*.faa"))
    if not files:
        print(f"WARNING: no single-copy sequences for {sp}"); continue
    per_sp[sp] = len(files)
    for f in files:
        bid = os.path.basename(f)[:-4]
        s = "".join(l.strip() for l in open(f) if not l.startswith(">")).replace("*", "")
        seqs[bid][sp] = s

n_sp = len(per_sp)
need = a.min_frac * n_sp
keep = sorted(b for b, d in seqs.items() if len(d) >= need)
os.makedirs(os.path.join(a.out, "genes"), exist_ok=True)
for b in keep:
    with open(os.path.join(a.out, "genes", b + ".faa"), "w") as fo:
        for sp, s in sorted(seqs[b].items()):
            fo.write(f">{sp}\n{s}\n")
with open(os.path.join(a.out, "busco_occupancy.tsv"), "w") as fo:
    fo.write("species\tsingle_copy_buscos\tkept_genes_present\n")
    for sp in sorted(per_sp):
        fo.write(f"{sp}\t{per_sp[sp]}\t{sum(1 for b in keep if sp in seqs[b])}\n")
print(f"{n_sp} species; {len(seqs)} BUSCOs single-copy in >=1 species; "
      f"{len(keep)} kept (single-copy in >= {a.min_frac:.0%} of species = {need:.0f})")
