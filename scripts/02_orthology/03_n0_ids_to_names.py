#!/usr/bin/env python3
"""Rebuild N0.tsv from OrthoFinder's internal N0.ids.tsv (not converted to names in our 3.1.5 run).
Usage: python3 03_n0_ids_to_names.py N0.ids.tsv SequenceIDs.txt OUT_N0.tsv"""
import sys
ids_tsv, seqids, out = sys.argv[1:4]
name = {}
with open(seqids) as f:
    for line in f:
        k, v = line.rstrip("\n").split(": ", 1)
        name[k] = v.split()[0]
n_hog = n_genes = 0; missing, wrong_sp = set(), 0
with open(ids_tsv) as f, open(out, "w") as o:
    hdr = f.readline().rstrip("\n").split("\t"); o.write("\t".join(hdr) + "\n"); species = hdr[3:]
    for line in f:
        c = line.rstrip("\n").split("\t"); c += [""] * (len(hdr) - len(c)); new = c[:3]
        for sp, cell in zip(species, c[3:]):
            genes = []
            for g in cell.split(","):
                g = g.strip()
                if not g: continue
                if g not in name: missing.add(g); continue
                nm = name[g]
                if nm.split("|", 1)[0] != sp: wrong_sp += 1
                genes.append(nm)
            n_genes += len(genes); new.append(", ".join(genes))
        o.write("\t".join(new) + "\n"); n_hog += 1
print(f"HOGs: {n_hog}; genes: {n_genes}; species columns: {len(species)}")
print(f"unmapped IDs: {len(missing)}; genes in wrong species column: {wrong_sp}")
if missing or wrong_sp: print("WARNING: mapping not clean"); sys.exit(1)
print("OK:", out)
