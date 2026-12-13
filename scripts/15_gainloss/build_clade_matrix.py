#!/usr/bin/env python3
"""
Build the clade x species copy-number matrix for gain/loss analysis:
45 Lamiaceae (gene_to_clade.tsv) + outgroups (EPA-ng clade assignments).

Clade18 (the RNL + TNL lineage of the NB-ARC family tree) is split by domain
content into Clade18_TNL (TIR or TIR_2), Clade18_RNL (RPW8, no TIR) and
Clade18_other, so that the TNL and RNL histories are not mixed.
Outgroup placements on the backbone or with clade_support below
--min-support are not counted (reported in the summary).

Usage:
  python3 build_clade_matrix.py gene_to_clade.tsv protein_architecture.tsv \
      og_assignments.tsv og_pfamA_vs_nbarc.domtbl OUT --ingroup-dir proteomes_45 [--min-support 0.5]
Writes OUT_matrix.tsv (rows clades, columns species) and OUT_ingroup.txt (Lamiaceae species).
"""
import argparse
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument("g2c"); ap.add_argument("arch"); ap.add_argument("og"); ap.add_argument("ogdom"); ap.add_argument("out")
ap.add_argument("--min-support", type=float, default=0.5)
ap.add_argument("--ingroup-dir", required=True, help="folder with one <Species>.faa per ingroup species (e.g. proteomes_45); other species in gene_to_clade (reference leaves) are ignored")
ap.add_argument("--ievalue", type=float, default=1e-3)
a = ap.parse_args()

def split18(clade, tir, rpw8):
    if clade != "Clade18":
        return clade
    return "Clade18_TNL" if tir else ("Clade18_RNL" if rpw8 else "Clade18_other")

arch = {}
with open(a.arch) as fh:
    h = next(fh).rstrip("\n").split("\t"); ix = {k: i for i, k in enumerate(h)}
    for line in fh:
        f = line.rstrip("\n").split("\t")
        arch[f[0]] = (f[ix["has_TIR"]] == "1", f[ix["has_RPW8"]] == "1")

import glob, os
keep = {os.path.basename(f)[:-4] for f in glob.glob(os.path.join(a.ingroup_dir, "*.faa"))}
M = defaultdict(lambda: defaultdict(int))
lam, ignored = set(), defaultdict(int)
with open(a.g2c) as fh:
    next(fh)
    for line in fh:
        g, sp, cl = line.rstrip("\n").split("\t")[:3]
        if sp not in keep:
            ignored[sp] += 1; continue
        tir, rpw8 = arch.get(g, (False, False))
        M[split18(cl, tir, rpw8)][sp] += 1; lam.add(sp)

dom = defaultdict(set)
with open(a.ogdom) as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.split()
        if float(f[12]) <= a.ievalue:
            dom[f[0]].add(f[3])
og_sp, skipped = set(), defaultdict(int)
with open(a.og) as fh:
    next(fh)
    for line in fh:
        q, sp, _, _, _, cl, sup = line.rstrip("\n").split("\t")
        og_sp.add(sp)
        if cl == "backbone" or float(sup) < a.min_support:
            skipped[sp] += 1; continue
        d = dom.get(q, set())
        M[split18(cl, bool(d & {"TIR", "TIR_2"}), "RPW8" in d)][sp] += 1

species = sorted(lam) + sorted(og_sp)
clades = sorted(M, key=lambda c: (int("".join(ch for ch in c[5:7] if ch.isdigit()) or 0), c))
with open(a.out + "_matrix.tsv", "w") as fo:
    fo.write("clade\t" + "\t".join(species) + "\n")
    for c in clades:
        fo.write(c + "\t" + "\t".join(str(M[c][s]) for s in species) + "\n")
with open(a.out + "_ingroup.txt", "w") as fo:
    fo.write("\n".join(sorted(lam)) + "\n")
c18 = {c: (sum(M[c][s] for s in lam), sum(M[c][s] for s in og_sp)) for c in clades if c.startswith("Clade18")}
print("ignored (not in ingroup dir): " + ", ".join(f"{k} {v}" for k, v in sorted(ignored.items())))
if keep - lam:
    print(f"WARNING: ingroup species without any clade gene: {sorted(keep - lam)}")
print(f"{len(clades)} clades x {len(species)} species ({len(lam)} Lamiaceae, {len(og_sp)} outgroups)")
print("Clade18 split (Lamiaceae, outgroups): " + ", ".join(f"{c} {v[0]}/{v[1]}" for c, v in c18.items()))
print("outgroup placements not counted (backbone or low support): " + ", ".join(f"{s} {n}" for s, n in sorted(skipped.items())))
