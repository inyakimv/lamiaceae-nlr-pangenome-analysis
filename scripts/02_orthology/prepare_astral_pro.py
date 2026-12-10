#!/usr/bin/env python3
"""
Convert OrthoFinder Resolved_Gene_Trees (one 'OGxxxx: newick' per line, leaves 'Sp_Sp|gene')
into ASTRAL-Pro input: one newick per line, each leaf relabelled to its species, internal node
labels and branch lengths removed. Trees with < MIN_SP species are skipped.

Usage: python3 prepare_astral_pro.py RESOLVED_GENE_TREES_FILE SPECIES_IDS.txt OUT.nwk [--min-sp 4]
"""
import argparse, os, re
ap = argparse.ArgumentParser(); ap.add_argument("trees"); ap.add_argument("sids"); ap.add_argument("out")
ap.add_argument("--min-sp", type=int, default=4); a = ap.parse_args()

species = sorted((os.path.splitext(l.rstrip("\n").split(": ", 1)[1])[0] for l in open(a.sids)), key=len, reverse=True)
def sp_of(leaf):
    pre = leaf.split("|")[0]
    for s in species:                       # longest names first, so no prefix clashes
        if pre.startswith(s): return s
    raise SystemExit(f"cannot map leaf {leaf}")

leaf_re = re.compile(r"(?<=[(,])([^:(),;]+)")
kept = skipped = 0; used = set()
with open(a.out, "w") as o:
    for line in open(a.trees):
        line = line.strip()
        if not line: continue
        nwk = line.split(": ", 1)[1] if ": " in line[:20] else line
        nwk = re.sub(r"\)[^:(),;]+", ")", nwk)          # drop internal node labels (n1, n2 ...)
        nwk = re.sub(r":[0-9.eE+-]+", "", nwk)          # drop branch lengths
        sps = set()
        def rep(m):
            s = sp_of(m.group(1)); sps.add(s); return s
        nwk = leaf_re.sub(rep, nwk)
        if len(sps) < a.min_sp: skipped += 1; continue
        o.write(nwk + "\n"); kept += 1; used |= sps
print(f"gene trees written: {kept}; skipped (<{a.min_sp} species): {skipped}; species seen: {len(used)}/{len(species)}")
