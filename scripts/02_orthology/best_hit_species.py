#!/usr/bin/env python3
"""
Contamination / mislabelling check from OrthoFinder DIAMOND results.
For every protein of a query species, find the species of its best non-self hit (highest bitscore)
and report how the best hits are distributed among the other species, with median % identity.

Usage: python3 best_hit_species.py ORTHOFINDER_WORKING_DIR SPECIES_SUBSTRING [SPECIES_SUBSTRING ...]
  ORTHOFINDER_WORKING_DIR = directory holding SpeciesIDs.txt and Blast{i}_{j}.txt(.gz)
"""
import collections, glob, gzip, os, statistics, sys

wd, queries = sys.argv[1], sys.argv[2:]
sp = {}
for line in open(os.path.join(wd, "SpeciesIDs.txt")):
    i, name = line.rstrip("\n").split(": ", 1)
    sp[int(i)] = os.path.splitext(name)[0]
def opener(fn): return gzip.open(fn, "rt") if fn.endswith(".gz") else open(fn)

for q in queries:
    qi = [i for i, n in sp.items() if q in n]
    if len(qi) != 1: sys.exit(f"'{q}' matches {len(qi)} species: {[sp[i] for i in qi]}")
    qi = qi[0]; best = {}
    for j in sp:
        if j == qi: continue
        fns = glob.glob(os.path.join(wd, f"Blast{qi}_{j}.txt*"))
        if not fns: print(f"  missing Blast{qi}_{j}", file=sys.stderr); continue
        with opener(fns[0]) as f:
            for line in f:
                c = line.split("\t"); bits = float(c[11])
                if c[0] not in best or bits > best[c[0]][0]: best[c[0]] = (bits, j, float(c[2]))
    tally = collections.Counter(b[1] for b in best.values()); pid = collections.defaultdict(list)
    for b in best.values(): pid[b[1]].append(b[2])
    n = len(best)
    print(f"\n=== {sp[qi]}: {n} proteins with a hit in another species ===")
    print(f"{'best-hit species':40s} {'proteins':>9s} {'%':>6s} {'median %id':>11s}")
    for j, k in tally.most_common(10):
        print(f"{sp[j]:40s} {k:9d} {100*k/n:6.1f} {statistics.median(pid[j]):11.1f}")
