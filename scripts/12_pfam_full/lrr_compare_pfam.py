#!/usr/bin/env python3
"""Compare structural LRR segments with Pfam LRR-clan domains. Usage: lrr_compare_pfam.py lrr_structure.tsv pfam.domtbl Pfam-A.clans.tsv OUT.tsv"""
import collections, csv, sys, statistics as s
st, dom, clans, out = sys.argv[1:5]; clan = {}
for l in open(clans):
    p = l.rstrip("\n").split("\t")
    if len(p) >= 4: clan[p[3]] = p[1]
pf = collections.defaultdict(list)
for l in open(dom):
    if l.startswith("#"): continue
    f = l.split()
    if float(f[12]) <= 1e-3 and (clan.get(f[0]) == "CL0022" or f[0].startswith("LRR")): pf[f[3]].append((int(f[19]), int(f[20]), f[0]))
rows = []
for r in csv.DictReader(open(st), delimiter="\t"):
    segs = [tuple(map(int, x.split("-"))) for x in r["struct_LRR_segments"].split(";") if x]
    sres = set(i for a, b in segs for i in range(a, b + 1)); d = pf.get(r["model"], [])
    pres = set(i for a, b, _ in d for i in range(a, b + 1)); inter = len(sres & pres)
    rows.append([r["model"], r["length"], r["struct_LRR_segments"], len(sres), r["approx_repeats"], len(d), len(pres), ";".join(sorted({n for _, _, n in d})), f"{inter/len(sres):.2f}" if sres else "NA"])
with open(out, "w") as o:
    o.write("model\tlength\tstruct_LRR_segments\tstruct_LRR_residues\tstruct_approx_repeats\tpfam_LRR_domains\tpfam_LRR_residues\tpfam_LRR_families\tfraction_struct_LRR_covered_by_pfam\n")
    for x in rows: o.write("\t".join(map(str, x)) + "\n")
print(f"models: {len(rows)}")
print(f"median LRR residues  structure: {s.median([r[3] for r in rows])}  Pfam: {s.median([r[6] for r in rows])}")
print(f"median repeats (structure, approx): {s.median([float(r[4]) for r in rows])}   median Pfam LRR domains: {s.median([r[5] for r in rows])}")
cov = [float(r[8]) for r in rows if r[8] != "NA"]
if cov: print(f"median fraction of structural LRR region covered by Pfam: {s.median(cov):.2f}")
print(f"models with structural LRR but no Pfam LRR: {sum(1 for r in rows if r[3] > 0 and r[5] == 0)}")
for r in rows: print("  " + "\t".join(map(str, [r[0], r[1], r[2], r[4], r[5], r[8]])))
