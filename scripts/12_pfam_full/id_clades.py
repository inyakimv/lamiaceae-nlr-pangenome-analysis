#!/usr/bin/env python3
"""Assign NB-ARC family-tree clades (CD-HIT 85% reps -> all members) to integrated-domain NLRs.
Usage: python3 id_clades.py CLADE_MEMBERS.tsv CDHIT85.clstr RESULTS_DIR"""
import collections, csv, os, re, sys
members, clstr, res = sys.argv[1:4]
def norm(x):
    x = x.strip().lstrip(">").split("...")[0].split()[0]
    if "|" not in x: return None
    sp, g = x.split("|", 1); sp = re.sub(r"^GC[AF]_\d+\.\d+_", "", sp); sp = re.sub(r"_genomic$", "", sp)
    m = re.match(r"(.+?\.t\d+)", g); return f"{sp}|{m.group(1) if m else g}"
rep_clade = {}
for line in open(members):
    p = line.rstrip("\n").split("\t")
    if len(p) >= 2:
        n = norm(p[1])
        if n: rep_clade[n] = p[0]
gene_clade, cluster = {}, []
def flush():
    reps = [g for g, star in cluster if star]; c = rep_clade.get(reps[0]) if reps else None
    if c:
        for g, _ in cluster: gene_clade.setdefault(g, c)
for line in open(clstr):
    if line.startswith(">Cluster"):
        if cluster: flush()
        cluster = []
    else:
        n = norm(line.split(">", 1)[1])
        if n: cluster.append((n, line.rstrip().endswith("*")))
if cluster: flush()
for g, c in rep_clade.items(): gene_clade.setdefault(g, c)
with open(os.path.join(res, "gene_to_clade.tsv"), "w") as o:
    o.write("gene\tspecies\tclade\n")
    for g in sorted(gene_clade): o.write(f"{g}\t{g.split('|')[0]}\t{gene_clade[g]}\n")
clade_n = collections.Counter(gene_clade.values())
clade_id = collections.defaultdict(set); clade_dom = collections.defaultdict(collections.Counter)
rows = list(csv.reader(open(os.path.join(res, "id_nlrs.tsv")), delimiter="\t")); hdr, body = rows[0], rows[1:]; miss = 0
with open(os.path.join(res, "id_nlrs_with_clade.tsv"), "w") as o:
    o.write("\t".join(hdr + ["clade"]) + "\n")
    for r in body:
        c = gene_clade.get(r[0], "not_in_tree"); miss += c == "not_in_tree"
        o.write("\t".join(r + [c]) + "\n")
        if r[5] == "ID": clade_id[c].add(r[0]); clade_dom[c][r[4]] += 1
with open(os.path.join(res, "id_by_clade.tsv"), "w") as o:
    o.write("clade\tnbarc_genes_in_clade\tgenes_with_ID\tfraction\tID_domains\n")
    for c in sorted(clade_id, key=lambda c: -len(clade_id[c])):
        n = clade_n.get(c, 0); doms = ", ".join(f"{d}({k})" for d, k in clade_dom[c].most_common())
        o.write(f"{c}\t{n}\t{len(clade_id[c])}\t{(len(clade_id[c])/n if n else 0):.3f}\t{doms}\n")
print(f"representatives with clade: {len(rep_clade)}; genes with clade after CD-HIT expansion: {len(gene_clade)}; clades: {len(clade_n)}")
print(f"ID rows: {len(body)}; not found in tree: {miss}")
print("clades with non-TE ID-NLRs:")
for c in sorted(clade_id, key=lambda c: -len(clade_id[c]))[:20]:
    print(f"  {c:14s} {len(clade_id[c]):4d} / {clade_n.get(c,0):5d} genes  {', '.join(f'{d}({k})' for d, k in clade_dom[c].most_common(4))}")
