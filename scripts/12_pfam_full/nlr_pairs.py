#!/usr/bin/env python3
"""Genomic neighbour pairs of NB-ARC genes (ANNEVO GFF3): are Clade 38 / ID-NLRs in head-to-head pairs?
Usage: python3 nlr_pairs.py GFF_DIR RESULTS_DIR SPECIES_LIST [--max-dist 20000] [--focus Clade38]"""
import argparse, bisect, collections, csv, glob, os, re
ap = argparse.ArgumentParser(); ap.add_argument("gff_dir"); ap.add_argument("res"); ap.add_argument("species")
ap.add_argument("--max-dist", type=int, default=20000); ap.add_argument("--focus", default="Clade38"); a = ap.parse_args()
species = {l.strip() for l in open(a.species) if l.strip()}
def tsv(fn): return csv.DictReader(open(os.path.join(a.res, fn)), delimiter="\t")
nbarc = {r["protein"] for r in tsv("protein_architecture.tsv") if r["has_NBARC"] == "1"}
clade = {r["gene"]: r["clade"] for r in tsv("gene_to_clade.tsv")}
idd = collections.defaultdict(set)
for r in tsv("id_nlrs.tsv"):
    if r["type"] == "ID": idd[r["protein"]].add(r["domain"])
pairs = []
for gff in sorted(glob.glob(os.path.join(a.gff_dir, "*_genomic.annevo.gff3"))):
    sp = re.sub(r"_genomic\.annevo\.gff3$", "", re.sub(r"^GC[AF]_\d+\.\d+_", "", os.path.basename(gff)))
    if sp not in species: continue
    allm = collections.defaultdict(list); nlr = collections.defaultdict(list)
    for line in open(gff):
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "mRNA": continue
        tid = re.search(r"ID=([^;]+)", f[8]).group(1); s, e, st = int(f[3]), int(f[4]), f[6]
        allm[f[0]].append(s); p = f"{sp}|{tid}"
        if p in nbarc: nlr[f[0]].append((s, e, st, p))
    for ctg, genes in nlr.items():
        starts = sorted(allm[ctg]); genes.sort()
        for g1, g2 in zip(genes, genes[1:]):
            d = g2[0] - g1[1]
            if d > a.max_dist: continue
            ori = "head-to-head" if (g1[2], g2[2]) == ("-", "+") else ("tail-to-tail" if (g1[2], g2[2]) == ("+", "-") else "tandem")
            between = bisect.bisect_left(starts, g2[0]) - bisect.bisect_right(starts, g1[0])
            pairs.append([sp, ctg, g1[3], g2[3], ori, d, max(0, between), clade.get(g1[3], "NA"), clade.get(g2[3], "NA"),
                          ";".join(sorted(idd.get(g1[3], ()))), ";".join(sorted(idd.get(g2[3], ())))])
with open(os.path.join(a.res, "nlr_pairs.tsv"), "w") as o:
    o.write("species\tcontig\tgene1\tgene2\torientation\tdistance_bp\tgenes_between\tclade1\tclade2\tID1\tID2\n")
    for r in pairs: o.write("\t".join(map(str, r)) + "\n")
out = []
def say(s): print(s); out.append(s)
tot = collections.Counter(r[4] for r in pairs)
say(f"adjacent NB-ARC pairs within {a.max_dist} bp: {len(pairs)}  {dict(tot)}")
say(f"background head-to-head fraction among adjacent pairs: {(tot['head-to-head']/len(pairs) if pairs else 0):.3f}")
def report(label, is_focal):
    sub = [r for r in pairs if is_focal(r[2]) or is_focal(r[3])]; c = collections.Counter(r[4] for r in sub)
    say(f"\n== {label}: pairs involving them: {len(sub)}  {dict(c)}" + (f"  head-to-head fraction {c['head-to-head']/len(sub):.3f}" if sub else ""))
    h = [r for r in sub if r[4] == "head-to-head"]; pc = collections.Counter()
    for r in h:
        if is_focal(r[2]): pc[r[8]] += 1
        if is_focal(r[3]): pc[r[7]] += 1
    if h: say("   partner clades in head-to-head pairs: " + ", ".join(f"{k}({v})" for k, v in pc.most_common(10)))
    for r in h[:30]:
        say(f"   {r[0]:26s} {r[2].split('|')[1]:24s}[{r[7]}|{r[9] or '-'}]  <->  {r[3].split('|')[1]:24s}[{r[8]}|{r[10] or '-'}]  {r[5]} bp, {r[6]} genes between")
report(a.focus, lambda g: clade.get(g) == a.focus)
report("NLRs with a non-TE integrated domain", lambda g: g in idd)
focus_genes = {g for g, c in clade.items() if c == a.focus and g.split("|")[0] in species}
in_pair = {g for r in pairs if r[4] == "head-to-head" for g in (r[2], r[3])}
say(f"\n{a.focus} genes in the tree: {len(focus_genes)}; in a head-to-head pair: {len(focus_genes & in_pair)}")
say(f"ID-NLRs: {len(set(idd))}; in a head-to-head pair: {len(set(idd) & in_pair)}")
open(os.path.join(a.res, "nlr_pairs_summary.txt"), "w").write("\n".join(out) + "\n")
