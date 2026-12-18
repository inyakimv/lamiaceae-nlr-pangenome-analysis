#!/usr/bin/env python3
"""Do the core NLR clades sit in conserved collinear context across Lamiaceae?

For every clade, each reference gene is asked whether a syntenic anchor links it to a gene of
the same clade in another backbone genome. Three outcomes are distinguished:

  same_clade   anchored to a gene of this clade          the locus is collinear and still the same gene
  other        anchored, but to a gene of another clade   collinear region, different occupant
  none         no anchor at all                           no collinear block, or the gene was lost

Clades whose genes are overwhelmingly same_clade occupy ancestral loci that have been retained
across the family, which single-copy clades such as Clade76 are expected to show and recent,
lineage-specific expansions are not. The NLR-wide rate is reported as the background any one
clade should be judged against.

Usage:
  syn_clade_anchors.py CLADE_MEMBERS.tsv OUT_PREFIX --ref SPECIES --anchors FILE [FILE ...]
    FILE is <ref>.<sp>.lifted.anchors as written by syn_pairs.sh
"""
import argparse, os, re, sys
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument("members"); ap.add_argument("out")
ap.add_argument("--ref", required=True, help="reference species, as spelled in the anchors file names")
ap.add_argument("--anchors", nargs="+", required=True)
ap.add_argument("--bed", help="reference BED; adds the genome-wide anchor rate as the ALL_GENES row, "
                               "which is the background any clade should be judged against")
ap.add_argument("--clade-col", help="column holding the clade name (default: detected)")
ap.add_argument("--gene-col", help="column holding the gene identifier (default: detected)")
ap.add_argument("--core", default="Clade18,Clade38,Clade42,Clade76,Clade03,Clade37,Clade45,Clade66",
                help="clades to report first (default: the core and stem-gained clades)")
a = ap.parse_args()

GENE = re.compile(r"[A-Za-z0-9.]+-g\d+\.t\d+")

def bare(gene):
    """Elsholtzia_splendens|CM112683.1-g1.t1 -> CM112683.1-g1.t1"""
    m = GENE.search(gene)
    return m.group(0) if m else None

def species_of(gene):
    """GCA_049638885.1_Elsholtzia_splendens_genomic|CM1.1-g1.t1 -> Elsholtzia_splendens"""
    if "|" not in gene: return None
    s = gene.split("|")[0]
    s = re.sub(r"^GC[AF]_\d+\.\d+_", "", s)
    s = re.sub(r"_(genomic|genome)$", "", s)
    return s

# ---- clade membership -------------------------------------------------------
with open(a.members) as f:
    rows_in = [ln.rstrip("\n").split("\t") for ln in f if ln.strip()]
if not rows_in:
    sys.exit(f"{a.members}: no rows")
# the file may or may not carry a header: a first line that already holds a gene identifier is data
if any(GENE.search(x or "") for x in rows_in[0]):
    head = [f"col{i+1}" for i in range(len(rows_in[0]))]
    body = rows_in
    print("no header line; columns numbered", file=sys.stderr)
else:
    head, body = rows_in[0], rows_in[1:]
if not body:
    sys.exit(f"{a.members}: no data rows")

def pick(explicit, score):
    if explicit:
        if explicit not in head: sys.exit(f"no column {explicit!r}; columns are {head}")
        return head.index(explicit)
    best = max(range(len(head)), key=lambda i: score(i))
    if score(best) == 0: sys.exit(f"could not detect the column; columns are {head}")
    return best

gi = pick(a.gene_col,  lambda i: sum(1 for r in body if len(r) > i and GENE.search(r[i])))
ci = pick(a.clade_col, lambda i: sum(1 for r in body if len(r) > i and re.fullmatch(r"Clade\w*", r[i] or "")))
print(f"clade column {head[ci]!r}, gene column {head[gi]!r}", file=sys.stderr)

clade_of, members = {}, defaultdict(lambda: defaultdict(set))   # clade -> species -> {bare gene}
for r in body:
    if len(r) <= max(gi, ci): continue
    g, c = bare(r[gi]), r[ci]
    if not g or not c: continue
    clade_of[g] = c
    members[c][species_of(r[gi]) or "?"].add(g)

# ---- anchors ----------------------------------------------------------------
pairs = {}                                   # species -> ref gene -> {partner genes}
for path in a.anchors:
    name = os.path.basename(path)
    sp = name.replace(".lifted.anchors", "").replace(".anchors", "")
    sp = sp[len(a.ref) + 1:] if sp.startswith(a.ref + ".") else sp
    d = defaultdict(set)
    with open(path) as f:
        for ln in f:
            if ln.startswith("#"): continue
            p = ln.split()
            if len(p) < 2: continue
            g1, g2 = bare(p[0]), bare(p[1])
            if g1 and g2: d[g1].add(g2); d[g2].add(g1)   # orientation is not guaranteed
    pairs[sp] = d
    print(f"{sp}: {sum(len(v) for v in d.values())//2} anchor pairs", file=sys.stderr)

# ---- tabulate ---------------------------------------------------------------
def tally(ref_genes, sp, sp_genes):
    same = other = none = 0
    d = pairs[sp]
    for g in ref_genes:
        partners = d.get(g)
        if not partners: none += 1
        elif partners & sp_genes: same += 1
        else: other += 1
    return same, other, none

def frac(d):
    tot = d["same_clade"] + d["other_clade"] + d["no_anchor"]
    d["frac_same"] = round(d["same_clade"] / tot, 3) if tot else 0.0
    d["frac_anchored"] = round((d["same_clade"] + d["other_clade"]) / tot, 3) if tot else 0.0
    return d

rows = []
all_ref = {g for g, c in clade_of.items() if g in members[c].get(a.ref, ())}
for clade in sorted(members):
    ref_genes = members[clade].get(a.ref, set())
    if not ref_genes: continue
    for sp in sorted(pairs):
        same, other, none = tally(ref_genes, sp, members[clade].get(sp, set()))
        rows.append(frac(dict(clade=clade, species=sp, n_ref_genes=len(ref_genes),
                              same_clade=same, other_clade=other, no_anchor=none)))

# NLR-wide background, over every reference gene in the table
bg = []
for sp in sorted(pairs):
    same = other = none = 0
    for g in all_ref:
        partners = pairs[sp].get(g)
        if not partners: none += 1
        elif any(clade_of.get(p) == clade_of[g] for p in partners): same += 1
        else: other += 1
    bg.append(frac(dict(clade="ALL_NLR", species=sp, n_ref_genes=same + other + none,
                        same_clade=same, other_clade=other, no_anchor=none)))

# genome-wide background: how often does any reference gene have a syntenic anchor at all?
if a.bed:
    with open(a.bed) as f:
        genome = {ln.split("\t")[3] for ln in f if ln.count("\t") >= 3}
    print(f"{len(genome)} genes in {os.path.basename(a.bed)}", file=sys.stderr)
    for sp in sorted(pairs):
        anchored = sum(1 for g in genome if g in pairs[sp])
        bg.insert(0, frac(dict(clade="ALL_GENES", species=sp, n_ref_genes=len(genome),
                               same_clade=0, other_clade=anchored, no_anchor=len(genome) - anchored)))

import csv
with open(a.out + "_by_species.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0] if rows else bg[0]), delimiter="\t")
    w.writeheader(); w.writerows(bg + rows)

# pooled per clade
pooled = defaultdict(lambda: [0, 0, 0])
for r in bg + rows:
    t = pooled[r["clade"]]
    t[0] += r["same_clade"]; t[1] += r["other_clade"]; t[2] += r["no_anchor"]
with open(a.out + "_by_clade.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["clade", "same_clade", "other_clade", "no_anchor", "frac_same", "frac_anchored"])
    for c, (s, o, n) in sorted(pooled.items(), key=lambda kv: -sum(kv[1])):
        tot = s + o + n
        w.writerow([c, s, o, n, round(s / tot, 3) if tot else 0,
                    round((s + o) / tot, 3) if tot else 0])

core = [c for c in (x.strip() for x in a.core.split(",")) if c]
core = [c for c in pooled if any(c == k or c.startswith(k + "_") for k in core)]
head_rows = [c for c in ("ALL_GENES", "ALL_NLR") if c in pooled]
rest = [c for c in sorted(pooled) if c not in core + head_rows]
print(f"\n{'clade':16s} {'same':>7s} {'other':>7s} {'none':>7s} {'frac_same':>10s} {'frac_anchored':>14s}")
for c in head_rows + sorted(core) + rest:
    s, o, n = pooled[c]; tot = s + o + n
    if not tot: print(f"{c:16s}   empty"); continue
    same = "       -" if c == "ALL_GENES" else f"{s/tot:10.3f}"
    print(f"{c:16s} {s:7d} {o:7d} {n:7d} {same:>10s} {(s+o)/tot:14.3f}")
print(f"\nwrote {a.out}_by_species.tsv and {a.out}_by_clade.tsv")
