#!/usr/bin/env python3
"""
Compare two OrthoFinder runs on the same DIAMOND results that differ only in the species tree.
  1) species tree of each run vs a reference tree (clade/bipartition agreement)
  2) orthogroups (OG, MCL): identical gene sets?
  3) N0 HOGs restricted to a gene list (e.g. NB-ARC/NLR proteins): how much does the grouping change?
     - pairwise co-membership agreement (Rand index) among the listed genes
     - for each old HOG with >=2 listed genes: best-matching new HOG and Jaccard
     - an optional list of old HOG IDs of interest (e.g. conserved ID fusions) is reported in full

Usage: python3 compare_orthofinder_runs.py OLD_RESULTS NEW_RESULTS REF_TREE.nwk GENES.txt OUT_PREFIX [HOG_ID ...]
  *_RESULTS: OrthoFinder results dirs (with Orthogroups/Orthogroups.tsv, Species_Tree/SpeciesTree_rooted.txt and
             Phylogenetic_Hierarchical_Orthogroups/N0.tsv)
  GENES.txt: one gene ID per line, as written in the OrthoFinder tables (e.g. Species|gene)
"""
import collections, csv, os, re, sys
from itertools import combinations

old, new, reftree, genef, out = sys.argv[1:6]; hog_ids = sys.argv[6:]
csv.field_size_limit(10**9)

def leaves_splits(fn):
    s = open(fn).read().strip()
    s = re.sub(r":[0-9.eE+-]+", "", s); s = re.sub(r"\)[^,();]+", ")", s)
    stack, splits, all_leaves = [], set(), set()
    tok = re.findall(r"\(|\)|,|[^(),;]+", s)
    for t in tok:
        if t == "(": stack.append(set())
        elif t == ")":
            c = stack.pop(); splits.add(frozenset(c))
            if stack: stack[-1] |= c
        elif t == ",": pass
        else:
            name = t.strip()
            all_leaves.add(name)
            if stack: stack[-1].add(name)
    splits = {x for x in splits if 1 < len(x) < len(all_leaves)}
    return all_leaves, splits

def norm(x): return re.sub(r"^GC[AF]_\d+\.\d+_", "", x).replace("_genomic", "").replace(".faa", "")

def read_groups(fn, skip):
    groups = {}
    with open(fn) as f:
        r = csv.reader(f, delimiter="\t"); hdr = next(r)
        for row in r:
            genes = set()
            for cell in row[skip:]:
                for g in cell.split(","):
                    g = g.strip()
                    if g: genes.add(g)
            groups[row[0]] = genes
    return groups

lines = []
def say(s=""): print(s); lines.append(s)

# 1) species trees
L_ref, S_ref = leaves_splits(reftree)
for tag, d in (("old", old), ("new", new)):
    L, S = leaves_splits(os.path.join(d, "Species_Tree", "SpeciesTree_rooted.txt"))
    L = {norm(x) for x in L}; S = {frozenset(norm(y) for y in x) for x in S}
    comp = lambda s, U: frozenset(U - s)
    U = frozenset(L)
    same = sum(1 for x in S if x in S_ref or comp(x, U) in S_ref)
    say(f"species tree {tag}: {len(L)} leaves; {same}/{len(S)} clades also in the reference tree"
        + ("  -> identical topology" if same == len(S) == len(S_ref) else ""))

# 2) orthogroups
o1 = read_groups(os.path.join(old, "Orthogroups", "Orthogroups.tsv"), 1)
o2 = read_groups(os.path.join(new, "Orthogroups", "Orthogroups.tsv"), 1)
s1 = {frozenset(v) for v in o1.values()}; s2 = {frozenset(v) for v in o2.values()}
say(f"orthogroups: old {len(o1)}, new {len(o2)}; identical gene sets: {len(s1 & s2)}; "
    + ("ALL IDENTICAL" if s1 == s2 else f"only in old {len(s1 - s2)}, only in new {len(s2 - s1)}"))
same_ids = sum(1 for k, v in o1.items() if o2.get(k) == v)
say(f"orthogroups with the same ID and the same genes: {same_ids}/{len(o1)}")

# 3) N0 HOGs on the listed genes
genes = {l.strip() for l in open(genef) if l.strip()}
h1 = read_groups(os.path.join(old, "Phylogenetic_Hierarchical_Orthogroups", "N0.tsv"), 3)
h2 = read_groups(os.path.join(new, "Phylogenetic_Hierarchical_Orthogroups", "N0.tsv"), 3)
g1 = {g: k for k, v in h1.items() for g in v if g in genes}
g2 = {g: k for k, v in h2.items() for g in v if g in genes}
both = sorted(set(g1) & set(g2))
say(f"listed genes: {len(genes)}; in an N0 HOG old {len(g1)}, new {len(g2)}, both {len(both)}")
# Rand index on co-membership, computed by counting within groups (no all-pairs loop)
def pairs(groups): return sum(len(v) * (len(v) - 1) // 2 for v in groups)
by1 = collections.defaultdict(set); by2 = collections.defaultdict(set); byboth = collections.defaultdict(set)
for g in both: by1[g1[g]].add(g); by2[g2[g]].add(g); byboth[(g1[g], g2[g])].add(g)
p1, p2, p12 = pairs(by1.values()), pairs(by2.values()), pairs(byboth.values())
n = len(both); tot = n * (n - 1) // 2
rand = (tot - p1 - p2 + 2 * p12) / tot if tot else 1.0
say(f"co-membership: pairs together old {p1}, new {p2}, in both {p12}; Rand index {rand:.5f}")
say(f"pairs together in old kept together in new: {p12 / p1:.4f}" if p1 else "")

rows = []
for hid, members in by1.items():
    cnt = collections.Counter(g2[g] for g in members)
    best, k = cnt.most_common(1)[0]
    jac = len(members & by2[best]) / len(members | by2[best])
    rows.append((hid, len(members), best, len(by2[best]), k, jac, len(cnt)))
with open(out + "_hog_matches.tsv", "w") as o:
    o.write("old_HOG\tlisted_genes_old\tbest_new_HOG\tlisted_genes_new\tshared\tjaccard\tn_new_HOGs\n")
    for r in sorted(rows, key=lambda r: r[5]): o.write("\t".join(map(str, r[:5])) + f"\t{r[5]:.3f}\t{r[6]}\n")
multi = [r for r in rows if r[1] >= 2]
exact = sum(1 for r in multi if r[5] == 1.0)
say(f"old HOGs with >=2 listed genes: {len(multi)}; identical in new run: {exact} ({100 * exact / len(multi):.1f} %)" if multi else "")
for hid in hog_ids:
    m = [r for r in rows if r[0] == hid or r[0] == "N0." + hid]
    if m: r = m[0]; say(f"  {r[0]}: {r[1]} listed genes -> {r[2]} ({r[3]}); shared {r[4]}; Jaccard {r[5]:.3f}; split into {r[6]}")
    else: say(f"  {hid}: not found among old HOGs with listed genes")
open(out + "_summary.txt", "w").write("\n".join(lines) + "\n")
