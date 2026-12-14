#!/usr/bin/env python3
"""Per-clade status for the circular figure, from Dollo parsimony (a clade is gained once, at the most
recent common ancestor of all species carrying it, and lost wherever absent below that node).

  shared     present in Lamiaceae and in at least one outgroup -> gained before Lamiaceae
  lam_stem   Lamiaceae only, and its species span the Lamiaceae crown -> gained on the Lamiaceae stem
  lam_within Lamiaceae only, within a subclade -> gained inside the family
  og_only    outgroups only (absent from Lamiaceae; includes clades lost on the stem)

Usage: dollo_status.py MATRIX.tsv INGROUP.txt ROOTED_TREE.nwk OUT.tsv
MATRIX: clade x species copy numbers (build_clade_matrix.py; Clade18_RNL/_TNL/_other summed to Clade18).
ROOTED_TREE: <prefix>_rooted.nwk from wagner_gainloss.py (any rooted tree with the same species works).
"""
import collections, re, sys

mat_f, ing_f, tree_f, out_f = sys.argv[1:5]
ing = {l.strip() for l in open(ing_f) if l.strip()}

def parse(s):
    s = s.strip().rstrip(";"); i = 0
    def node():
        nonlocal i
        ch = []
        if s[i] == "(":
            i += 1
            while True:
                ch.append(node())
                if s[i] == ",": i += 1; continue
                if s[i] == ")": i += 1; break
        m = re.match(r"[^,():;\[]*", s[i:]); name = m.group(0); i += len(name)
        if i < len(s) and s[i] == ":":
            m = re.match(r":[^,();\[]*", s[i:]); i += len(m.group(0))
        return {"name": name, "ch": ch}
    return node()

tree = parse(open(tree_f).read())
def tips(n): return {n["name"]} if not n["ch"] else set().union(*(tips(c) for c in n["ch"]))
def mrca_tips(n, want):
    """tip set of the smallest node containing all of `want`"""
    for c in n["ch"]:
        if want <= tips(c): return mrca_tips(c, want)
    return tips(n)
lam_in_tree = ing & tips(tree)
crown = mrca_tips(tree, lam_in_tree)
if crown != lam_in_tree: sys.exit("Lamiaceae are not monophyletic in this tree")

rows = [l.rstrip("\n").split("\t") for l in open(mat_f)]
head, body = rows[0], rows[1:]
counts = collections.defaultdict(lambda: collections.Counter())
for r in body:
    cl = r[0].split("_")[0]
    for sp, v in zip(head[1:], r[1:]): counts[cl][sp] += int(float(v))

out = []
for cl in sorted(counts, key=lambda c: int(re.sub(r"\D", "", c) or 0)):
    lam = {s for s, v in counts[cl].items() if v > 0 and s in lam_in_tree}
    og = {s for s, v in counts[cl].items() if v > 0 and s in tips(tree) and s not in ing}
    if lam and og: st = "shared"
    elif lam: st = "lam_stem" if mrca_tips(tree, lam) == crown else "lam_within"
    elif og: st = "og_only"
    else: st = "none"
    out.append((cl, st, len(lam), len(og)))
with open(out_f, "w") as fo:
    fo.write("clade\tstatus\tlamiaceae_species\toutgroup_species\n")
    for r in out: fo.write("\t".join(map(str, r)) + "\n")
c = collections.Counter(r[1] for r in out)
print(f"{out_f}: {len(out)} clades; " + ", ".join(f"{k} {c[k]}" for k in ("shared", "lam_stem", "lam_within", "og_only", "none") if c[k]))
print("gained on the Lamiaceae stem:", ", ".join(r[0] for r in out if r[1] == "lam_stem"))
