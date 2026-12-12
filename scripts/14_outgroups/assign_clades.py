#!/usr/bin/env python3
"""
Assign EPA-ng placements of outgroup NB-ARC domains to the clades of the
NB-ARC family tree (refs_clade_members.tsv from 01_partition_refs.py).

Each edge of the reference tree splits its leaves in two. A placement edge
gets clade C if all clade-labelled leaves on one side of it belong to C (so a
query placed inside a clade, or on its stem, takes that clade); otherwise the
edge lies on the backbone between clades ("backbone"). This test does not
depend on where the tree is rooted. Per query: label of the best placement
(highest LWR) and the summed LWR of all its placements carrying that label
(clade_support).

Outputs:
  OUT_assignments.tsv   query, species, best_edge, best_LWR, pendant_length, clade, clade_support
  OUT_counts.tsv        species x clade counts (assigned with clade_support >= --min-support)

Usage: python3 assign_clades.py epa_result.jplace refs_clade_members.tsv OUT [--min-support 0.5]
"""
import argparse, json, re
from collections import Counter, defaultdict

class Node:
    __slots__ = ("children", "name", "edge")
    def __init__(self):
        self.children, self.name, self.edge = [], None, None

def parse_jplace_tree(s):
    """Newick with {edge_num} after each branch length, as in jplace."""
    s = s.strip().rstrip(";")
    i, n = 0, len(s)
    def node():
        nonlocal i
        nd = Node()
        if s[i] == "(":
            i += 1
            while True:
                nd.children.append(node())
                if s[i] == ",":
                    i += 1; continue
                if s[i] == ")":
                    i += 1; break
        m = re.compile(r"[^:,(){}\[\]]*").match(s, i); nd.name = m.group(0) or None; i = m.end()
        if i < n and s[i] == ":":
            m = re.compile(r":[^,(){}\[\]]*").match(s, i); i = m.end()
        if i < n and s[i] == "{":
            j = s.index("}", i); nd.edge = int(s[i + 1:j]); i = j + 1
        if i < n and s[i] == "[":
            i = s.index("]", i) + 1
        return nd
    return node()

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("jplace"); ap.add_argument("members"); ap.add_argument("out")
    ap.add_argument("--min-support", type=float, default=0.5)
    a = ap.parse_args()

    clade_of = {}
    with open(a.members) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2 and f[0].startswith("Clade"):
                clade_of[f[1]] = f[0]

    J = json.load(open(a.jplace))
    root = parse_jplace_tree(J["tree"])
    fields = J["fields"]
    fi = {f: k for k, f in enumerate(fields)}

    total = Counter()
    below = {}          # edge -> Counter of clades below it
    parent_edge = {}    # edge -> edge of the parent node (None at the root)
    n_leaves = n_lab = 0
    def walk(nd, up=None):
        nonlocal n_leaves, n_lab
        c = Counter()
        if not nd.children:
            n_leaves += 1
            cl = clade_of.get(nd.name)
            if cl:
                c[cl] += 1; n_lab += 1
        for ch in nd.children:
            c.update(walk(ch, nd.edge))
        if nd.edge is not None:
            below[nd.edge] = c
            parent_edge[nd.edge] = up
        return c
    total = walk(root)
    print(f"reference tree: {n_leaves} leaves, {n_lab} with a clade label, {len(total)} clades, {len(below)} edges")

    def edge_label(e):
        b = below[e]
        while not b and parent_edge.get(e) is not None:   # only unlabelled leaves below (e.g. a reference NLR): use the parent edge
            e = parent_edge[e]; b = below[e]
        if len(b) == 1:
            return next(iter(b))
        above = total - b
        if len(above) == 1:
            return next(iter(above))
        return "backbone"
    lab_cache = {}

    rows = []
    for pl in J["placements"]:
        names = [x if isinstance(x, str) else x[0] for x in pl.get("n", pl.get("nm", []))]
        ps = sorted(pl["p"], key=lambda r: -r[fi["like_weight_ratio"]])
        mass = defaultdict(float)
        for r in ps:
            e = r[fi["edge_num"]]
            if e not in lab_cache:
                lab_cache[e] = edge_label(e)
            mass[lab_cache[e]] += r[fi["like_weight_ratio"]]
        b = ps[0]; lab = lab_cache[b[fi["edge_num"]]]
        for q in names:
            rows.append((q, q.split("|")[0], b[fi["edge_num"]], b[fi["like_weight_ratio"]],
                         b[fi["pendant_length"]], lab, mass[lab]))

    with open(a.out + "_assignments.tsv", "w") as fo:
        fo.write("query\tspecies\tbest_edge\tbest_LWR\tpendant_length\tclade\tclade_support\n")
        for r in sorted(rows, key=lambda r: (r[1], r[5], r[0])):
            fo.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.3f}\t{r[4]:.4f}\t{r[5]}\t{r[6]:.3f}\n")

    cnt = defaultdict(Counter)
    for q, sp, e, lwr, pend, lab, sup in rows:
        cnt[sp][lab if sup >= a.min_support else "uncertain"] += 1
    species = sorted(cnt)
    labels = sorted({l for c in cnt.values() for l in c},
                    key=lambda x: (not x.startswith("Clade"), x))
    with open(a.out + "_counts.tsv", "w") as fo:
        fo.write("clade\t" + "\t".join(species) + "\n")
        for l in labels:
            fo.write(l + "\t" + "\t".join(str(cnt[s][l]) for s in species) + "\n")
    n_b = sum(1 for r in rows if r[5] == "backbone")
    n_u = sum(1 for r in rows if r[6] < a.min_support)
    print(f"{len(rows)} queries: {len(rows) - n_b} placed in a clade, {n_b} on the backbone; "
          f"{n_u} with clade_support < {a.min_support}")

if __name__ == "__main__":
    main()
