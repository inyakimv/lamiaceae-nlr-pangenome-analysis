#!/usr/bin/env python3
"""
Gene gain/loss of NLR clades on a species tree by parsimony, computed exactly
by Sankoff dynamic programming on integer copy numbers.

Two reconstructions per clade:
  copy number      Wagner parsimony (Farris 1970; as in the Count program):
                   states 0..max, --gain-cost per copy gained, 1 per copy lost
                   (1 = classic Wagner; 2-3 = gains costlier, a common sensitivity check)
  presence/absence Dollo parsimony: a clade arises once (gain cost larger than the
                   number of species) and can be lost any number of times
The root is treated as descending from an ancestor without the clade, so copies
present at the root count as gains. Ties: at the root the smallest optimal state
is taken; on a branch the child keeps the parent state when that is optimal.
The number of equally parsimonious root states is reported.
In OUT_events.tsv the event type comes from the Dollo reconstruction and the
copy numbers from the Wagner one, so they can disagree (e.g. a Dollo loss
where Wagner already has 0 copies at the parent).

Input tree: Newick (e.g. ASTRAL output, unrooted); it is rooted on the branch
to --outgroup. Matrix: rows clades, columns species (build_clade_matrix.py).

Outputs:
  OUT_rooted.nwk    the rooted tree, internal nodes labelled with their ids
  OUT_nodes.tsv     node, parent, n_leaves, leaves (the clade of species below the branch above the node)
  OUT_branches.tsv  per branch: copies gained, copies lost, clades gained, clades lost
  OUT_events.tsv    every presence/absence change: clade, node, gain/loss, copies at parent -> node
  OUT_ancestral.tsv copy number of every clade at every internal node
  OUT_summary.txt   totals, root, ingroup stem (MRCA of --ingroup species) and its events

Usage: python3 wagner_gainloss.py TREE MATRIX OUT --outgroup Solanum_lycopersicum [--ingroup ingroup.txt] [--gain-cost 1]
"""
import argparse, re, sys
from collections import defaultdict

sys.setrecursionlimit(100000)

class Node:
    def __init__(self, name=None):
        self.name, self.ch, self.parent, self.id = name, [], None, None

def parse_newick(s):
    s = s.strip().rstrip(";")
    i = 0
    def node():
        nonlocal i
        nd = Node()
        if s[i] == "(":
            i += 1
            while True:
                c = node(); c.parent = nd; nd.ch.append(c)
                if s[i] == ",":
                    i += 1; continue
                i += 1; break
        m = re.compile(r"[^:,();\[\]]*").match(s, i); i = m.end()
        nd.name = m.group(0) if not nd.ch else None
        if i < len(s) and s[i] == ":":
            i = re.compile(r":[^,();\[\]]*").match(s, i).end()
        if i < len(s) and s[i] == "[":
            i = s.index("]", i) + 1
        return nd
    return node()

def reroot(root, outgroup):
    adj = defaultdict(list)
    leaves, stack = {}, [root]
    while stack:
        n = stack.pop()
        if not n.ch:
            leaves[n.name] = n
        for c in n.ch:
            adj[n].append(c); adj[c].append(n); stack.append(c)
    if outgroup not in leaves:
        sys.exit(f"outgroup {outgroup} not in tree")
    og = leaves[outgroup]; nb = adj[og][0]
    new = Node()
    def build(cur, prev):
        nn = Node(cur.name if not [x for x in adj[cur] if x is not prev] else None)
        for x in adj[cur]:
            if x is prev:
                continue
            c = build(x, cur); c.parent = nn; nn.ch.append(c)
        if nn.ch:
            nn.name = None
        return nn
    a, b = build(og, nb), build(nb, og)
    for c in (a, b):
        c.parent = new; new.ch.append(c)
    def collapse(n):              # remove degree-2 nodes left over from the old root
        for k, c in enumerate(n.ch):
            while len(c.ch) == 1:
                g = c.ch[0]; g.parent = n; n.ch[k] = g; c = g
            collapse(c)
    collapse(new)
    return new

def postorder(n):
    out, stack = [], [(n, False)]
    while stack:
        x, done = stack.pop()
        if done or not x.ch:
            out.append(x)
        else:
            stack.append((x, True)); stack.extend((c, False) for c in x.ch)
    return out

def dist(p, t, g):
    """cost of going from parent state p to child state t: g per copy gained, 1 per copy lost"""
    return g * (t - p) if t > p else (p - t)

def l1_min(cost, g):
    """f(s) = min_t cost[t] + dist(s, t) (asymmetric distance transform, two passes)."""
    f = cost[:]
    for s in range(1, len(f)):           # child t < s: losses
        f[s] = min(f[s], f[s - 1] + 1)
    for s in range(len(f) - 2, -1, -1):  # child t > s: gains
        f[s] = min(f[s], f[s + 1] + g)
    return f

def sankoff(nodes, root, vals, K, g=1):
    INF = float("inf")
    C = {}
    for n in nodes:
        if not n.ch:
            v = vals[n.name]; C[n] = [0 if s == v else INF for s in range(K + 1)]
        else:
            tot = [0] * (K + 1)
            for c in n.ch:
                f = l1_min(C[c], g)
                tot = [x + y for x, y in zip(tot, f)]
            C[n] = tot
    R = [C[root][s] + g * s for s in range(K + 1)]   # the root descends from an ancestor without the clade
    best = min(R); ties = sum(1 for x in R if x == best)
    S = {root: R.index(best)}
    stack = [root]
    while stack:
        n = stack.pop()
        for c in n.ch:
            p = S[n]
            S[c] = min(range(K + 1), key=lambda t: (C[c][t] + dist(p, t, g), abs(p - t)))
            stack.append(c)
    return S, best, ties

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tree"); ap.add_argument("matrix"); ap.add_argument("out")
    ap.add_argument("--outgroup", required=True); ap.add_argument("--ingroup")
    ap.add_argument("--gain-cost", type=float, default=1.0, help="cost of one copy gained (loss = 1); 1 = Wagner")
    a = ap.parse_args()

    root = reroot(parse_newick(open(a.tree).read()), a.outgroup)
    nodes = postorder(root)
    leaves_of = {}
    for k, n in enumerate(nodes):
        n.id = n.name if not n.ch else f"N{k:03d}"
        leaves_of[n] = [n.name] if not n.ch else sorted(x for c in n.ch for x in leaves_of[c])
    tips = set(leaves_of[root])

    with open(a.matrix) as fh:
        sp = next(fh).rstrip("\n").split("\t")[1:]
        mat = {f[0]: dict(zip(sp, map(int, f[1:]))) for f in (l.rstrip("\n").split("\t") for l in fh)}
    missing = tips - set(sp); extra = set(sp) - tips
    if missing:
        sys.exit(f"species in tree but not in matrix: {sorted(missing)}")
    if extra:
        print(f"note: matrix species not in tree, ignored: {sorted(extra)}")

    br = defaultdict(lambda: [0, 0, 0, 0])      # copies gained, lost, clades gained, lost
    events, anc, root_ties = [], {}, {}
    for cl, row in mat.items():
        vals = {s: row[s] for s in tips}
        K = max(vals.values())
        S, cost, ties = sankoff(nodes, root, vals, K, a.gain_cost)
        P, pcost, pties = sankoff(nodes, root, {s: int(v > 0) for s, v in vals.items()}, 1, len(tips) + 1)
        anc[cl] = S; root_ties[cl] = (ties, pties)
        for n in nodes:
            if n is root:
                continue
            d = S[n] - S[n.parent]
            if d > 0: br[n][0] += d
            elif d < 0: br[n][1] -= d
            if P[n] != P[n.parent]:
                kind = "gain" if P[n] else "loss"
                br[n][2 if P[n] else 3] += 1
                events.append((cl, n.id, kind, S[n.parent], S[n]))

    stem = None
    if a.ingroup:
        ing = {l.strip() for l in open(a.ingroup) if l.strip()} & tips
        cand = [n for n in nodes if set(leaves_of[n]) >= ing]
        stem = min(cand, key=lambda n: len(leaves_of[n]))

    def to_newick(n):
        if not n.ch:
            return n.name
        return "(" + ",".join(to_newick(c) for c in n.ch) + ")" + n.id
    with open(a.out + "_rooted.nwk", "w") as fo:          # rooted topology, internal nodes labelled with their ids
        fo.write(to_newick(root) + ";\n")
    with open(a.out + "_nodes.tsv", "w") as fo:
        fo.write("node\tparent\tn_leaves\tleaves\n")
        for n in nodes:
            fo.write(f"{n.id}\t{n.parent.id if n.parent else 'root'}\t{len(leaves_of[n])}\t{','.join(leaves_of[n])}\n")
    with open(a.out + "_branches.tsv", "w") as fo:
        fo.write("node\tn_leaves\tcopies_gained\tcopies_lost\tclades_gained\tclades_lost\tnote\n")
        for n in nodes:
            if n is root:
                continue
            g = br[n]
            note = "ingroup_stem" if n is stem else ""
            fo.write(f"{n.id}\t{len(leaves_of[n])}\t{g[0]}\t{g[1]}\t{g[2]}\t{g[3]}\t{note}\n")
    with open(a.out + "_events.tsv", "w") as fo:
        fo.write("clade\tnode\ttype\tcopies_parent\tcopies_node\n")
        for e in sorted(events, key=lambda e: (e[1], e[0])):
            fo.write("\t".join(map(str, e)) + "\n")
    internal = [n for n in nodes if n.ch]
    with open(a.out + "_ancestral.tsv", "w") as fo:
        fo.write("clade\t" + "\t".join(n.id for n in internal) + "\n")
        for cl in mat:
            fo.write(cl + "\t" + "\t".join(str(anc[cl][n]) for n in internal) + "\n")

    tg = sum(v[0] for v in br.values()); tl = sum(v[1] for v in br.values())
    lines = [f"tree: {len(tips)} species, rooted on {a.outgroup}; {len(mat)} clades",
             f"total copy-number changes: {tg} gains, {tl} losses",
             f"root (ancestor of all species): {sum(1 for cl in mat if anc[cl][root] > 0)} clades present, "
             f"{sum(anc[cl][root] for cl in mat)} copies",
             f"clades with tied optimal root states (copy number / presence): "
             f"{sum(1 for v in root_ties.values() if v[0] > 1)} / {sum(1 for v in root_ties.values() if v[1] > 1)}"]
    if stem is not None:
        par = stem.parent
        lines += [f"ingroup stem = branch above {stem.id} ({len(leaves_of[stem])} species)",
                  f"  at the ingroup ancestor: {sum(1 for cl in mat if anc[cl][stem] > 0)} clades, {sum(anc[cl][stem] for cl in mat)} copies",
                  f"  on the stem branch: {br[stem][0]} copies gained, {br[stem][1]} lost; "
                  f"clades gained {br[stem][2]}, lost {br[stem][3]}",
                  "  presence/absence changes on the stem (Dollo): " +
                  ("; ".join(f"{e[0]} {e[2]}" for e in events if e[1] == stem.id) or "none"),
                  "  copy-number changes on the stem (Wagner): " +
                  ("; ".join(f"{cl} {anc[cl][par]}->{anc[cl][stem]}" for cl in mat if anc[cl][stem] != anc[cl][par]) or "none")]
    open(a.out + "_summary.txt", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))

if __name__ == "__main__":
    main()
