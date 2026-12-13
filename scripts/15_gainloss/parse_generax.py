#!/usr/bin/env python3
"""Per-family GeneRax reconciliation summary at the Lamiaceae crown.
GeneRax 2.0.4 reports per-species-node event counts summed over all families, so each family is first
re-evaluated alone on its final gene tree (--strategy EVAL, seconds per family); this script then reads
<evaldir>/<family>/per_species_event_counts.txt (lines: NODE S=.. SL=.. D=.. T=.. TL=..).

Copies of a family present at species node X = S(X) + SL(X) (every lineage at X either speciates or
speciates and loses one child). D(X) = duplications on the branch above X.

Usage: parse_generax.py EVALDIR INGROUP.txt OUT.tsv --families Clade18 Clade38 ...
"""
import argparse, os, re, sys

ap = argparse.ArgumentParser()
ap.add_argument("evaldir"); ap.add_argument("ingroup"); ap.add_argument("out")
ap.add_argument("--families", nargs="+", required=True)
a = ap.parse_args()
ing = set(l.strip() for l in open(a.ingroup) if l.strip())

def parse_newick(s):
    """minimal parser -> (children, label) nested tuples; keeps internal labels."""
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
        m = re.match(r"[^,():;\[]*", s[i:]); lab = m.group(0); i += len(lab)
        if i < len(s) and s[i] == ":":
            m = re.match(r":[^,();\[]*", s[i:]); i += len(m.group(0))
        return (ch, lab)
    return node()

def tips(n): return {n[1]} if not n[0] else set().union(*(tips(c) for c in n[0]))

def crown_and_parent(tree):
    """labels of the smallest node containing all ingroup tips present, and of its parent."""
    best = [None, None]
    def walk(n, parent):
        t = tips(n)
        if n[0] and ing & t and (ing & tips(tree)) <= t:
            if best[0] is None or len(t) < len(tips(best[0])): best[0], best[1] = n, parent
        for c in n[0]: walk(c, n)
    walk(tree, None)
    return (best[0][1] if best[0] else None), (best[1][1] if best[1] else None)

rows = []
for fam in a.families:
    d = os.path.join(a.evaldir, fam)
    f = os.path.join(d, "per_species_event_counts.txt")
    if not os.path.exists(f): print(f"{fam}: no {f}", file=sys.stderr); continue
    ev = {}
    for line in open(f):
        if line.startswith("#") or not line.strip(): continue
        p = line.split(); ev[p[0]] = {k: int(v) for k, v in (x.split("=") for x in p[1:])}
    crown, parent = ("LAMIACEAE", "LAM_STEM_PARENT") if "LAMIACEAE" in ev else (None, None)
    if crown is None:                                   # GeneRax renamed internal nodes: locate them in its species tree
        st = [os.path.join(d, "species_trees", x) for x in os.listdir(os.path.join(d, "species_trees"))
              if x.endswith(".newick")] if os.path.isdir(os.path.join(d, "species_trees")) else []
        if not st: print(f"{fam}: cannot find the Lamiaceae node", file=sys.stderr); continue
        crown, parent = crown_and_parent(parse_newick(open(sorted(st)[0]).read()))
    cp = lambda n: ev.get(n, {}).get("S", 0) + ev.get(n, {}).get("SL", 0)
    leaves_lam = [n for n in ev if n in ing]
    row = {"family": fam,
           "copies_at_stem_parent": cp(parent), "dup_on_stem": ev.get(crown, {}).get("D", 0),
           "copies_at_lamiaceae_crown": cp(crown),
           "present_day_lamiaceae_genes": sum(ev[n].get("S", 0) for n in leaves_lam),
           "lamiaceae_species_with_genes": sum(1 for n in leaves_lam if ev[n].get("S", 0) > 0),
           "dup_total": sum(v.get("D", 0) for v in ev.values()),
           "speciation_loss_total": sum(v.get("SL", 0) for v in ev.values())}
    rows.append(row)

cols = list(rows[0].keys()) if rows else []
with open(a.out, "w") as fo:
    fo.write("\t".join(cols) + "\n")
    for r in rows: fo.write("\t".join(str(r[c]) for c in cols) + "\n")
for r in rows:
    print(f"{r['family']:8s} stem-parent {r['copies_at_stem_parent']:3d} -> +{r['dup_on_stem']} dup on stem -> "
          f"crown {r['copies_at_lamiaceae_crown']:3d} -> today {r['present_day_lamiaceae_genes']:4d} genes "
          f"in {r['lamiaceae_species_with_genes']} Lamiaceae species")
print(f"wrote {a.out}")
