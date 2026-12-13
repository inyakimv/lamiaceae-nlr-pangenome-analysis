#!/usr/bin/env python3
"""Copies at the Lamiaceae crown (and its stem parent) across GeneRax reconciliation samples.

For each family reads <dir>/<fam>/reconciliations/<fam>_samples.nhx (one reconciled gene tree per
sample, NHX tags S=<species node>, D=Y/N) and, as a check, <fam>_reconciliated.nhx (the ML one).
A gene lineage (edge parent->child) is present at species node X if X lies on its species path:
it starts at the parent's species node when the parent is a duplication (duplications happen on the
branch above that node), otherwise one node below it; it ends at the child's species node unless
the child is itself a duplication (then it ends just above it).

Usage: generax_samples_ci.py SAMPLEDIR SPECIES_TREE.nwk OUT.tsv --families Clade18 ...
"""
import argparse, re, statistics, sys

ap = argparse.ArgumentParser()
ap.add_argument("dir"); ap.add_argument("species_tree"); ap.add_argument("out")
ap.add_argument("--families", nargs="+", required=True)
ap.add_argument("--node", default="LAMIACEAE"); ap.add_argument("--stem", default="LAM_STEM_PARENT")
a = ap.parse_args()

def parse(s):
    """newick/NHX -> nested dict {name, tags, ch}"""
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
        tags = {}
        if i < len(s) and s[i] == "[":
            j = s.index("]", i); body = s[i + 1:j]; i = j + 1
            for kv in body.replace("&&NHX:", "").split(":"):
                if "=" in kv: k, v = kv.split("=", 1); tags[k] = v
        return {"name": name, "tags": tags, "ch": ch}
    return node()

# species tree: parent map
sp = parse(open(a.species_tree).read())
parent = {}
def walk(n, p):
    parent[n["name"]] = p
    for c in n["ch"]: walk(c, n["name"])
walk(sp, None)
def ancestors(x):                      # x, parent(x), ..., root
    out = []
    while x is not None: out.append(x); x = parent.get(x)
    return out

def copies(gtree, targets):
    cnt = {t: 0 for t in targets}; dups_at = {t: 0 for t in targets}
    def path_nodes(p, c):
        """species nodes where the lineage p->c is present"""
        sc = c["tags"]["S"]; up = ancestors(sc)          # sc .. root
        if p is None: start = sc
        else:
            sp_p = p["tags"]["S"]
            if p["tags"].get("D") == "Y": start = sp_p
            else:                                        # the child of sp_p on the way to sc
                if sp_p == sc: return []                 # malformed; ignore
                start = up[up.index(sp_p) - 1]
        seg = up[:up.index(start) + 1]                   # sc .. start
        if c["tags"].get("D") == "Y": seg = seg[1:]      # ends just above sc
        return seg
    def rec(n, p):
        for x in path_nodes(p, n):
            if x in cnt: cnt[x] += 1
        if n["tags"].get("D") == "Y" and n["tags"]["S"] in dups_at: dups_at[n["tags"]["S"]] += 1
        for c in n["ch"]: rec(c, n)
    rec(gtree, None)
    return cnt, dups_at

def q(v, f):
    v = sorted(v); k = (len(v) - 1) * f; lo = int(k); hi = min(lo + 1, len(v) - 1)
    return v[lo] + (v[hi] - v[lo]) * (k - lo)

rows = []
for fam in a.families:
    rd = f"{a.dir}/{fam}/reconciliations"
    try:
        samples = [parse(t) for t in open(f"{rd}/{fam}_samples.nhx").read().split(";") if t.strip()]
        ml = parse(open(f"{rd}/{fam}_reconciliated.nhx").read())
    except FileNotFoundError as e:
        print(f"{fam}: {e}", file=sys.stderr); continue
    tg = [a.node, a.stem]
    ml_c, ml_d = copies(ml, tg)
    crown = [copies(t, tg)[0][a.node] for t in samples]
    stemp = [copies(t, tg)[0][a.stem] for t in samples]
    dstem = [copies(t, tg)[1][a.node] for t in samples]
    rows.append({"family": fam, "n_samples": len(samples),
                 "crown_ml": ml_c[a.node], "crown_median": statistics.median(crown),
                 "crown_lo95": q(crown, .025), "crown_hi95": q(crown, .975), "crown_min": min(crown), "crown_max": max(crown),
                 "stem_parent_ml": ml_c[a.stem], "stem_parent_median": statistics.median(stemp),
                 "dup_on_stem_ml": ml_d[a.node], "dup_on_stem_median": statistics.median(dstem)})
cols = list(rows[0]) if rows else []
with open(a.out, "w") as fo:
    fo.write("\t".join(cols) + "\n")
    for r in rows: fo.write("\t".join(str(r[c]) for c in cols) + "\n")
for r in rows:
    print(f"{r['family']:8s} crown: ML {r['crown_ml']:3d} | samples median {r['crown_median']:5.1f} "
          f"(95% {r['crown_lo95']:.0f}-{r['crown_hi95']:.0f}, range {r['crown_min']}-{r['crown_max']}) | "
          f"stem parent ML {r['stem_parent_ml']}, dup on stem ML {r['dup_on_stem_ml']}")
print(f"wrote {a.out}")
