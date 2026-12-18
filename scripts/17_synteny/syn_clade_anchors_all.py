#!/usr/bin/env python3
"""Do the NLR clades sit in conserved collinear context across Lamiaceae?

Every pair of backbone genomes is used, so each observation is a distinct gene from a distinct
genome rather than one reference gene compared N times. For a gene of clade C in genome A,
compared against genome B:

  same_clade   a syntenic anchor links it to a gene of clade C in B   ancestral locus, still occupied
  other        anchored, but to a gene of another clade               collinear region, different occupant
  none         no anchor at all                                       no collinear block, or the gene was lost

Observations of one gene across the pairs are not independent, so the pooled fractions are
descriptive only. The test counts each gene once: a gene is retained when more than
--retained-frac of its comparisons find a same-clade anchor, and each clade is compared with the
NLR-wide retention rate by Fisher's exact test over genes, Benjamini-Hochberg corrected across
the clades tested.

Both definitions of a comparison are reported side by side, because they bound the answer:

  all        every genome pair counts. A genome that simply lacks the clade then counts against
             retention, which penalises patchily distributed clades.
  present    a gene is compared only against genomes whose gene set includes its clade. Nothing
             is forced, but a clade present in two genomes has almost no information left.

A clade whose retention holds under both is a real result; one that moves between them is not.

Genes with fewer than --min-cmp informative comparisons are dropped, and clades left with fewer
than --min-genes genes are reported but not tested, so that two-gene clades neither carry a claim
nor dilute the multiple-testing correction. The ALL_GENES row is the genome-wide anchor rate over
non-NLR genes, which is what frac_anchored should be read against; its same_clade is undefined and
its other_clade column holds the anchored count.

Usage:
  syn_clade_anchors_all.py GENE_TO_CLADE.tsv OUT_PREFIX --anchors FILE [FILE ...] [--bed-dir DIR]
    FILE is <A>.<B>.lifted.anchors as written by syn_pairs_all.sh
"""
import argparse, csv, os, re, sys
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument("members"); ap.add_argument("out")
ap.add_argument("--anchors", nargs="+", required=True)
ap.add_argument("--bed-dir", help="directory holding <species>.bed; adds the genome-wide ALL_GENES rate")
ap.add_argument("--min-cmp", type=int, default=5, help="informative comparisons a gene needs (default 5)")
ap.add_argument("--min-genes", type=int, default=5, help="genes a clade needs to be tested (default 5)")
ap.add_argument("--retained-frac", type=float, default=0.5,
                help="fraction of a gene's comparisons that must find a same-clade anchor (default 0.5)")
ap.add_argument("--clade-col"); ap.add_argument("--gene-col"); ap.add_argument("--species-col")
ap.add_argument("--core", default="Clade18,Clade38,Clade42,Clade76,Clade03,Clade37,Clade45,Clade66")
a = ap.parse_args()

GENE = re.compile(r"[A-Za-z0-9.]+-g\d+\.t\d+")
def bare(g):
    m = GENE.search(g or "")
    return m.group(0) if m else None

# ---- clade membership -------------------------------------------------------
with open(a.members) as f:
    rows_in = [ln.rstrip("\n").split("\t") for ln in f if ln.strip()]
if not rows_in: sys.exit(f"{a.members}: no rows")
if any(GENE.search(x or "") for x in rows_in[0]):
    head, body = [f"col{i+1}" for i in range(len(rows_in[0]))], rows_in
    print("no header line; columns numbered", file=sys.stderr)
else:
    head, body = rows_in[0], rows_in[1:]
if not body: sys.exit(f"{a.members}: no data rows")

def pick(explicit, score, what):
    if explicit:
        if explicit not in head: sys.exit(f"no column {explicit!r}; columns are {head}")
        return head.index(explicit)
    best = max(range(len(head)), key=score)
    if score(best) == 0: sys.exit(f"could not detect the {what} column; columns are {head}")
    return best

gi = pick(a.gene_col,  lambda i: sum(1 for r in body if len(r) > i and GENE.search(r[i] or "")), "gene")
ci = pick(a.clade_col, lambda i: sum(1 for r in body if len(r) > i and re.fullmatch(r"Clade\w*", r[i] or "")), "clade")
si = pick(a.species_col,
          lambda i: 0 if i in (gi, ci) else
                    sum(1 for r in body if len(r) > i and re.fullmatch(r"[A-Z][a-z]+_[a-z_x.]+", r[i] or "")),
          "species")
print(f"gene {head[gi]!r}, species {head[si]!r}, clade {head[ci]!r}", file=sys.stderr)

clade_of, species_of, members = {}, {}, defaultdict(lambda: defaultdict(set))
clash = 0
for r in body:
    if len(r) <= max(gi, ci, si): continue
    g, sp, c = bare(r[gi]), r[si], r[ci]
    if not (g and sp and c): continue
    if g in clade_of and clade_of[g] != c: clash += 1
    clade_of[g] = c; species_of[g] = sp
    members[c][sp].add(g)
if clash:
    print(f"WARNING {clash} genes assigned to more than one clade; the last assignment was kept",
          file=sys.stderr)
print(f"{len(clade_of)} genes in {len(members)} clades, {len(set(species_of.values()))} species",
      file=sys.stderr)

# ---- anchors, one adjacency per genome pair ---------------------------------
known = set(species_of.values())
adj = {}
for path in a.anchors:
    stem = re.sub(r"\.(lifted\.)?anchors$", "", os.path.basename(path))
    parts = stem.split(".")
    pair = next(((x, y) for k in range(1, len(parts))
                 for x, y in [(".".join(parts[:k]), ".".join(parts[k:]))] if x in known and y in known), None)
    if pair is None:
        print(f"skipping {os.path.basename(path)}: species not in the clade table", file=sys.stderr); continue
    if pair[0] == pair[1]:
        print(f"skipping {os.path.basename(path)}: self comparison", file=sys.stderr); continue
    d = defaultdict(set)
    with open(path) as f:
        for ln in f:
            if ln.startswith("#"): continue
            p = ln.split()
            if len(p) < 2: continue
            g1, g2 = bare(p[0]), bare(p[1])
            if g1 and g2: d[g1].add(g2); d[g2].add(g1)   # orientation is not guaranteed
    adj[pair] = d
if not adj: sys.exit("no usable anchors file")
backbone = sorted({s for p in adj for s in p})
print(f"{len(adj)} genome pairs over {len(backbone)} genomes", file=sys.stderr)

by_species = defaultdict(set)
for g, sp in species_of.items():
    if sp in backbone: by_species[sp].add(g)
n_backbone_genes = sum(len(v) for v in by_species.values())

# ---- classify, under both definitions of a comparison -----------------------
def build(present_only):
    t = defaultdict(lambda: [0, 0, 0])            # gene -> [same, other, none]
    for (A, B), d in adj.items():
        for X, Y in ((A, B), (B, A)):
            for g in by_species.get(X, ()):
                target = members[clade_of[g]].get(Y, set())
                if present_only and not target: continue
                partners = d.get(g)
                if not partners: t[g][2] += 1
                elif partners & target: t[g][0] += 1
                else: t[g][1] += 1
    return t

MODES = ("all", "present")
tal = {m: build(m == "present") for m in MODES}
for m in MODES:
    usable = {g: v for g, v in tal[m].items() if sum(v) >= a.min_cmp}
    print(f"{m}: {len(usable)} of {n_backbone_genes} backbone genes keep at least "
          f"{a.min_cmp} comparisons", file=sys.stderr)
    tal[m] = usable

def retained(t):
    s, o, n = t
    return s > a.retained_frac * (s + o + n)

def summarise(genes, t):
    s = o = n = 0
    for g in genes:
        v = t[g]; s += v[0]; o += v[1]; n += v[2]
    tot = s + o + n
    ret = sum(1 for g in genes if retained(t[g]))
    return dict(n_genes=len(genes), same_clade=s, other_clade=o, no_anchor=n,
                frac_same=round(s / tot, 3) if tot else 0.0,
                frac_anchored=round((s + o) / tot, 3) if tot else 0.0,
                genes_retained=ret,
                frac_genes_retained=round(ret / len(genes), 3) if genes else 0.0,
                median_cmp=sorted(sum(t[g]) for g in genes)[len(genes) // 2] if genes else 0)

try:
    from scipy.stats import fisher_exact
except Exception:
    fisher_exact = None
    print("WARNING scipy is missing, so no p-values are computed", file=sys.stderr)

stats = {}
for m in MODES:
    t = tal[m]
    nlr = summarise(set(t), t)
    per = {}
    for clade in sorted(members):
        genes = {g for g in t if clade_of[g] == clade}
        if genes: per[clade] = summarise(genes, t)

    # Fisher over genes: this clade against the other NLRs
    for clade, r in per.items():
        r["p"] = float("nan")
        if fisher_exact is None or r["n_genes"] < a.min_genes: continue
        a11, a12 = r["genes_retained"], r["n_genes"] - r["genes_retained"]
        a21 = nlr["genes_retained"] - a11
        a22 = (nlr["n_genes"] - nlr["genes_retained"]) - a12
        if min(a11 + a12, a21 + a22) > 0:
            r["p"] = fisher_exact([[a11, a12], [a21, a22]])[1]

    tested = sorted((r for r in per.values() if r["p"] == r["p"]), key=lambda r: r["p"])
    k, prev = len(tested), 1.0
    for i, r in enumerate(reversed(tested), start=1):
        prev = min(prev, r["p"] * k / (k - i + 1))
        r["q"] = prev
    for r in per.values(): r.setdefault("q", float("nan"))
    stats[m] = dict(nlr=nlr, per=per, n_tested=k)

# ---- genome-wide background, over non-NLR genes -----------------------------
genome_row = None
if a.bed_dir:
    beds = {}
    for sp in backbone:
        path = os.path.join(a.bed_dir, sp + ".bed")
        if not os.path.exists(path):
            print(f"no BED for {sp}", file=sys.stderr); continue
        with open(path) as f:
            beds[sp] = {ln.split("\t")[3] for ln in f if ln.count("\t") >= 3} - set(clade_of)
    if beds:
        anch = notanch = 0
        for (A, B), d in adj.items():
            for X in (A, B):
                for g in beds.get(X, ()):
                    if g in d: anch += 1
                    else: notanch += 1
        tot = anch + notanch
        genome_row = dict(n_genes=sum(len(v) for v in beds.values()), same_clade=0,
                          other_clade=anch, no_anchor=notanch, frac_same=float("nan"),
                          frac_anchored=round(anch / tot, 3) if tot else 0.0,
                          genes_retained="", frac_genes_retained=float("nan"),
                          median_cmp=len(backbone) - 1, p=float("nan"), q=float("nan"))

# ---- write ------------------------------------------------------------------
def num(x, nd=4):
    if isinstance(x, str) or x is None: return x
    if x != x: return ""
    return f"{x:.3g}" if (0 < abs(x) < 1e-3) else round(x, nd)

clades = sorted(set(stats["all"]["per"]) | set(stats["present"]["per"]))
fields = ["clade", "n_genes", "median_cmp", "same_clade", "other_clade", "no_anchor",
          "frac_same", "frac_anchored", "genes_retained", "frac_genes_retained", "p", "q"]
with open(a.out + "_by_clade.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["clade", "mode"] + fields[1:])
    if genome_row: w.writerow(["ALL_GENES", "all"] + [num(genome_row[k]) for k in fields[1:]])
    for m in MODES:
        w.writerow(["ALL_NLR", m] + [num(stats[m]["nlr"].get(k, "")) for k in fields[1:]])
    for c in clades:
        for m in MODES:
            r = stats[m]["per"].get(c)
            if r: w.writerow([c, m] + [num(r.get(k, "")) for k in fields[1:]])

with open(a.out + "_by_gene.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["gene", "species", "clade"] +
               [f"{x}_{m}" for m in MODES for x in ("same", "other", "none", "retained")])
    for g in sorted(set(tal["all"]) | set(tal["present"])):
        row = [g, species_of[g], clade_of[g]]
        for m in MODES:
            v = tal[m].get(g)
            row += (list(v) + [int(retained(v))]) if v else ["", "", "", ""]
        w.writerow(row)

# ---- print ------------------------------------------------------------------
def pv(x):
    if isinstance(x, str) or x is None or x != x: return ""
    return f"{x:.1e}" if x < 1e-3 else f"{x:.3f}"

core = [c for c in clades if any(c == k or c.startswith(k + "_")
                                 for k in (x.strip() for x in a.core.split(",")) if k)]
def sort_key(c):
    r = stats["present"]["per"].get(c) or stats["all"]["per"].get(c)
    return -(r["frac_genes_retained"] if r else -1)
rest = sorted((c for c in clades if c not in core), key=sort_key)

def cell(r, key, width=8, nd=3):
    """a clade can be present under one definition of a comparison and dropped under the other"""
    if r is None: return f"{'.':>{width}s}"
    v = r.get(key)
    if isinstance(v, str) or v is None or v != v: return f"{'-':>{width}s}"
    return f"{v:{width}d}" if isinstance(v, int) else f"{v:{width}.{nd}f}"

print(f"\n{'clade':16s} | {'genes':>6s} {'ret':>8s} {'q':>9s} | {'genes':>6s} {'ret':>8s}"
      f" {'q':>9s} {'anch':>8s} |")
print(f"{'':16s} | {'all comparisons':^25s} | {'clade present in both genomes':^34s} |")
if genome_row:
    print(f"{'ALL_GENES':16s} | {genome_row['n_genes']:6d} {'-':>8s} {'':>9s} |"
          f" {'':>6s} {'':>8s} {'':>9s} {genome_row['frac_anchored']:8.3f} |")
na, npz = stats["all"]["nlr"], stats["present"]["nlr"]
print(f"{'ALL_NLR':16s} | {cell(na, 'n_genes', 6)} {cell(na, 'frac_genes_retained')} {'':>9s} |"
      f" {cell(npz, 'n_genes', 6)} {cell(npz, 'frac_genes_retained')} {'':>9s}"
      f" {cell(npz, 'frac_anchored')} |")
for c in core + rest:
    ra, rp = stats["all"]["per"].get(c), stats["present"]["per"].get(c)
    n = max((r["n_genes"] for r in (ra, rp) if r), default=0)
    flag = "" if n >= a.min_genes else "  (not tested)"
    print(f"{c:16s} | {cell(ra, 'n_genes', 6)} {cell(ra, 'frac_genes_retained')}"
          f" {pv(ra['q']) if ra else '.':>9s} |"
          f" {cell(rp, 'n_genes', 6)} {cell(rp, 'frac_genes_retained')}"
          f" {pv(rp['q']) if rp else '.':>9s} {cell(rp, 'frac_anchored')} |{flag}")

print(f"\nretained: a same-clade anchor in more than {a.retained_frac:.0%} of a gene's comparisons; "
      f"genes need >= {a.min_cmp} comparisons, clades >= {a.min_genes} genes to be tested "
      f"({stats['all']['n_tested']} and {stats['present']['n_tested']} clades tested, "
      f"Benjamini-Hochberg within each mode).")
print("A dot means the clade kept too few comparisons under that definition to be counted.")
print("Read the two retention columns together: a clade that holds under both is a result, one that "
      "moves between them is not. anch_pres against the ALL_GENES rate says whether the clade "
      "sits in collinear blocks at all.")
print(f"\nwrote {a.out}_by_clade.tsv and {a.out}_by_gene.tsv")
