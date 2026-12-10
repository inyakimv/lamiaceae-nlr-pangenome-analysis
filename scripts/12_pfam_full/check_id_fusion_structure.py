#!/usr/bin/env python3
"""
Are NLR-ID fusions real or two neighbouring genes merged by the annotation?
For each NLR carrying one of the given integrated domains, compare its gene model with the
other complete-like NLRs of the same species: genomic span, number of exons, longest intron,
and the intron that separates the ID from the NB-ARC/LRR part (the "junction" intron).

A merged-gene artefact typically shows an unusually long span and a very long junction intron
right where the ID begins.

Usage: python3 check_id_fusion_structure.py RESULTS_DIR GFF_DIR OUT.tsv DOMAIN [DOMAIN ...]
  RESULTS_DIR: holds id_nlrs.tsv, domains_classified.tsv, protein_architecture.tsv
  GFF_DIR:     ANNEVO gff3 files, one per species (*.gff3)
"""
import collections, csv, glob, os, re, statistics, sys

res, gffdir, out, domains = sys.argv[1], sys.argv[2], sys.argv[3], set(sys.argv[4:])
def tsv(fn): return list(csv.DictReader(open(os.path.join(res, fn)), delimiter="\t"))
def norm_sp(x):
    x = re.sub(r"^GC[AF]_\d+\.\d+_", "", os.path.basename(x))
    return re.sub(r"(_genomic)?(\.annevo)?\.gff3?$", "", x)

arch = {r["protein"]: r for r in tsv("protein_architecture.tsv")}
targets = collections.defaultdict(set)                      # protein -> domains of interest
for r in tsv("id_nlrs.tsv"):
    if r["type"] == "ID" and r["domain"] in domains: targets[r["protein"]].add(r["domain"])
if not targets: sys.exit(f"no ID-NLRs with domains {sorted(domains)}")
canon_end = collections.defaultdict(int); id_start = {}
for r in tsv("domains_classified.tsv"):
    p = r["protein"]
    if r["class"] == "canonical": canon_end[p] = max(canon_end[p], int(r["env_end"]))
    if p in targets and r["domain"] in domains: id_start[p] = min(id_start.get(p, 10**9), int(r["env_start"]))

species = {p.split("|")[0] for p in targets}
baseline = collections.defaultdict(set)                     # complete-like NLRs without IDs
for p, a in arch.items():
    sp = p.split("|")[0]
    if sp in species and a["complete_like"] == "1" and a["n_IDs"] in ("0", ""): baseline[sp].add(p)

def models(gff, wanted):
    """CDS segments per transcript id for the wanted transcript ids."""
    cds = collections.defaultdict(list); strand = {}; seq = {}
    for line in open(gff):
        if line.startswith("#"): continue
        c = line.rstrip("\n").split("\t")
        if len(c) < 9 or c[2] != "CDS": continue
        m = re.search(r"Parent=([^;]+)", c[8])
        if not m: continue
        for t in m.group(1).split(","):
            if t in wanted:
                cds[t].append((int(c[3]), int(c[4]))); strand[t] = c[6]; seq[t] = c[0]
    return cds, strand, seq

def describe(segs, strand, junction_aa=None):
    segs = sorted(segs)
    introns = [b[0] - a[1] - 1 for a, b in zip(segs, segs[1:])]
    d = {"span": segs[-1][1] - segs[0][0] + 1, "exons": len(segs), "max_intron": max(introns, default=0), "junction_intron": ""}
    if junction_aa:                                          # intron closest to the ID start (protein coordinate)
        order = segs if strand == "+" else segs[::-1]; nt = 0; target = junction_aa * 3
        best = None
        for i, (s, e) in enumerate(order[:-1]):
            nt += e - s + 1
            dist = abs(nt - target)
            if best is None or dist < best[0]:
                a, b = (order[i], order[i + 1]) if strand == "+" else (order[i + 1], order[i])
                best = (dist, b[0] - a[1] - 1)
        if best: d["junction_intron"] = best[1]
    return d

rows = []
for gff in sorted(glob.glob(os.path.join(gffdir, "*.gff3"))):
    sp = norm_sp(gff)
    if sp not in species: continue
    tid = lambda p: p.split("|", 1)[1]
    want_t = {tid(p) for p in targets if p.startswith(sp + "|")}
    want_b = {tid(p) for p in baseline[sp]}
    cds, strand, seq = models(gff, want_t | want_b)
    base = [describe(cds[t], strand[t]) for t in want_b if t in cds]
    if not base: print(f"WARNING no baseline NLR models found for {sp}", file=sys.stderr); continue
    med_span = statistics.median(b["span"] for b in base)
    p95_intron = sorted(b["max_intron"] for b in base)[int(0.95 * (len(base) - 1))]
    for p in sorted(x for x in targets if x.startswith(sp + "|")):
        t = tid(p)
        if t not in cds: print(f"WARNING {p} not found in {os.path.basename(gff)}", file=sys.stderr); continue
        d = describe(cds[t], strand[t], id_start.get(p))
        j = d["junction_intron"]
        flag = "suspect_merge" if (j != "" and j > p95_intron and d["span"] > 2 * med_span) else ""
        rows.append([p, sp, ",".join(sorted(targets[p])), seq[t], d["span"], int(med_span), d["exons"],
                     d["max_intron"], j, p95_intron, flag])

hdr = ["protein", "species", "domains", "seq", "span_bp", "median_span_NLRs_bp", "exons", "max_intron_bp",
       "junction_intron_bp", "p95_max_intron_NLRs_bp", "flag"]
with open(out, "w") as o:
    o.write("\t".join(hdr) + "\n")
    for r in rows: o.write("\t".join(map(str, r)) + "\n")
n_flag = sum(r[-1] == "suspect_merge" for r in rows)
print(f"{len(rows)} ID-NLRs checked ({', '.join(sorted(domains))}); flagged as possible merged genes: {n_flag}")
by_sp = collections.Counter(r[1] for r in rows); fl_sp = collections.Counter(r[1] for r in rows if r[-1])
for s in sorted(by_sp): print(f"  {s:35s} {by_sp[s]:3d} checked  {fl_sp[s]:3d} flagged")
