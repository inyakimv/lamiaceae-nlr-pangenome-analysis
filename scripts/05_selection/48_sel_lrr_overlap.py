#!/usr/bin/env python3
"""Do selected codons fall inside the structurally defined LRR domain?

Every column of a HyPhy codon alignment is mapped to its residue position in each aligned protein,
and that position is checked against the LRR span that geom_lrr found in the protein's ESMFold model
(lrr_annot_*_per_protein.tsv, column struct_LRR, full-protein coordinates).

The unit of analysis is the alignment column, which is what FEL and MEME test: pooling
(protein, column) pairs would treat one site as many. A column counts as LRR when at least
--min-frac of the proteins that have a structure place it inside their own LRR span.
Columns are cross-tabulated against site class and tested with Fisher's exact test.

Site classes (p <= --p, as in the selection figure):
  positive   FEL, beta > alpha      diversifying selection
  purifying  FEL, beta < alpha      internal control: not expected to concentrate in the LRR
  episodic   MEME

Usage:
  sel_lrr_overlap.py ANNOT_per_protein.tsv SAMPLE_table.tsv OUT_PREFIX --clade NAME=STEM [NAME=STEM ...]
    STEM is the HyPhy prefix, e.g. .../hyphy_out/ADR1
    (reads STEM.hy.fasta, STEM.fel.json, STEM.meme.json)
"""
import argparse, csv, difflib, json, os, re, sys
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument("annot"); ap.add_argument("table"); ap.add_argument("out")
ap.add_argument("--clade", nargs="+", required=True, metavar="NAME=STEM")
ap.add_argument("--p", type=float, default=0.1, help="p-value cutoff (default 0.1, as in the selection figure)")
ap.add_argument("--proteins", help="FASTA of full-length proteins; aligned sequences are mapped onto them "
                                   "by sequence identity, which is required when the codon alignment was trimmed")
ap.add_argument("--min-frac", type=float, default=0.5, help="fraction of structures that must place a column in the LRR (default 0.5)")
a = ap.parse_args()

SUF = re.compile(r"([A-Za-z0-9.]+-g\d+\.t\d+)$")       # CM142503.1-g1438.t1: unique, and stops at the last _ of the species name
def suffix(name):
    m = SUF.search(name.strip())
    return m.group(1) if m else None

def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))

# ---- structures: LRR span per protein, keyed by the gene suffix
lrr, dup = {}, 0
for r in read_tsv(a.annot):
    if r.get("status") != "ok":
        continue
    k = suffix(r["protein"])
    if k is None:
        continue
    # struct_LRR holds one or more segments, e.g. 606-886;968-1215
    rng = [(int(x), int(y)) for x, y in re.findall(r"(\d+)\s*-\s*(\d+)", r.get("struct_LRR") or "")]
    if k in lrr: dup += 1
    lrr[k] = rng                                        # empty when the structure has no LRR
full_len = {suffix(r["protein"]): int(r["full_length"]) for r in read_tsv(a.table)
            if suffix(r["protein"]) and r.get("full_length", "").isdigit()}
print(f"{len(lrr)} proteins with an annotated structure ({sum(1 for v in lrr.values() if v)} with an LRR span)"
      + (f"; WARNING {dup} duplicate suffixes" if dup else ""))

def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]; seqs[name] = []
        elif name:
            seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}

BASES, AAS = "TCAG", "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {b1 + b2 + b3: AAS[i] for i, (b1, b2, b3) in enumerate(
    (x, y, z) for x in BASES for y in BASES for z in BASES)}

def translate(seq):
    """ungapped codons of an aligned sequence -> amino acids, in order"""
    out = []
    for j in range(len(seq) // 3):
        cod = seq[3*j:3*j+3].upper().replace("U", "T")
        if cod == "---": continue
        out.append(CODON.get(cod, "X"))
    return "".join(out)

def map_to_protein(aa, prot):
    """position in the full-length protein (1-based) for every residue of aa; 0 where unmatched.

    The codon alignment may have been trimmed, so residues are missing in varying numbers at
    varying places and no constant offset exists. Matching blocks recover the true positions.
    """
    posmap = [0] * len(aa)
    for i, j, n in difflib.SequenceMatcher(None, aa, prot, autojunk=False).get_matching_blocks():
        for t in range(n):
            posmap[i + t] = j + t + 1
    return posmap

def sites(stem):
    """alignment column (0-based) -> set of classes"""
    out = defaultdict(set)
    fel = stem + ".fel.json"
    if os.path.exists(fel):
        j = json.load(open(fel)); h = [x[0] for x in j["MLE"]["headers"]]
        ia, ib, ip = h.index("alpha"), h.index("beta"), h.index("p-value")
        for i, row in enumerate(j["MLE"]["content"]["0"]):
            if row[ip] <= a.p:
                out[i].add("positive" if row[ib] > row[ia] else "purifying")
    meme = stem + ".meme.json"
    if os.path.exists(meme):
        j = json.load(open(meme)); h = [x[0] for x in j["MLE"]["headers"]]
        ip = h.index("p-value")
        for i, row in enumerate(j["MLE"]["content"]["0"]):
            if row[ip] <= a.p: out[i].add("episodic")
    return out

def fisher(a11, a12, a21, a22):
    try:
        from scipy.stats import fisher_exact
        odds, p = fisher_exact([[a11, a12], [a21, a22]])
        return odds, p
    except Exception:
        return float("nan"), float("nan")

prots = read_fasta(a.proteins) if a.proteins else {}
prots = {suffix(k): v.replace("*", "") for k, v in prots.items() if suffix(k)}
if a.proteins:
    print(f"{len(prots)} full-length protein sequences read")

CLASSES = ["positive", "episodic", "purifying"]
rows, summary = [], []
for spec in a.clade:
    name, _, stem = spec.partition("=")
    aln = read_fasta(stem + ".hy.fasta")
    if not aln:
        print(f"{name}: no alignment at {stem}.hy.fasta", file=sys.stderr); continue
    ncod = min(len(s) for s in aln.values()) // 3
    cls = sites(stem)

    # residue position of every column, per protein with a structure
    counts = [0] * ncod
    nseq = 0
    bad_len = no_prot = 0
    n_res = n_mapped = 0
    for nm, seq in aln.items():
        k = suffix(nm)
        if k is None or k not in lrr: continue
        nseq += 1
        rng = lrr[k]
        if k in full_len:                      # sanity: ungapped codons vs protein length
            ung = sum(1 for j in range(ncod) if seq[3*j:3*j+3] != "---")
            if abs(ung - full_len[k]) > 2: bad_len += 1
        posmap = None
        if prots:                              # map onto the full-length protein by sequence identity
            if k in prots:
                aa = translate(seq[:3*ncod])
                posmap = map_to_protein(aa, prots[k])
                n_res += len(aa); n_mapped += sum(1 for x in posmap if x)
            else:
                no_prot += 1
        pos = 0
        for j in range(ncod):
            if seq[3*j:3*j+3] == "---": continue
            pos += 1
            p = posmap[pos-1] if posmap else pos
            if p and any(x <= p <= y for x, y in rng): counts[j] += 1
    if nseq == 0:
        print(f"{name}: no sequence has a structure", file=sys.stderr); continue
    frac = [c / nseq for c in counts]
    is_lrr = [f >= a.min_frac for f in frac]
    n_lrr = sum(is_lrr)

    print(f"\n== {name}: {len(aln)} sequences, {nseq} with a structure; {ncod} codons, "
          f"{n_lrr} ({100*n_lrr/ncod:.1f} %) of columns are LRR"
          + (f"; {100*n_mapped/n_res:.1f} % of residues mapped onto the full-length protein" if n_res else "")
          + (f"; WARNING {no_prot} proteins absent from the protein FASTA" if no_prot else "")
          + (f"; {bad_len} proteins whose aligned length differs from the protein length"
             + (" (handled by the mapping)" if prots else " — WARNING, pass --proteins to correct this")
             if bad_len else ""))
    for c in CLASSES:
        sel = [j for j in range(ncod) if c in cls.get(j, ())]
        if not sel: print(f"  {c:9s}: no site"); continue
        a11 = sum(1 for j in sel if is_lrr[j]); a12 = len(sel) - a11
        a21 = n_lrr - a11; a22 = (ncod - len(sel)) - a21
        odds, p = fisher(a11, a12, a21, a22)
        print(f"  {c:9s}: {len(sel):4d} sites, {a11:4d} in the LRR ({100*a11/len(sel):5.1f} %), "
              f"background {100*n_lrr/ncod:5.1f} %, odds ratio {odds:5.2f}, Fisher p = {p:.2g}")
        summary.append(dict(clade=name, site_class=c, n_sites=len(sel), n_sites_in_LRR=a11,
                            pct_sites_in_LRR=round(100*a11/len(sel), 1), n_codons=ncod, n_LRR_columns=n_lrr,
                            pct_LRR_columns=round(100*n_lrr/ncod, 1), odds_ratio=round(odds, 3),
                            fisher_p=p, n_structures=nseq))
    for j in range(ncod):
        rows.append(dict(clade=name, column=j+1, frac_structures_in_LRR=round(frac[j], 3),
                         is_LRR_column=int(is_lrr[j]), classes=";".join(sorted(cls.get(j, ()))) or "-"))

for path, data in ((a.out + "_columns.tsv", rows), (a.out + "_summary.tsv", summary)):
    if not data: continue
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]), delimiter="\t"); w.writeheader(); w.writerows(data)
    print(f"wrote {path}")
