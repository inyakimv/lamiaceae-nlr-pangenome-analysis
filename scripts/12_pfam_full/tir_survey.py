#!/usr/bin/env python3
"""
Proteome-wide survey of TIR-domain proteins (not only NB-ARC proteins).
  1) architecture of every TIR protein from its full Pfam-A annotation:
       TNL  TIR + NB-ARC + LRR          TN   TIR + NB-ARC, no LRR
       TNP  TIR + TPR (with or without NB-ARC; cf. Johanndrees et al. 2023)
       TIR-only  no other Pfam domain    TX   TIR + other domains
  2) presence of the NADase catalytic glutamate (RPS4 E88; Wan et al. 2019) in each TIR domain,
     read from an hmmalign alignment (Pfam TIR_2 model) of the TIR domains that includes the RPS4 TIR as reference.

Usage: python3 tir_survey.py PFAM_DOMTBL PFAM_CLANS.tsv TIR_ALIGNMENT.afa REF_NAME REF_OFFSET OUT_PREFIX
  REF_NAME / REF_OFFSET: name of the reference sequence in the alignment and the protein position
  of its first aligned residue (the catalytic E is RPS4 position 88).
"""
import collections, csv, sys

domtbl, clans, afa, ref_name, ref_off, out = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), sys.argv[6]
CAT_POS = 88
clan_of = {}
for r in csv.reader(open(clans), delimiter="\t"):
    if len(r) >= 4: clan_of[r[3]] = r[1]
def is_tir(n): return clan_of.get(n) == "CL0173" or n.startswith("TIR")
def is_tpr(n): return clan_of.get(n) == "CL0020" or n.startswith("TPR")
def is_lrr(n): return clan_of.get(n) == "CL0022" or n.startswith("LRR")

doms = collections.defaultdict(list)
for line in open(domtbl):
    if line.startswith("#"): continue
    c = line.split()
    if float(c[12]) > 1e-3: continue
    doms[c[0]].append((c[3], int(c[19]), int(c[20])))

def arch(ds):
    names = {d[0] for d in ds}
    tir = any(is_tir(n) for n in names); nb = "NB-ARC" in names
    lrr = any(is_lrr(n) for n in names); tpr = any(is_tpr(n) for n in names)
    other = sorted(n for n in names if not (is_tir(n) or is_tpr(n) or is_lrr(n) or n == "NB-ARC"))
    if not tir: return None, other
    if tpr: return "TNP", other
    if nb and lrr: return "TNL", other
    if nb: return "TN", other
    if not other and not lrr: return "TIR-only", other
    return "TX", other

# ---- catalytic E from the alignment
seqs, name = {}, None
for line in open(afa):
    line = line.rstrip("\n")
    if line.startswith(">"): name = line[1:].split()[0]; seqs[name] = []
    elif name: seqs[name].append(line)
seqs = {k: "".join(v) for k, v in seqs.items()}
if ref_name not in seqs: sys.exit(f"reference {ref_name} not in alignment")
pos, col = ref_off - 1, None
for i, ch in enumerate(seqs[ref_name]):
    if ch.isalpha():
        pos += 1
        if pos == CAT_POS: col = i; break
if col is None or seqs[ref_name][col].upper() != "E":
    sys.exit(f"reference residue {CAT_POS} is not E in the alignment (check REF_OFFSET)")
cat = collections.defaultdict(list)                       # protein -> residues at the catalytic column (one per TIR domain)
for k, s in seqs.items():
    if k == ref_name: continue
    prot = k.split("/")[0]                                 # domain copies are named protein/start-end
    ch = s[col] if col < len(s) else "-"
    cat[prot].append(ch.upper() if ch.isalpha() else "-")

rows = []; tab = collections.defaultdict(collections.Counter); ecount = collections.defaultdict(collections.Counter)
for p, ds in sorted(doms.items()):
    a, other = arch(ds)
    if a is None: continue
    sp = p.split("|")[0]
    res = cat.get(p, [])
    e = "yes" if "E" in res else ("not_aligned" if not res else ("gap" if set(res) == {"-"} else "no"))
    rows.append([p, sp, a, ",".join(sorted({d[0] for d in ds if is_tir(d[0])})), ",".join(other), "".join(res) or "-", e])
    tab[sp][a] += 1; ecount[a][e] += 1

with open(out + "_proteins.tsv", "w") as o:
    o.write("protein\tspecies\tarchitecture\tTIR_families\tother_domains\tresidue_at_RPS4_E88\tcatalytic_E\n")
    for r in rows: o.write("\t".join(r) + "\n")
classes = ["TNL", "TN", "TNP", "TIR-only", "TX"]
with open(out + "_by_species.tsv", "w") as o:
    o.write("species\t" + "\t".join(classes) + "\ttotal\n")
    for sp in sorted(tab): o.write(sp + "\t" + "\t".join(str(tab[sp][c]) for c in classes) + f"\t{sum(tab[sp].values())}\n")
print(f"TIR proteins: {len(rows)} in {len(tab)} species")
print(f"{'class':10s} {'n':>5s} {'E88 yes':>8s} {'other aa':>9s} {'gap':>5s} {'not aligned':>11s}")
for c in classes:
    n = sum(ecount[c].values())
    if n: print(f"{c:10s} {n:5d} {ecount[c]['yes']:8d} {ecount[c]['no']:9d} {ecount[c]['gap']:5d} {ecount[c]['not_aligned']:11d}")
print("species with TNP:", ", ".join(sorted(s for s in tab if tab[s]["TNP"])) or "none")
