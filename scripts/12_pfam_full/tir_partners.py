#!/usr/bin/env python3
"""
Assign EDS1-family proteins (EDS1 / PAD4 / SAG101) and helper RNLs (ADR1 / NRG1) by their best hit
to Arabidopsis references, and tabulate them per species next to the TIR-protein counts.
EDS1-family calls require the EDS1 EP domain; RNL calls require RPW8 + NB-ARC.

Usage: python3 tir_partners.py DIAMOND.tsv REF_MAP.tsv EP_IDS.txt RNL_IDS.txt TIR_BY_SPECIES.tsv OUT_PREFIX
"""
import collections, csv, sys
hits, refmap, epf, rnlf, tirf, out = sys.argv[1:7]
ref = {}
for line in open(refmap):
    acc, fam = line.rstrip("\n").split("\t"); ref[acc] = fam
ep = {l.strip() for l in open(epf) if l.strip()}
rnl = {l.strip() for l in open(rnlf) if l.strip()}
EDS = {"EDS1", "PAD4", "SAG101"}; RNL = {"ADR1", "NRG1"}

best = {}
for line in open(hits):
    q, s, pid, ln, ql, sl, ev, bits = line.rstrip("\n").split("\t")
    acc = s.split("|")[1] if "|" in s else s
    fam = ref.get(acc)
    if fam is None: continue
    if q not in best or float(bits) > best[q][1]:
        best[q] = (fam, float(bits), float(pid), int(ln) / int(sl))

rows = []; tab = collections.defaultdict(collections.Counter)
for q, (fam, bits, pid, cov) in sorted(best.items()):
    ok = (fam in EDS and q in ep) or (fam in RNL and q in rnl)
    if not ok: continue
    sp = q.split("|")[0]; tab[sp][fam] += 1
    rows.append([q, sp, fam, f"{pid:.1f}", f"{cov:.2f}", f"{bits:.0f}"])

tir = {r["species"]: r for r in csv.DictReader(open(tirf), delimiter="\t")}
species = sorted(set(tir) | set(tab))
fams = ["EDS1", "PAD4", "SAG101", "ADR1", "NRG1"]
with open(out + "_proteins.tsv", "w") as o:
    o.write("protein\tspecies\tfamily\tpct_identity\tref_coverage\tbitscore\n")
    for r in rows: o.write("\t".join(r) + "\n")
with open(out + "_by_species.tsv", "w") as o:
    o.write("species\tTNL\tTN\tTIR-only\t" + "\t".join(fams) + "\n")
    for sp in species:
        t = tir.get(sp, {})
        o.write(f"{sp}\t{t.get('TNL', 0)}\t{t.get('TN', 0)}\t{t.get('TIR-only', 0)}\t" + "\t".join(str(tab[sp][f]) for f in fams) + "\n")
print(f"{'species':28s} {'TNL':>4s} {'TN':>4s} {'TIRo':>5s} " + " ".join(f"{f:>6s}" for f in fams))
for sp in species:
    t = tir.get(sp, {})
    print(f"{sp[:28]:28s} {t.get('TNL', '0'):>4s} {t.get('TN', '0'):>4s} {t.get('TIR-only', '0'):>5s} " + " ".join(f"{tab[sp][f]:6d}" for f in fams))
n_sp = len(species)
print("\nspecies with >=1:", ", ".join(f"{f} {sum(1 for s in species if tab[s][f])}/{n_sp}" for f in fams))
