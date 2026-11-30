#!/usr/bin/env python3
"""ID-NLRs: flag TE-derived domains, NLR class, ID position, and conservation within N0 HOGs.
Usage: python3 id_conservation.py RESULTS_DIR N0.tsv"""
import collections, csv, os, re, sys
res, n0 = sys.argv[1:3]
TE = re.compile(r"Transpos|Tnp|MULE|Chromo|SH3_Tf2|SWIM|Pif1|Helitron|^rve|RVT|Retrotrans|gag|zf-CCHC|DUF4216|DUF4218|Plant_tran|Dimer_Tnp|HTH_Tnp|Ty3|Ty1|UBN2", re.I)
def rows(fn):
    with open(os.path.join(res, fn)) as f: yield from csv.DictReader(f, delimiter="\t")
arch = {r["protein"]: r for r in rows("protein_architecture.tsv")}
doms = collections.defaultdict(list)
for r in rows("domains_classified.tsv"): doms[r["protein"]].append(r)
hog_of, hog_size, hog_species = {}, collections.Counter(), collections.defaultdict(set)
with open(n0) as f:
    hdr = f.readline().rstrip("\n").split("\t")
    for line in f:
        c = line.rstrip("\n").split("\t")
        for sp, cell in zip(hdr[3:], c[3:]):
            for g in cell.split(","):
                g = g.strip()
                if g: hog_of[g] = c[0]; hog_size[c[0]] += 1; hog_species[c[0]].add(sp)
def nlr_class(a):
    if a["has_RPW8"] == "1": return "RNL"
    if a["has_TIR"] == "1": return "TNL"
    if a["has_RxN"] == "1": return "CNL"
    return "NL"
id_rows = []; fus = collections.defaultdict(lambda: {"prot": set(), "sp": set()})
for p, ds in doms.items():
    ids = [d for d in ds if d["class"] == "integrated"]
    if not ids: continue
    a = arch[p]; canon = [d for d in ds if d["class"] == "canonical"]
    nb = [d for d in canon if d["domain"] == "NB-ARC"]
    lrr = [d for d in canon if d["domain"].startswith("LRR") or d["clan"] == "CL0022"]
    nb_s = min(int(d["env_start"]) for d in nb) if nb else None
    c_end = max(int(d["env_end"]) for d in (lrr or nb)) if (lrr or nb) else None
    hog = hog_of.get(p, "unassigned")
    for d in ids:
        s, e = int(d["env_start"]), int(d["env_end"])
        pos = "N-terminal" if nb_s and e < nb_s else ("C-terminal" if c_end and s > c_end else "internal")
        te = "TE-like" if TE.search(d["domain"]) else "ID"
        id_rows.append([p, a["species"], nlr_class(a), a["complete_like"], d["domain"], te, pos, s, e, hog])
        if te == "ID": fus[(hog, d["domain"])]["prot"].add(p); fus[(hog, d["domain"])]["sp"].add(a["species"])
n_sp_same = {k: len(v["sp"]) for k, v in fus.items()}
for r in id_rows: k = (r[9], r[4]); r += [n_sp_same.get(k, 0), len(hog_species.get(r[9], ())), hog_size.get(r[9], 0)]
def w(fn, hdr, rr):
    with open(os.path.join(res, fn), "w") as o:
        o.write("\t".join(hdr) + "\n")
        for r in rr: o.write("\t".join(map(str, r)) + "\n")
w("id_nlrs.tsv", ["protein","species","nlr_class","complete_like","domain","type","position","start","end","HOG","n_species_same_ID_in_HOG","n_species_in_HOG","n_genes_in_HOG"], id_rows)
hog_rows = sorted([[h, d, len(v["prot"]), len(v["sp"]), len(hog_species.get(h, ())), hog_size.get(h, 0)] for (h, d), v in fus.items()], key=lambda r: (-r[3], -r[2]))
w("id_fusions_by_hog.tsv", ["HOG","domain","n_proteins_with_ID","n_species_with_ID","n_species_in_HOG","n_genes_in_HOG"], hog_rows)
sp_tab = collections.defaultdict(collections.Counter)
for r in id_rows:
    if r[5] == "ID": sp_tab[r[1]][r[4]] += 1
dlist = sorted({d for c in sp_tab.values() for d in c})
w("id_by_species.tsv", ["species"] + dlist, [[s] + [sp_tab[s][d] for d in dlist] for s in sorted(sp_tab)])
real = [r for r in id_rows if r[5] == "ID"]
print(f"protein x ID rows: {len(id_rows)}  (ID: {len(real)}, TE-like: {len(id_rows)-len(real)})")
print(f"proteins with a non-TE ID: {len({r[0] for r in real})}")
print("by class:", dict(collections.Counter(r[2] for r in real)))
print("by position:", dict(collections.Counter(r[6] for r in real)))
cons = [r for r in hog_rows if r[3] >= 2]
print(f"fusions (HOG x domain): {len(hog_rows)}; conserved in >=2 species: {len(cons)}; single-species: {len(hog_rows)-len(cons)}")
print("conserved fusions:")
for r in cons[:25]: print(f"  {r[0]:16s} {r[1]:18s} {r[2]:3d} prot  {r[3]:2d}/{r[4]:2d} species with ID  (HOG {r[5]} genes)")
