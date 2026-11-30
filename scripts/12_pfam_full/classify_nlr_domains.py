#!/usr/bin/env python3
"""Classify full Pfam-A domains of NB-ARC proteins: canonical / redundant (P-loop NTPase or overlapping
a canonical domain >=50%) / integrated (NLR-IDs); report TPRs in TIR proteins.
Usage: python3 classify_nlr_domains.py pfamA_vs_nbarc.domtbl Pfam-A.clans.tsv OUT_DIR [--ievalue 1e-3]"""
import argparse, collections, os
ap = argparse.ArgumentParser(); ap.add_argument("domtbl"); ap.add_argument("clans"); ap.add_argument("out")
ap.add_argument("--ievalue", type=float, default=1e-3); a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
clan_of, desc_of = {}, {}
for line in open(a.clans):
    p = line.rstrip("\n").split("\t")
    if len(p) >= 4: clan_of[p[3]] = p[1] or ""; desc_of[p[3]] = p[4] if len(p) > 4 else ""
CANON = {"WHD_ROQ1", "NB-ARC", "WH_DRP", "Rx_N", "RPW8", "C-JID"}
def is_lrr(n): return clan_of.get(n) == "CL0022" or n.startswith("LRR")
def is_tir(n): return clan_of.get(n) == "CL0173" or n.startswith("TIR")
def is_tpr(n): return clan_of.get(n) == "CL0020" or n.startswith("TPR")
def is_canon(n): return n in CANON or is_lrr(n) or is_tir(n)
hits = collections.defaultdict(list)
for line in open(a.domtbl):
    if line.startswith("#"): continue
    f = line.split(); iev = float(f[12])
    if iev > a.ievalue: continue
    hits[f[0]].append(dict(name=f[3], acc=f[4].split(".")[0], clan=clan_of.get(f[3], ""), s=int(f[19]), e=int(f[20]), score=float(f[13]), iev=iev))
def ov(x, y): return max(0, min(x["e"], y["e"]) - max(x["s"], y["s"]) + 1)
dom_rows, arch_rows, tir_rows = [], [], []
id_prot = collections.defaultdict(set); id_cl = collections.defaultdict(set); id_sp = collections.defaultdict(set)
spc = collections.defaultdict(lambda: [0, 0, 0])
for prot, hs in hits.items():
    sp = prot.split("|", 1)[0]; hs.sort(key=lambda h: -h["score"]); kept = []
    for h in hs:
        key = h["clan"] or h["name"]
        if any((k["clan"] or k["name"]) == key and ov(h, k) > 0.5 * min(h["e"]-h["s"]+1, k["e"]-k["s"]+1) for k in kept): continue
        kept.append(h)
    canon = [h for h in kept if is_canon(h["name"])]
    for h in kept:
        L = h["e"] - h["s"] + 1
        h["cls"] = "canonical" if is_canon(h["name"]) else ("redundant" if h["clan"] == "CL0023" or h["name"].startswith("AAA_lid") or h["name"] in ("ClpB_D2-small", "Vps4_C") or any(ov(h, c) >= 0.5 * L for c in canon) else "integrated")
    kept.sort(key=lambda h: h["s"]); names = [h["name"] for h in kept]
    lrr = [h for h in kept if is_lrr(h["name"])]; tir = [h for h in kept if is_tir(h["name"])]
    complete = "NB-ARC" in names and len(lrr) > 0; ids = [h for h in kept if h["cls"] == "integrated"]
    tprs = [h for h in kept if is_tpr(h["name"])]; arch = "-".join(h["name"] for h in kept if h["cls"] != "redundant")
    arch_rows.append([prot, sp, int("NB-ARC" in names), int(bool(tir)), int("Rx_N" in names), int("RPW8" in names), len(lrr), int(complete), len(ids), ";".join(sorted({h["name"] for h in ids})), arch])
    spc[sp][0] += 1; spc[sp][1] += complete; spc[sp][2] += bool(ids)
    for h in ids:
        id_prot[h["name"]].add(prot); id_sp[h["name"]].add(sp)
        if complete: id_cl[h["name"]].add(prot)
    if tir: tir_rows.append([prot, sp, ";".join(h["name"] for h in tir), int(bool(tprs)), ";".join(f'{h["name"]}:{h["s"]}-{h["e"]}' for h in tprs), arch])
    for h in kept: dom_rows.append([prot, sp, h["name"], h["acc"], h["clan"], h["s"], h["e"], h["score"], h["iev"], h["cls"]])
def w(fn, hdr, rows):
    with open(os.path.join(a.out, fn), "w") as o:
        o.write("\t".join(hdr) + "\n")
        for r in rows: o.write("\t".join(map(str, r)) + "\n")
w("domains_classified.tsv", ["protein","species","domain","pfam_acc","clan","env_start","env_end","score","i_evalue","class"], dom_rows)
w("protein_architecture.tsv", ["protein","species","has_NBARC","has_TIR","has_RxN","has_RPW8","n_LRR_domains","complete_like","n_IDs","IDs","architecture"], arch_rows)
w("integrated_domains_summary.tsv", ["domain","description","clan","n_proteins","n_complete_like","n_species"], sorted([[d, desc_of.get(d,""), clan_of.get(d,""), len(id_prot[d]), len(id_cl[d]), len(id_sp[d])] for d in id_prot], key=lambda r: -r[3]))
w("ids_by_species.tsv", ["species","nbarc_proteins","complete_like","proteins_with_ID"], sorted([[s]+v for s, v in spc.items()]))
w("tir_proteins_tpr.tsv", ["protein","species","TIR_domains","has_TPR","TPR_hits","architecture"], tir_rows)
n = len(arch_rows); ncl = sum(r[7] for r in arch_rows); nid = sum(1 for r in arch_rows if r[8] > 0)
print(f"proteins: {n}; complete_like (NB-ARC + LRR clan): {ncl}; with >=1 integrated domain: {nid}")
print(f"integrated domain families: {len(id_prot)}; TIR proteins: {len(tir_rows)} (with TPR: {sum(r[3] for r in tir_rows)})")
for d in sorted(id_prot, key=lambda d: -len(id_prot[d]))[:25]:
    print(f"  {d:22s} {len(id_prot[d]):5d} prot {len(id_cl[d]):5d} CL {len(id_sp[d]):2d} sp  {desc_of.get(d,'')[:50]}")
