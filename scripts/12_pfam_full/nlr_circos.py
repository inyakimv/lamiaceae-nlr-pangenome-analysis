#!/usr/bin/env python3
"""
Circos plots of NLR genes on the chromosomes of selected genomes (pyCirclize).

Tracks (outside -> inside): chromosomes; density of all genes (1 Mb bins, grey);
density of NLR genes (1 Mb bins, red); individual NLRs coloured by class
(CNL, TNL, RNL, NL = NB-ARC without a recognised N-terminal domain); core-clade NLRs marked.

Usage:
  python3 nlr_circos.py GENE_POSITIONS.tsv RESULTS_DIR OUT_PREFIX SPECIES [SPECIES ...] [--bin 1000000]
    GENE_POSITIONS.tsv : output of nlr_genome_distribution.py
    RESULTS_DIR        : contains protein_architecture.tsv and gene_to_clade.tsv
"""
import argparse, collections, csv, math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from pycirclize import Circos

ap = argparse.ArgumentParser()
ap.add_argument("positions"); ap.add_argument("res"); ap.add_argument("out"); ap.add_argument("species", nargs="+")
ap.add_argument("--bin", type=int, default=1_000_000)
ap.add_argument("--core", default="Clade18,Clade38,Clade42,Clade76")
a = ap.parse_args()
core = set(a.core.split(","))

arch = {r["protein"]: r for r in csv.DictReader(open(os.path.join(a.res, "protein_architecture.tsv")), delimiter="\t")}
clade = {r["gene"]: r["clade"] for r in csv.DictReader(open(os.path.join(a.res, "gene_to_clade.tsv")), delimiter="\t")}
def nlr_class(g):
    r = arch.get(g)
    if r is None: return "NL"
    if r["has_RPW8"] == "1": return "RNL"
    if r["has_TIR"] == "1": return "TNL"
    if r["has_RxN"] == "1": return "CNL"
    return "NL"
COL = {"CNL": "#0072B2", "TNL": "#D17A00", "RNL": "#7A5195", "NL": "#9E9E9E"}   # as in the NB-ARC family tree figure

genes = collections.defaultdict(list)
for r in csv.DictReader(open(a.positions), delimiter="\t"):
    if r["species"] in a.species:
        genes[r["species"]].append(r)

n = len(a.species); ncol = 2 if n > 1 else 1; nrow = math.ceil(n / ncol)
fig = plt.figure(figsize=(6.2 * ncol, 6.4 * nrow))
for k, sp in enumerate(a.species):
    rows = genes[sp]
    if not rows:
        print(f"no genes for {sp}"); continue
    seqlen = {}
    for r in rows: seqlen[r["seq"]] = int(r["seq_len"])
    seqs = sorted(seqlen, key=lambda s: -seqlen[s])
    names = {s: f"{i + 1}" for i, s in enumerate(seqs)}           # chromosomes numbered by length
    sectors = {names[s]: seqlen[s] for s in seqs}
    circos = Circos(sectors, space=1.5)
    nlrs = [r for r in rows if r["is_nlr"] == "1"]
    hist = {}
    for x in seqs:
        edges = np.arange(0, seqlen[x] + a.bin, a.bin)
        ha, _ = np.histogram([int(r["start"]) for r in rows if r["seq"] == x], bins=edges)
        hn, _ = np.histogram([int(r["start"]) for r in nlrs if r["seq"] == x], bins=edges)
        hist[x] = (np.clip((edges[:-1] + edges[1:]) / 2, 0, seqlen[x]), ha, hn)
    max_all = max(1, max(h[1].max() for h in hist.values()))
    max_nlr = max(1, max(h[2].max() for h in hist.values()))
    for sector in circos.sectors:
        s = next(x for x in seqs if names[x] == sector.name)
        mids, ha, hn = hist[s]
        sector.text(sector.name, r=106, size=8, adjust_rotation=False, rotation=0)
        t0 = sector.add_track((97, 100)); t0.axis(fc="#4d4d4d", ec="none")
        t1 = sector.add_track((84, 95)); t1.axis(fc="#f4f4f4", ec="none")
        t1.fill_between(mids, ha, vmin=0, vmax=max_all, color="#9e9e9e")
        t2 = sector.add_track((70, 82)); t2.axis(fc="#FBEFF4", ec="none")
        t2.bar(mids, hn, width=a.bin * 0.9, vmin=0, vmax=max_nlr, color="#C2447C")
        t3 = sector.add_track((60, 68))
        for cls in ("NL", "CNL", "TNL", "RNL"):
            xs = [int(r["start"]) for r in nlrs if r["seq"] == s and nlr_class(r["gene"]) == cls]
            if xs: t3.scatter(xs, [0.5] * len(xs), vmin=0, vmax=1, s=6, color=COL[cls], lw=0)
        t4 = sector.add_track((54, 59))
        xs = [int(r["start"]) for r in nlrs if r["seq"] == s and clade.get(r["gene"]) in core]
        if xs: t4.scatter(xs, [0.5] * len(xs), vmin=0, vmax=1, s=14, marker="v", color="#0F8F7E", lw=0)
    ax = fig.add_subplot(nrow, ncol, k + 1, projection="polar")
    circos.plotfig(ax=ax)
    n_nlr = len(nlrs)
    ax.set_title(f"{chr(97 + k)}   ", loc="left", fontweight="bold", fontsize=12)
    it = "$\\it{" + sp.replace("_x_", "}$ × $\\it{").replace("_", "~") + "}$"
    ax.text(0.5, 0.5, it + f"\n{n_nlr} NLRs\n{len(seqs)} sequences ≥5 Mb",
            transform=ax.transAxes, ha="center", va="center", fontsize=9)

handles = [Line2D([], [], marker="o", ls="", color=COL[c], label={"TNL": "TIR-NLR"}.get(c, c)) for c in ("CNL", "TNL", "RNL", "NL")]
handles += [Line2D([], [], marker="v", ls="", color="#0F8F7E", label="core clade (18, 38, 42, 76)"),
            Line2D([], [], color="#9e9e9e", lw=6, label="all genes per Mb"),
            Line2D([], [], color="#C2447C", lw=6, label="NLR genes per Mb")]
fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=8)
fig.tight_layout(rect=(0, 0.05, 1, 1))
for ext in ("png", "pdf"):
    fig.savefig(f"{a.out}.{ext}", dpi=300, bbox_inches="tight")
print("written", a.out + ".png/.pdf")
