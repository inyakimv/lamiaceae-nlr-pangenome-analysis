#!/usr/bin/env python3
"""
Supplementary figure: NLR genes on the chromosomes of every genome (linear karyotype plots).
Each genome is one panel; chromosomes (sequences >= 5 Mb, as in nlr_genome_distribution.py) are drawn
to scale within the genome, longest first; NLR genes are red ticks. 15 genomes per page.

Usage: python3 nlr_karyoplots.py GENE_POSITIONS.tsv TELOMERE_BY_SPECIES.tsv OUT_PREFIX [--per-page 15]
"""
import argparse, collections, csv, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

ap = argparse.ArgumentParser(); ap.add_argument("positions"); ap.add_argument("telo"); ap.add_argument("out")
ap.add_argument("--per-page", type=int, default=15); a = ap.parse_args()
seqlen = collections.defaultdict(dict); nlr = collections.defaultdict(list)
for r in csv.DictReader(open(a.positions), delimiter="\t"):
    seqlen[r["species"]][r["seq"]] = int(r["seq_len"])
    if r["is_nlr"] == "1": nlr[r["species"]].append((r["seq"], int(r["start"])))
stats = {r["species"]: r for r in csv.DictReader(open(a.telo), delimiter="\t")}
species = sorted(seqlen)
def label(sp): return sp.replace("_x_", " × ").replace("_", " ")
pages = math.ceil(len(species) / a.per_page)
with PdfPages(a.out + ".pdf") as pdf:
    for pg in range(pages):
        sub = species[pg * a.per_page:(pg + 1) * a.per_page]
        ncol = 3; nrow = math.ceil(len(sub) / ncol)
        fig, axes = plt.subplots(nrow, ncol, figsize=(11, 2.9 * nrow))
        for ax in axes.flat: ax.axis("off")
        for ax, sp in zip(axes.flat, sub):
            L = seqlen[sp]; seqs = sorted(L, key=lambda s: -L[s]); mx = L[seqs[0]]
            for i, s in enumerate(seqs):
                y = -i
                ax.add_patch(plt.Rectangle((0, y - 0.3), L[s] / mx, 0.6, fc="#e6e6e6", ec="#8c8c8c", lw=0.4))
                xs = [p / mx for c, p in nlr[sp] if c == s]
                ax.vlines(xs, y - 0.3, y + 0.3, color="#c0392b", lw=0.5)
            ax.set_xlim(-0.02, 1.02); ax.set_ylim(-len(seqs) + 0.3, 0.9)
            st = stats.get(sp, {})
            enr = f"\nterminal enrichment {st['terminal_enrichment']}" if st else ""
            it = "$\\it{" + label(sp).replace(" ", "~").replace("~×~", "}$ × $\\it{") + "}$"
            ax.set_title(it + f"\n{len(nlr[sp])} NLRs, {len(seqs)} sequences ≥5 Mb (longest {mx/1e6:.0f} Mb){enr}", fontsize=7.5, loc="left")
        fig.tight_layout()
        pdf.savefig(fig, dpi=200)
        fig.savefig(f"{a.out}_page{pg + 1}.png", dpi=200)
        plt.close(fig)
print(f"written {a.out}.pdf and {pages} PNG pages")
