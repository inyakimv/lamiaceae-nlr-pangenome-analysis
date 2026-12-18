#!/usr/bin/env python3
"""Figure: syntenic retention of NLR clades across the Lamiaceae backbone.

Panel a shows, for every clade, the fraction of its genes whose locus is still occupied by a gene
of the same clade in another genome, under both definitions of a comparison. A clade whose two
points coincide is robust; one whose points move is not. Panel b shows how often those genes sit
inside a collinear block at all, against the genome-wide rate.

Usage: fig_synteny_clades.py SYN_PREFIX_by_clade.tsv OUT.png [--min-genes 10]
"""
import argparse, csv
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ap = argparse.ArgumentParser()
ap.add_argument("tsv"); ap.add_argument("out")
ap.add_argument("--min-genes", type=int, default=10, help="smallest clade to plot (default 10)")
ap.add_argument("--alpha", type=float, default=0.05, help="q threshold (default 0.05)")
ap.add_argument("--core", default="Clade03,Clade18,Clade37,Clade38,Clade42,Clade45,Clade66,Clade76",
                help="clades highlighted by the gain/loss analysis, shown in bold")
a = ap.parse_args()

TEAL, MAGENTA, GREY, META = "#085F54", "#C2447C", "#9A9A9A", "#6B6B6B"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
    "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False,
    "xtick.direction": "out", "ytick.direction": "out", "savefig.dpi": 400,
    "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42,
})

# ---- read the long-format table --------------------------------------------
def num(x):
    try: return float(x)
    except (TypeError, ValueError): return None

rec = defaultdict(dict)
with open(a.tsv) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        rec[r["clade"]][r["mode"]] = dict(n=num(r["n_genes"]), ret=num(r["frac_genes_retained"]),
                                          q=num(r["q"]), anch=num(r["frac_anchored"]))

nlr = rec.pop("ALL_NLR", {})
gen = rec.pop("ALL_GENES", {}).get("all", {})
nlr_all = nlr.get("all", {}).get("ret")
nlr_pres = nlr.get("present", {}).get("ret")
nlr_anch = nlr.get("present", {}).get("anch")
gen_anch = gen.get("anch")

clades = [c for c, m in rec.items()
          if max((v["n"] or 0) for v in m.values()) >= a.min_genes and m.get("all", {}).get("ret") is not None]

def cls(m):
    """teal when retention is robustly above the NLR background, magenta when robustly below"""
    A, P = m.get("all"), m.get("present")
    if not (A and P and P.get("ret") is not None): return "unresolved"
    if A["q"] is None or P["q"] is None: return "unresolved"
    if max(A["q"], P["q"]) >= a.alpha: return "unresolved"
    above = A["ret"] > nlr_all and P["ret"] > nlr_pres
    below = A["ret"] < nlr_all and P["ret"] < nlr_pres
    return "above" if above else "below" if below else "unresolved"

COLOR = {"above": TEAL, "below": MAGENTA, "unresolved": GREY}
klass = {c: cls(rec[c]) for c in clades}
clades.sort(key=lambda c: (rec[c].get("present", {}).get("ret")
                           if rec[c].get("present", {}).get("ret") is not None
                           else rec[c]["all"]["ret"]))

core = {x.strip() for x in a.core.split(",") if x.strip()}
n = len(clades)
fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.2, max(3.2, 0.165 * n + 1.75)),
                               gridspec_kw=dict(width_ratios=[1.0, 0.52], wspace=0.07), sharey=True)

# ---- panel a: retention ------------------------------------------------------
for i, c in enumerate(clades):
    col = COLOR[klass[c]]
    A, P = rec[c]["all"], rec[c].get("present")
    if P and P["ret"] is not None:
        axA.plot([A["ret"], P["ret"]], [i, i], color=col, lw=1.0, zorder=2, solid_capstyle="round")
        axA.plot(P["ret"], i, "o", mfc="white", mec=col, mew=1.1, ms=4.4, zorder=3)
    axA.plot(A["ret"], i, "o", color=col, ms=4.4, zorder=3)

for v, style in ((nlr_all, "-"), (nlr_pres, ":")):
    if v is not None: axA.axvline(v, color=META, lw=0.9, ls=style, zorder=1)
axA.text(nlr_pres, -0.6, " NLR background", color=META, fontsize=7, ha="left", va="bottom",
         rotation=90, rotation_mode="anchor")

axA.set_xlim(-0.03, 1.03); axA.set_ylim(-0.8, n - 0.2)
axA.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
axA.set_xlabel("Genes whose locus still carries the same clade")
axA.set_title("a  Most clades lose their ancestral locus", loc="left", fontweight="bold", pad=8)
axA.set_yticks(range(n))
def label(c):
    both = rec[c].get("present", {}).get("ret") is not None
    return f"{c.replace('Clade', 'C')} ({int(rec[c]['all']['n'])})" + ("" if both else " \u2020")
axA.set_yticklabels([label(c) for c in clades])
for t, c in zip(axA.get_yticklabels(), clades):
    if c in core: t.set_fontweight("bold")
axA.tick_params(axis="y", length=0)

# ---- panel b: anchored at all ------------------------------------------------
for i, c in enumerate(clades):
    P = rec[c].get("present")
    if P and P.get("anch") is not None:
        axB.plot(P["anch"], i, "o", color=COLOR[klass[c]], ms=4.4, zorder=3)
for v, lab in ((gen_anch, "all genes"), (nlr_anch, "all NLRs")):
    if v is not None:
        axB.axvline(v, color=META, lw=0.9, ls="--" if lab == "all genes" else ":", zorder=1)
axB.set_xlim(-0.03, 1.03); axB.set_xticks([0, 0.5, 1.0])
axB.set_xlabel("Genes inside a collinear block")
axB.set_title("b  Rarely collinear", loc="left", fontweight="bold", pad=8)

handles = [Line2D([], [], color=TEAL, marker="o", ls="", ms=4.4, label="retained, both definitions"),
           Line2D([], [], color=MAGENTA, marker="o", ls="", ms=4.4, label="not retained, both definitions"),
           Line2D([], [], color=GREY, marker="o", ls="", ms=4.4, label="unresolved"),
           Line2D([], [], color=META, marker="o", mfc="white", ls="-", lw=1.0, ms=4.4,
                  label="all comparisons \u2192 clade present only"),
           Line2D([], [], color="none", ls="", label="\u2020 not evaluable under both"),
           Line2D([], [], color=META, ls="--", lw=0.9, label="b: all genes"),
           Line2D([], [], color=META, ls=":", lw=0.9, label="b: all NLRs")]
fig.legend(handles=handles, frameon=False, loc="lower center", ncol=3, fontsize=8,
           bbox_to_anchor=(0.5, 0.0), handletextpad=0.5, columnspacing=1.6)
fig.subplots_adjust(bottom=0.085 + 0.9 / fig.get_figheight())

fig.savefig(a.out)
plt.close(fig)

with open(a.out.rsplit(".", 1)[0] + "_caption.txt", "w") as f:
    f.write(
        "Syntenic retention of NLR clades across ten chromosome-level Lamiaceae genomes. "
        f"(a) For each clade with at least {a.min_genes} genes in the backbone, the fraction of its genes "
        "for which a syntenic anchor links the gene to a member of the same clade in another genome "
        "(a gene counts as retained when more than half of its comparisons do so). Filled circles count "
        "every genome pair; open circles count only pairs in which both genomes have the clade, which "
        "avoids penalising patchily distributed clades. Clades are coloured where retention differs "
        "significantly from the NLR-wide background under both definitions (Fisher's exact test over "
        f"genes, Benjamini-Hochberg q < {a.alpha}); a dagger marks clades that keep too few informative "
        "comparisons to be evaluated under both definitions. Clade labels carry the number of backbone genes, and "
        "clades highlighted by the gain and loss analysis are in bold. (b) The fraction of the same "
        "genes that lie inside a collinear block at all, against the genome-wide rate over non-NLR "
        "genes and the rate over all NLRs.\n")
print("script written")
