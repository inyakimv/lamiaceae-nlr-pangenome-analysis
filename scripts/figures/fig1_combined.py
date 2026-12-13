import re, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy import stats
from Bio import Phylo

TREE = "/data/tfg_users/mollai/project/03b_species_tree_astral/species_tree_astralpro_cladogram.nwk"
COUNTS, TAND = "tandem_annevo_45.csv", "tandem_perm_45_gap10.csv"
XV = "xval_45/"
POLYPLOID = {"Ocimum basilicum", "Pogostemon cablin", "Galeopsis tetrahit", "Glechoma hederacea",
             "Salvia splendens", "Mentha x piperita", "Mentha aquatica"}
C_DIP, C_POLY = "#4A90C8", "#E08214"
C_PTS = "#C2447C"
C_ANN, C_NLR = "#6A3D9A", "#33A02C"              # c: methods

lab = lambda s: re.sub(r"^GC[AF]_\d+\.\d+_", "", s).replace("_genomic", "").replace("_", " ")
disp = lambda s: s.replace(" x ", " \u00d7 ")

# ---- panel a data
cdf = pd.read_csv(COUNTS); cdf["label"] = cdf.species.apply(lab)
cdf = cdf[~cdf.label.str.contains("Paraleonurus")]
counts = dict(zip(cdf.label, cdf.n_nbarc_genes))
tree = Phylo.read(TREE, "newick")
for t in list(tree.get_terminals()):
    if "Paraleonurus" in t.name or "Athaliana" in t.name: tree.prune(t)
leaves = [lab(t.name) for t in tree.get_terminals()]
assert set(leaves) == set(counts), (set(leaves) ^ set(counts))
assert len(leaves) == 45, len(leaves)
ypos = {l: i for i, l in enumerate(leaves)}
def height(c): return 0 if c.is_terminal() else 1 + max(height(k) for k in c.clades)
H = height(tree.root); n = len(leaves)

# ---- panels b, c, d data
d = pd.read_csv(XV + "nlr_method_comparison_detailed.csv"); assert len(d) == 45
x, y = d["nlr_annotator_complete"].values, d["annevo_hmmer_complete_like"].values
r, _ = stats.pearsonr(x, y)
la = pd.read_csv(XV + "gene_lengths_annevo.csv")["length_bp"].values
ln = pd.read_csv(XV + "gene_lengths_nlr_annotator.csv")["length_bp"].values
tp = pd.read_csv(TAND); assert len(tp) == 45
print(f"b: r={r:.3f}; c: medians {np.median(la):.0f}/{np.median(ln):.0f}; d: median obs {tp.observed_pct.median():.1f}, null {tp.null_mean_pct.median():.1f}, p<0.05 {(tp.p_one_sided<0.05).sum()}/45")
print("polyploids drawn:", sum(l in POLYPLOID for l in leaves))

plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
fig = plt.figure(figsize=(11.5, 10.2))
axT = fig.add_axes([0.005, 0.05, 0.10, 0.92]); axB = fig.add_axes([0.285, 0.05, 0.19, 0.92])
axb = fig.add_axes([0.60, 0.745, 0.37, 0.215]); axc = fig.add_axes([0.60, 0.40, 0.37, 0.24]); axd = fig.add_axes([0.60, 0.065, 0.37, 0.235])

def draw(c):
    if c.is_terminal(): return ypos[lab(c.name)], 0
    cs = [draw(k) for k in c.clades]; h = 1 + max(k[1] for k in cs); ys = [k[0] for k in cs]
    for (yy, ch) in cs: axT.plot([-h, -ch], [yy, yy], color="#444444", lw=0.9, solid_capstyle="butt")
    axT.plot([-h, -h], [min(ys), max(ys)], color="#444444", lw=0.9, solid_capstyle="butt")
    return (min(ys) + max(ys)) / 2, h
draw(tree.root)
axT.set_xlim(-H - 0.3, 0); axT.set_ylim(n - 0.4, -0.6); axT.axis("off")
vals = [counts[l] for l in leaves]
axB.barh(range(n), vals, color=[C_POLY if l in POLYPLOID else C_DIP for l in leaves], height=0.72)
axB.set_ylim(n - 0.4, -0.6); axB.set_yticks([]); axB.tick_params(axis="x", labelsize=7.5)
axB.set_xlabel("Complete-like NLR genes (ANNEVO)")
for i, l in enumerate(leaves):
    axB.text(-0.012, i, disp(l), ha="right", va="center", fontsize=6.8, fontstyle="italic", transform=axB.get_yaxis_transform())
axB.legend(handles=[Patch(color=C_DIP, label="Diploid"), Patch(color=C_POLY, label="Polyploid")], title="Ploidy", frameon=False, fontsize=8, title_fontsize=8, loc="upper right")
# PGLS (Pagel's lambda) on log10 complete-like counts, ASTRAL-Pro tree; from 15_gainloss/pgls/fig1a_pgls.tsv
axB.text(0.97, 0.012, "Polyploid vs diploid: 1.87-fold\nPGLS (Pagel's \u03bb), p = 0.0011", transform=axB.transAxes,
         ha="right", va="bottom", fontsize=7, color="#555555")

# b
m = max(x.max(), y.max()) * 1.05
axb.plot([0, m], [0, m], color="#999999", lw=0.8, ls="--", zorder=1)
axb.scatter(x, y, s=18, color=C_PTS, edgecolor="white", linewidth=0.5, zorder=2)
i = int(np.argmax(x)); nm = lab(d["genome"].iloc[i]).split(" ")
axb.annotate(r"$\mathit{%s}$ × $\mathit{%s}$" % (nm[0], nm[2]) if nm[1] == "x" else r"$\mathit{%s}$ $\mathit{%s}$" % (nm[0], nm[1]),
             (x[i], y[i]), xytext=(10, -34), textcoords="offset points", ha="right", va="top", fontsize=7.5,
             arrowprops=dict(arrowstyle="-", color="#666666", lw=0.6, shrinkA=1, shrinkB=3))
axb.set_xlim(0, m); axb.set_ylim(0, m)
axb.set_xlabel("NLR-Annotator, complete NLR loci per species"); axb.set_ylabel("ANNEVO + HMMER,\ncomplete-like NLR genes")
axb.text(0.04, 0.96, f"Pearson r = {r:.3f}\nn = 45 species\ndashed line: y = x", transform=axb.transAxes, va="top", fontsize=7.5)

# c
data = [np.log10(la), np.log10(ln)]
pt = axc.violinplot(data, positions=[1, 2], showextrema=False, widths=0.8)
for pc, c in zip(pt["bodies"], [C_ANN, C_NLR]): pc.set_facecolor(c); pc.set_edgecolor("none"); pc.set_alpha(0.9)
for pos, v in zip([1, 2], data):
    q1, med, q3 = np.percentile(v, [25, 50, 75]); axc.vlines(pos, q1, q3, color="black", lw=3); axc.scatter([pos], [med], color="white", s=12, zorder=3)
tk = [500, 1000, 2000, 5000, 10000, 50000]
axc.set_yticks(np.log10(tk)); axc.set_yticklabels([f"{t:,}" for t in tk]); axc.set_xticks([1, 2])
axc.set_xticklabels([f"ANNEVO + HMMER\n(n = {len(la):,}; median {np.median(la):,.0f} bp)", f"NLR-Annotator\n(n = {len(ln):,}; median {np.median(ln):,.0f} bp)"])
axc.set_ylabel("Gene / locus length (bp, log scale)")
axc.text(0.98, 0.98, "white dot: median\nblack bar: interquartile range", transform=axc.transAxes, ha="right", va="top", fontsize=7, color="#555555")

# d
axd.plot([0, 100], [0, 100], color="#999999", lw=0.8, ls="--", zorder=1)
axd.errorbar(tp.null_mean_pct, tp.observed_pct, xerr=[tp.null_mean_pct - tp.null_lo95, tp.null_hi95 - tp.null_mean_pct],
             fmt="o", ms=4, color=C_PTS, ecolor="#E6B3C8", elinewidth=0.9, mec="white", mew=0.4, zorder=2)
axd.set_xlim(0, 100); axd.set_ylim(0, 100)
axd.set_xlabel("Expected under the null (%), with 95% interval"); axd.set_ylabel("Observed (%)")
axd.text(0.97, 0.04, f"NLR genes in tandem clusters (gap \u2264 10)\n{int((tp.p_one_sided<0.05).sum())}/45 species above the null (p < 0.05)\nmedian {tp.observed_pct.median():.1f}% observed vs {tp.null_mean_pct.median():.1f}% expected",
         transform=axd.transAxes, va="bottom", ha="right", fontsize=7.5)

for a_, (xx, yy, s) in {"a": (0.005, 0.975, "a"), "b": (0.575, 0.975, "b"), "c": (0.575, 0.665, "c"), "d": (0.575, 0.325, "d")}.items():
    fig.text(xx, yy, s, fontsize=13, fontweight="bold")
fig.patch.set_facecolor("white")
fig.savefig("Fig1_combined.png", dpi=300); fig.savefig("Fig1_combined.pdf")
