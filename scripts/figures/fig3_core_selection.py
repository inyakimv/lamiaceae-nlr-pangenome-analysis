#!/usr/bin/env python3
"""Figure 3: the four core clades. (a) copies per species, (b) purifying selection (FEL), (c) episodic selection (MEME).
Usage: fig3_core_selection.py OUT_PREFIX [TREE_NEWICK]
Reads HyPhy JSON directly (p <= 0.1; percentages over all codons of the alignment, as in the Results table)."""
import os, re, sys, glob, json
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

OUT = sys.argv[1]
TREE = sys.argv[2] if len(sys.argv) > 2 else "/data/tfg_users/mollai/project/03_orthofinder/proteomes/OrthoFinder/Results_Jul25/Species_Tree/SpeciesTree_rooted.txt"
GENES = "/data/tfg_users/mollai/project/11_nbarc_family_tree/family_tree_out"
MAIN = "/data/tfg_users/mollai/structure_test/hyphy_out"
SIN = "/data/tfg_users/mollai/structure_test/sin_para/hyphy_out"
SUB = "/data/tfg_users/mollai/structure_test/hyphy_sub_45"
for k in ("GENES", "MAIN", "SIN", "SUB"):
    if os.environ.get("FIG3_" + k): globals()[k] = os.environ["FIG3_" + k]
EXCLUDE = ("Paraleonurus",)
P = 0.1

# ---------- helpers ----------
def short(sp):
    s = re.sub(r"^GC[AF]_\d+\.\d+_", "", sp.strip()); s = re.sub(r"_genomic$", "", s)
    return s
def pretty(s): return s.replace("_x_", " × ").replace("_", " ")

# ---------- panel a: copies per species ----------
CORE = [("Clade18", "ADR1\n(Clade 18)"), ("Clade76", "Clade 76"), ("Clade42", "Clade 42"), ("Clade38", "Clade 38")]
cnt = {}
for cid, _ in CORE:
    g = pd.read_csv(f"{GENES}/{cid}_genes.tsv", sep="\t")
    g["sp"] = g["species"].map(short)
    g = g[~g["sp"].str.contains("|".join(EXCLUDE))]
    cnt[cid] = g.groupby("sp").size()
    print(f"{cid}: {len(g)} genes in {g['sp'].nunique()} species (excluding {', '.join(EXCLUDE)})")
M = pd.DataFrame(cnt).fillna(0).astype(int)
order = None
if os.path.exists(TREE):
    try:
        from Bio import Phylo
        t = Phylo.read(TREE, "newick")
        leaves = [short(l.name) for l in t.get_terminals()]
        leaves = [l for l in leaves if not any(x in l for x in EXCLUDE) and "thaliana" not in l]
        order = [l for l in leaves if l in set(M.index) or True]
        print(f"species tree: {len(order)} leaves after pruning")
    except Exception as e:
        print("tree not used:", e)
if order is None or len(order) < 40:
    print("WARNING: species order is alphabetical (tree not matched)")
    order = sorted(M.index)
M = M.reindex(order).fillna(0).astype(int)
print(f"species in panel a: {len(M)}; with a copy: " + ", ".join(f"{c}={int((M[c] > 0).sum())}" for c, _ in CORE))

# ---------- panels b, c: selection ----------
def load(path):
    return json.load(open(path)) if os.path.exists(path) else None
def hy_stats(stem):
    fel, meme, bus = load(stem + ".fel.json"), load(stem + ".meme.json"), load(stem + ".busted.json")
    r = {}
    if fel:
        h = [x[0] for x in fel["MLE"]["headers"]]; rows = fel["MLE"]["content"]["0"]
        a, b, p = h.index("alpha"), h.index("beta"), h.index("p-value")
        n = len(rows); pur = sum(1 for x in rows if x[p] <= P and x[b] < x[a])
        r.update(n=n, pur=pur, pur_pct=100 * pur / n)
    if meme:
        h = [x[0] for x in meme["MLE"]["headers"]]; rows = meme["MLE"]["content"]["0"]
        p = h.index("p-value"); n = len(rows); ep = sum(1 for x in rows if x[p] <= P)
        r.update(ep=ep, ep_pct=100 * ep / n)
    if bus:
        tr = bus.get("test results", {}); r["busted_p"] = tr.get("p", tr.get("p-value", np.nan))
    return r
ROWS = [("ADR1", "ADR1", MAIN, "ADR1", "core"), ("Clade76", "Clade 76", SIN, "Clade76", "core"), ("Clade38", "Clade 38", SIN, "Clade38", "core"),
        ("Clade32", "Clade 32", SIN, "Clade32", "control"), ("Clade30", "Clade 30", MAIN, "Clade30", "control"), ("Clade49", "Clade 49", MAIN, "Clade49", "control")]
full = {}
for key, lab, d, stem, grp in ROWS:
    full[key] = hy_stats(f"{d}/{stem}")
    r = full[key]
    print(f"{lab}: purifying {r.get('pur_pct', np.nan):.1f} % ({r.get('pur')}/{r.get('n')}), episodic {r.get('ep_pct', np.nan):.1f} % ({r.get('ep')}/{r.get('n')}), BUSTED p = {r.get('busted_p', np.nan):.3g}")
rare = {}
for f in sorted(glob.glob(f"{SUB}/*_n54_r*.fel.json")):
    pre = os.path.basename(f).split("_n54_r")[0]
    rare.setdefault(pre, []).append(hy_stats(f[:-len(".fel.json")]))
for k, v in rare.items():
    print(f"rarefied {k}: {len(v)} replicates; purifying {min(x['pur_pct'] for x in v):.1f}-{max(x['pur_pct'] for x in v):.1f} %, episodic {min(x['ep_pct'] for x in v):.1f}-{max(x['ep_pct'] for x in v):.1f} %")

# ---------- figure ----------
INK, MUTED = "#222222", "#6b6b6b"
OPTS = {"A": ("#3F4FA8", "#E9A23B"), "B": ("#6B4FA0", "#E2A02E"), "C": ("#7A4CA0", "#E58A3A"), "D": ("#8E3B8E", "#3B8EC0")}
C_PUR, C_EPI = OPTS[os.environ.get("FIG3_OPT", "D")]; C_CNT = "#0F8F7E"
nsp = len(M)
fig = plt.figure(figsize=(11.6, 0.19 * nsp + 1.6), dpi=200)
gs = fig.add_gridspec(2, 2, width_ratios=[0.62, 1.0], height_ratios=[1, 1], left=0.20, right=0.88, top=0.915, bottom=0.135, wspace=0.55, hspace=0.45)
axa = fig.add_subplot(gs[:, 0]); axb = fig.add_subplot(gs[0, 1]); axc = fig.add_subplot(gs[1, 1])

# a
vmax = max(1, int(M.values.max()))
cmap = matplotlib.colors.LinearSegmentedColormap.from_list("cnt", ["#FFFFFF", C_CNT])
im = axa.imshow(M.values, cmap=cmap, vmin=0, vmax=max(vmax, 4), aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        v = M.values[i, j]
        axa.text(j, i, str(v) if v else "", ha="center", va="center", fontsize=6.3, color="white" if v >= 0.6 * max(vmax, 4) else INK)
axa.set_xticks(range(len(CORE))); axa.set_xticklabels([l for _, l in CORE], fontsize=7.5, color=INK)
axa.xaxis.tick_top()
axa.set_yticks(range(nsp)); axa.set_yticklabels([pretty(s) for s in M.index], fontsize=6.4, style="italic", color=INK)
axa.set_xticks(np.arange(-.5, len(CORE), 1), minor=True); axa.set_yticks(np.arange(-.5, nsp, 1), minor=True)
axa.grid(which="minor", color="#E4E7EB", lw=.5); axa.tick_params(which="both", length=0)
for sp in axa.spines.values(): sp.set_visible(False)
axa.text(-0.02, 1.045, "a", transform=axa.transAxes, fontsize=13, fontweight="bold", color=INK, ha="right", va="bottom")
V = max(vmax, 4)
cax = fig.add_axes([0.215, 0.083, 0.17, 0.010])
cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=list(range(0, V + 1, 1 if V <= 8 else 2)))
cb.ax.tick_params(labelsize=7, colors=INK, length=2); cb.outline.set_visible(False)
cax.set_title("Gene copies per species", fontsize=7.5, color=INK, pad=3)

# b, c
def panel(ax, letter, metric, color, xlabel, xmax, title):
    ys = np.arange(len(ROWS))[::-1]
    for y, (key, lab, d, stem, grp) in zip(ys, ROWS):
        v = full[key].get(metric + "_pct", np.nan)
        ax.barh(y, v, height=0.52, color=color, alpha=.9, zorder=2)
        rr = rare.get(key, [])
        xs = [x[metric + "_pct"] for x in rr]
        if xs:
            ax.scatter(xs, y + np.linspace(-0.13, 0.13, len(xs)), s=15, c="white", edgecolors=INK, linewidths=.9, zorder=5)
        ax.text(max([v] + xs) + xmax * 0.025, y, "%.1f" % v, va="center", fontsize=7, color=INK, zorder=4)
    ax.set_yticks(ys); ax.set_yticklabels([f"{lab} ({grp})" for _, lab, _, _, grp in ROWS], fontsize=7.5, color=INK)
    ax.axhline(2.5, color=MUTED, lw=.7, ls="--", zorder=1)
    ax.set_xlim(0, xmax); ax.set_ylim(-0.6, len(ROWS) - 0.4)
    ax.set_xlabel(xlabel, color=INK, fontsize=8); ax.tick_params(colors=INK, labelsize=7.5)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.text(-0.30, 1.06, letter, transform=ax.transAxes, fontsize=13, fontweight="bold", color=INK, ha="right", va="bottom")
    ax.set_title(title, fontsize=8.5, color=INK, loc="left", pad=6)
    return ys
ys = panel(axb, "b", "pur", C_PUR, "Codons under purifying selection (FEL, %)", 100, "Purifying selection")
ys = panel(axc, "c", "ep", C_EPI, "Codons under episodic selection (MEME, %)", 25, "Episodic selection")
axc.text(1.03, 1.06, "BUSTED", transform=axc.transAxes, fontsize=7.5, color=MUTED, ha="left", va="bottom")
for y, (key, lab, d, stem, grp) in zip(ys, ROWS):
    p = full[key].get("busted_p", np.nan)
    s = "p < 0.001" if p < 0.001 else ("p = %.3f" % p if p < 0.1 else "p = %.2f" % p)
    axc.text(1.03, y, s, transform=axc.get_yaxis_transform(), fontsize=7.2, color=INK, va="center", ha="left")
H = [Patch(color=C_PUR, label="purifying, all sequences"), Patch(color=C_EPI, label="episodic, all sequences"),
     Line2D([], [], marker="o", ls="", mfc="white", mec=INK, label="rarefied to 54 sequences (5 replicates)")]
fig.legend(handles=H, loc="lower right", bbox_to_anchor=(0.88, 0.028), ncol=3, frameon=False, fontsize=7.5)
fig.text(0.20, 0.004, "Dashed line separates core from control clades. Clade 76 has 54 sequences and was not rarefied.\nClade 42 (core) is not shown: its synonymous sites are saturated (median third-codon p-distance 0.619).", fontsize=7, color=MUTED, ha="left", va="bottom", linespacing=1.4)
for e in ("png", "pdf"): fig.savefig(f"{OUT}.{e}", facecolor="white")
pd.DataFrame([dict(clade=lab, group=grp, **{k: v for k, v in full[key].items()}) for key, lab, d, stem, grp in ROWS]).to_csv(OUT + "_selection_summary.tsv", sep="\t", index=False)
M.to_csv(OUT + "_copies_per_species.tsv", sep="\t")
print("ok")
