#!/usr/bin/env python3
"""
Panels b and c of the outgroup figure, from the output of wagner_gainloss.py.

b  Species tree (rooted, cladogram) with NB-ARC clade gains and losses (Dollo
   parsimony) on every branch: internal branches labelled on the branch, terminal
   branches in a column right of the species names. The Lamiaceae stem branch is
   highlighted; ASTRAL local posterior probabilities below 0.95 are printed at
   their nodes (taken from SUPPORT_TREE by matching leaf sets).
c  For every clade present in Lamiaceae: copies at the Lamiaceae ancestor
   (Wagner parsimony) against mean copies per present-day Lamiaceae species,
   with the 1:1 line; the title states how many clades lie above it.

Usage:
  python3 fig_gainloss_panels.py GAINLOSS_PREFIX CLADE_MATRIX.tsv INGROUP.txt SUPPORT_TREE.nwk OUT.png
         [--core Clade18,Clade38,Clade42,Clade76] [--title-note TEXT]
GAINLOSS_PREFIX: prefix given to wagner_gainloss.py (reads _rooted.nwk, _branches.tsv, _ancestral.tsv).
"""
import argparse, re, csv
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("prefix"); ap.add_argument("matrix"); ap.add_argument("ingroup"); ap.add_argument("support"); ap.add_argument("out")
ap.add_argument("--core", default="Clade18,Clade38,Clade42,Clade76")
ap.add_argument("--title-note", default="")
a = ap.parse_args()
CORE = a.core.split(",")
LAM = "#0F8F7E"; OG = "#6B6B6B"; INK = "#222222"; MUTED = "#6B6B6B"; GREY = "#9E9E9E"   # paper palette A
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "savefig.dpi": 400, "savefig.bbox": "tight", "axes.titlelocation": "left"})

# ---------- trees ----------
class Nd:
    def __init__(s): s.ch, s.name, s.label = [], None, None
def parse(t):
    t = t.strip().rstrip(";"); i = 0
    def node():
        nonlocal i
        n = Nd()
        if t[i] == "(":
            i += 1
            while True:
                n.ch.append(node())
                if t[i] == ",": i += 1; continue
                i += 1; break
        if i < len(t) and t[i] == "'":
            j = t.index("'", i + 1); lab = t[i + 1:j]; i = j + 1
        else:
            m = re.compile(r"[^:,();\[]*").match(t, i); lab = m.group(0); i = m.end()
        if i < len(t) and t[i] == "[":
            j = t.index("]", i); lab = lab or t[i:j + 1]; i = j + 1
        if n.ch: n.label = lab
        else: n.name = lab
        if i < len(t) and t[i] == ":":
            i = re.compile(r":[^,();\[]*").match(t, i).end()
        if i < len(t) and t[i] == "[":
            j = t.index("]", i); n.label = n.label or t[i:j + 1]; i = j + 1
        return n
    return node()
def leaves(n): return [n.name] if not n.ch else [x for c in n.ch for x in leaves(c)]
def support_value(lab):
    if not lab: return None
    m = re.search(r"pp1=([0-9.eE-]+)", lab)
    if m: return float(m.group(1))
    m = re.match(r"\s*([0-9]*\.?[0-9]+)", lab)
    return float(m.group(1)) if m else None

T = parse(open(a.prefix + "_rooted.nwk").read())
S = parse(open(a.support).read())
ALL = frozenset(leaves(T))
sup = {}
def collect(n):
    if n.ch:
        L = frozenset(leaves(n)) & ALL
        v = support_value(n.label)
        if v is not None and 1 < len(L) < len(ALL) - 1:
            sup[L] = v; sup[ALL - L] = v
        for c in n.ch: collect(c)
collect(S)

br = {}
with open(a.prefix + "_branches.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        br[r["node"]] = (int(r["clades_gained"]), int(r["clades_lost"]), r["note"])
ing = [l.strip() for l in open(a.ingroup) if l.strip()]
ing_in_tree = [s for s in ing if s in ALL]

# ladderize and lay out
def nleaf(n): return 1 if not n.ch else sum(nleaf(c) for c in n.ch)
def ladder(n):
    for c in n.ch: ladder(c)
    n.ch.sort(key=nleaf)
ladder(T)
depth = {}
def dmax(n): return 0 if not n.ch else 1 + max(dmax(c) for c in n.ch)
D = dmax(T)
xs, ys, order = {}, {}, []
def lay(n, d):
    if not n.ch:
        xs[n] = D; ys[n] = len(order); order.append(n); return
    for c in n.ch: lay(c, d + 1)
    xs[n] = d; ys[n] = np.mean([ys[c] for c in n.ch])
lay(T, 0)
nid = lambda n: n.name if not n.ch else n.label

# ---------- panel c data ----------
with open(a.matrix) as fh:
    hdr = next(fh).rstrip("\n").split("\t")[1:]
    M = {f[0]: dict(zip(hdr, map(int, f[1:]))) for f in (l.rstrip("\n").split("\t") for l in fh)}
stem_id = next((k for k, v in br.items() if v[2] == "ingroup_stem"), None)
with open(a.prefix + "_ancestral.tsv") as fh:
    ahdr = next(fh).rstrip("\n").split("\t")[1:]
    ANC = {f[0]: dict(zip(ahdr, map(int, f[1:]))) for f in (l.rstrip("\n").split("\t") for l in fh)}
pts = []
for cl, row in M.items():
    now = np.mean([row[s] for s in ing])
    if now == 0: continue
    pts.append((cl, ANC[cl][stem_id], now))
n_above = sum(1 for _, x, y in pts if y > x); n_new = sum(1 for _, x, y in pts if x == 0)

# ---------- figure ----------
fig = plt.figure(figsize=(7.2, 8.4))
gs = fig.add_gridspec(2, 2, width_ratios=[2.3, 1], height_ratios=[1, 1.15], wspace=0.28, hspace=0.35)
axb = fig.add_subplot(gs[:, 0]); axc = fig.add_subplot(gs[0, 1])

# panel b
stem_node = next((n for n in xs if nid(n) == stem_id), None)
def draw(n):
    for c in n.ch:
        hot = c is stem_node
        col = LAM if hot else "#555555"; lw = 2.2 if hot else 0.8
        axb.plot([xs[n], xs[n]], [ys[n], ys[c]], color="#555555", lw=0.8, solid_capstyle="butt")
        axb.plot([xs[n], xs[c]], [ys[c], ys[c]], color=col, lw=lw, solid_capstyle="butt")
        g, l, _ = br.get(nid(c), (0, 0, ""))
        if c.ch and (g or l):
            txt = " ".join(t for t in (f"+{g}" if g else "", f"−{l}" if l else "") if t)
            axb.text((xs[n] + xs[c]) / 2, ys[c] - 0.18, txt, fontsize=7, ha="center", va="bottom",
                     color=LAM if hot else INK, fontweight="bold" if hot else "normal", zorder=4,
                     bbox=dict(boxstyle="square,pad=0.02", fc="white", ec="none"))
        draw(c)
draw(T)
def draw_support(n, parent=None):            # support of clade n: below the branch leading to n
    for c in n.ch:
        draw_support(c, n)
    if n.ch and parent is not None:
        v = sup.get(frozenset(leaves(n)))
        if v is not None and v < 0.95:
            axb.text((xs[parent] + xs[n]) / 2, ys[n] + 0.16, f"{v:.2f}", fontsize=7, ha="center", va="top", color=MUTED, zorder=4,
                     bbox=dict(boxstyle="square,pad=0.02", fc="white", ec="none"))
draw_support(T)
xname = D + 0.25; xcol = D + 13.0
for n in order:
    nm = n.name.replace("_x_", " × ").replace("_", " ")
    axb.text(xname, ys[n], nm, fontsize=7, va="center", style="italic", color=INK if n.name in ing else OG)
    g, l, _ = br.get(n.name, (0, 0, ""))
    axb.text(xcol, ys[n], f"+{g}" if g else "·", fontsize=7, va="center", ha="right", color=INK)
    axb.text(xcol + 2.4, ys[n], f"−{l}" if l else "·", fontsize=7, va="center", ha="right", color=INK)
axb.text(xcol, -1.3, "gained", fontsize=7, ha="right", color=MUTED); axb.text(xcol + 2.4, -1.3, "lost", fontsize=7, ha="right", color=MUTED)
axb.set_xlim(-0.3, xcol + 2.7); axb.set_ylim(len(order) - 0.4, -2.0); axb.axis("off")
axb.set_title("Clade gains (+) and losses (−) on the species tree (Dollo)", pad=2)
axb.text(-0.3, -3.0, "b", fontsize=10, fontweight="bold", va="bottom")

# panel c
xs_c = np.array([p[1] for p in pts], float); ys_c = np.array([p[2] for p in pts], float)
rng = np.random.default_rng(1); jit = rng.uniform(-0.18, 0.18, len(xs_c))
core_mask = np.array([p[0].split("_")[0] in CORE for p in pts])
axc.scatter(xs_c[~core_mask] + jit[~core_mask], ys_c[~core_mask], s=12, color=GREY, edgecolor="none", alpha=0.85, label="other clades", zorder=2)
axc.scatter(xs_c[core_mask] + jit[core_mask], ys_c[core_mask], s=26, color=LAM, edgecolor="white", linewidth=0.5, label="core clades", zorder=3)
for (cl, x, y), j, c in zip(pts, jit, core_mask):
    if c:
        axc.annotate(cl.replace("Clade", "C"), (x + j, y), xytext=(4, 3), textcoords="offset points", fontsize=7, color=LAM)
top = max(ys_c.max(), xs_c.max(), 1) * 1.5
gx = np.linspace(0.5, max(xs_c.max(), 1) + 0.5, 50)
axc.plot(gx, gx, color=MUTED, lw=0.8, ls="--", zorder=1)
axc.text(gx[-1], gx[-1] * 1.12, "1:1", fontsize=7, color=MUTED, ha="right", va="bottom")
axc.set_yscale("log"); axc.set_ylim(min(ys_c.min(), 0.5) * 0.7, top)
axc.set_xlim(-0.6, xs_c.max() + 0.8)
axc.set_xlabel("Copies at the Lamiaceae ancestor\n(Wagner parsimony)")
axc.set_ylabel("Mean copies per present-day species")
axc.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
axc.set_title(f"{n_above} of {len(pts)} clades have more copies today\nthan in the Lamiaceae ancestor", pad=4)
axc.legend(loc="lower right", frameon=False, handletextpad=0.3)
axc.text(-0.22, 1.06, "c", transform=axc.transAxes, fontsize=10, fontweight="bold", va="bottom")

note = (f"n = {len(pts)} clades present in Lamiaceae ({n_new} absent from the Lamiaceae ancestor, at 0). "
        f"Dashed line: same copy number (curved because only y is on a log scale). Points jittered along x. Ancestral copies: {sum(xs_c):.0f} in total."
        + (" " + a.title_note if a.title_note else ""))
fig.text(0.70, 0.40, note, fontsize=7, color=MUTED, va="top", wrap=True)
fig.savefig(a.out)
print(f"panel c: {len(pts)} clades, {n_above} above the 1:1 line, {n_new} at 0 in the ancestor; ancestral total {sum(xs_c):.0f}")
print("ok")
