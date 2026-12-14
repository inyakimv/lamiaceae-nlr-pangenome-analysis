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
ap.add_argument("--letters", default="ab", help="panel letters for the tree and the scatter (default ab; use bc inside a larger figure)")
ap.add_argument("--generax", default=None, help="generax_crown_ci.tsv: panel c from reconciliation (crown copies with 95%% interval) instead of Wagner")
ap.add_argument("--label-outgroup-branches", action="store_true", help="also label internal branches outside Lamiaceae (crowded)")
ap.add_argument("--stem-gained", default="Clade03,Clade37,Clade45,Clade66", help="clades gained on the Lamiaceae stem (panel c colour)")
ap.add_argument("--min-tips", type=int, default=5, help="label internal branches leading to at least this many species (all values are in _branches.tsv)")
a = ap.parse_args()
CORE = a.core.split(",")
LAM = "#0F8F7E"; OG = "#6B6B6B"; INK = "#222222"; MUTED = "#6B6B6B"; GREY = "#9E9E9E"   # paper palette A
import matplotlib.patheffects as pe
LOSS = "#C2447C"   # palette magenta for losses
HALO = [pe.withStroke(linewidth=2.6, foreground="white")]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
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
gs = fig.add_gridspec(2, 2, width_ratios=[2.6, 1], height_ratios=[1, 1.15], wspace=0.28, hspace=0.35)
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
        if c.ch and (g or l) and (hot or (nleaf(c) >= a.min_tips and (a.label_outgroup_branches or set(leaves(c)) <= set(ing)))):
            kw = dict(fontsize=7, ha="right", zorder=6, bbox=dict(boxstyle="square,pad=0.06", fc="white", ec="none"), fontweight="bold" if hot else "normal")
            if g: axb.text(xs[c] - 0.12, ys[c] - 0.10, f"+{g}", va="bottom", color=LAM if hot else INK, **kw)
            if l: axb.text(xs[c] - 0.12, ys[c] + 0.10, f"−{l}", va="top", color=LOSS, **kw)
        draw(c)
draw(T)
n_low = 0
def draw_support(n, parent=None):            # nodes with local PP < 0.95: open grey circle
    global n_low
    for c in n.ch:
        draw_support(c, n)
    if n.ch and parent is not None:
        v = sup.get(frozenset(leaves(n)))
        if v is not None and v < 0.95:
            axb.plot(xs[n], ys[n], marker="o", ms=3.6, mfc="white", mec=MUTED, mew=0.9, zorder=5); n_low += 1
draw_support(T)
xname = D + 0.25
og_rows = [ys[n] for n in order if n.name not in ing]
lam_rows = [ys[n] for n in order if n.name in ing]
name_txt = [axb.text(xname, ys[n], n.name.replace("_x_", " × ").replace("_", " "), fontsize=7, va="center",
                     style="italic", color=INK) for n in order]
axb.set_ylim(len(order) - 0.4, -2.0)
xcol = xname + 12.0
for _ in range(4):                            # columns start 1.2 units after the widest name, whatever the font
    xbr = xcol + 3.6
    axb.set_xlim(-0.3, xbr + 2.4)
    fig.canvas.draw()
    inv = axb.transData.inverted()
    right = max(inv.transform(t.get_window_extent().get_points())[1, 0] for t in name_txt)
    xcol = right + 2.0
xbr = xcol + 3.6
axb.set_xlim(-0.3, xbr + 2.4)
if og_rows:
    axb.fill_between([xname - 0.15, xcol + 2.9], min(og_rows) - 0.5, max(og_rows) + 0.5, color="#EDEDED", lw=0, zorder=0)
for n in order:
    g, l, _ = br.get(n.name, (0, 0, ""))
    axb.text(xcol, ys[n], f"+{g}" if g else "·", fontsize=7, va="center", ha="right", color=INK)
    axb.text(xcol + 2.7, ys[n], f"−{l}" if l else "·", fontsize=7, va="center", ha="right", color=LOSS if l else INK)
for rows, lab, col in ((og_rows, "outgroups", MUTED), (lam_rows, f"Lamiaceae ({len(ing_in_tree)})", LAM)):
    if rows:
        y0, y1 = min(rows) - 0.35, max(rows) + 0.35
        axb.plot([xbr, xbr + 0.35, xbr + 0.35, xbr], [y0, y0, y1, y1], color=col, lw=1.0, clip_on=False)
        axb.text(xbr + 0.75, (y0 + y1) / 2, lab, rotation=270, fontsize=8, va="center", ha="left", color=col,
                 fontweight="bold" if col == LAM else "normal")
axb.text(xcol, -1.3, "gained", fontsize=7, ha="right", color=MUTED); axb.text(xcol + 2.7, -1.3, "lost", fontsize=7, ha="right", color=LOSS)
axb.axis("off")
axb.set_title("Clade gains (+) and losses (−) on the species tree (Dollo)", pad=2)
L1, L2 = a.letters[0], a.letters[1]
axb.text(-0.3, -3.0, L1, fontsize=10, fontweight="bold", va="bottom")

# panel c
if a.generax:
    import csv
    G = {r["family"]: r for r in csv.DictReader(open(a.generax), delimiter="\t")}
    now = {}
    for cl, row in M.items():                      # Clade18_RNL/_TNL/_other summed back to Clade18
        b = cl.split("_")[0]; now[b] = now.get(b, 0) + np.mean([row[s_] for s_ in ing])
    SG = a.stem_gained.split(",")
    keep = [f for f in G if float(G[f]["crown_ml"]) > 0]
    dropped = [f for f in G if f not in keep]
    MAG = "#C2447C"; labs_c = []; placed_c = [(np.log10(float(G[f]["crown_ml"])), np.log10(max(now.get(f, 0), 1e-3))) for f in keep]
    for f in keep:
        x, lo, hi, y = float(G[f]["crown_ml"]), float(G[f]["crown_lo95"]), float(G[f]["crown_hi95"]), now.get(f, 0)
        same = [g for g in keep if g != f and float(G[g]["crown_ml"]) == x and abs(np.log10(max(now.get(g, 0), 1e-3)) - np.log10(max(y, 1e-3))) < 0.06]
        if same:                                             # nudge overlapping markers apart (x is an integer count; shift is display only)
            x = x * (0.94 if f < same[0] else 1.06); lo = lo * x / float(G[f]["crown_ml"]); hi = hi * x / float(G[f]["crown_ml"])
        core_ = f in CORE
        axc.errorbar(x, y, xerr=[[x - lo], [hi - x]], fmt="o" if core_ else "D", ms=6 if core_ else 5,
                     color=LAM if core_ else MAG, mec="white", mew=0.6, elinewidth=1.0, capsize=0, zorder=3)
        labs_c.append((f, x, y, core_))

    # labels in columns: points with x < 3 get a column just right of x = 1-2, the rest a column at x ~ 11;
    # within a column labels keep the points' vertical order and are spread to >= 0.11 log10 units apart
    cols = {}
    for f, x, y, core_ in labs_c:
        cols.setdefault("left" if x < 3 else "right", []).append([f, x, y, core_, np.log10(max(y, 1e-3))])
    for side, items in cols.items():
        items.sort(key=lambda t: -t[4])
        for k in range(1, len(items)):                       # push down until 0.11 apart
            items[k][4] = min(items[k][4], items[k - 1][4] - 0.11)
        lx = 10 ** (np.log10(max(t[1] for t in items)) + 0.12) if side == "left" else 11.5
        for f, x, y, core_, ly in items:
            colr = LAM if core_ else MAG
            axc.annotate(f.replace("Clade", "C"), (x, y), xytext=(lx, 10 ** ly), textcoords="data", fontsize=7,
                         color=colr, va="center", ha="left", path_effects=HALO, zorder=5,
                         arrowprops=dict(arrowstyle="-", color=colr, lw=0.5, alpha=0.8, shrinkA=1, shrinkB=3))
    lim = (0.08, 30)
    axc.plot(lim, lim, color=MUTED, lw=0.8, ls="--", zorder=1)
    xe = 18                                                 # right end of the x axis (xlim below) = top end of the visible line
    axc.text(xe * 1.06, xe, "1:1", fontsize=7, color=MUTED, ha="left", va="center", clip_on=False)
    axc.set_xscale("log"); axc.set_yscale("log"); axc.set_xlim(0.7, 18); axc.set_ylim(*lim)
    fmt = matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}")
    axc.xaxis.set_major_formatter(fmt); axc.yaxis.set_major_formatter(fmt)
    axc.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    axc.set_xticks([1, 2, 5, 10])
    axc.set_xlabel("Copies at the Lamiaceae ancestor\n(GeneRax reconciliation, 95% interval)")
    axc.set_ylabel("Mean copies per present-day genome")
    axc.set_title("Core clades shrank or stayed single-copy;\nClade 3 expanded after its gain", pad=4)
    from matplotlib.lines import Line2D
    axc.legend(handles=[Line2D([], [], marker="o", ls="", color=LAM, mec="white", label="core clades"),
                        Line2D([], [], marker="D", ls="", color=MAG, mec="white", label="gained on the Lamiaceae stem")],
               loc="upper center", bbox_to_anchor=(0.5, -0.30), ncol=1, frameon=False, handletextpad=0.3)
    axc.text(-0.22, 1.06, L2, transform=axc.transAxes, fontsize=10, fontweight="bold", va="bottom")
    note = (f"Panel {L2}: ancestral copies from the maximum-likelihood reconciliation (UndatedDL), bars 95% interval over 100 sampled "
            f"reconciliations on the ML gene tree; present-day copies averaged over the {len(ing)} Lamiaceae genomes. "
            f"Not shown (0 ancestral copies, lost on the stem): {', '.join(dropped) or 'none'}. Both axes log scale; dashed line, equal copy number. "
            f"Panel {L1}: Dollo parsimony; gains above each branch, losses (magenta) below; internal branches labelled when they lead to >= {a.min_tips} Lamiaceae species (values for all branches in the gain/loss table); "
            f"open circles, ASTRAL local posterior probability < 0.95." + (" " + a.title_note if a.title_note else ""))
    summary = "panel c (GeneRax): " + "; ".join(f"{f} {G[f]['crown_ml']}->{now.get(f, 0):.2f}" for f in keep)
else:
    xs_c = np.array([p[1] for p in pts], float); ys_c = np.array([p[2] for p in pts], float)
    rng = np.random.default_rng(1); jit = rng.uniform(-0.18, 0.18, len(xs_c))
    core_mask = np.array([p[0].split("_")[0] in CORE for p in pts])
    axc.scatter(xs_c[~core_mask] + jit[~core_mask], ys_c[~core_mask], s=12, color=GREY, edgecolor="none", alpha=0.85, label="other clades", zorder=2)
    axc.scatter(xs_c[core_mask] + jit[core_mask], ys_c[core_mask], s=26, color=LAM, edgecolor="white", linewidth=0.5, label="core clades", zorder=3)
    def pretty(cl):
        base, _, sub = cl.partition("_")
        return base.replace("Clade", "C") + (f" ({sub})" if sub else "")
    core_pts = sorted([(p, j) for p, j, c in zip(pts, jit, core_mask) if c], key=lambda t: -t[0][2])
    placed = []                                   # (x, log10 y) of labels already placed
    for (cl, x, y), j in core_pts:                # label beside its point; nudged down (with a leader) only if it would collide
        lx, ly = x + j + 0.55, y
        while any(abs(lx - px) < 3.0 and abs(np.log10(ly) - py) < 0.14 for px, py in placed):
            ly = ly / 10 ** 0.14
        placed.append((lx, np.log10(ly)))
        moved = abs(np.log10(ly) - np.log10(y)) > 1e-9
        axc.annotate(pretty(cl), (x + j, y), xytext=(lx, ly), textcoords="data", fontsize=7, color=LAM, va="center", ha="left", path_effects=HALO, zorder=5,
                     arrowprops=dict(arrowstyle="-", color=LAM, lw=0.5, shrinkA=0, shrinkB=2.5) if moved else None)
    top = max(ys_c.max(), xs_c.max(), 1) * 1.5
    gx = np.linspace(0.5, max(xs_c.max(), 1) + 0.5, 50)
    axc.plot(gx, gx, color=MUTED, lw=0.8, ls="--", zorder=1)
    axc.text(gx[-1], gx[-1] * 1.12, "1:1", fontsize=7, color=MUTED, ha="right", va="bottom")
    axc.set_yscale("log"); axc.set_ylim(min(ys_c.min(), 0.5) * 0.7, top)
    axc.set_xlim(-0.6, xs_c.max() + 2.2)
    axc.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
    axc.set_xlabel("Copies at the Lamiaceae ancestor\n(Wagner parsimony)")
    axc.set_ylabel("Mean copies per present-day species")
    axc.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    axc.set_title(f"{n_above} of {len(pts)} clades have more copies today\nthan in the Lamiaceae ancestor", pad=4)
    axc.legend(loc="upper center", bbox_to_anchor=(0.5, -0.30), ncol=2, frameon=False, handletextpad=0.3, columnspacing=1.2)
    axc.text(-0.22, 1.06, L2, transform=axc.transAxes, fontsize=10, fontweight="bold", va="bottom")

    note = (f"n = {len(pts)} clades present in Lamiaceae (Clade18 split into RNL and TNL) ({n_new} absent from the Lamiaceae ancestor, at 0). "
            f"Dashed line: same copy number (curved because only y is on a log scale). Points jittered along x. Ancestral copies: {sum(xs_c):.0f} in total. Panel {L1}: gains above each branch, losses (magenta) below; internal branches labelled when they lead to >= {a.min_tips} species; all branch values are in the gain/loss table. Open circles: species-tree nodes with ASTRAL local posterior probability < 0.95."
            + (" " + a.title_note if a.title_note else ""))
    summary = f"panel c: {len(pts)} clades, {n_above} above the 1:1 line, {n_new} at 0 in the ancestor; ancestral total {sum(xs_c):.0f}"
fig.savefig(a.out)
open(a.out.rsplit(".", 1)[0] + "_caption.txt", "w").write(note + "\n")
print(summary); print("caption note written to", a.out.rsplit(".", 1)[0] + "_caption.txt")
print("ok")
