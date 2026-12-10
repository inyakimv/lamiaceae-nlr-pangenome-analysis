#!/usr/bin/env python3
"""
Figure: integrated domains (IDs) in Lamiaceae NLRs.
  a  most frequent non-TE integrated domains (proteins, stacked by ID position; species count at bar end)
  b  fraction of NB-ARC genes carrying an ID per NB-ARC family-tree clade (core clades highlighted)
  c  conserved ID fusions (same ID in the same N0 HOG in >=2 species) x species, ordered by the species tree;
     dark = species has the fusion, light = species present in the HOG without the ID

Inputs come from classify_nlr_domains.py, id_conservation.py and id_clades.py.
Usage: python3 nlr_id_figure.py RESULTS_DIR SPECIES_TREE.nwk N0.tsv OUT_PREFIX [--top 15] [--min-clade 20]
"""
import argparse, collections, csv, os, re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

ap = argparse.ArgumentParser()
ap.add_argument("res"); ap.add_argument("tree"); ap.add_argument("n0"); ap.add_argument("out")
ap.add_argument("--top", type=int, default=15); ap.add_argument("--min-clade", type=int, default=20)
ap.add_argument("--core", default="18,38,42,76"); ap.add_argument("--reverse", action="store_true")
a = ap.parse_args()
CORE = {int(x) for x in a.core.split(",")}
POS_COL = {"N-terminal": "#4890C8", "internal": "#9E9E9E", "C-terminal": "#C2447C"}

def tsv(fn):
    with open(os.path.join(a.res, fn)) as f: return list(csv.DictReader(f, delimiter="\t"))
def norm_sp(x):
    x = os.path.basename(x)
    x = re.sub(r"^GC[AF]_\d+\.\d+_", "", x)
    return re.sub(r"(_genomic)?(\.annevo)?(\.(faa|fa|fasta|pep))?$", "", x)
def label(sp): return sp.replace("_x_", " × ").replace("_", " ")
def clade_num(c):
    m = re.search(r"(\d+)", c); return int(m.group(1)) if m else None

ids = [r for r in tsv("id_nlrs.tsv") if r["type"] == "ID"]

# ---- species order from the species tree
leaves = [norm_sp(x) for x in re.findall(r"[(,]\s*([^():,;\s]+)", open(a.tree).read())]
known = {r["species"] for r in ids}
order = []
for lf in leaves:
    hit = lf if lf in known else next((s for s in known if s in lf or lf in s), lf)
    if hit not in order: order.append(hit)

# ---- panel a data
# one count per protein and domain (repeated hits of the same domain, e.g. Arm repeats, count once);
# position = the most frequent position of that domain in the protein
pp = collections.defaultdict(collections.Counter); dom_sp = collections.defaultdict(set)
for r in ids:
    pp[(r["domain"], r["protein"])][r["position"]] += 1; dom_sp[r["domain"]].add(r["species"])
dom_pos = collections.defaultdict(collections.Counter)
for (d, p), c in pp.items(): dom_pos[d][c.most_common(1)[0][0]] += 1
top = sorted(dom_pos, key=lambda d: (-sum(dom_pos[d].values()), -len(dom_sp[d]), d))[:a.top]

# ---- panel b data
clades = [r for r in tsv("id_by_clade.tsv") if r["clade"] != "not_in_tree" and int(r["nbarc_genes_in_clade"]) >= a.min_clade]
clades.sort(key=lambda r: -float(r["fraction"]))

# ---- panel c data
fus = [r for r in tsv("id_fusions_by_hog.tsv") if int(r["n_species_with_ID"]) >= 2 and r["HOG"] != "unassigned"]
fus.sort(key=lambda r: (-int(r["n_species_with_ID"]), r["domain"]))
has_id = collections.defaultdict(set)
for r in ids: has_id[(r["HOG"], r["domain"])].add(r["species"])
want = {r["HOG"] for r in fus}; in_hog = collections.defaultdict(set)
with open(a.n0) as f:
    f.readline()
    for line in f:
        c = line.rstrip("\n").split("\t")
        if c[0] in want:
            for cell in c[3:]:
                for g in cell.split(","):
                    g = g.strip()
                    if "|" in g: in_hog[c[0]].add(norm_sp(g.split("|")[0]))
for s in {s for v in in_hog.values() for s in v} | {s for v in has_id.values() for s in v}:
    if s not in order: order.append(s)

if a.reverse: order = order[::-1]
# ---- draw
fig = plt.figure(figsize=(11, 9))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05], width_ratios=[1, 1], hspace=0.35, wspace=0.55)
ax = fig.add_subplot(gs[0, 0])
y = range(len(top))[::-1]
for yy, d in zip(y, top):
    left = 0
    for pos in ("N-terminal", "internal", "C-terminal"):
        n = dom_pos[d][pos]
        if n: ax.barh(yy, n, left=left, color=POS_COL[pos], height=0.7); left += n
    ax.text(left + 0.5, yy, f"{len(dom_sp[d])} spp.", va="center", fontsize=7)
ax.set_yticks(list(y)); ax.set_yticklabels(top, fontsize=8)
ax.set_xlabel("NLR proteins with the integrated domain"); ax.spines[["top", "right"]].set_visible(False)
ax.set_xlim(0, max(sum(dom_pos[d].values()) for d in top) * 1.25)
ax.legend(handles=[Patch(color=v, label=k) for k, v in POS_COL.items()], frameon=False, fontsize=7, loc="lower left", bbox_to_anchor=(1.02, 0.0), title="ID position", title_fontsize=7)
ax.set_title("a", loc="left", fontweight="bold", x=-0.45)

ax = fig.add_subplot(gs[0, 1])
y = range(len(clades))[::-1]
cols = ["#0F8F7E" if clade_num(r["clade"]) in CORE else "#BFBFBF" for r in clades]
ax.barh(list(y), [float(r["fraction"]) * 100 for r in clades], color=cols, height=0.7)
for yy, r in zip(y, clades):
    ax.text(float(r["fraction"]) * 100 + 0.4, yy, f"{r['genes_with_ID']}/{r['nbarc_genes_in_clade']}", va="center", fontsize=7)
ax.set_yticks(list(y)); ax.set_yticklabels([f"Clade {clade_num(r['clade']):02d}" if clade_num(r["clade"]) is not None else r["clade"] for r in clades], fontsize=8)
ax.set_xlabel("NB-ARC genes carrying an ID (%)"); ax.spines[["top", "right"]].set_visible(False)
ax.set_xlim(0, max(float(r["fraction"]) for r in clades) * 100 * 1.3)
ax.legend(handles=[Patch(color="#0F8F7E", label="core clade"), Patch(color="#BFBFBF", label="other clade")], frameon=False, fontsize=7, loc="lower right")
ax.set_title("b", loc="left", fontweight="bold", x=-0.3)

ax = fig.add_subplot(gs[1, :])
for i, r in enumerate(fus):
    k = (r["HOG"], r["domain"])
    for j, s in enumerate(order):
        if s in has_id[k]: c = "#C2447C"
        elif s in in_hog[r["HOG"]]: c = "#F2D4E1"
        else: continue
        ax.add_patch(plt.Rectangle((j, i), 0.9, 0.85, color=c, lw=0))
ax.set_xlim(0, len(order)); ax.set_ylim(len(fus), 0)
ax.set_xticks([j + 0.45 for j in range(len(order))]); ax.set_xticklabels([label(s) for s in order], rotation=90, fontsize=7, fontstyle="italic")
ax.set_yticks([i + 0.42 for i in range(len(fus))])
ax.set_yticklabels([f"{r['domain']} ({r['HOG'].replace('N0.', '')})  {r['n_species_with_ID']}/{r['n_species_in_HOG']}" for r in fus], fontsize=7.5)
ax.tick_params(length=0); ax.spines[:].set_visible(False)
ax.legend(handles=[Patch(color="#C2447C", label="fusion present"), Patch(color="#F2D4E1", label="ortholog in HOG, no ID")],
          frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(1.0, 1.0))
ax.set_title("c", loc="left", fontweight="bold", x=-0.3)

fig.savefig(a.out + ".png", dpi=300, bbox_inches="tight"); fig.savefig(a.out + ".pdf", bbox_inches="tight")
print(f"{len(ids)} non-TE ID rows; {len(top)} domains in a; {len(clades)} clades in b (>= {a.min_clade} genes); {len(fus)} conserved fusions in c; {len(order)} species")
missing = [s for s in known if s not in leaves]
if missing: print("WARNING species not matched to tree leaves (appended at the end):", ", ".join(missing))
