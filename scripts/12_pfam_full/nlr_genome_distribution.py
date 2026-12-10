#!/usr/bin/env python3
"""Genome-wide position of NB-ARC genes along chromosomes vs all annotated genes.
d = min(start, L - end) / L (0 = chromosome end, 0.5 = middle), sequences >= MIN_LEN only.
Usage: python3 nlr_genome_distribution.py FAI_DIR GFF_DIR RESULTS_DIR SPECIES_LIST OUT_DIR [--min-len 5000000]"""
import argparse, csv, glob, os, re
import numpy as np
from scipy.stats import mannwhitneyu, fisher_exact
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ap = argparse.ArgumentParser(); ap.add_argument("fai_dir"); ap.add_argument("gff_dir"); ap.add_argument("res"); ap.add_argument("species"); ap.add_argument("out")
ap.add_argument("--min-len", type=int, default=5_000_000); a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
species = [l.strip() for l in open(a.species) if l.strip()]
def sp_of(fn, suffix): return re.sub(suffix + "$", "", re.sub(r"^GC[AF]_\d+\.\d+_", "", os.path.basename(fn)))
fai = {sp_of(f, r"_genomic\.fna\.fai"): f for f in glob.glob(os.path.join(a.fai_dir, "*_genomic.fna.fai"))}
gff = {sp_of(f, r"_genomic\.annevo\.gff3"): f for f in glob.glob(os.path.join(a.gff_dir, "*_genomic.annevo.gff3"))}
nbarc = {r["protein"] for r in csv.DictReader(open(os.path.join(a.res, "protein_architecture.tsv")), delimiter="\t") if r["has_NBARC"] == "1"}
rows, per_sp = [], []
for sp in species:
    if sp not in fai or sp not in gff: print(f"skip {sp}: fai={sp in fai} gff={sp in gff}"); continue
    L = {}
    for line in open(fai[sp]): f = line.split("\t"); L[f[0]] = int(f[1])
    big = {s for s, l in L.items() if l >= a.min_len}; frac_big = sum(L[s] for s in big) / sum(L.values()) if L else 0
    d_all, d_nlr = [], []
    for line in open(gff[sp]):
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "mRNA" or f[0] not in big: continue
        tid = re.search(r"ID=([^;]+)", f[8]).group(1); s, e = int(f[3]), int(f[4]); l = L[f[0]]
        d = min(s, l - e) / l; isn = f"{sp}|{tid}" in nbarc
        rows.append([sp, f"{sp}|{tid}", f[0], s, e, f[6], l, f"{d:.5f}", int(isn)]); d_all.append(d)
        if isn: d_nlr.append(d)
    if len(d_nlr) < 10: print(f"skip {sp}: only {len(d_nlr)} NLRs on sequences >= {a.min_len} bp"); continue
    d_all, d_nlr = np.array(d_all), np.array(d_nlr)
    p = mannwhitneyu(d_nlr, d_all, alternative="less").pvalue; t_n, t_a = (d_nlr < 0.1).mean(), (d_all < 0.1).mean()
    per_sp.append([sp, len(big), f"{frac_big:.3f}", len(d_all), len(d_nlr), f"{np.median(d_all):.3f}", f"{np.median(d_nlr):.3f}", f"{t_a:.3f}", f"{t_n:.3f}", f"{(t_n / t_a if t_a else float('nan')):.2f}", f"{p:.2e}"])
with open(os.path.join(a.out, "gene_positions.tsv"), "w") as o:
    o.write("species\tgene\tseq\tstart\tend\tstrand\tseq_len\trel_dist_end\tis_nlr\n")
    for r in rows: o.write("\t".join(map(str, r)) + "\n")
hdr = ["species","n_chrom_scale_seqs","fraction_assembly_in_them","genes","nlrs","median_d_genes","median_d_nlrs","frac_genes_terminal10","frac_nlrs_terminal10","terminal_enrichment","mannwhitney_p_nlrs_closer_to_ends"]
with open(os.path.join(a.out, "telomere_by_species.tsv"), "w") as o:
    o.write("\t".join(hdr) + "\n")
    for r in per_sp: o.write("\t".join(map(str, r)) + "\n")
# Benjamini-Hochberg q-values for the per-species Mann-Whitney tests
_p = [float(r[10]) for r in per_sp]; _o = sorted(range(len(_p)), key=lambda i: _p[i]); _q = [0.0] * len(_p); _prev = 1.0
for _rank, _i in reversed(list(enumerate(_o, 1))):
    _prev = min(_prev, _p[_i] * len(_p) / _rank); _q[_i] = _prev
for r, q in zip(per_sp, _q): r.append(f"{q:.2e}")
hdr.append("bh_q")
with open(os.path.join(a.out, "telomere_by_species.tsv"), "w") as o:
    o.write("\t".join(hdr) + "\n")
    for r in per_sp: o.write("\t".join(map(str, r)) + "\n")
used = {r[0] for r in per_sp}
dA = np.array([float(r[7]) for r in rows if r[0] in used]); dN = np.array([float(r[7]) for r in rows if r[0] in used and r[8] == 1])
OR, pf = fisher_exact([[(dN < 0.1).sum(), (dN >= 0.1).sum()], [(dA < 0.1).sum(), (dA >= 0.1).sum()]])
enr = np.array([float(r[9]) for r in per_sp]); sig = sum(1 for r in per_sp if float(r[11]) < 0.05 and float(r[9]) > 1)
print(f"species analysed: {len(per_sp)} of {len(species)}")
print(f"pooled: NLRs in terminal 10 %: {(dN < 0.1).mean():.3f}  vs all genes: {(dA < 0.1).mean():.3f}  (odds ratio {OR:.2f}, Fisher p = {pf:.1e})")
print(f"median relative distance to end: NLRs {np.median(dN):.3f}, all genes {np.median(dA):.3f}")
print(f"per-species terminal enrichment: median {np.median(enr):.2f} (range {enr.min():.2f}-{enr.max():.2f}); species with NLRs significantly closer to ends (BH q < 0.05): {sig} of {len(per_sp)}")
plt.rcParams.update({"font.size": 9, "font.family": "sans-serif"})
fig, ax = plt.subplots(1, 2, figsize=(10, 7), gridspec_kw={"width_ratios": [1.1, 1]}); bins = np.linspace(0, 0.5, 26)
ax[0].hist(dA, bins=bins, density=True, histtype="stepfilled", color="#bfbfbf", label=f"All genes (n = {len(dA):,})")
ax[0].hist(dN, bins=bins, density=True, histtype="step", lw=2, color="#C2447C", label=f"NLR genes (n = {len(dN):,})")
ax[0].set_xlabel("Relative distance to the nearest chromosome end"); ax[0].set_ylabel("Density")
ax[0].set_xticks([0, 0.1, 0.2, 0.3, 0.4, 0.5]); ax[0].set_xticklabels(["0\n(end)", "0.1", "0.2", "0.3", "0.4", "0.5\n(middle)"])
ax[0].axvline(0.1, color="k", lw=0.8, ls=":"); ax[0].legend(frameon=False, fontsize=8); ax[0].set_title("a", loc="left", fontweight="bold")
order = sorted(per_sp, key=lambda r: float(r[9])); y = np.arange(len(order))
ax[1].barh(y, [float(r[9]) for r in order], color=["#C2447C" if float(r[11]) < 0.05 else "#9E9E9E" for r in order], height=0.75)
ax[1].axvline(1, color="k", lw=0.8, ls="--"); ax[1].set_yticks(y); ax[1].set_yticklabels([r[0].replace("_x_", " × ").replace("_", " ") for r in order], fontsize=7, fontstyle="italic"); ax[1].set_ylim(-0.7, len(order) - 0.3)
ax[1].set_xlabel("NLR enrichment in the terminal 10 % of arms\n(NLR fraction / all-gene fraction)"); ax[1].set_title("b", loc="left", fontweight="bold")
from matplotlib.patches import Patch
ax[1].legend(handles=[Patch(color="#C2447C", label="NLRs closer to ends (BH q < 0.05)"), Patch(color="#9E9E9E", label="not significant")], frameon=False, fontsize=7, loc="lower right")
for s in ("top", "right"): ax[0].spines[s].set_visible(False); ax[1].spines[s].set_visible(False)
fig.tight_layout()
for ext in ("png", "pdf"): fig.savefig(os.path.join(a.out, f"nlr_vs_genes_position.{ext}"), dpi=300, bbox_inches="tight")
