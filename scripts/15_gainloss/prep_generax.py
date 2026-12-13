#!/usr/bin/env python3
"""Prepare GeneRax input for selected NB-ARC clades: Lamiaceae + outgroup NB-ARC domains per clade,
hmmalign to the NB-ARC HMM (match columns only), drop short domains, IQ-TREE starting trees,
gene->species mapping, a families file and a rooted species tree with labelled internal nodes.

Usage (run inside generax_env, which has iqtree2; hmmalign from /usr/bin):
  prep_generax.py OUTDIR --clades Clade18 Clade38 ... [--threads 4]
Defaults point to the project paths on Salvia; override with the options below.
"""
import argparse, collections, os, re, subprocess, sys

P = os.path.expanduser("~/project")
ap = argparse.ArgumentParser()
ap.add_argument("out")
ap.add_argument("--clades", nargs="+", required=True)
ap.add_argument("--lam-g2c", default=f"{P}/12_pfam_full/results_astral/gene_to_clade.tsv")
ap.add_argument("--og-assign", default=f"{P}/12_pfam_full_outgroups/placement/og_assignments.tsv")
ap.add_argument("--og-min-support", type=float, default=0.5)
ap.add_argument("--lam-faa", default=f"{P}/12_pfam_full/nbarc_proteins.faa")
ap.add_argument("--og-faa", default=f"{P}/12_pfam_full_outgroups/nbarc_proteins.faa")
ap.add_argument("--lam-domtbl", default=f"{P}/12_pfam_full/pfamA_vs_nbarc.domtbl")
ap.add_argument("--og-domtbl", default=f"{P}/12_pfam_full_outgroups/pfamA_vs_nbarc.domtbl")
ap.add_argument("--hmm", default=f"{P}/11_nbarc_family_tree/nbarc_only.hmm")
ap.add_argument("--species-tree", default=f"{P}/03c_species_tree_busco51/species_tree_busco51_pro.nwk")
ap.add_argument("--min-cov", type=float, default=0.70, help="min fraction of HMM match columns covered (as for EPA-ng)")
ap.add_argument("--threads", type=int, default=4)
ap.add_argument("--iqtree", default=None, help="IQ-TREE binary (default: first of iqtree3, iqtree2, iqtree on PATH)")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
import shutil
a.iqtree = a.iqtree or next((b for b in ("iqtree3", "iqtree2", "iqtree") if shutil.which(b)), None)
if not a.iqtree or not shutil.which("hmmalign"): sys.exit("need IQ-TREE and hmmalign on PATH")

def safe(x): return re.sub(r"[^A-Za-z0-9_.-]", "__", x)

def read_fasta(path, keep):
    seqs, name = {}, None
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].split()[0]; name = name if name in keep else None
                if name: seqs[name] = []
            elif name: seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}

def nbarc_env(domtbl, prots):
    """best-scoring NB-ARC domain (PF00931) per protein: (env_from, env_to), 1-based inclusive."""
    best = {}
    for line in open(domtbl):
        if line.startswith("#"): continue
        f = line.split()
        if len(f) < 21: continue
        if f[0] in prots: prot, hmm, acc = f[0], f[3], f[4]
        elif f[3] in prots: prot, hmm, acc = f[3], f[0], f[1]
        else: continue
        if not (hmm.upper().replace("_", "-") == "NB-ARC" or acc.startswith("PF00931")): continue
        sc = float(f[13])
        if prot not in best or sc > best[prot][0]: best[prot] = (sc, int(f[19]), int(f[20]))
    return {p: (s, e) for p, (_, s, e) in best.items()}

# species tree tips
tips = set(re.findall(r"[(,]\s*([A-Za-z][A-Za-z0-9_.]*)\s*:", open(a.species_tree).read()))
want = set(a.clades)

members = collections.defaultdict(list)          # clade -> [(gene, species, source)]
with open(a.lam_g2c) as f:
    next(f)
    for line in f:
        g, sp, cl = line.rstrip("\n").split("\t")[:3]
        if cl in want and sp in tips: members[cl].append((g, sp, "lam"))
with open(a.og_assign) as f:
    h = f.readline().rstrip("\n").split("\t"); ix = {k: i for i, k in enumerate(h)}
    for line in f:
        r = line.rstrip("\n").split("\t")
        cl, sp = r[ix["clade"]], r[ix["species"]]
        if cl in want and sp in tips and r[ix["clade_support"]] not in ("", "NA") and float(r[ix["clade_support"]]) >= a.og_min_support:
            members[cl].append((r[ix["query"]], sp, "og"))

need = {"lam": {g for v in members.values() for g, _, s in v if s == "lam"},
        "og": {g for v in members.values() for g, _, s in v if s == "og"}}
seq = {**read_fasta(a.lam_faa, need["lam"]), **read_fasta(a.og_faa, need["og"])}
env = {**nbarc_env(a.lam_domtbl, need["lam"]), **nbarc_env(a.og_domtbl, need["og"])}

fam_lines, report = ["[FAMILIES]"], []
for cl in a.clades:
    d = os.path.join(a.out, cl); os.makedirs(d, exist_ok=True)
    raw, mapping, miss = os.path.join(d, "nbarc_raw.faa"), {}, 0
    with open(raw, "w") as fo:
        for g, sp, src in members.get(cl, []):
            if g not in seq or g not in env: miss += 1; continue
            s, e = env[g]
            fo.write(f">{safe(g)}\n{seq[g][s-1:e]}\n"); mapping[safe(g)] = sp
    if len(mapping) < 4:
        report.append(f"{cl}: only {len(mapping)} sequences, skipped"); continue
    sto = subprocess.run(["hmmalign", "--trim", "--outformat", "afa", a.hmm, raw], capture_output=True, text=True, check=True).stdout
    aln, name = {}, None
    for line in sto.splitlines():
        if line.startswith(">"): name = line[1:].split()[0]; aln[name] = []
        elif name: aln[name].append(line.strip())
    aln = {k: "".join(c for c in "".join(v) if not (c.islower() or c == ".")) for k, v in aln.items()}
    L = max(len(v) for v in aln.values())
    keep = {k: v for k, v in aln.items() if sum(c != "-" for c in v) / L >= a.min_cov}
    afa = os.path.join(d, "nbarc_aln.fasta")
    with open(afa, "w") as fo:
        for k, v in keep.items(): fo.write(f">{k}\n{v}\n")
    with open(os.path.join(d, "mapping.txt"), "w") as fo:
        for k in keep: fo.write(f"{k} {mapping[k]}\n")
    lam_ids = {safe(g) for g, _, src in members[cl] if src == "lam"}
    n_lam = sum(1 for k in keep if k in lam_ids)
    pre = os.path.join(d, "start")
    subprocess.run([a.iqtree, "-s", afa, "-m", "LG+G4", "-T", str(a.threads), "--prefix", pre, "-redo", "-quiet"], check=True)
    fam_lines += [f"- {cl}", f"starting_gene_tree = {os.path.abspath(pre + '.treefile')}",
                  f"alignment = {os.path.abspath(afa)}", f"mapping = {os.path.abspath(os.path.join(d, 'mapping.txt'))}",
                  "subst_model = LG+G4"]
    report.append(f"{cl}: {len(keep)} domains kept ({n_lam} Lamiaceae, {len(keep)-n_lam} outgroup), "
                  f"{len(aln)-len(keep)} dropped as < {a.min_cov:.0%} of {L} columns, {miss} without sequence/domain")
open(os.path.join(a.out, "families.txt"), "w").write("\n".join(fam_lines) + "\n")
print("\n".join(report))
print(f"families file: {os.path.join(a.out, 'families.txt')}")
