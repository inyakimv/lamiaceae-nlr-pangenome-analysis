#!/usr/bin/env python3
"""
Build the stratified sample of NLR proteins for structure-based LRR annotation
(ESMFold + Xu et al. 2024 winding-number method), and crop each protein to the
region after the NB-ARC domain.

Population: every protein with an NB-ARC hit (nbarc_proteins.faa).
Strata: NB-ARC tree clade (gene_to_clade.tsv); proteins not placed in the tree
form one extra stratum, "unplaced". Core clades are taken in full; the rest of
the budget (--n) is split across the other strata in proportion to their size,
with at least --min-per-stratum proteins each (or all, if fewer). Random draws
use --seed.

Crop: from PAD residues before the end of the last NB-ARC envelope
(hmmsearch --domtblout, i-Evalue <= 1e-5) to the C-terminus. If the crop would
exceed --max-len (ESMFold limit on a 16 GB T4), the start is moved
C-terminally just enough to fit and the protein is flagged. Crops shorter
than --min-len are not folded (flagged "short_cterm": little or no room for
an LRR) but stay in the table.

Outputs:
  OUT.faa        cropped sequences to fold
  OUT_table.tsv  protein, species, stratum, core, pfam_LRR_domains, complete_like,
                 full_length, nbarc_end, crop_start, offset, crop_length, fold, note
  OUT_strata.tsv stratum size and number sampled

Usage:
  python3 make_lrr_sample.py nbarc_proteins.faa protein_architecture.tsv gene_to_clade.tsv \
      nbarc_proteins.domtbl OUT [--n 3000] [--core Clade18,Clade38,Clade42,Clade76] \
      [--min-per-stratum 10] [--pad 100] [--max-len 790] [--min-len 150] [--seed 1]
"""
import argparse, random

def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf).replace("*", "")
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line)
    if name:
        seqs[name] = "".join(buf).replace("*", "")
    return seqs

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fasta"); ap.add_argument("arch"); ap.add_argument("clades")
    ap.add_argument("domtbl"); ap.add_argument("out")
    ap.add_argument("--n", type=int, default=3000)
    ap.add_argument("--core", default="Clade18,Clade38,Clade42,Clade76")
    ap.add_argument("--min-per-stratum", type=int, default=10)
    ap.add_argument("--pad", type=int, default=100)
    ap.add_argument("--max-len", type=int, default=790)
    ap.add_argument("--min-len", type=int, default=150)
    ap.add_argument("--max-ievalue", type=float, default=1e-5)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    core = set(a.core.split(","))

    seqs = read_fasta(a.fasta)
    arch = {}
    with open(a.arch) as fh:
        hdr = next(fh).rstrip("\n").split("\t"); ix = {h: i for i, h in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            arch[f[0]] = (f[ix["species"]], f[ix["n_LRR_domains"]], f[ix["complete_like"]])
    clade = {}
    with open(a.clades) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t"); clade[f[0]] = f[2]
    nb_end = {}
    with open(a.domtbl) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split()
            if float(f[12]) <= a.max_ievalue:
                nb_end[f[0]] = max(nb_end.get(f[0], 0), int(f[20]))

    # population: proteins with sequence and an NB-ARC envelope
    pop = [p for p in seqs if p in nb_end]
    strata = {}
    for p in pop:
        strata.setdefault(clade.get(p, "unplaced"), []).append(p)

    chosen = set()
    for s, members in strata.items():
        if s in core:
            chosen.update(members)
    budget = max(0, a.n - len(chosen))
    others = {s: m for s, m in strata.items() if s not in core}
    total = sum(len(m) for m in others.values())
    alloc = {}
    for s, m in others.items():
        alloc[s] = min(len(m), max(a.min_per_stratum, round(budget * len(m) / total)))
    # trim proportional overshoot from the largest strata
    over = sum(alloc.values()) - budget
    for s in sorted(alloc, key=lambda s: -alloc[s]):
        if over <= 0:
            break
        cut = min(over, alloc[s] - min(len(others[s]), a.min_per_stratum))
        alloc[s] -= cut; over -= cut
    for s, m in others.items():
        chosen.update(rng.sample(sorted(m), alloc[s]))

    n_fold = 0
    with open(a.out + ".faa", "w") as ff, open(a.out + "_table.tsv", "w") as ft:
        ft.write("protein\tspecies\tstratum\tcore\tpfam_LRR_domains\tcomplete_like\tfull_length\tnbarc_end\t"
                 "crop_start\toffset\tcrop_length\tfold\tnote\n")
        for p in sorted(chosen):
            s = seqs[p]; L = len(s); e = nb_end[p]
            start = max(1, e - a.pad); note = "ok"
            if L - start + 1 > a.max_len:
                start = L - a.max_len + 1
                note = "pad_reduced" if start <= e else "start_after_nbarc_end"
            crop = s[start - 1:]
            fold = len(crop) >= a.min_len
            if not fold:
                note = "short_cterm"
            sp, nlrr, cl = arch.get(p, (p.split("|")[0], "NA", "NA"))
            st = clade.get(p, "unplaced")
            ft.write(f"{p}\t{sp}\t{st}\t{'yes' if st in core else 'no'}\t{nlrr}\t{cl}\t{L}\t{e}\t"
                     f"{start}\t{start - 1}\t{len(crop)}\t{'yes' if fold else 'no'}\t{note}\n")
            if fold:
                ff.write(f">{p}\n{crop}\n"); n_fold += 1
    with open(a.out + "_strata.tsv", "w") as fs:
        fs.write("stratum\tcore\tsize\tsampled\n")
        for s in sorted(strata, key=lambda s: -len(strata[s])):
            k = len([p for p in strata[s] if p in chosen])
            fs.write(f"{s}\t{'yes' if s in core else 'no'}\t{len(strata[s])}\t{k}\n")

    lens = sorted(len(seqs[p]) - (max(1, nb_end[p] - a.pad) - 1) for p in chosen)
    print(f"population {len(pop)} NB-ARC proteins in {len(strata)} strata "
          f"({len(seqs) - len(pop)} without an NB-ARC envelope at i-E <= {a.max_ievalue:g} excluded)")
    print(f"core clades: {sum(len(strata.get(c, [])) for c in core)} proteins (all taken); sampled total {len(chosen)}; to fold {n_fold}")
    print(f"uncapped crop length median {lens[len(lens)//2]}; crops capped at {a.max_len}: "
          f"{sum(l > a.max_len for l in lens)}")

if __name__ == "__main__":
    main()
