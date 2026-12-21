#!/usr/bin/env python3
"""Total protein-coding genes per species, from the ANNEVO GFF3s.

gene_positions.tsv holds only chromosome-scale sequences, so its totals would
be biased by how much of each assembly sits in chromosomes -- exactly the thing
this covariate is meant to control.  These counts come from the whole GFF3.

Writes genes_per_species.tsv and checks every count against a sanity range,
naming any species that falls outside it instead of writing a silent outlier.
"""
import argparse
import glob
import os
import sys

HOME = os.path.expanduser("~")
P = os.path.join(HOME, "project")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gff", default=os.path.join(P, "00b_annevo_annotation_final"))
    ap.add_argument("--proteomes", default=os.path.join(P, "proteomes_45"))
    ap.add_argument("--out", default="genes_per_species.tsv")
    ap.add_argument("--min", type=int, default=10000)
    ap.add_argument("--max", type=int, default=200000)
    a = ap.parse_args()

    species = sorted(os.path.basename(f)[:-4]
                     for f in glob.glob(os.path.join(a.proteomes, "*.faa")))
    if len(species) != 45:
        sys.exit("ERROR: %s holds %d proteomes, expected 45"
                 % (a.proteomes, len(species)))

    rows, odd = [], []
    for i, sp in enumerate(species, 1):
        hits = glob.glob(os.path.join(a.gff, "*_%s_genomic.annevo.gff3" % sp)) or \
               glob.glob(os.path.join(a.gff, "*%s*.gff3" % sp))
        if len(hits) != 1:
            sys.exit("ERROR: GFF3 of %s: %d matches" % (sp, len(hits)))
        n = 0
        with open(hits[0]) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.split("\t", 4)
                if len(f) > 2 and f[2] == "gene":
                    n += 1
        rows.append((sp, n))
        if not (a.min <= n <= a.max):
            odd.append("%s: %d genes" % (sp, n))
        sys.stderr.write("\r  %d/45  %s      " % (i, sp))
    sys.stderr.write("\n")

    if odd:
        sys.stderr.write("outside the sanity range %d-%d:\n" % (a.min, a.max))
        for o in odd:
            sys.stderr.write("   " + o + "\n")
        sys.exit("ERROR: %d species with an implausible gene count; look at "
                 "their GFF3 before using these as a covariate" % len(odd))

    with open(a.out, "w") as fh:
        fh.write("species\ttotal_genes\n")
        for sp, n in rows:
            fh.write("%s\t%d\n" % (sp, n))
    ns = sorted(n for _, n in rows)
    print("wrote %s: 45 species, %d-%d genes, median %d"
          % (a.out, ns[0], ns[-1], ns[22]))


if __name__ == "__main__":
    main()
