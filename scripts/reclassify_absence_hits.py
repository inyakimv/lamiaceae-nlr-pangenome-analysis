#!/usr/bin/env python3
"""Re-sort the miniprot hits of clade_absence_scan.py against the annotation.

The scan's own classification compared GeneRax gene ids (which carry a
transcript suffix, '...-g1438.t1') with the ID of 'gene' features in the ANNEVO
GFF3 ('...-g1438'), so nothing ever matched and every hit on a real gene was
filed as annotated_nonnlr.  The alignments themselves are fine, so this reads
them back from the TSV and classifies them again.  No realignment.

It does not assume which way the ids join.  It tries several, measures each on
the control species -- where the gene is known to be there, so a hit MUST land
on it -- and uses the one that works, printing the score of every scheme.  If
none reaches the floor it says so and writes nothing, because a classification
that cannot recover a gene known to be present cannot be trusted to call a gene
absent.
"""
import argparse
import glob
import os
import re
import sys
from collections import defaultdict

HOME = os.path.expanduser("~")
P = os.path.join(HOME, "project")
PRETTY = {"Clade18": "ADR1 (Clade 18)", "Clade76": "Clade 76",
          "Clade42": "Clade 42", "Clade38": "Clade 38"}


def die(msg):
    sys.stderr.write("ERROR: %s\n" % msg)
    sys.exit(1)


# --- candidate ways of joining a GeneRax gene id to a GFF3 feature id --------
SCHEMES = {
    "as written": lambda s: s,
    "drop .tN": lambda s: re.sub(r"\.t\d+$", "", s),
    "drop .tN and gene- prefix": lambda s: re.sub(r"^gene[-:]", "",
                                                  re.sub(r"\.t\d+$", "", s)),
    "last field after |": lambda s: s.rsplit("|", 1)[-1],
}


def read_hits(path):
    rows, head = [], None
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if head is None:
                head = f
                continue
            rows.append(dict(zip(head, f)))
    if not rows:
        die("%s has no hits" % path)
    for r in rows:
        r["start"], r["end"] = int(r["start"]), int(r["end"])
    return rows


def read_mapping(clade, generax_dir):
    path = os.path.join(generax_dir, clade, "mapping.txt")
    if not os.path.exists(path):
        die("no mapping for %s at %s" % (clade, path))
    out = {}
    for line in open(path):
        f = line.split()
        if len(f) >= 2:
            gene = f[0]
            out[gene.split("__", 1)[1] if "__" in gene else gene] = f[1]
    return out


def gff_for(species, gff_dir):
    for pat in ("*_%s_genomic.annevo.gff3" % species, "*%s*.gff3" % species):
        hits = glob.glob(os.path.join(gff_dir, pat))
        if len(hits) == 1:
            return hits[0]
        if len(hits) > 1:
            die("GFF3 of %s is ambiguous (%d matches)" % (species, len(hits)))
    return None


def read_features(gff):
    """seqid -> [(start, end, [ids])], from gene and mRNA features together."""
    byloc = defaultdict(list)
    with open(gff) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("gene", "mRNA"):
                continue
            ids = re.findall(r"(?:^|;)(?:ID|Parent)=([^;]+)", f[8])
            flat = []
            for i in ids:
                flat.extend(i.split(","))
            byloc[f[0]].append((int(f[3]), int(f[4]), flat))
    for k in byloc:
        byloc[k].sort()
    return byloc


def overlapping_ids(hit, feats):
    out = []
    for s, e, ids in feats.get(hit["seqid"], []):
        if s <= hit["end"] and e >= hit["start"]:
            out.extend(ids)
    return out


def score_scheme(fn, controls, feats_by_sp, clade_genes):
    """Per control species-clade pair, did ANY hit land on its own clade member?

    Counting hits one by one cannot reach 100 %: eight query proteins per genome
    produce many hits, and most land on paralogous NLRs rather than on the one
    gene of the clade.  The question the control asks is whether the pipeline
    finds the gene that is known to be there at all, so the unit is the pair.
    """
    pairs = {}
    for r in controls:
        key = (r["clade"], r["species"])
        ids = {fn(i) for i in overlapping_ids(r, feats_by_sp[r["species"]])}
        pairs[key] = pairs.get(key, False) or bool(ids & clade_genes[r["clade"]][fn])
    return sum(1 for v in pairs.values() if v), len(pairs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hits", default="clade_absence_hits.tsv")
    ap.add_argument("--generax", default=os.path.join(P, "16_generax"))
    ap.add_argument("--gff", default=os.path.join(P, "00b_annevo_annotation_final"))
    ap.add_argument("--gene-positions",
                    default=os.path.join(P, "12_pfam_full/genome_distribution/gene_positions.tsv"),
                    help="used only to tell an annotated NLR from an annotated non-NLR")
    ap.add_argument("--out", default="clade_absence_classified.tsv")
    ap.add_argument("--min-control", type=float, default=0.80,
                    help="share of control hits that must land on their own clade")
    a = ap.parse_args()

    rows = read_hits(a.hits)
    clades = sorted({r["clade"] for r in rows})
    species = sorted({r["species"] for r in rows})
    print("read %d hits: %d species, clades %s"
          % (len(rows), len(species), ", ".join(clades)))

    feats_by_sp = {}
    for s in species:
        g = gff_for(s, a.gff)
        if g is None:
            die("no GFF3 for %s under %s" % (s, a.gff))
        feats_by_sp[s] = read_features(g)
    nfeat = sum(len(v) for f in feats_by_sp.values() for v in f.values())
    print("read %d gene/mRNA features over those genomes" % nfeat)

    raw_clade_genes = {c: set(read_mapping(c, a.generax)) for c in clades}
    clade_genes = {c: {fn: {fn(g) for g in raw_clade_genes[c]}
                       for fn in SCHEMES.values()} for c in clades}

    controls = [r for r in rows if r["kind"] == "control"]
    if not controls:
        die("the hit table has no control rows; rerun the scan with --controls")

    npairs = len({(r["clade"], r["species"]) for r in controls})
    print("\nhow each way of joining the ids does on the %d control "
          "species-clade pairs (%d hits):" % (npairs, len(controls)))
    best, best_name, best_share = None, None, -1.0
    for name, fn in SCHEMES.items():
        ok, n = score_scheme(fn, controls, feats_by_sp, clade_genes)
        share = ok / n if n else 0.0
        print("   %-28s %3d/%3d  (%.0f %%)" % (name, ok, n, 100 * share))
        if share > best_share:
            best, best_name, best_share = fn, name, share

    if best_share < a.min_control:
        sys.stderr.write(
            "\nno scheme recovers the controls (best %s at %.0f %%, floor %.0f %%).\n"
            "A pipeline that cannot find a gene known to be there cannot say a\n"
            "gene is absent, so nothing is written. Look at a control hit by hand:\n"
            % (best_name, 100 * best_share, 100 * a.min_control))
        r = controls[0]
        ids = overlapping_ids(r, feats_by_sp[r["species"]])
        sys.stderr.write("   hit: %s %s:%d-%d (query %s)\n"
                         % (r["species"], r["seqid"], r["start"], r["end"], r["query"]))
        sys.stderr.write("   ids of the features it overlaps: %s\n"
                         % (", ".join(ids[:6]) if ids else "none - the hit is in "
                            "unannotated sequence, so check the GFF3 is the right one"))
        sys.stderr.write("   ids expected for %s: %s\n"
                         % (r["clade"], ", ".join(sorted(raw_clade_genes[r["clade"]])[:4])))
        sys.exit(1)
    print("using %r (%.0f %% of controls recovered)" % (best_name, 100 * best_share))

    # --- the NLR set, to tell an annotated NLR from an annotated non-NLR
    nlr = set()
    if os.path.exists(a.gene_positions):
        with open(a.gene_positions) as fh:
            head = fh.readline().split()
            gi, ni = head.index("gene"), head.index("is_nlr")
            for line in fh:
                f = line.split()
                if len(f) > max(gi, ni) and f[ni] == "1":
                    g = f[gi]
                    nlr.add(best(g.split("|", 1)[1] if "|" in g else g))
        print("NLR set: %d genes from %s" % (len(nlr), os.path.basename(a.gene_positions)))
    else:
        print("WARNING: %s not found; every annotated hit outside the four clades "
              "will be called annotated_nonnlr" % a.gene_positions)
    for c in clades:
        nlr |= clade_genes[c][best]

    allclade = {}
    for c in clades:
        for g in clade_genes[c][best]:
            allclade[g] = c

    counts = defaultdict(lambda: defaultdict(int))
    out = []
    for r in rows:
        ids = [best(i) for i in overlapping_ids(r, feats_by_sp[r["species"]])]
        own = [i for i in ids if allclade.get(i) == r["clade"]]
        other = [i for i in ids if i in allclade and allclade[i] != r["clade"]]
        nlrs = [i for i in ids if i in nlr]
        if own:
            cls, gid = "annotated_same_clade", own[0]
        elif other:
            cls, gid = "annotated_other_clade", other[0]
        elif nlrs:
            cls, gid = "annotated_other_nlr", nlrs[0]
        elif ids:
            cls, gid = "annotated_nonnlr", ids[0]
        else:
            cls, gid = "unannotated", ""
        r["class"], r["gene"] = cls, gid
        counts[r["kind"]][cls] += 1
        out.append(r)

    head = ["clade", "clade_label", "species", "kind", "seqid", "start", "end",
            "strand", "query", "identity", "aligned_aa", "class", "gene"]
    with open(a.out, "w") as fh:
        fh.write("\t".join(head) + "\n")
        for r in out:
            fh.write("\t".join(str(r.get(h, "")) for h in head) + "\n")
    print("\nwrote %s" % a.out)
    for kind in sorted(counts):
        print("%s: %s" % (kind, ", ".join("%s=%d" % kv
                                          for kv in sorted(counts[kind].items()))))

    bestper = {}
    for r in out:
        if r["kind"] == "control" and r["class"] == "annotated_same_clade":
            k = (r["clade"], r["species"])
            bestper[k] = max(bestper.get(k, 0.0), float(r["identity"]))
    ctrl_id = sorted(bestper.values())
    if ctrl_id:
        print("controls, best identity on the real clade member, one per species: "
              "min %.3f, median %.3f, "
              "max %.3f (n = %d)"
              % (ctrl_id[0], ctrl_id[len(ctrl_id) // 2], ctrl_id[-1], len(ctrl_id)))
        floor = ctrl_id[0]
        strong = [r for r in out if r["kind"] == "blank"
                  and r["class"] == "unannotated" and float(r["identity"]) >= floor]
        print("\nblanks in unannotated sequence at or above the weakest control "
              "(%.3f): %d" % (floor, len(strong)))
        for r in sorted(strong, key=lambda r: -float(r["identity"]))[:15]:
            print("   %-22s %-16s %s:%s-%s  id %s  %s aa"
                  % (r["species"], PRETTY.get(r["clade"], r["clade"]), r["seqid"],
                     r["start"], r["end"], r["identity"], r["aligned_aa"]))
        print("\nThose are the only ones that threaten the core: each is a locus "
              "ANNEVO annotated nothing in, matching the clade as well as a known "
              "member does. Place them on the NB-ARC tree before calling any of "
              "them a member.")


if __name__ == "__main__":
    main()
