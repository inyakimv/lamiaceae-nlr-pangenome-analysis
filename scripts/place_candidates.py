#!/usr/bin/env python3
"""Decide whether an unannotated locus really belongs to the clade it matched.

Input: clade_absence_classified.tsv.  The hits in class 'unannotated' are
candidates for genes the annotation missed, but matching one clade member well
is not membership: NLRs resemble each other, so a locus can sit just outside
the clade.  This asks the question properly.

For each distinct locus (overlapping hits are merged, not counted twice):

  1. cut the region out of the genome with a flank,
  2. realign the clade's proteins to it with miniprot and take the best model,
  3. translate its CDS, giving the protein the annotation would have called,
  4. blastp that protein against every NLR of all 45 species, and read off
     which clade its best hits belong to.

A locus whose top hits are nearly all of the clade it matched is a member the
annotation missed.  One whose top hits are spread over other clades is a
relative, and the blank cell stands.

Control loci (kind=control, class=annotated_same_clade) go through the very
same steps, so the verdict is read against genes known to belong.
"""
import argparse
import glob
import gzip
import os
import re
import subprocess
import sys
import tempfile
from collections import defaultdict

HOME = os.path.expanduser("~")
P = os.path.join(HOME, "project")

CODONS = {}
_b = "TCAG"
_aa = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
for i, c1 in enumerate(_b):
    for j, c2 in enumerate(_b):
        for k, c3 in enumerate(_b):
            CODONS[c1 + c2 + c3] = _aa[i * 16 + j * 4 + k]


def die(msg):
    sys.stderr.write("ERROR: %s\n" % msg)
    sys.exit(1)


def translate(dna):
    dna = dna.upper().replace("U", "T")
    return "".join(CODONS.get(dna[i:i + 3], "X") for i in range(0, len(dna) - 2, 3))


def revcomp(s):
    return s.translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))[::-1]


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


FASTA_EXT = (".fna", ".fa", ".fasta", ".fna.gz", ".fa.gz", ".fasta.gz", ".seq")


def genome_for(species, genome_dir, _c={}):
    if not _c:
        _c["f"] = []
        for root, _d, files in os.walk(genome_dir):
            for fn in files:
                if fn.startswith("agat_log") or ".annevo" in fn:
                    continue
                if fn.lower().endswith(FASTA_EXT):
                    _c["f"].append(os.path.join(root, fn))
    hits = [f for f in _c["f"] if species in os.path.basename(f)]
    if not hits:
        return None
    hits.sort(key=lambda f: (f.endswith(".gz"), len(f)))
    return hits[0]


def fetch_region(genome, seqid, start, end):
    """1-based inclusive. Reads the file once; genomes are big but this is rare."""
    want, seq, taking = seqid, [], False
    with opener(genome) as fh:
        for line in fh:
            if line.startswith(">"):
                if taking:
                    break
                taking = line[1:].split()[0] == want
                continue
            if taking:
                seq.append(line.strip())
    if not seq:
        return None
    s = "".join(seq)
    return s[max(0, start - 1):end]


def read_proteome(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def read_mapping(clade, generax_dir):
    path = os.path.join(generax_dir, clade, "mapping.txt")
    out = {}
    if not os.path.exists(path):
        die("no mapping for %s" % clade)
    for line in open(path):
        f = line.split()
        if len(f) >= 2:
            out[f[0]] = f[1]
    return out


def merge_loci(rows, slack=2000):
    """Overlapping hits of one species and contig are one locus."""
    by = defaultdict(list)
    for r in rows:
        by[(r["clade"], r["species"], r["seqid"])].append(r)
    loci = []
    for key, rs in by.items():
        rs.sort(key=lambda r: int(r["start"]))
        cur = None
        for r in rs:
            s, e = int(r["start"]), int(r["end"])
            if cur and s <= cur["end"] + slack:
                cur["end"] = max(cur["end"], e)
                cur["best"] = max(cur["best"], float(r["identity"]))
                cur["n"] += 1
            else:
                if cur:
                    loci.append(cur)
                cur = {"clade": key[0], "species": key[1], "seqid": key[2],
                       "start": s, "end": e, "best": float(r["identity"]),
                       "n": 1, "kind": r["kind"]}
        if cur:
            loci.append(cur)
    return sorted(loci, key=lambda l: (l["clade"], l["species"], l["start"]))


def miniprot_cds(region_fa, queries, miniprot, threads):
    """Best model on the cut-out region -> list of (start, end, strand)."""
    r = subprocess.run([miniprot, "-t", str(threads), "--gff", region_fa, queries],
                       capture_output=True, text=True)
    if r.returncode != 0:
        die("miniprot failed on a region:\n%s" % r.stderr[-1500:])
    best, cur = None, None
    for line in r.stdout.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        f = line.split("\t")
        if len(f) < 9:
            continue
        if f[2] == "mRNA":
            m = re.search(r"Identity=([0-9.]+)", f[8])
            cur = {"ident": float(m.group(1)) if m else 0.0,
                   "strand": f[6], "cds": []}
            if best is None or cur["ident"] > best["ident"]:
                best = cur
        elif f[2] == "CDS" and cur is not None:
            cur["cds"].append((int(f[3]), int(f[4])))
    return best


def protein_from(region_seq, model):
    if not model or not model["cds"]:
        return ""
    parts = [region_seq[s - 1:e] for s, e in sorted(model["cds"])]
    dna = "".join(parts)
    if model["strand"] == "-":
        dna = revcomp(dna)
    return translate(dna).split("*")[0] if "*" in translate(dna)[:-1] else translate(dna).rstrip("*")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--classified", default="clade_absence_classified.tsv")
    ap.add_argument("--generax", default=os.path.join(P, "16_generax"))
    ap.add_argument("--genomes", default=os.path.join(P, "00_genomes"))
    ap.add_argument("--proteomes", default=os.path.join(P, "proteomes_45"))
    ap.add_argument("--queries-dir", default="absence_queries")
    ap.add_argument("--gene-positions",
                    default=os.path.join(P, "12_pfam_full/genome_distribution/gene_positions.tsv"))
    ap.add_argument("--min-identity", type=float, default=0.55)
    ap.add_argument("--flank", type=int, default=5000)
    ap.add_argument("--top", type=int, default=20, help="blastp hits to read the verdict from")
    ap.add_argument("--controls", type=int, default=6, help="control loci put through the same steps")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--miniprot", default="miniprot")
    ap.add_argument("--out", default="clade_candidates_placed.tsv")
    ap.add_argument("--fasta-out", default="clade_candidates.faa")
    a = ap.parse_args()

    rows, head = [], None
    with open(a.classified) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if head is None:
                head = f
                continue
            rows.append(dict(zip(head, f)))

    cand = [r for r in rows if r["kind"] == "blank" and r["class"] == "unannotated"
            and float(r["identity"]) >= a.min_identity]
    ctrl = [r for r in rows if r["kind"] == "control"
            and r["class"] == "annotated_same_clade"]
    loci = merge_loci(cand)
    ctrl_loci = merge_loci(ctrl)[:a.controls]
    print("%d candidate hits above identity %.2f collapse into %d distinct loci"
          % (len(cand), a.min_identity, len(loci)))
    for l in loci:
        print("   %-22s %-9s %s:%d-%d  best id %.3f (%d hits)"
              % (l["species"], l["clade"], l["seqid"], l["start"], l["end"],
                 l["best"], l["n"]))
    print("plus %d control loci through the same steps" % len(ctrl_loci))

    # --- the NLR database: every NLR protein of the 45, labelled by clade
    clade_of = {}
    for c in ("Clade18", "Clade76", "Clade42", "Clade38"):
        for gene in read_mapping(c, a.generax):
            clade_of[gene.split("__", 1)[1] if "__" in gene else gene] = c
    nlr = set()
    if os.path.exists(a.gene_positions):
        with open(a.gene_positions) as fh:
            h = fh.readline().split()
            gi, ni = h.index("gene"), h.index("is_nlr")
            for line in fh:
                f = line.split()
                if len(f) > max(gi, ni) and f[ni] == "1":
                    nlr.add(f[gi].split("|", 1)[1] if "|" in f[gi] else f[gi])
    else:
        print("WARNING: %s not found; the database will hold only the four "
              "clades, so a locus outside them cannot be told apart"
              % a.gene_positions)
    nlr |= set(clade_of)

    tmp = tempfile.mkdtemp(prefix="place_")
    dbfa = os.path.join(tmp, "nlr_db.faa")
    nwritten = 0
    with open(dbfa, "w") as out:
        for fp in sorted(glob.glob(os.path.join(a.proteomes, "*.faa"))):
            sp = os.path.basename(fp)[:-4]
            for name, seq in read_proteome(fp).items():
                gid = name.split("|", 1)[1] if "|" in name else name
                if gid in nlr:
                    out.write(">%s|%s|%s\n%s\n"
                              % (sp, gid, clade_of.get(gid, "other"), seq))
                    nwritten += 1
    print("blast database: %d NLR proteins, %d of them in the four clades"
          % (nwritten, len(clade_of)))
    if nwritten < 1000:
        die("the database holds only %d proteins; check --gene-positions" % nwritten)
    subprocess.run(["makeblastdb", "-in", dbfa, "-dbtype", "prot", "-out",
                    os.path.join(tmp, "nlrdb")], check=True,
                   stdout=subprocess.DEVNULL)

    results, fasta = [], []
    for l in loci + ctrl_loci:
        g = genome_for(l["species"], a.genomes)
        if g is None:
            die("no genome for %s" % l["species"])
        reg = fetch_region(g, l["seqid"], max(1, l["start"] - a.flank),
                           l["end"] + a.flank)
        if not reg:
            die("could not cut %s:%d-%d out of %s"
                % (l["seqid"], l["start"], l["end"], os.path.basename(g)))
        rfa = os.path.join(tmp, "region.fa")
        with open(rfa, "w") as fh:
            fh.write(">region\n%s\n" % reg)
        q = os.path.join(a.queries_dir, l["clade"] + ".faa")
        if not os.path.exists(q):
            die("no query file at %s (run the scan in this folder first)" % q)
        model = miniprot_cds(rfa, q, a.miniprot, a.threads)
        prot = protein_from(reg, model)
        tag = "%s_%s_%s_%d" % (l["species"], l["clade"], l["seqid"], l["start"])
        if len(prot) < 150:
            results.append([tag, l["species"], l["clade"], l["kind"], l["seqid"],
                            l["start"], l["end"], "%.3f" % l["best"], len(prot),
                            "no model", "", "", ""])
            continue
        fasta.append((tag, prot))
        pf = os.path.join(tmp, "p.faa")
        with open(pf, "w") as fh:
            fh.write(">%s\n%s\n" % (tag, prot))
        bl = subprocess.run(
            ["blastp", "-query", pf, "-db", os.path.join(tmp, "nlrdb"),
             "-outfmt", "6 sseqid pident length evalue bitscore",
             "-max_target_seqs", str(a.top), "-num_threads", str(a.threads)],
            capture_output=True, text=True, check=True)
        hits = [x.split("\t") for x in bl.stdout.splitlines() if x.strip()]
        labels = [h[0].split("|")[2] for h in hits]
        own = labels.count(l["clade"])
        top_label = labels[0] if labels else ""
        top_id = hits[0][1] if hits else ""
        verdict = ("member" if labels and labels[0] == l["clade"] and own >= 0.5 * len(labels)
                   else "relative" if labels else "no hit")
        results.append([tag, l["species"], l["clade"], l["kind"], l["seqid"],
                        l["start"], l["end"], "%.3f" % l["best"], len(prot),
                        verdict, top_label, top_id,
                        "%d/%d" % (own, len(labels))])
        sys.stderr.write("\r  placed %d/%d     " % (len(results), len(loci) + len(ctrl_loci)))
    sys.stderr.write("\n")

    head = ["locus", "species", "clade", "kind", "seqid", "start", "end",
            "scan_identity", "protein_aa", "verdict", "top_hit_clade",
            "top_hit_pident", "own_clade_in_top"]
    with open(a.out, "w") as fh:
        fh.write("\t".join(head) + "\n")
        for r in results:
            fh.write("\t".join(str(x) for x in r) + "\n")
    with open(a.fasta_out, "w") as fh:
        for tag, prot in fasta:
            fh.write(">%s\n%s\n" % (tag, prot))
    print("\nwrote %s and %s" % (a.out, a.fasta_out))

    cv = [r for r in results if r[3] == "control"]
    print("controls: " + ", ".join(
        "%s=%d" % (v, sum(1 for r in cv if r[9] == v)) for v in sorted({r[9] for r in cv}))
        + "  (these are known members; anything but 'member' is the method's error rate)")
    bv = [r for r in results if r[3] == "blank"]
    print("candidates: " + ", ".join(
        "%s=%d" % (v, sum(1 for r in bv if r[9] == v)) for v in sorted({r[9] for r in bv})))
    for r in bv:
        print("   %-22s %-9s %-9s top hit %s at %s %%, own clade %s of top"
              % (r[1], r[2], r[9], r[10], r[11], r[12]))
    print("\n'member' = a gene of that clade the annotation missed: its blank "
          "cell is wrong.\n'relative' = a different NLR nearby: the blank cell "
          "stands.")


if __name__ == "__main__":
    main()
