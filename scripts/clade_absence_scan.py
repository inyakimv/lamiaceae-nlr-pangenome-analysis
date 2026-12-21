#!/usr/bin/env python3
"""Ask whether a clade missing from a species' annotation is really absent.

A blank cell in the clade-by-species matrix means ANNEVO annotated no member of
that clade in that genome.  That is not the same as the gene not being there.
This script aligns the clade's full-length proteins to the genome with miniprot
and sorts every hit into one of three classes:

  annotated_other   the hit sits on a gene ANNEVO did annotate, and that gene
                    belongs to a different clade -> the absence is real
  annotated_nonnlr  the hit sits on an annotated gene outside the NLR set
                    -> the absence is real
  unannotated       the hit sits in sequence ANNEVO annotated nothing in
                    -> a candidate the annotation missed; these, and only
                       these, need placing before anything is claimed

Species that DO carry the clade are scanned too, as positive controls: they
calibrate the identity and coverage a true member reaches in this pipeline, so
the cutoff is read off the data instead of guessed.

Run with --dry-run first: it resolves every path, rebuilds the per-clade
species counts and checks them against the published ones, writes the query
files, and stops before any alignment.  If a count disagrees it names the clade
and exits non-zero without scanning, because a scan built on the wrong
membership would answer the wrong question.
"""
import argparse
import os
import re
import subprocess
import sys
from collections import defaultdict

HOME = os.path.expanduser("~")
P = os.path.join(HOME, "project")

# the counts the figure prints; the scan refuses to run if it cannot rebuild them
EXPECT = {"Clade18": 45, "Clade76": 44, "Clade42": 42, "Clade38": 36}
PRETTY = {"Clade18": "ADR1 (Clade 18)", "Clade76": "Clade 76",
          "Clade42": "Clade 42", "Clade38": "Clade 38"}


def die(msg):
    sys.stderr.write("ERROR: %s\n" % msg)
    sys.exit(1)


EXCLUDED = "Paraleonurus"          # dropped from the analysis upstream


def species_from_proteomes(proteomes_dir, raw_members):
    """The 45 species = the files in proteomes_45/.

    The GeneRax mappings also carry the 6 outgroups (51 in all) and
    Paraleonurus, and species_list.txt holds assembly names that do not join
    the mappings.  proteomes_45/ is the set the paper analyses, so it is the
    universe here; everything else in the mappings is reported and dropped.
    """
    import glob
    sp = sorted(os.path.basename(f)[:-4]
                for f in glob.glob(os.path.join(proteomes_dir, "*.faa")))
    if not sp:
        die("no proteomes found in %s" % proteomes_dir)
    if len(sp) != 45:
        die("%s holds %d proteomes, expected 45 (first few: %s)"
            % (proteomes_dir, len(sp), ", ".join(sp[:4])))
    inmap = set()
    for m in raw_members.values():
        inmap |= set(m.values())
    extra = sorted(inmap - set(sp))
    if extra:
        print("dropped %d species in the mappings but not in proteomes_45 "
              "(outgroups and excluded): %s"
              % (len(extra), ", ".join(extra)))
    short = sorted(set(sp) - inmap)
    if short:
        print("note: %d of the 45 appear in no clade mapping: %s"
              % (len(short), ", ".join(short)))
    return sp


def read_mapping(clade, generax_dir):
    """gene -> species, from GeneRax's mapping.txt (gene ids use '__')."""
    path = os.path.join(generax_dir, clade, "mapping.txt")
    if not os.path.exists(path):
        die("no mapping for %s at %s" % (clade, path))
    out = {}
    for line in open(path):
        f = line.split()
        if len(f) >= 2:
            out[f[0]] = f[1]
    if not out:
        die("%s is empty" % path)
    return out


def find_one(patterns, what):
    import glob
    for pat in patterns:
        hits = [h for h in glob.glob(pat) if "agat_log" not in os.path.basename(h)]
        if len(hits) == 1:
            return hits[0]
        if len(hits) > 1:
            die("%s is ambiguous: %s matched %d files (%s ...)"
                % (what, pat, len(hits), ", ".join(sorted(hits)[:3])))
    return None


FASTA_EXT = (".fna", ".fa", ".fasta", ".fna.gz", ".fa.gz", ".fasta.gz", ".seq")


def genome_for(species, genome_dir, _cache={}):
    """Any fasta under genome_dir whose name carries the species."""
    if not _cache:
        for root, _dirs, files in os.walk(genome_dir):
            for fn in files:
                if fn.startswith("agat_log") or ".annevo" in fn:
                    continue
                if fn.lower().endswith(FASTA_EXT):
                    _cache.setdefault("_files", []).append(os.path.join(root, fn))
        _cache.setdefault("_files", [])
    hits = [f for f in _cache["_files"] if species in os.path.basename(f)]
    if len(hits) == 1:
        return hits[0]
    if len(hits) > 1:
        hits.sort(key=lambda f: (f.endswith(".gz"), len(f)))
        return hits[0]
    return None


def show_genome_dir(genome_dir):
    """Print what is actually there, so a miss needs no second round."""
    try:
        entries = sorted(os.listdir(genome_dir))
    except OSError as e:
        sys.stderr.write("cannot list %s: %s\n" % (genome_dir, e))
        return
    sys.stderr.write("%s holds %d entries; the first 12 are:\n"
                     % (genome_dir, len(entries)))
    for e in entries[:12]:
        full = os.path.join(genome_dir, e)
        sys.stderr.write("   %s%s\n" % (e, "/" if os.path.isdir(full) else ""))
    exts = {}
    for root, _d, files in os.walk(genome_dir):
        for fn in files:
            exts[os.path.splitext(fn)[1]] = exts.get(os.path.splitext(fn)[1], 0) + 1
    sys.stderr.write("extensions below it: %s\n"
                     % ", ".join("%s x%d" % (k or "(none)", v)
                                 for k, v in sorted(exts.items(), key=lambda kv: -kv[1])[:8]))


def gff_for(species, gff_dir):
    return find_one([os.path.join(gff_dir, "*_%s_genomic.annevo.gff3" % species),
                     os.path.join(gff_dir, "*%s*.gff3" % species)],
                    "GFF3 of %s" % species)


def read_proteome(path):
    """header 'Species|ID' or plain ID -> sequence"""
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                if "|" in name:
                    name = name.split("|", 1)[1]
                buf = []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def pick_queries(members, proteomes_dir, n):
    """Up to n clade members, spread over genera, longest first within a genus."""
    by_genus = defaultdict(list)
    cache = {}
    for gene, species in members.items():
        pp = os.path.join(proteomes_dir, species + ".faa")
        if species not in cache:
            if not os.path.exists(pp):
                die("no proteome for %s at %s" % (species, pp))
            cache[species] = read_proteome(pp)
        gid = gene.split("__", 1)[1] if "__" in gene else gene
        seq = cache[species].get(gid)
        if seq:
            by_genus[species.split("_")[0]].append((len(seq), gene, seq))
    if not by_genus:
        die("no clade member could be found in the proteomes")
    for g in by_genus:
        by_genus[g].sort(reverse=True)
    picked, genera = [], sorted(by_genus, key=lambda g: -by_genus[g][0][0])
    i = 0
    while len(picked) < n and any(by_genus[g] for g in genera):
        g = genera[i % len(genera)]
        if by_genus[g]:
            picked.append(by_genus[g].pop(0))
        i += 1
    return picked


def read_genes(gff):
    """seqid -> sorted [(start, end, gene_id)] from gene features."""
    out = defaultdict(list)
    with open(gff) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            m = re.search(r"ID=([^;]+)", f[8])
            out[f[0]].append((int(f[3]), int(f[4]), m.group(1) if m else "?"))
    for k in out:
        out[k].sort()
    return out


def run_miniprot(genome, queries, threads, miniprot):
    cmd = [miniprot, "-t", str(threads), "--gff", genome, queries]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        die("miniprot failed on %s:\n%s" % (genome, r.stderr[-2000:]))
    return r.stdout


def parse_miniprot(gff_text):
    """mRNA lines -> hits with identity and query coverage."""
    hits = []
    for line in gff_text.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        f = line.split("\t")
        if len(f) < 9 or f[2] != "mRNA":
            continue
        at = f[8]
        ident = re.search(r"Identity=([0-9.]+)", at)
        tgt = re.search(r"Target=(\S+)\s+(\d+)\s+(\d+)", at)
        if not (ident and tgt):
            continue
        qs, qe = int(tgt.group(2)), int(tgt.group(3))
        hits.append({"seqid": f[0], "start": int(f[3]), "end": int(f[4]),
                     "strand": f[6], "query": tgt.group(1),
                     "identity": float(ident.group(1)),
                     "qstart": qs, "qend": qe, "aa": qe - qs + 1})
    return hits


def classify(hit, genes, clade_genes, nlr_genes):
    ov = [g for g in genes.get(hit["seqid"], [])
          if g[0] <= hit["end"] and g[1] >= hit["start"]]
    if not ov:
        return "unannotated", ""
    ids = [g[2] for g in ov]
    for gid in ids:
        if gid in clade_genes:
            return "annotated_same_clade", gid       # control species: expected
    for gid in ids:
        if gid in nlr_genes:
            return "annotated_other_nlr", gid
    return "annotated_nonnlr", ids[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--generax", default=os.path.join(P, "16_generax"))
    ap.add_argument("--genomes", default=os.path.join(P, "00_genomes"))
    ap.add_argument("--gff", default=os.path.join(P, "00b_annevo_annotation_final"))
    ap.add_argument("--proteomes", default=os.path.join(P, "proteomes_45"))
    ap.add_argument("--out", default="clade_absence_hits.tsv")
    ap.add_argument("--queries-dir", default="absence_queries")
    ap.add_argument("--n-queries", type=int, default=8)
    ap.add_argument("--controls", type=int, default=3,
                    help="species per clade that DO carry it, scanned to calibrate")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--miniprot", default="miniprot")
    ap.add_argument("--min-aa", type=int, default=100)
    ap.add_argument("--min-identity", type=float, default=0.35)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    raw_members = {c: read_mapping(c, a.generax) for c in EXPECT}
    species = species_from_proteomes(a.proteomes, raw_members)
    sset = set(species)

    # --- membership, checked against the published counts before anything runs
    members, present, bad = {}, {}, []
    for clade in EXPECT:
        m = {g: s for g, s in raw_members[clade].items() if s in sset}
        members[clade] = m
        present[clade] = sorted(set(m.values()))
        if len(present[clade]) != EXPECT[clade]:
            bad.append("%s: rebuilt %d species with a copy, published %d"
                       % (clade, len(present[clade]), EXPECT[clade]))
    if bad:
        sys.stderr.write("membership does not reproduce the figure:\n")
        for b in bad:
            sys.stderr.write("   " + b + "\n")
        sys.stderr.write("refusing to scan; the absences would be the wrong set\n")
        sys.exit(1)
    print("membership reproduces the figure: " +
          ", ".join("%s=%d" % (c, len(present[c])) for c in sorted(EXPECT)))

    absent = {c: [s for s in species if s not in set(present[c])] for c in EXPECT}
    total = sum(len(v) for v in absent.values())
    print("blank cells to test: " +
          ", ".join("%s=%d" % (PRETTY[c], len(absent[c])) for c in sorted(EXPECT))
          + " (%d in all)" % total)

    # --- queries, and the gene ids of each clade, for classifying hits
    os.makedirs(a.queries_dir, exist_ok=True)
    qfile, clade_genes = {}, {}
    for clade in sorted(EXPECT):
        picked = pick_queries(members[clade], a.proteomes, a.n_queries)
        path = os.path.join(a.queries_dir, clade + ".faa")
        with open(path, "w") as fh:
            for _, gene, seq in picked:
                fh.write(">%s\n%s\n" % (gene, seq))
        qfile[clade] = path
        clade_genes[clade] = {g.split("__", 1)[1] if "__" in g else g
                              for g in members[clade]}
        print("  %-16s %d query proteins, %d-%d aa, %d genera"
              % (clade, len(picked), min(p[0] for p in picked),
                 max(p[0] for p in picked),
                 len({p[1].split("__")[0].split("_")[0] for p in picked})))

    nlr_genes = set()
    for c in EXPECT:
        nlr_genes |= clade_genes[c]

    # --- what will be scanned: the blanks, plus controls that do carry the clade
    jobs = []
    for clade in sorted(EXPECT):
        for s in absent[clade]:
            jobs.append((clade, s, "blank"))
        for s in present[clade][:a.controls]:
            jobs.append((clade, s, "control"))

    missing = []
    for clade, s, kind in jobs:
        if genome_for(s, a.genomes) is None:
            missing.append("genome of " + s)
        if gff_for(s, a.gff) is None:
            missing.append("GFF3 of " + s)
    if missing:
        for m in sorted(set(missing)):
            sys.stderr.write("NOT FOUND: %s\n" % m)
        if any(m.startswith("genome") for m in missing):
            show_genome_dir(a.genomes)
        die("%d input(s) missing; pass --genomes with the right folder"
            % len(set(missing)))

    print("%d alignments to run (%d blanks, %d controls) over %d genomes"
          % (len(jobs), total, len(jobs) - total,
             len({s for _, s, _ in jobs})))
    if a.dry_run:
        print("dry run: every path resolved and the queries are written; "
              "rerun without --dry-run to scan")
        return

    rows, done = [], 0
    for clade, s, kind in jobs:
        gtext = run_miniprot(genome_for(s, a.genomes), qfile[clade],
                             a.threads, a.miniprot)
        genes = read_genes(gff_for(s, a.gff))
        for h in parse_miniprot(gtext):
            if h["aa"] < a.min_aa or h["identity"] < a.min_identity:
                continue
            cls, gid = classify(h, genes, clade_genes[clade], nlr_genes)
            rows.append([clade, PRETTY[clade], s, kind, h["seqid"], h["start"],
                         h["end"], h["strand"], h["query"],
                         "%.3f" % h["identity"], h["aa"], cls, gid])
        done += 1
        sys.stderr.write("\r  %d/%d  %s / %s      " % (done, len(jobs), clade, s))
    sys.stderr.write("\n")

    head = ["clade", "clade_label", "species", "kind", "seqid", "start", "end",
            "strand", "query", "identity", "aligned_aa", "class", "gene"]
    with open(a.out, "w") as fh:
        fh.write("\t".join(head) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")

    # --- what the controls reach, so the cutoff is read off the data
    ctrl = [float(r[9]) for r in rows if r[3] == "control" and r[11] == "annotated_same_clade"]
    print("\nwrote %s (%d hits)" % (a.out, len(rows)))
    if ctrl:
        ctrl.sort()
        print("controls, identity of hits on the real clade member: "
              "min %.3f, median %.3f, max %.3f (n = %d)"
              % (ctrl[0], ctrl[len(ctrl) // 2], ctrl[-1], len(ctrl)))
    else:
        print("WARNING: no control hit landed on a real clade member; the "
              "pipeline did not recover genes that are known to be there, so "
              "do not read the blanks until that is understood")
    for kind in ("blank",):
        per = defaultdict(int)
        for r in rows:
            if r[3] == kind:
                per[r[11]] += 1
        print("blanks, hits by class: " +
              (", ".join("%s=%d" % (k, v) for k, v in sorted(per.items()))
               if per else "none above the floor"))
    print("only 'unannotated' hits threaten the core; place those before "
          "reporting anything")


if __name__ == "__main__":
    main()
