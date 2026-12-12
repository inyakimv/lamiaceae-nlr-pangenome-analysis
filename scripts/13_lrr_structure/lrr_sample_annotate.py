#!/usr/bin/env python3
"""
Structure-based LRR annotation of the stratified NLR sample and comparison
with Pfam LRR calls.

For each folded crop (ESMFold, .pdb or .pdb.gz) the winding-number method of
Xu et al. 2024 (geom_lrr, github.com/amcerbu/LRR-Annotation) is run exactly as
in the pilot (lrr_structure_check.py): Analyzer.compute_windings +
compute_regressions, LRR segments = consecutive breakpoint pairs, repeats =
winding change over the segments. Proteins run one at a time in a process
pool; a failure is recorded, not fatal. Coordinates are shifted back to
full-length numbering with the crop offset.

Pfam LRR calls come from a domtbl of Pfam-A against the same proteins
(hmmscan or hmmsearch; families whose name starts with "LRR"), restricted to
the cropped region so that both methods see the same residues.

A protein has a structural LRR if the method gives >= --min-repeats repeats.
Proteins whose C-terminal region was too short to fold ("short_cterm") count
as having no LRR. Population estimates weight each protein by
stratum size / proteins sampled in the stratum.

Outputs:
  OUT_per_protein.tsv  one row per sampled protein
  OUT_by_stratum.tsv   per clade / "unplaced": n, structural LRR %, Pfam LRR %, Pfam-missed %, median repeats, coverage
  OUT_by_species.tsv   same, per species (unweighted)
  OUT_summary.txt      weighted and unweighted population estimates

Usage:
  python3 lrr_sample_annotate.py LRR_ANNOTATION_REPO lrr_sample_table.tsv lrr_sample_strata.tsv \
      PDB_DIR PFAM.domtbl OUT [--min-repeats 3] [--pfam-ievalue 1e-3] [--threads 8]
"""
import argparse, gzip, os, sys, statistics as st
from multiprocessing import Pool

REPO = None

def init(repo):
    global REPO
    REPO = repo
    sys.path.insert(0, repo)

def read_ca(path):
    op = gzip.open if path.endswith(".gz") else open
    xyz, bf = [], []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                xyz.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
                bf.append(float(line[60:66]))
    return xyz, bf

def annotate(args):
    key, path = args
    import numpy as np
    from geom_lrr import Analyzer
    try:
        xyz, bf = read_ca(path)
        A = Analyzer()
        A.load_structures({key: np.array(xyz)})
        A.compute_windings(progress=False)
        A.compute_regressions(progress=False)
        bp = [int(round(x)) for x in A.breakpoints[key]]
        w = A.windings[key]
        segs = [(bp[i], bp[i + 1]) for i in range(0, len(bp) - 1, 2)]
        reps = sum(abs(w[min(b, len(w) - 1)] - w[min(a, len(w) - 1)]) for a, b in segs)
        scale = 100.0 if max(bf) <= 1.0 else 1.0
        lrr_res = [i for a, b in segs for i in range(a, min(b, len(bf)))]
        pl_lrr = st.mean(bf[i] for i in lrr_res) * scale if lrr_res else float("nan")
        return key, dict(segs=[(a + 1, b) for a, b in segs], reps=reps, plddt=st.mean(bf) * scale,
                         plddt_lrr=pl_lrr, status="ok")
    except Exception as e:
        return key, dict(segs=[], reps=0.0, plddt=float("nan"), plddt_lrr=float("nan"),
                         status="fail:" + type(e).__name__)

def load_pfam_lrr(path, ids, max_iev):
    """LRR envelopes per protein from a Pfam domtbl (hmmscan or hmmsearch)."""
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split()
            if len(f) < 22:
                continue
            if f[0] in ids:
                prot, fam = f[0], f[3]
            elif f[3] in ids:
                prot, fam = f[3], f[0]
            else:
                continue
            if not fam.startswith("LRR") or float(f[12]) > max_iev:
                continue
            out.setdefault(prot, []).append((int(f[19]), int(f[20]), fam))
    return out

def wmean(vals, wts):
    s = sum(wts)
    return sum(v * w for v, w in zip(vals, wts)) / s if s else float("nan")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("repo"); ap.add_argument("table"); ap.add_argument("strata")
    ap.add_argument("pdbdir"); ap.add_argument("pfam"); ap.add_argument("out")
    ap.add_argument("--min-repeats", type=float, default=3.0)
    ap.add_argument("--pfam-ievalue", type=float, default=1e-3)
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()

    rows = []
    with open(a.table) as fh:
        hdr = next(fh).rstrip("\n").split("\t")
        for line in fh:
            rows.append(dict(zip(hdr, line.rstrip("\n").split("\t"))))
    size, sampled = {}, {}
    with open(a.strata) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t"); size[f[0]] = int(f[2]); sampled[f[0]] = int(f[3])

    jobs = []
    for r in rows:
        if r["fold"] != "yes":
            continue
        base = r["protein"].replace("|", "__").replace("/", "_")
        for ext in (".pdb.gz", ".pdb"):
            p = os.path.join(a.pdbdir, base + ext)
            if os.path.exists(p):
                jobs.append((r["protein"], p)); break
    print(f"{len(rows)} sampled proteins, {len(jobs)} structures found", flush=True)

    res = {}
    with Pool(a.threads, initializer=init, initargs=(a.repo,)) as pool:
        for i, (k, v) in enumerate(pool.imap_unordered(annotate, jobs, chunksize=4), 1):
            res[k] = v
            if i % 100 == 0:
                print(f"  {i}/{len(jobs)}", flush=True)

    pfam = load_pfam_lrr(a.pfam, {r["protein"] for r in rows}, a.pfam_ievalue)

    out_rows = []
    for r in rows:
        k = r["protein"]; off = int(r["offset"]); cs = int(r["crop_start"])
        st_ = r["stratum"]; w = size[st_] / sampled[st_]
        pf = [(s, e, f) for s, e, f in pfam.get(k, []) if e >= cs]          # Pfam LRR within the crop
        pf_res = {i for s, e, _ in pf for i in range(max(s, cs), e + 1)}
        if r["fold"] != "yes":
            status, segs, reps, pl, pll = "short_cterm", [], 0.0, float("nan"), float("nan")
        elif k not in res:
            status, segs, reps, pl, pll = "no_structure", [], float("nan"), float("nan"), float("nan")
        else:
            v = res[k]; status = v["status"]
            segs = [(s + off, e + off) for s, e in v["segs"]]; reps = v["reps"]; pl = v["plddt"]; pll = v["plddt_lrr"]
        has_struct = status in ("ok", "short_cterm") and reps >= a.min_repeats
        st_res = {i for s, e in segs for i in range(s, e + 1)} if has_struct else set()
        cov = len(st_res & pf_res) / len(st_res) if st_res else float("nan")
        out_rows.append(dict(protein=k, species=r["species"], stratum=st_, core=r["core"], weight=w,
                             crop_start=cs, status=status,
                             struct_LRR=";".join(f"{s}-{e}" for s, e in segs) if has_struct else "",
                             struct_residues=len(st_res), struct_repeats=reps, has_struct_LRR=int(has_struct),
                             pfam_LRR_domains=len(pf), pfam_families=";".join(sorted({f for _, _, f in pf})),
                             pfam_residues=len(pf_res), has_pfam_LRR=int(bool(pf)),
                             pfam_coverage_of_struct=cov, mean_plddt=pl, mean_plddt_LRR=pll))

    cols = list(out_rows[0].keys())
    def fmt(x):
        return f"{x:.3f}" if isinstance(x, float) else str(x)
    with open(a.out + "_per_protein.tsv", "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for o in out_rows:
            fo.write("\t".join(fmt(o[c]) for c in cols) + "\n")

    usable = [o for o in out_rows if o["status"] in ("ok", "short_cterm")]
    def stats(group):
        n = len(group)
        if not n:
            return None
        s = [o for o in group if o["has_struct_LRR"]]
        miss = [o for o in s if not o["has_pfam_LRR"]]
        covs = [o["pfam_coverage_of_struct"] for o in s]
        reps = [o["struct_repeats"] for o in s]
        return dict(n=n, struct=len(s) / n, pfam=sum(o["has_pfam_LRR"] for o in group) / n,
                    missed=len(miss) / len(s) if s else float("nan"),
                    med_reps=st.median(reps) if reps else float("nan"),
                    med_cov=st.median(covs) if covs else float("nan"))
    for name, keyf in (("by_stratum", lambda o: o["stratum"]), ("by_species", lambda o: o["species"])):
        groups = {}
        for o in usable:
            groups.setdefault(keyf(o), []).append(o)
        with open(f"{a.out}_{name}.tsv", "w") as fo:
            fo.write("group\tn\tstruct_LRR_frac\tpfam_LRR_frac\tpfam_missed_frac_of_struct\tmedian_repeats\tmedian_pfam_coverage\n")
            for g in sorted(groups, key=lambda g: -len(groups[g])):
                s = stats(groups[g])
                fo.write(f"{g}\t{s['n']}\t{s['struct']:.3f}\t{s['pfam']:.3f}\t{s['missed']:.3f}\t{s['med_reps']:.1f}\t{s['med_cov']:.2f}\n")

    W = [o["weight"] for o in usable]
    ind_s = [o["has_struct_LRR"] for o in usable]
    ind_p = [o["has_pfam_LRR"] for o in usable]
    sl = [o for o in usable if o["has_struct_LRR"]]
    ind_miss = [1 - o["has_pfam_LRR"] for o in sl]; Ws = [o["weight"] for o in sl]
    covs = [o["pfam_coverage_of_struct"] for o in sl]
    both = sum(1 for o in usable if o["has_struct_LRR"] and o["has_pfam_LRR"])
    s_only = sum(1 for o in usable if o["has_struct_LRR"] and not o["has_pfam_LRR"])
    p_only = sum(1 for o in usable if not o["has_struct_LRR"] and o["has_pfam_LRR"])
    none = len(usable) - both - s_only - p_only
    fails = sum(1 for o in out_rows if o["status"].startswith("fail"))
    nostruct = sum(1 for o in out_rows if o["status"] == "no_structure")
    core = [o for o in usable if o["core"] == "yes"]
    def frac(x, n):
        return f"{x / n:8.1%}" if n else "     n/a"
    n_u, n_s = len(usable), len(sl)
    core_s = sum(o["has_struct_LRR"] for o in core)
    core_m = sum(1 for o in core if o["has_struct_LRR"] and not o["has_pfam_LRR"])
    med_cov = f"{st.median(covs):8.2f}" if covs else "     n/a"
    med_rep = f"{st.median(o['struct_repeats'] for o in sl):8.1f}" if sl else "     n/a"
    msg = (f"sampled {len(out_rows)}; usable {n_u} (annotation failures {fails}, structures missing {nostruct})\n"
           f"structural LRR = >= {a.min_repeats:g} repeats; Pfam LRR = families LRR*, i-Evalue <= {a.pfam_ievalue:g}, within the crop\n\n"
           f"                                   unweighted   weighted (population)\n"
           f"proteins with structural LRR        {frac(sum(ind_s), n_u)}     {wmean(ind_s, W):8.1%}\n"
           f"proteins with Pfam LRR              {frac(sum(ind_p), n_u)}     {wmean(ind_p, W):8.1%}\n"
           f"struct-LRR proteins missed by Pfam  {frac(sum(ind_miss), n_s)}     {wmean(ind_miss, Ws):8.1%}\n"
           f"median Pfam coverage of struct LRR  {med_cov}\n"
           f"median structural repeats           {med_rep}\n\n"
           f"cross-tab (unweighted): both {both}, structure only {s_only}, Pfam only {p_only}, neither {none}\n"
           f"core clades: {len(core)} proteins, structural LRR {frac(core_s, len(core)).strip()}, "
           f"missed by Pfam {frac(core_m, core_s).strip()}\n")
    with open(a.out + "_summary.txt", "w") as fs:
        fs.write(msg)
    print(msg)

if __name__ == "__main__":
    main()
