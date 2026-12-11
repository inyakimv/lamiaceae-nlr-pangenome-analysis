#!/usr/bin/env python3
"""
Compare structure-based LRR annotations (Xu et al. 2024 winding-number method,
output of lrr_structure_check.py) obtained on AlphaFold3 and on ESMFold models
of the same sequences.

Per protein: LRR span and residues in each model, Jaccard overlap of the LRR
residue sets, start/end differences, repeat counts. Summary: Pearson r and
median absolute difference of repeat counts, median Jaccard, boundary shifts.

Usage: python3 compare_lrr_af3_esmfold.py AF3_lrr_structure.tsv ESMFOLD_lrr_structure.tsv OUT_PREFIX [--min-repeats 3] [--esm-offsets crop_offsets.tsv]
"""
import sys, statistics as st

def load(path):
    d = {}
    with open(path) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            segs = []
            for s in f[2].split(";"):
                if "-" in s:
                    a, b = s.split("-"); segs.append((int(a), int(b)))
            d[f[0]] = dict(length=int(f[1]), segs=segs, reps=float(f[4]))
    return d

def residues(segs):
    r = set()
    for a, b in segs:
        r.update(range(a, b + 1))
    return r

def pearson(x, y):
    mx, my = st.mean(x), st.mean(y)
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sx = sum((a - mx) ** 2 for a in x) ** .5; sy = sum((b - my) ** 2 for b in y) ** .5
    return sxy / (sx * sy) if sx and sy else float("nan")

def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("af3"); ap.add_argument("esmfold"); ap.add_argument("out")
    ap.add_argument("--min-repeats", type=float, default=3.0)
    ap.add_argument("--esm-offsets", help="crop_offsets.tsv: shift ESMFold coordinates of cropped models to full-length numbering")
    g = ap.parse_args()
    af, es, out, minrep = g.af3, g.esmfold, g.out, g.min_repeats
    A, E = load(af), load(es)
    if g.esm_offsets:
        off = {}
        with open(g.esm_offsets) as fh:
            next(fh)
            for line in fh:
                f = line.rstrip("\n").split("\t"); off[f[0]] = int(f[4])
        for k, v in E.items():
            o = off.get(k, 0)
            v["segs"] = [(x + o, y + o) for x, y in v["segs"]]
            v["length"] += o
    common = sorted(set(A) & set(E))
    rows, used = [], []
    for k in common:
        a, e = A[k], E[k]
        ra, re_ = residues(a["segs"]), residues(e["segs"])
        jac = len(ra & re_) / len(ra | re_) if (ra | re_) else float("nan")
        sa = (min(s for s, _ in a["segs"]), max(t for _, t in a["segs"])) if a["segs"] else (None, None)
        se = (min(s for s, _ in e["segs"]), max(t for _, t in e["segs"])) if e["segs"] else (None, None)
        ds = (se[0] - sa[0]) if None not in (sa[0], se[0]) else None
        de = (se[1] - sa[1]) if None not in (sa[1], se[1]) else None
        keep = a["reps"] >= minrep
        rows.append((k, a["length"], f"{sa[0]}-{sa[1]}", f"{se[0]}-{se[1]}", ds, de, f"{jac:.2f}", a["reps"], e["reps"], "yes" if keep else "no"))
        if keep:
            used.append((a["reps"], e["reps"], jac, ds, de))
    with open(out + "_per_protein.tsv", "w") as fo:
        fo.write("model\tlength\tAF3_LRR_span\tESMFold_LRR_span\tstart_shift\tend_shift\tjaccard\tAF3_repeats\tESMFold_repeats\tin_summary\n")
        for r in rows:
            fo.write("\t".join(str(x) for x in r) + "\n")
    xa = [u[0] for u in used]; xe = [u[1] for u in used]
    jac = [u[2] for u in used]
    ds = [abs(u[3]) for u in used if u[3] is not None]; de = [abs(u[4]) for u in used if u[4] is not None]
    msg = (f"proteins in both: {len(common)} (AF3 only: {len(set(A)-set(E))}, ESMFold only: {len(set(E)-set(A))})\n"
           f"summary on {len(used)} proteins with >= {minrep:g} AF3 repeats\n"
           f"repeat count: Pearson r = {pearson(xa, xe):.3f}; median |diff| = {st.median(abs(a-b) for a, b in zip(xa, xe)):.2f}; "
           f"within 1 repeat: {sum(abs(a-b) <= 1 for a, b in zip(xa, xe))}/{len(xa)}\n"
           f"LRR residue overlap: median Jaccard = {st.median(jac):.2f} (min {min(jac):.2f})\n"
           f"boundaries: median |start shift| = {st.median(ds):.0f} aa, median |end shift| = {st.median(de):.0f} aa\n")
    with open(out + "_summary.txt", "w") as fs:
        fs.write(msg)
    print(msg)

if __name__ == "__main__":
    main()
