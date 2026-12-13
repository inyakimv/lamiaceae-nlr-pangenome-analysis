#!/usr/bin/env python3
"""Convert the clade x species copy-number matrix (build_clade_matrix.py) to CAFE5 input.
Usage: matrix_to_cafe.py MATRIX.tsv TREE.nwk OUT.tsv
Keeps only species present in the tree (checked by name), drops clades absent from every species,
and reports clades whose counts span > 100 copies (CAFE5 may need them run separately)."""
import csv, re, sys

mat, tree, out = sys.argv[1:4]
tips = set(re.findall(r"[(,]\s*([A-Za-z][A-Za-z0-9_.]*)\s*:", open(tree).read()))
rows = list(csv.reader(open(mat), delimiter="\t"))
head, body = rows[0], rows[1:]
sp = [s for s in head[1:] if s in tips]
missing_tree = sorted(tips - set(head[1:])); missing_mat = sorted(set(head[1:]) - tips)
if missing_tree: sys.exit(f"species in tree but not in matrix: {missing_tree}")
idx = [head.index(s) for s in sp]
kept, wide = [], []
with open(out, "w") as f:
    f.write("Desc\tFamily ID\t" + "\t".join(sp) + "\n")
    for r in body:
        c = [int(r[i]) for i in idx]
        if max(c) == 0: continue
        if max(c) - min(c) > 100: wide.append((r[0], min(c), max(c)))
        f.write(f"(null)\t{r[0]}\t" + "\t".join(map(str, c)) + "\n"); kept.append(r[0])
print(f"{out}: {len(kept)} clades x {len(sp)} species"
      + (f"; matrix species not in tree (dropped): {missing_mat}" if missing_mat else ""))
for name, lo, hi in wide: print(f"  wide range: {name} {lo}-{hi}")
