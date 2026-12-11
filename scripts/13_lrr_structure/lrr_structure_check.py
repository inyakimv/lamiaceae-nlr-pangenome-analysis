#!/usr/bin/env python3
"""Structure-aware LRR annotation (winding number; Xu et al. 2024) on AlphaFold models.
Usage: python3 lrr_structure_check.py LRR_ANNOTATION_REPO OUT_DIR MODEL.cif [...]"""
import os, sys
import numpy as np
repo, out = sys.argv[1], sys.argv[2]; models = sys.argv[3:]; sys.path.insert(0, repo)
from Bio.PDB import MMCIFParser, PDBParser, PDBIO, PPBuilder
from geom_lrr import Analyzer
os.makedirs(os.path.join(out, "pdb"), exist_ok=True); structs, seqs = {}, {}
for m in models:
    key = os.path.basename(m).replace("_model_0", "").rsplit(".", 1)[0]
    s = (MMCIFParser(QUIET=True) if m.endswith(".cif") else PDBParser(QUIET=True)).get_structure(key, m)
    chain = next(s[0].get_chains()); io = PDBIO(); io.set_structure(chain); io.save(os.path.join(out, "pdb", key + ".pdb"))
    res = [r for r in chain.get_residues() if "CA" in r]
    structs[key] = np.array([list(r["CA"].get_vector()) for r in res])
    seqs[key] = "".join(str(pp.get_sequence()) for pp in PPBuilder().build_peptides(chain))
with open(os.path.join(out, "models.faa"), "w") as o:
    for k, s in seqs.items(): o.write(f">{k}\n{s}\n")
A = Analyzer(); A.load_structures(structs); A.compute_windings(progress=False); A.compute_regressions(progress=False)
with open(os.path.join(out, "lrr_structure.tsv"), "w") as o:
    o.write("model\tlength\tstruct_LRR_segments\tstruct_LRR_residues\tapprox_repeats\n")
    for k in structs:
        bp = list(A.breakpoints[k]); w = A.windings[k]
        segs = [(bp[i], bp[i + 1]) for i in range(0, len(bp) - 1, 2)]
        cov = sum(b - a for a, b in segs); reps = sum(abs(w[min(b, len(w)-1)] - w[min(a, len(w)-1)]) for a, b in segs)
        o.write(f"{k}\t{len(structs[k])}\t{';'.join(f'{a+1}-{b}' for a, b in segs)}\t{cov}\t{reps:.1f}\n")
