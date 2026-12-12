#!/usr/bin/env bash
# Place outgroup NB-ARC domains on the NB-ARC family tree that defined the paper's clades
# (nbarc_hmm_plus_refs: hmmalign, 248 match columns; clades from 01_partition_refs.py, CAP 300).
# Model parameters are re-estimated on the fixed reference topology (RAxML-NG --evaluate, LG+G4),
# queries are placed with EPA-ng, and each placement gets the clade of its edge (assign_clades.py).
set -euo pipefail
T=16
FT=~/project/11_nbarc_family_tree
REF_ALN=$FT/nbarc_hmm_plus_refs.fasta
REF_TREE=$FT/nbarc_hmm_plus_refs.treefile
MEMBERS=$FT/family_tree_out/refs_clade_members.tsv
OG=~/project/12_pfam_full_outgroups
SCRIPTS=$(cd "$(dirname "$0")" && pwd)

mkdir -p $OG/placement && cd $OG/placement
echo "== queries $(date)"
python3 $SCRIPTS/prep_queries.py $OG/nbarc_proteins.faa $OG/nbarc_og.domtbl $OG/nbarc.hmm og

echo "== resolve multifurcations (zero-length branches) $(date)"
python3 $SCRIPTS/resolve_polytomies.py $REF_TREE ref_binary.tree

eval "$(conda shell.bash hook)"; conda activate placement_env
echo "== RAxML-NG evaluate (fixed topology) $(date)"
raxml-ng --evaluate --msa $REF_ALN --tree ref_binary.tree --model LG+G4 --threads $T --prefix ref_eval --redo > ref_eval.out 2>&1
grep -E "Final LogLikelihood|alpha" ref_eval.raxml.log | tail -2
echo "== EPA-ng $(date)"
mkdir -p epa
epa-ng --ref-msa $REF_ALN --tree ref_eval.raxml.bestTree --query og_aligned.fasta \
       --model ref_eval.raxml.bestModel --threads $T --outdir epa --redo > epa.out 2>&1
echo "== clades $(date)"
python3 $SCRIPTS/assign_clades.py epa/epa_result.jplace $MEMBERS og
echo "== done $(date)"
