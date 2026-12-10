#!/usr/bin/env bash
# Re-run OrthoFinder 3.1.5 from the existing DIAMOND results (-b), supplying the
# ASTRAL-Pro 3 species tree as the user species tree (-s). OrthoFinder 3 builds
# its final orthogroups from the N0 HOGs, which depend on the species tree, so
# this run replaces the one that used OrthoFinder's own (STAG) tree.
# Gene trees from the first run (01_run_orthofinder_45.sh) were used to infer
# the ASTRAL-Pro tree (prepare_astral_pro.py); the tree was rooted on
# Callicarpa nudiflora and converted to a cladogram before use here.
# N0.tsv is not written by OrthoFinder 3: rebuild it with 03_n0_ids_to_names.py.
set -euo pipefail
eval "$(conda shell.bash hook)"
conda activate orthofinder_env

WD=~/project/03_orthofinder_45/OrthoFinder/Results_paper45/WorkingDirectory
CLADO=~/project/03b_species_tree_astral/species_tree_astralpro_cladogram.nwk

orthofinder -b "$WD" -s "$CLADO" -t 16 -a 16 -n paper45_astral \
    > ~/project/03b_species_tree_astral/orthofinder_b.log 2>&1
# Output: Results_paper45_astral (next to Results_paper45)
