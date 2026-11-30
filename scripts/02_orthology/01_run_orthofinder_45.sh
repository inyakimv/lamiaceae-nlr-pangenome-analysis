#!/bin/bash
# OrthoFinder on the 45 Lamiaceae ANNEVO proteomes (same files as FANTASIA).
# Usage: bash 01_run_orthofinder_45.sh [IN_DIR] [OUT_DIR] [THREADS]
set -euo pipefail
IN_DIR="${1:-$HOME/project/proteomes_45}"
OUT_DIR="${2:-$HOME/project/03_orthofinder_45/OrthoFinder}"
THREADS="${3:-32}"
CONDA_ENV="orthofinder_env"; EXPECTED=45; EXCLUDE_PATTERN="Paraleonurus|Athaliana|Arabidopsis"
[ -d "$IN_DIR" ] || { echo "ERROR: $IN_DIR not found"; exit 1; }
[ -e "$OUT_DIR" ] && { echo "ERROR: $OUT_DIR already exists"; exit 1; }
mapfile -t FILES < <(ls "$IN_DIR"/*.faa 2>/dev/null)
N=${#FILES[@]}; echo "Proteomes found in $IN_DIR: $N"
[ "$N" -eq "$EXPECTED" ] || { echo "ERROR: expected $EXPECTED .faa files"; exit 1; }
if printf '%s\n' "${FILES[@]}" | grep -Eq "$EXCLUDE_PATTERN"; then echo "ERROR: excluded species in input"; exit 1; fi
DUP=$(cat "${FILES[@]}" | grep '^>' | cut -d' ' -f1 | sort | uniq -d | head -3)
[ -z "$DUP" ] || { echo "ERROR: duplicated IDs:"; echo "$DUP"; exit 1; }
WORK="$(dirname "$OUT_DIR")/input_45"; mkdir -p "$WORK"
for f in "${FILES[@]}"; do ln -sf "$(readlink -f "$f")" "$WORK/$(basename "$f")"; done
set +u; source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "$CONDA_ENV"
orthofinder --version 2>/dev/null | head -1 || true
echo "Running OrthoFinder ($THREADS threads), started $(date)"
orthofinder -f "$WORK" -o "$OUT_DIR" -n paper45 -t "$THREADS" -a "$THREADS"
conda deactivate
echo "Finished $(date). Results: $OUT_DIR/Results_paper45"
chmod -R g+rX,o+rX "$(dirname "$OUT_DIR")"
