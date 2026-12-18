#!/usr/bin/env bash
# Pairwise synteny of the backbone against the reference genome.
#
# Each run writes <ref>.<sp>.anchors (collinear blocks) and <ref>.<sp>.lifted.anchors
# (blocks plus anchors recovered inside them). Identifiers contain dots, so
# --no_strip_names is required or jcvi truncates them at the first dot.
set -euo pipefail

OUT="${1:-$HOME/project/17_synteny}"
REF="${REF:-Elsholtzia_splendens}"
cd "$OUT"

for sp in $(grep -v "^${REF}$" backbone_species.txt); do
    if [ -s "${REF}.${sp}.anchors" ]; then
        echo "== $sp: already done"; continue
    fi
    echo "== $sp: $(date +%H:%M)"
    python -m jcvi.compara.catalog ortholog "$REF" "$sp" --dbtype prot --no_strip_names
done

echo
printf '%-28s %8s %8s\n' species anchors lifted
for sp in $(grep -v "^${REF}$" backbone_species.txt); do
    a=$(grep -vc "^#" "${REF}.${sp}.anchors" 2>/dev/null || echo 0)
    l=$(grep -vc "^#" "${REF}.${sp}.lifted.anchors" 2>/dev/null || echo 0)
    printf '%-28s %8s %8s\n' "$sp" "$a" "$l"
done
