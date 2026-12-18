#!/usr/bin/env bash
# All pairwise synteny comparisons within the backbone.
#
# One reference genome gives only as many observations as that genome has genes in a clade,
# and the nine comparisons of a single gene are not independent replicates. Every pair turns
# those into distinct genes from distinct species. Pairs already computed are skipped.
set -euo pipefail

OUT="${1:-$HOME/project/17_synteny}"
cd "$OUT"
mapfile -t SP < backbone_species.txt
n=${#SP[@]}
total=$(( n * (n - 1) / 2 )); done_n=0; ran=0

for ((i = 0; i < n; i++)); do
  for ((j = i + 1; j < n; j++)); do
    A="${SP[i]}"; B="${SP[j]}"
    if [ -s "${A}.${B}.anchors" ] || [ -s "${B}.${A}.anchors" ]; then
        done_n=$(( done_n + 1 )); continue
    fi
    ran=$(( ran + 1 ))
    echo "== [$(( done_n + ran ))/$total] $A vs $B: $(date +%H:%M)"
    python -m jcvi.compara.catalog ortholog "$A" "$B" --dbtype prot --no_strip_names
  done
done

echo
echo "$done_n pairs were already present, $ran computed now"
printf '%-30s %-30s %8s %8s\n' genome_a genome_b anchors lifted
for f in *.lifted.anchors; do
    base="${f%.lifted.anchors}"
    printf '%-30s %-30s %8s %8s\n' "${base%%.*}" "${base#*.}" \
        "$(grep -vc '^#' "${base}.anchors" 2>/dev/null || echo 0)" "$(grep -vc '^#' "$f")"
done
