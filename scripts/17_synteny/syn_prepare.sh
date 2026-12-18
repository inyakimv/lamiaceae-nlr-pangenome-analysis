#!/usr/bin/env bash
# Prepare BED and protein FASTA files for a chromosome-level synteny backbone.
#
# jcvi needs <species>.bed and <species>.pep sharing one identifier space. The ANNEVO GFF3
# carries the bare mRNA ID (CM112678.1-g1752.t1) while the proteomes prefix it with the
# species name (Elsholtzia_splendens|CM112678.1-g1752.t1), so the prefix is stripped here.
set -euo pipefail

PROJ="${PROJ:-$HOME/project}"
GFFDIR="$PROJ/00b_annevo_annotation_final"
PEPDIR="$PROJ/proteomes_45"
OUT="${1:-$PROJ/17_synteny}"

SPECIES=(
  Elsholtzia_splendens        # 8 scaffolds   Nepetoideae (Elsholtzieae) - reference
  Mentha_suaveolens           # 12            Nepetoideae (Mentheae)
  Phlomoides_rotata           # 13            Lamioideae
  Scutellaria_galericulata    # 17            Scutellarioideae
  Ballota_nigra               # 21            Lamioideae
  Agastache_rugosa            # 30            Nepetoideae
  Isodon_lophanthoides        # 35            Nepetoideae (Ocimeae)
  Teucrium_botrys             # 37            Ajugoideae
  Salvia_sclarea              # 72            Nepetoideae (Mentheae)
  Callicarpa_nudiflora        # 97            Callicarpoideae
)

mkdir -p "$OUT"; cd "$OUT"
printf '%s\n' "${SPECIES[@]}" | sed 's/ *#.*//' > backbone_species.txt

fail=0
for sp in "${SPECIES[@]}"; do
    gff=$(ls "$GFFDIR"/*_"${sp}"_genomic.annevo.gff3 2>/dev/null | head -1 || true)
    pep="$PEPDIR/${sp}.faa"
    [ -n "$gff" ] || { echo "MISSING GFF: $sp" >&2; fail=1; continue; }
    [ -f "$pep" ]  || { echo "MISSING PEP: $pep" >&2; fail=1; continue; }

    # BED: one line per mRNA, keyed by the bare ANNEVO identifier
    python -m jcvi.formats.gff bed --type=mRNA --key=ID --primary_only "$gff" -o "${sp}.bed" \
        || python -m jcvi.formats.gff bed --type=mRNA --key=ID "$gff" -o "${sp}.bed"

    # PEP: drop the species prefix, keep one sequence per identifier, stop codons removed
    awk -v sp="$sp" '
        /^>/ { id = substr($1, 2); sub(/^[^|]*\|/, "", id); print ">" id; next }
        { gsub(/\*/, ""); print }
    ' "$pep" > "${sp}.pep"

    nb=$(cut -f4 "${sp}.bed" | sort -u | wc -l)
    np=$(grep -c "^>" "${sp}.pep")
    shared=$(comm -12 <(cut -f4 "${sp}.bed" | sort -u) <(grep "^>" "${sp}.pep" | sed 's/^>//' | sort -u) | wc -l)
    printf '%-28s bed %6d   pep %6d   shared %6d\n' "$sp" "$nb" "$np" "$shared"
    if [ "$shared" -lt $(( nb / 2 )) ]; then
        echo "  ERROR: fewer than half of the BED identifiers are in the proteome" >&2; fail=1
    fi
done

[ "$fail" -eq 0 ] || { echo "prepare failed" >&2; exit 1; }
echo
echo "ready in $OUT"
