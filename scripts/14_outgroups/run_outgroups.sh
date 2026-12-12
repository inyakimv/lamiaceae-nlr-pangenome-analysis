#!/usr/bin/env bash
set -u
cd ~/project/00_genomes_outgroups/annevo
for g in ../GCA_*_genomic.fna; do
  base=$(basename "$g" .fna)
  if [ ! -s "$base.annevo.gff3" ]; then
    echo "=== ANNEVO $base $(date)"
    ( time ~/software/01_Scripts/RunANNEVOv223.sh -g "$g" -o "$base.annevo.gff3" -c 1 -t 16 -l Magnoliopsida ) > "$base.annevo.log" 2>&1
  fi
  if [ ! -s "../annevo_proteins/$base.annevo_proteins.fasta" ]; then
    echo "=== AGAT $base $(date)"
    agat_sp_extract_sequences.pl -g "$base.annevo.gff3" -f "$g" -p -o "../annevo_proteins/$base.annevo_proteins.fasta" > "$base.agat.log" 2>&1
  fi
  echo "    genes: $(grep -cP '\tgene\t' "$base.annevo.gff3")  proteins: $(grep -c '>' "../annevo_proteins/$base.annevo_proteins.fasta")"
done
echo "=== done $(date)"
