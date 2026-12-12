#!/usr/bin/env bash
# Species tree of the 45 Lamiaceae + 6 outgroups from single-copy BUSCO genes:
# BUSCO 5.7.1 (proteins, eudicots_odb10) -> genes single-copy in >= 80 % of species
# -> MAFFT (--auto) -> IQ-TREE 3 (ModelFinder among LG/JTT/WAG/Q.plant, aBayes) -> ASTRAL-IV.
# Resumable: finished steps are skipped. At most 16 threads in total.
set -uo pipefail
W=~/project/03c_species_tree_busco51
LIN=eudicots_odb10
LINPATH=~/project/busco_downloads/lineages/$LIN
SCRIPTS=$(cd "$(dirname "$0")" && pwd)
mkdir -p $W/busco_runs $W/aln $W/trees && cd $W
eval "$(conda shell.bash hook)"

echo "== 1. BUSCO $(date)"
conda activate busco_env
ls ~/project/proteomes_45/*.faa ~/project/proteomes_outgroups/*.faa | while read f; do
  sp=$(basename $f .faa)
  ls busco_runs/$sp/short_summary*.txt >/dev/null 2>&1 || echo "$f"
done | xargs -r -P 2 -I{} bash -c 'f={}; sp=$(basename $f .faa); busco -i $f -m proteins -l '"$LINPATH"' --offline -c 8 -o $sp --out_path busco_runs -f > busco_runs/$sp.log 2>&1 && echo "   done $sp" || echo "   FAILED $sp"'
grep -h "C:" busco_runs/*/short_summary*.txt | sed 's/^\s*//' | head -60 > busco_summaries.txt
conda deactivate

echo "== 2. collect single-copy genes $(date)"
python3 $SCRIPTS/collect_busco.py busco_runs $LIN . --min-frac 0.8

echo "== 3. MAFFT + IQ-TREE per gene $(date)"
conda activate iqtree
ls genes/*.faa | xargs -P 16 -I{} bash -c 'g=$(basename {} .faa)
  [ -s trees/$g.treefile ] && exit 0
  [ -s aln/$g.aln ] || mafft --auto --thread 1 --quiet {} > aln/$g.aln
  iqtree3 -s aln/$g.aln -m MFP -mset LG,JTT,WAG,Q.plant --abayes -T 1 --prefix trees/$g -quiet > /dev/null 2>&1 || echo "   iqtree failed $g"'
cat trees/*.treefile > gene_trees.nwk
echo "   gene trees: $(wc -l < gene_trees.nwk)"
conda deactivate

echo "== 4. ASTRAL-IV $(date)"
conda activate astral_env
astral4 -i gene_trees.nwk -o species_tree_busco51.nwk -t 16 > astral4.log 2>&1
cat species_tree_busco51.nwk
echo "== done $(date)"
