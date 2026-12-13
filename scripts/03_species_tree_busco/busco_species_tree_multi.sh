#!/usr/bin/env bash
# Species tree of 45 Lamiaceae + 6 outgroups from complete BUSCO genes, single-copy AND
# duplicated (needed for polyploids such as Mentha x piperita): genes complete in >= 80 % of
# species -> MAFFT (--auto) -> IQ-TREE 3 (ModelFinder LG/JTT/WAG/Q.plant, aBayes)
# -> leaves relabelled to species -> ASTRAL-Pro 3 (same method as the 45-species tree).
# Reuses the BUSCO runs of busco_species_tree.sh. Resumable. At most 16 threads.
set -uo pipefail
W=~/project/03c_species_tree_busco51
LIN=eudicots_odb10
SCRIPTS=$(cd "$(dirname "$0")" && pwd)
cd $W && mkdir -p aln_multi trees_multi
eval "$(conda shell.bash hook)"

echo "== 2. collect complete (single + duplicated) BUSCOs $(date)"
python3 $SCRIPTS/collect_busco_multi.py busco_runs $LIN . --min-frac 0.8 --max-copies 4

echo "== 3. MAFFT + IQ-TREE per gene $(date)"
conda activate iqtree
ls genes_multi/*.faa | xargs -P 16 -I{} bash -c 'g=$(basename {} .faa)
  [ -s trees_multi/$g.treefile ] && exit 0
  [ -s aln_multi/$g.aln ] || mafft --auto --thread 1 --quiet {} > aln_multi/$g.aln
  iqtree3 -s aln_multi/$g.aln -m MFP -mset LG,JTT,WAG,Q.plant --abayes -T 1 --prefix trees_multi/$g -quiet > /dev/null 2>&1 || echo "   iqtree failed $g"'
cat trees_multi/*.treefile | sed -E 's/__c[0-9]+//g' > gene_trees_multi_species.nwk
echo "   gene trees: $(wc -l < gene_trees_multi_species.nwk)"
conda deactivate

echo "== 4. ASTRAL-Pro 3 $(date)"
conda activate astral_env
astral-pro3 -i gene_trees_multi_species.nwk -o species_tree_busco51_pro.nwk -t 16 > astral_pro3.log 2>&1
astral-pro3 -i gene_trees_multi_species.nwk -c species_tree_busco51_pro.nwk -u 2 -o species_tree_busco51_pro_support.nwk -t 16 >> astral_pro3.log 2>&1
cat species_tree_busco51_pro.nwk
echo "== done $(date)"
