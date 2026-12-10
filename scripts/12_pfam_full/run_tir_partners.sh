#!/bin/bash
# Presence of TIR-signalling partners in the 45 proteomes:
#   EDS1 family (EDS1, PAD4, SAG101): proteins with the Pfam EDS1 EP domain, assigned by best DIAMOND hit
#   helper RNLs (ADR1, NRG1): RPW8 + NB-ARC proteins from protein_architecture.tsv, assigned by best hit
# References: Arabidopsis thaliana, UniProt reviewed entries.
# Usage: bash run_tir_partners.sh [CPU]   (run from 12_pfam_full; needs results/ and tir_survey/ there)
set -eo pipefail
CPU=${1:-16}
PFAM=/data/shared_dbs/pfam/Pfam-A.hmm
PROT=/data/tfg_users/mollai/project/proteomes_45
HERE=$(pwd)
mkdir -p tir_partners && cd tir_partners
echo "start $(date)"

# EDS1 (At3g48090) PAD4 (At3g52430) SAG101 (At5g14930) ADR1 (At1g33560) ADR1-L1 (At4g33300)
# ADR1-L2 (At5g04720) NRG1A (At5g66900) NRG1B (At5g66910)
printf "Q9SU72\tEDS1\nQ9S745\tPAD4\nQ4F883\tSAG101\nQ9FW44\tADR1\nQ9SZA7\tADR1\nQ9LZ25\tADR1\nQ9FKZ1\tNRG1\nQ9FKZ0\tNRG1\n" > ref_map.tsv
: > refs.faa
for acc in $(cut -f1 ref_map.tsv); do curl -sf "https://rest.uniprot.org/uniprotkb/${acc}.fasta" >> refs.faa; done
echo "reference sequences: $(grep -c '^>' refs.faa) / 8"

EP=$(grep "^NAME " $PFAM | awk '{print $2}' | grep -x "EDS1_EP" || true)
[ -n "$EP" ] || { echo "EDS1_EP not in this Pfam-A.hmm"; exit 1; }
hmmfetch $PFAM EDS1_EP > eds1_ep.hmm
cat $PROT/*.faa > all_45.faa
hmmsearch --cut_ga --cpu $CPU --noali --tblout ep_hits.tbl eds1_ep.hmm all_45.faa > /dev/null
grep -v '^#' ep_hits.tbl | awk '{print $1}' | sort -u > ep_ids.txt
awk -F'\t' 'NR>1 && $3=="1" && $6=="1"{print $1}' "$HERE/results/protein_architecture.tsv" | sort -u > rnl_ids.txt
cat ep_ids.txt rnl_ids.txt | sort -u > cand_ids.txt
python3 - <<'PY'
ids = set(l.strip() for l in open("cand_ids.txt")); keep = False
with open("all_45.faa") as f, open("candidates.faa", "w") as o:
    for line in f:
        if line.startswith(">"): keep = line[1:].split()[0] in ids
        if keep: o.write(line)
PY
rm all_45.faa
echo "EP-domain proteins: $(wc -l < ep_ids.txt); RNLs: $(wc -l < rnl_ids.txt)"

set +u; source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate orthofinder_env
diamond makedb --in refs.faa -d refs --quiet
diamond blastp -q candidates.faa -d refs -o cand_vs_refs.tsv --more-sensitive --evalue 1e-10 \
    --max-target-seqs 8 --threads $CPU --quiet --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore
conda deactivate
python3 "$HERE/tir_partners.py" cand_vs_refs.tsv ref_map.tsv ep_ids.txt rnl_ids.txt \
    "$HERE/tir_survey/tir_survey_by_species.tsv" tir_partners
echo "done $(date)"
