#!/bin/bash
# Full Pfam-A annotation of all NB-ARC proteins in the 45 ANNEVO proteomes
set -eo pipefail
PFAM=/data/shared_dbs/pfam/Pfam-A.hmm
PROT=/data/tfg_users/mollai/project/proteomes_outgroups
CPU=32
echo "start $(date)"
hmmfetch $PFAM NB-ARC > nbarc.hmm
cat $PROT/*.faa > all_og.faa
hmmsearch --cut_ga --cpu $CPU --noali --tblout nbarc_hits.tbl nbarc.hmm all_og.faa > /dev/null
grep -v '^#' nbarc_hits.tbl | awk '{print $1}' | sort -u > nbarc_ids.txt
python3 - <<'PY'
ids = set(l.strip() for l in open("nbarc_ids.txt"))
keep = False
with open("all_og.faa") as f, open("nbarc_proteins.faa", "w") as o:
    for line in f:
        if line.startswith(">"):
            keep = line[1:].split()[0] in ids
        if keep:
            o.write(line)
PY
echo "NB-ARC proteins: $(grep -c '^>' nbarc_proteins.faa)  $(date)"
hmmsearch --cut_ga --cpu $CPU --noali --domtblout pfamA_vs_nbarc.domtbl $PFAM nbarc_proteins.faa > /dev/null
rm all_og.faa
echo "done $(date)"
