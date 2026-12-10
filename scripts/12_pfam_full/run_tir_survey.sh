#!/bin/bash
# Proteome-wide TIR survey of the 45 ANNEVO proteomes (all proteins, not only NB-ARC proteins):
# TIR clan search -> full Pfam-A on TIR proteins -> TIR domains aligned to Pfam TIR with RPS4 as reference
# Usage: bash run_tir_survey.sh PFAM_CLANS.tsv [CPU]
set -eo pipefail
CLANS=$(readlink -f "$1"); CPU=${2:-16}
PFAM=/data/shared_dbs/pfam/Pfam-A.hmm
PROT=/data/tfg_users/mollai/project/proteomes_45
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p tir_survey && cd tir_survey
echo "start $(date)"

awk -F'\t' '$2=="CL0173"{print $4}' "$CLANS" > tir_clan_names.txt
echo "TIR clan families (clans file): $(tr '\n' ' ' < tir_clan_names.txt)"
# the clans file can be newer than Pfam-A.hmm: keep only families present in this Pfam release
grep "^NAME " $PFAM | awk '{print $2}' | grep -Fx -f tir_clan_names.txt > tir_clan_names.present.txt
echo "TIR clan families in this Pfam-A.hmm: $(tr '\n' ' ' < tir_clan_names.present.txt)"
hmmfetch -f $PFAM tir_clan_names.present.txt > tir_clan.hmm
cat $PROT/*.faa > all_45.faa
hmmsearch --cut_ga --cpu $CPU --noali --domtblout tir_clan_hits.domtbl tir_clan.hmm all_45.faa > /dev/null
grep -v '^#' tir_clan_hits.domtbl | awk '{print $1}' | sort -u > tir_ids.txt
python3 - <<'PY'
ids = set(l.strip() for l in open("tir_ids.txt")); keep = False
with open("all_45.faa") as f, open("tir_proteins.faa", "w") as o:
    for line in f:
        if line.startswith(">"): keep = line[1:].split()[0] in ids
        if keep: o.write(line)
PY
rm all_45.faa
echo "TIR proteins: $(grep -c '^>' tir_proteins.faa)  $(date)"

hmmsearch --cut_ga --cpu $CPU --noali --domtblout pfamA_vs_tir.domtbl $PFAM tir_proteins.faa > /dev/null

# TIR domains (Pfam TIR_2 model: it matches all plant TIRs here, including divergent ones that
# PF01582 misses) + RPS4 TIR (Arabidopsis, UniProt Q9XGM3, residues 10-180; catalytic E88) as reference
python3 - <<'PY'
seq, name = {}, None
for line in open("tir_proteins.faa"):
    line = line.strip()
    if line.startswith(">"): name = line[1:].split()[0]; seq[name] = []
    else: seq[name].append(line)
seq = {k: "".join(v) for k, v in seq.items()}
rps4 = ("METSSISTVEDKPPQHQVFINFRGADLRRRFVSHLVTALKLNNINVFIDDYEDRGQPLDV"
        "LLKRIEESKIVLAIFSGNYTESVWCVRELEKIKDCTDEGTLVAIPIFYKLEPSTVRDLKG"
        "KFGDRFRSMAKGDERKKKWKEAFNLIPNIMGIIIDKKSVESEKVNEIVKAVKTALTGIPP")
assert rps4[87] == "E"
n = 0
with open("tir_domains.faa", "w") as o:
    o.write(">RPS4_ref\n" + rps4[9:180] + "\n")
    for line in open("pfamA_vs_tir.domtbl"):
        if line.startswith("#"): continue
        c = line.split()
        if c[3] != "TIR_2" or float(c[12]) > 1e-3: continue
        s, e = int(c[19]), int(c[20])
        o.write(f">{c[0]}/{s}-{e}\n{seq[c[0]][s-1:e]}\n"); n += 1
print("TIR_2 domains written:", n)
PY
hmmfetch $PFAM TIR_2 > TIR_2.hmm
hmmalign --outformat afa TIR_2.hmm tir_domains.faa > tir_domains.afa
python3 "$HERE/tir_survey.py" pfamA_vs_tir.domtbl "$CLANS" tir_domains.afa RPS4_ref 10 tir_survey
echo "done $(date)"
