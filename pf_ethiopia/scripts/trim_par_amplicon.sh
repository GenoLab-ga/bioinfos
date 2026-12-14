#!/usr/bin/env bash
# Retire les amorces (cutadapt) et range les reads dans un dossier par amplicon.
# Usage : trim_par_amplicon.sh liste_runs.txt
set -euo pipefail

liste=$1

# Un dossier par amplicon (le nom vient du fichier d'amorces)
for amplicon in $(cut -f1 ref/pfsmarrter_primers.tsv); do
    mkdir -p "trimmed/$amplicon"
done

while read -r run; do
    cutadapt -e 0.1 -j 4 --pair-adapters --discard-untrimmed \
        -g file:ref/adapt_R1.fasta -G file:ref/adapt_R2.fasta \
        -o "trimmed/{name}/${run}.1.fastq.gz" \
        -p "trimmed/{name}/${run}.2.fastq.gz" \
        "raw/fastq/${run}_1.fastq.gz" "raw/fastq/${run}_2.fastq.gz" \
        > "logs/trim_${run}.txt"
    echo "OK $run"
done < "$liste"
