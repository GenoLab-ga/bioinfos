#!/usr/bin/env bash
# Lance fastp (rapport seul) sur chaque run de la liste fournie.
# Usage : qc_fastp.sh liste_runs.txt
set -euo pipefail

liste=$1                 # un identifiant SRR par ligne
fastq=raw/fastq          # dossier des FASTQ
sortie=qc/fastp          # dossier des rapports

while read -r run; do
    # Si le rapport existe déjà, on passe au suivant (permet de relancer)
    if [[ -s $sortie/$run.json ]]; then
        continue
    fi

    fastp \
        -i "$fastq/${run}_1.fastq.gz" \
        -I "$fastq/${run}_2.fastq.gz" \
        --disable_adapter_trimming \
        -q 20 -l 50 \
        --thread 6 \
        -j "$sortie/$run.json" \
        -h "$sortie/$run.html" \
        2> "$sortie/$run.log"

    echo "OK $run"
done < "$liste"
