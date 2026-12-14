#!/usr/bin/env bash
# Pour chaque run : retire les amorces (cutadapt), aligne sur Pf3D7, produit un BAM trié.
# Usage : alignement.sh liste_runs.txt
set -euo pipefail

liste=$1
ref=ref/Pf3D7.fna
mkdir -p aln qc/flagstat

while read -r run; do
    # Reprise : on saute les runs dont le BAM existe déjà
    if [[ -s aln/$run.bam.bai ]]; then
        continue
    fi

    tmp=aln/tmp_$run
    mkdir -p "$tmp"

    # 1) Retrait des amorces ; les paires sans amorce reconnue sont écartées
    cutadapt -e 0.1 -j 4 --pair-adapters --discard-untrimmed \
        -g file:ref/adapt_R1.fasta -G file:ref/adapt_R2.fasta \
        -o "$tmp/{name}.1.fastq.gz" -p "$tmp/{name}.2.fastq.gz" \
        "raw/fastq/${run}_1.fastq.gz" "raw/fastq/${run}_2.fastq.gz" \
        > "$tmp/cutadapt.txt"

    # 2) Regroupement des 24 amplicons en un seul couple R1/R2
    cat "$tmp"/*.1.fastq.gz > "$tmp/R1.fastq.gz"
    cat "$tmp"/*.2.fastq.gz > "$tmp/R2.fastq.gz"

    # 3) Alignement, tri et index
    bwa-mem2 mem -t 6 -R "@RG\tID:$run\tSM:$run" "$ref" "$tmp/R1.fastq.gz" "$tmp/R2.fastq.gz" 2> "$tmp/bwa.log" \
        | samtools sort -@ 2 -o "aln/$run.bam" -
    samtools index "aln/$run.bam"
    samtools flagstat "aln/$run.bam" > "qc/flagstat/$run.txt"

    rm -rf "$tmp"
    echo "OK $run"
done < "$liste"
