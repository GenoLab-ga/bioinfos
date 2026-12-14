#!/usr/bin/env bash
# scripts/01_metadata.sh — structure du projet + métadonnées ENA
set -euo pipefail

ACC="PRJNA1177198"
PROJ="$HOME/projects/tbprofiler_${ACC}"

mkdir -p "$PROJ"/{metadata,data/fastq,results/{tbprofiler,collate},figures,logs,scripts}
cd "$PROJ"
[ -d .git ] || git init -q

curl -fsSL "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${ACC}&result=read_run&fields=run_accession,sample_accession,instrument_platform,library_layout,base_count,fastq_ftp,fastq_md5&format=tsv&download=true" \
  -o metadata/runinfo.tsv

echo "Runs : $(($(wc -l < metadata/runinfo.tsv) - 1))"
echo "Plateformes :"; cut -f3 metadata/runinfo.tsv | tail -n +2 | sort | uniq -c
awk -F'\t' 'NR>1{s+=$5} END{printf "Total : %.1f Gb\n", s/1e9}' metadata/runinfo.tsv
