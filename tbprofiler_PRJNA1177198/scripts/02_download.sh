#!/usr/bin/env bash
# scripts/02_download.sh — téléchargement ENA parallèle, reprise + MD5
set -euo pipefail
cd "$HOME/projects/tbprofiler_PRJNA1177198"

# Espace disque : prévoir ~2x (FASTQ + BAM/VCF intermédiaires)
df -h --output=avail . | tail -1

# Liste run / URL / md5 (colonnes lues par nom d'en-tête)
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next}
  {print $h["run_accession"]"\t"$h["fastq_ftp"]"\t"$h["fastq_md5"]}' \
  metadata/runinfo.tsv > metadata/download_list.tsv

fetch_one() {
  run=$1; url=$2; md5=$3
  out="data/fastq/${run}.fastq.gz"
  # Déjà présent et valide : on saute
  if [ -f "$out" ] && [ "$(md5sum "$out" | cut -d' ' -f1)" = "$md5" ]; then return 0; fi
  for try in 1 2 3; do
    curl -fsSL -C - --retry 3 "https://${url}" -o "$out" || continue
    [ "$(md5sum "$out" | cut -d' ' -f1)" = "$md5" ] && return 0
    rm -f "$out"
  done
  echo -e "${run}\tECHEC" >> logs/download_failed.tsv
}
export -f fetch_one

: > logs/download_failed.tsv
# Un seul fichier FASTQ par run Nanopore (single-end) ; -P 4 flux simultanés
parallel -j 2 --colsep '\t' fetch_one {1} {2} {3} :::: metadata/download_list.tsv \
  2>&1 | tee logs/download.log

echo "Fichiers : $(ls data/fastq/*.fastq.gz | wc -l) / 277"
echo "Échecs   : $(wc -l < logs/download_failed.tsv)"
