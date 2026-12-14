#!/usr/bin/env bash
# Classe les paires d'un run selon les amorces trouvées au début de R1 et R2.
# Usage : classer_paires.sh SRR...
run=$1
awk -F'\t' '
  FILENAME=="ref/F18_nom.tsv" { F[$1]=$2; next }
  FILENAME=="ref/R18_nom.tsv" { R[$1]=$2; next }
  {
    a = F[$1]; b = R[$2]
    if (a && b && a==b)      cat["meme_amplicon"]++
    else if (a && b)       { cat["amplicons_differents"]++; combo[a "->" b]++ }
    else if (a)              cat["seulement_R1"]++
    else if (b)              cat["seulement_R2"]++
    else                     cat["aucune_amorce"]++
  }
  END {
    for (k in cat)   print "categorie:" k, cat[k]
    for (k in combo) print "combo:" k, combo[k]
  }' ref/F18_nom.tsv ref/R18_nom.tsv \
  <(paste <(zcat raw/fastq/${run}_1.fastq.gz | awk 'NR%4==2{print substr($0,1,18)}') \
          <(zcat raw/fastq/${run}_2.fastq.gz | awk 'NR%4==2{print substr($0,1,18)}')) \
  | sort -k2,2nr
