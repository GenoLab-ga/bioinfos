#!/usr/bin/env bash
# Lance DADA2 sur les amplicons de diversité restants.
set -uo pipefail

for amplicon in HeOME_B HeOME_C HeOME_D HeOME_E HeOME_F HeOME_G HeOME_H AMA1; do
    Rscript scripts/dada2_amplicon.R "$amplicon" > "logs/dada2_${amplicon}.log" 2>&1
    echo "FIN $amplicon"
done
