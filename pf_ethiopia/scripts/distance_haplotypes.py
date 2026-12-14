#!/usr/bin/env python3
"""Pour un amplicon : distance entre les 2 haplotypes des échantillons à 2 haplotypes.
Usage : distance_haplotypes.py NOM_AMPLICON
"""
import csv
import statistics
import sys
from collections import Counter, defaultdict

amplicon = sys.argv[1]

# Séquence de chaque haplotype
seq = {}
with open(f"results/dada2/{amplicon}/haplotypes.fasta") as f:
    for ligne in f:
        if ligne.startswith(">"):
            nom = ligne[1:].strip()
        else:
            seq[nom] = ligne.strip()

# Haplotypes retenus par échantillon
par_run = defaultdict(list)
with open("results/haplotypes_filtres.tsv") as f:
    for l in csv.DictReader(f, delimiter="\t"):
        if l["amplicon"] == amplicon:
            par_run[l["run"]].append((float(l["fraction"]), l["haplotype"]))

distances = Counter()
minoritaires = []
for run, haps in par_run.items():
    if len(haps) != 2:
        continue
    haps.sort(reverse=True)
    a, b = seq[haps[0][1]], seq[haps[1][1]]
    if len(a) != len(b):
        distances["indel"] += 1
    else:
        distances[str(sum(x != y for x, y in zip(a, b)))] += 1
    minoritaires.append(haps[1][0])

print(f"== {amplicon} : {len(minoritaires)} échantillons à 2 haplotypes ==")
print("fraction minoritaire médiane :", round(statistics.median(minoritaires), 3))
print("différences entre les 2 haplotypes -> nb d'échantillons :")
for k, v in sorted(distances.items(), key=lambda x: -x[1])[:8]:
    print(" ", k, v)
