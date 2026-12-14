#!/usr/bin/env python3
"""Pour un amplicon : position et substitution des échantillons à 2 haplotypes différant d'une base.
Usage : positions_variants.py NOM_AMPLICON
"""
import csv
import sys
from collections import Counter, defaultdict

amplicon = sys.argv[1]

seq = {}
with open(f"results/dada2/{amplicon}/haplotypes.fasta") as f:
    for ligne in f:
        if ligne.startswith(">"):
            nom = ligne[1:].strip()
        else:
            seq[nom] = ligne.strip()

par_run = defaultdict(list)
with open("results/haplotypes_filtres.tsv") as f:
    for l in csv.DictReader(f, delimiter="\t"):
        if l["amplicon"] == amplicon:
            par_run[l["run"]].append((float(l["fraction"]), l["haplotype"]))

positions = Counter()
substitutions = Counter()
for run, haps in par_run.items():
    if len(haps) != 2:
        continue
    haps.sort(reverse=True)
    a, b = seq[haps[0][1]], seq[haps[1][1]]
    if len(a) != len(b):
        continue
    diff = [i for i, (x, y) in enumerate(zip(a, b)) if x != y]
    if len(diff) == 1:
        i = diff[0]
        positions[i + 1] += 1                      # position dans l'amplicon (1-based)
        substitutions[f"{a[i]}>{b[i]}"] += 1       # base dominante > base minoritaire

print(f"== {amplicon} : variants à 1 base ==")
print("positions les plus fréquentes :", positions.most_common(6))
print("substitutions :", substitutions.most_common(6))
