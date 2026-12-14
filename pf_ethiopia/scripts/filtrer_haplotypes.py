#!/usr/bin/env python3
"""Filtre les haplotypes DADA2 et résume la diversité par échantillon."""
import csv
from collections import Counter, defaultdict

PROFONDEUR_MIN = 50   # reads minimum par échantillon et par locus
READS_MIN = 10        # reads minimum pour retenir un haplotype
FRACTION_MIN = 0.02   # fraction minimale des reads de l'échantillon

amplicons = ["AMA1"] + [f"HeOME_{x}" for x in "ABCDEFGH"]
retenus = []

for amplicon in amplicons:
    dossier = f"results/dada2/{amplicon}"

    # Longueur de chaque haplotype (lue dans le FASTA)
    longueur = {}
    with open(f"{dossier}/haplotypes.fasta") as f:
        for ligne in f:
            if ligne.startswith(">"):
                nom = ligne[1:].strip()
            else:
                longueur[nom] = len(ligne.strip())

    with open(f"{dossier}/haplotypes_par_echantillon.tsv") as f:
        table = list(csv.DictReader(f, delimiter="\t"))

    # Longueur modale, pondérée par le nombre de reads
    lectures = Counter()
    for l in table:
        lectures[longueur[l["haplotype"]]] += int(l["reads"])
    modale = lectures.most_common(1)[0][0]

    # 1) On écarte les longueurs aberrantes
    gardes = [l for l in table if 0.8 * modale <= longueur[l["haplotype"]] <= 1.3 * modale]

    # 2) Filtre par échantillon
    par_echantillon = defaultdict(list)
    for l in gardes:
        par_echantillon[l["run"]].append(l)
    for run, haps in par_echantillon.items():
        total = sum(int(h["reads"]) for h in haps)
        if total < PROFONDEUR_MIN:
            continue
        for h in haps:
            n = int(h["reads"])
            if n >= READS_MIN and n / total >= FRACTION_MIN:
                retenus.append((run, amplicon, h["haplotype"], n, round(n / total, 4)))

# Écriture du tableau filtré
with open("results/haplotypes_filtres.tsv", "w") as out:
    out.write("run\tamplicon\thaplotype\treads\tfraction\n")
    for l in retenus:
        out.write("\t".join(str(x) for x in l) + "\n")

# Résumé
par_run = defaultdict(lambda: defaultdict(set))   # run -> amplicon -> haplotypes
for run, amp, hap, n, frac in retenus:
    par_run[run][amp].add(hap)

print("amplicon\téchantillons\thaplotypes retenus")
for amp in amplicons:
    echs = [r for r in par_run if amp in par_run[r]]
    haps = {h for r in echs for h in par_run[r][amp]}
    print(f"{amp}\t{len(echs)}\t{len(haps)}")

print("\nNb de loci genotypés par échantillon -> nb d'échantillons")
for k, v in sorted(Counter(len(par_run[r]) for r in par_run).items()):
    print(k, v)

print("\nNb max d'haplotypes sur un locus (indicatif de polyclonalité) -> nb d'échantillons")
for k, v in sorted(Counter(max(len(x) for x in par_run[r].values()) for r in par_run).items()):
    print(k, v)
