#!/usr/bin/env python3
"""Fusionne les haplotypes qui ne diffèrent que par une position masquée.
Usage : masquer_position.py AMPLICON POSITION      (position en 1-based)
Les fichiers d'origine sont conservés avec l'extension .orig
"""
import csv
import os
import shutil
import sys
from collections import defaultdict

amplicon, position = sys.argv[1], int(sys.argv[2])
dossier = f"results/dada2/{amplicon}"
fasta = f"{dossier}/haplotypes.fasta"
table = f"{dossier}/haplotypes_par_echantillon.tsv"

# Sauvegarde des fichiers d'origine (une seule fois)
for chemin in (fasta, table):
    if not os.path.exists(chemin + ".orig"):
        shutil.copy(chemin, chemin + ".orig")

# Lecture depuis les originaux
seq = {}
with open(fasta + ".orig") as f:
    for ligne in f:
        if ligne.startswith(">"):
            nom = ligne[1:].strip()
        else:
            seq[nom] = ligne.strip()

# Séquence masquée -> haplotype représentant (le plus abondant, donc le premier du FASTA)
representant = {}
nouveau = {}
for nom, s in seq.items():
    masquee = s[:position - 1] + "N" + s[position:]
    representant.setdefault(masquee, nom)
    nouveau[nom] = representant[masquee]

with open(fasta, "w") as out:
    for masquee, nom in representant.items():
        out.write(f">{nom}\n{masquee}\n")

# Nouveau tableau : somme des reads des haplotypes fusionnés
somme = defaultdict(int)
with open(table + ".orig") as f:
    for l in csv.DictReader(f, delimiter="\t"):
        somme[(l["run"], nouveau[l["haplotype"]])] += int(l["reads"])
with open(table, "w") as out:
    out.write("run\tamplicon\thaplotype\treads\n")
    for (run, hap), n in somme.items():
        out.write(f"{run}\t{amplicon}\t{hap}\t{n}\n")

print(f"{len(seq)} haplotypes -> {len(representant)} après masquage de la position {position}")
