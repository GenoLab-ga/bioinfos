#!/usr/bin/env python3
"""Compte les paires de reads par amplicon et par échantillon.

Usage : count_amplicons.py liste_runs.txt sortie.tsv
"""
import gzip
import sys
from multiprocessing import Pool

N = 18  # nombre de bases du début du read comparées à l'amorce

# Lecture du tableau d'amorces : nom, amorce F, amorce R
noms = []
par_F = {}   # début de l'amorce F -> nom de l'amplicon
par_R = {}   # début de l'amorce R -> nom de l'amplicon
for ligne in open("ref/pfsmarrter_primers.tsv"):
    nom, f, r = ligne.rstrip("\n").split("\t")
    noms.append(nom)
    par_F[f[:N]] = nom
    par_R[r[:N]] = nom


def compter(run):
    """Parcourt les deux FASTQ d'un run et compte les paires par amplicon."""
    compte = dict.fromkeys(noms, 0)
    total = 0
    with gzip.open(f"raw/fastq/{run}_1.fastq.gz", "rt") as r1, \
         gzip.open(f"raw/fastq/{run}_2.fastq.gz", "rt") as r2:
        for i, (l1, l2) in enumerate(zip(r1, r2)):
            if i % 4 != 1:            # on ne garde que la ligne de séquence
                continue
            total += 1
            a1 = par_F.get(l1[:N])
            a2 = par_R.get(l2[:N])
            if a1 is not None and a1 == a2:
                compte[a1] += 1
    return run, total, compte


if __name__ == "__main__":
    runs = [l.strip() for l in open(sys.argv[1]) if l.strip()]
    with Pool(6) as pool, open(sys.argv[2], "w") as sortie:
        sortie.write("run\ttotal_paires\tpaires_assignees\t" + "\t".join(noms) + "\n")
        for run, total, compte in pool.imap(compter, runs):
            assignees = sum(compte.values())
            valeurs = "\t".join(str(compte[n]) for n in noms)
            sortie.write(f"{run}\t{total}\t{assignees}\t{valeurs}\n")
            print(run, total, assignees, flush=True)
