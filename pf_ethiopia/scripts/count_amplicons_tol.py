#!/usr/bin/env python3
"""Comme count_amplicons.py, mais tolère jusqu'à MAX_MM substitutions dans l'amorce.

Usage : count_amplicons_tol.py liste_runs.txt sortie.tsv
"""
import gzip
import sys
from multiprocessing import Pool

N = 18        # bases du début du read comparées à l'amorce
MAX_MM = 2    # substitutions tolérées

noms = []
par_F = {}
par_R = {}
for ligne in open("ref/pfsmarrter_primers.tsv"):
    nom, f, r = ligne.rstrip("\n").split("\t")
    noms.append(nom)
    par_F[f[:N]] = nom
    par_R[r[:N]] = nom


def trouver(debut, table):
    """Renvoie l'amplicon dont l'amorce ressemble le plus au début du read, ou None."""
    exact = table.get(debut)
    if exact is not None:
        return exact
    candidats = []
    for amorce, nom in table.items():
        diff = sum(a != b for a, b in zip(debut, amorce))
        if diff <= MAX_MM:
            candidats.append((diff, nom))
    if not candidats:
        return None
    candidats.sort()
    # Si les deux meilleurs candidats sont à égalité et différents : ambigu, on rejette
    if len(candidats) > 1 and candidats[0][0] == candidats[1][0] and candidats[0][1] != candidats[1][1]:
        return None
    return candidats[0][1]


def compter(run):
    compte = dict.fromkeys(noms, 0)
    total = 0
    with gzip.open(f"raw/fastq/{run}_1.fastq.gz", "rt") as r1, \
         gzip.open(f"raw/fastq/{run}_2.fastq.gz", "rt") as r2:
        for i, (l1, l2) in enumerate(zip(r1, r2)):
            if i % 4 != 1:
                continue
            total += 1
            a1 = trouver(l1[:N], par_F)
            a2 = trouver(l2[:N], par_R)
            if a1 is not None and a1 == a2:
                compte[a1] += 1
    return run, total, compte


if __name__ == "__main__":
    runs = [l.strip() for l in open(sys.argv[1]) if l.strip()]
    with Pool(4) as pool, open(sys.argv[2], "w") as sortie:
        sortie.write("run\ttotal_paires\tpaires_assignees\t" + "\t".join(noms) + "\n")
        for run, total, compte in pool.imap(compter, runs):
            assignees = sum(compte.values())
            valeurs = "\t".join(str(compte[n]) for n in noms)
            sortie.write(f"{run}\t{total}\t{assignees}\t{valeurs}\n")
            print(run, total, assignees, flush=True)
