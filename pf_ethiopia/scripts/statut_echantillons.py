#!/usr/bin/env python3
"""Attribue un statut QC à chaque échantillon à partir de qc/amplicon_counts.tsv.

EXCLU          : moins de 1000 paires assignées (trop peu pour genotyper)
A_SURVEILLER   : taux d'assignation < 50 %, ou au moins un amplicon < 100 paires
OK             : le reste
"""
import csv
from collections import Counter

SEUIL_PAIRES = 100       # paires minimum par amplicon
SEUIL_ASSIGNEES = 1000   # paires assignées minimum par échantillon
SEUIL_TAUX = 0.5         # taux d'assignation minimum

with open("qc/amplicon_counts.tsv") as f:
    lignes = list(csv.DictReader(f, delimiter="\t"))
amplicons = [c for c in lignes[0] if c not in ("run", "total_paires", "paires_assignees")]

resultats = []
for l in lignes:
    total = int(l["total_paires"])
    assignees = int(l["paires_assignees"])
    taux = assignees / total if total else 0
    n_ok = sum(int(l[a]) >= SEUIL_PAIRES for a in amplicons)
    manquants = [a for a in amplicons if int(l[a]) < SEUIL_PAIRES]

    if assignees < SEUIL_ASSIGNEES:
        statut = "EXCLU"
    elif taux < SEUIL_TAUX or n_ok < len(amplicons):
        statut = "A_SURVEILLER"
    else:
        statut = "OK"
    resultats.append((l["run"], total, assignees, round(taux, 3), n_ok, statut, ",".join(manquants)))

with open("qc/statut_echantillons.tsv", "w") as sortie:
    sortie.write("run\ttotal_paires\tassignees\ttaux\tn_amplicons_ok\tstatut\tamplicons_faibles\n")
    for r in resultats:
        sortie.write("\t".join(str(x) for x in r) + "\n")

print(Counter(r[5] for r in resultats))
print("EXCLU :", [r[0] for r in resultats if r[5] == "EXCLU"])
