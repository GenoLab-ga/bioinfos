#!/usr/bin/env python3
"""Résume le tableau de comptage : taux d'assignation, couverture par amplicon."""
import csv
import statistics

SEUIL = 100  # paires minimum par amplicon pour le considérer genotypable

with open("qc/amplicon_counts.tsv") as f:
    table = list(csv.DictReader(f, delimiter="\t"))

amplicons = [c for c in table[0] if c not in ("run", "total_paires", "paires_assignees")]

# 1) Taux d'assignation par échantillon
for ligne in table:
    ligne["taux"] = int(ligne["paires_assignees"]) / int(ligne["total_paires"])
table.sort(key=lambda l: l["taux"])
print("== 10 échantillons au taux d'assignation le plus bas ==")
for l in table[:10]:
    print(l["run"], l["total_paires"], l["paires_assignees"], f"{100*l['taux']:.1f}%")

# 2) Couverture par amplicon
print(f"\n== Par amplicon : médiane de paires, et nb d'échantillons < {SEUIL} ==")
for a in amplicons:
    valeurs = [int(l[a]) for l in table]
    faibles = sum(v < SEUIL for v in valeurs)
    print(f"{a}\t{statistics.median(valeurs):.0f}\t{faibles}")

# 3) Échantillons avec les 24 amplicons >= seuil
complets = sum(all(int(l[a]) >= SEUIL for a in amplicons) for l in table)
print(f"\nÉchantillons avec les {len(amplicons)} amplicons >= {SEUIL} paires : {complets} / {len(table)}")
