#!/usr/bin/env python3
"""Génotype par échantillon et par codon, puis prévalence par marqueur.

Entrée  : qc/codons.tsv
Sorties : qc/genotypes.tsv (un génotype par échantillon et par codon)
          et un tableau de prévalence affiché à l'écran.
"""
import csv
from collections import defaultdict

PROFONDEUR_MIN = 20   # fragments minimum pour genotyper un codon
FRACTION_MIN = 0.05   # fraction minimale pour retenir un allèle
N_MIN = 10            # fragments minimum pour retenir un allèle

# Acide aminé sauvage (le sauvage de DHPS 437 est A, la référence 3D7 porte G)
SAUVAGE = {
    ("K13", 441): "P", ("K13", 446): "F", ("K13", 458): "N", ("K13", 469): "C",
    ("K13", 476): "M", ("K13", 493): "Y", ("K13", 539): "R", ("K13", 543): "I",
    ("K13", 553): "P", ("K13", 561): "R", ("K13", 574): "P", ("K13", 580): "C",
    ("K13", 622): "R", ("K13", 675): "A", ("CRT", 76): "K", ("MDR1", 86): "N",
    ("MDR1", 184): "Y", ("MDR1", 1246): "D", ("DHFR", 51): "N", ("DHFR", 59): "C",
    ("DHFR", 108): "S", ("DHFR", 164): "I", ("DHPS", 437): "A", ("DHPS", 540): "K",
    ("DHPS", 581): "A", ("DHPS", 613): "A",
}

# Regroupe les comptes par (échantillon, gène, position) puis par acide aminé
comptes = defaultdict(lambda: defaultdict(int))
runs = []
with open("qc/codons.tsv") as f:
    for l in csv.DictReader(f, delimiter="\t"):
        cle = (l["run"], l["gene"], int(l["aa_pos"]))
        comptes[cle][l["aa"]] += int(l["n_fragments"])
        if l["run"] not in runs:
            runs.append(l["run"])

# Génotype de chaque échantillon à chaque codon
stats = defaultdict(lambda: {"genotype": 0, "sauvage": 0, "mutant": 0, "mixte": 0})
with open("qc/genotypes.tsv", "w") as out:
    out.write("run\tgene\taa_pos\tprofondeur\tgenotype\tclasse\n")
    for (run, gene, pos), aas in comptes.items():
        aas = {a: n for a, n in aas.items() if a not in ("*", "X")}
        profondeur = sum(aas.values())
        if profondeur < PROFONDEUR_MIN:
            out.write(f"{run}\t{gene}\t{pos}\t{profondeur}\tNA\tnon_genotype\n")
            continue
        retenus = sorted((a for a, n in aas.items()
                          if n >= N_MIN and n / profondeur >= FRACTION_MIN),
                         key=lambda a: -aas[a])
        if not retenus:
            continue
        sauvage = SAUVAGE[(gene, pos)]
        if retenus == [sauvage]:
            classe = "sauvage"
        elif sauvage in retenus:
            classe = "mixte"
        else:
            classe = "mutant"
        out.write(f"{run}\t{gene}\t{pos}\t{profondeur}\t{'/'.join(retenus)}\t{classe}\n")
        s = stats[(gene, pos)]
        s["genotype"] += 1
        s[classe] += 1

print(f"Seuils : profondeur >= {PROFONDEUR_MIN}, fraction >= {FRACTION_MIN}, n >= {N_MIN}")
print("marqueur\tgenotypes\tsauvage\tmutant\tmixte\t%mutant_ou_mixte")
for (gene, pos), s in sorted(stats.items(), key=lambda x: (x[0][0], x[0][1])):
    sauvage = SAUVAGE[(gene, pos)]
    pct = 100 * (s["mutant"] + s["mixte"]) / s["genotype"]
    print(f"{gene}{sauvage}{pos}\t{s['genotype']}\t{s['sauvage']}\t{s['mutant']}\t{s['mixte']}\t{pct:.1f}")
