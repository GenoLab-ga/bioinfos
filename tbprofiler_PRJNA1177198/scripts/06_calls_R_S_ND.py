#!/usr/bin/env python3
"""Classe chaque échantillon x médicament en R / S / ND selon la profondeur du gène associé."""
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

MIN_DEPTH = 5  # profondeur minimale pour qualifier un gène « sensible »
out = Path("results/summary")

# Gène principal associé à chaque médicament (approximation : voir limites dans le rapport)
DRUG_GENE = {"rifampicin": "rpoB", "isoniazid": "katG", "ethambutol": "embB",
             "pyrazinamide": "pncA", "moxifloxacin": "gyrA", "levofloxacin": "gyrA",
             "bedaquiline": "Rv0678", "linezolid": "rplC", "amikacin": "rrs",
             "kanamycin": "rrs", "streptomycin": "rpsL", "ethionamide": "ethA"}

depth = pd.read_csv(out / "profondeur_par_gene.tsv", sep="\t", index_col=0)
calls = pd.read_csv("results/tbprofiler/collated.txt", sep="\t").set_index("sample")
print("Gènes absents des cibles:", [g for g in set(DRUG_GENE.values()) if g not in depth.columns])

rows = {}
for drug, gene in DRUG_GENE.items():
    covered = depth.get(gene, pd.Series(0, index=depth.index)).reindex(calls.index).fillna(0) >= MIN_DEPTH
    mutated = calls[drug].ne("-")
    rows[drug] = pd.Series("ND", index=calls.index).mask(covered, "S").mask(mutated, "R")
status = pd.DataFrame(rows)
status.to_csv(out / "statut_R_S_ND.tsv", sep="\t")
summary = status.apply(lambda s: s.value_counts()).fillna(0).astype(int).T.reindex(columns=["R", "S", "ND"], fill_value=0)
summary.to_csv(out / "resume_R_S_ND.tsv", sep="\t"); print(summary)

# Runs avec beaucoup de reads mais peu de profondeur (signale un défaut de couverture ciblée)
low = calls[(calls["num_reads_mapped"] >= 100000) & (depth["rpoB"].reindex(calls.index).fillna(0) < MIN_DEPTH)]
print(f"{len(low)} runs avec >=100 000 reads mais rpoB < {MIN_DEPTH}x")

summary.plot.barh(stacked=True, figsize=(7, 5), color={"R": "#C44E52", "S": "#55A868", "ND": "#BBBBBB"})
plt.gca().invert_yaxis(); plt.xlabel("Échantillons"); plt.title(f"Statut par médicament (seuil {MIN_DEPTH}x)")
plt.tight_layout(); plt.savefig(out / "statut_R_S_ND.png", dpi=300)
