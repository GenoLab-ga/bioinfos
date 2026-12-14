#!/usr/bin/env python3
"""Synthèse TBProfiler (tNGS Nanopore) : tableaux + figures."""
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

out = Path("results/summary"); out.mkdir(parents=True, exist_ok=True)
df = pd.read_csv("results/tbprofiler/collated.txt", sep="\t")
meta = ["sample", "main_lineage", "sub_lineage", "spoligotype", "drtype",
        "target_median_depth", "pct_reads_mapped", "num_reads_mapped", "num_dr_variants", "num_other_variants"]
drugs = [c for c in df.columns if c not in meta]
df["main_lineage"] = df["main_lineage"].fillna("non assigné")

# Résistant = mutation rapportée (valeur différente de "-")
res = df[drugs].apply(lambda s: s.ne("-") & s.notna())
freq = res.sum().sort_values(ascending=False)
df.assign(n_drugs_R=res.sum(axis=1)).to_csv(out / "tableau_complet.tsv", sep="\t", index=False)
freq.rename("n_R").to_csv(out / "resistance_par_medicament.tsv", sep="\t")
print(df["drtype"].value_counts(), "\n", freq[freq > 0], "\n", df["target_median_depth"].describe())

fig, ax = plt.subplots(2, 2, figsize=(12, 9))
df["main_lineage"].value_counts().plot.bar(ax=ax[0, 0], color="#4C72B0"); ax[0, 0].set_title("Lignées")
order = ["Susceptible", "HR-TB", "RR-TB", "MDR-TB", "Pre-XDR-TB", "XDR-TB", "Other"]
df["drtype"].value_counts().reindex([o for o in order if o in set(df["drtype"])]).plot.bar(ax=ax[0, 1], color="#C44E52")
ax[0, 1].set_title("Profil de résistance")
(100 * freq[freq > 0] / len(df)).plot.barh(ax=ax[1, 0], color="#55A868"); ax[1, 0].invert_yaxis()
ax[1, 0].set_title("Résistance par médicament"); ax[1, 0].set_xlabel("% d'échantillons")
df["target_median_depth"].plot.hist(bins=30, ax=ax[1, 1], color="grey"); ax[1, 1].axvline(10, ls="--", c="k")
ax[1, 1].set_title("Profondeur médiane (cibles)"); ax[1, 1].set_xlabel("×")
for a in ax[0]: a.set_ylabel("Échantillons"); a.tick_params(axis="x", rotation=45)
plt.tight_layout(); plt.savefig(out / "synthese.png", dpi=300)
