#!/usr/bin/env python3
"""Figure finale : profondeur (log10) par gène et statut R/S/ND par médicament, par échantillon."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

out = Path("results/summary")

# 1) Charge la matrice de profondeur (échantillons x gènes) et les statuts R/S/ND
depth = pd.read_csv(out / "profondeur_par_gene.tsv", sep="\t", index_col=0)
status = pd.read_csv(out / "statut_R_S_ND.tsv", sep="\t", index_col=0)

# 2) Ordonne les échantillons par profondeur médiane décroissante (lecture facilitée)
order = depth.median(axis=1).sort_values(ascending=False).index
depth, status = depth.loc[order], status.reindex(order)

# 3) Garde les 25 gènes les mieux couverts pour une figure lisible
genes = depth.median().sort_values(ascending=False).index[:25]
logd = np.log10(depth[genes].fillna(0) + 1)

fig, ax = plt.subplots(1, 2, figsize=(14, 10), gridspec_kw={"width_ratios": [2, 1]})

# 4) Panneau A : profondeur log10(x+1) par gène
im = ax[0].imshow(logd.values, aspect="auto", cmap="viridis")
ax[0].set_xticks(range(len(genes))); ax[0].set_xticklabels(genes, rotation=90)
ax[0].set_yticks([]); ax[0].set_ylabel(f"{len(depth)} échantillons (profondeur décroissante)")
ax[0].set_title("A. Profondeur médiane par gène")
plt.colorbar(im, ax=ax[0], label="log10(profondeur + 1)", shrink=0.6)

# 5) Panneau B : statut R/S/ND par médicament (R rouge, S vert, ND gris)
code = status.replace({"S": 0, "R": 1, "ND": 2}).astype(int)
ax[1].imshow(code.values, aspect="auto", cmap=ListedColormap(["#55A868", "#C44E52", "#BBBBBB"]), vmin=0, vmax=2)
ax[1].set_xticks(range(status.shape[1])); ax[1].set_xticklabels(status.columns, rotation=90)
ax[1].set_yticks([]); ax[1].set_title("B. Statut par médicament (seuil 5x)")
ax[1].legend(handles=[Patch(color=c, label=l) for c, l in
             [("#C44E52", "R"), ("#55A868", "S"), ("#BBBBBB", "ND")]], loc="upper right", fontsize=8)

plt.tight_layout(); plt.savefig(out / "heatmaps_finales.png", dpi=300)
print("figure:", out / "heatmaps_finales.png")
