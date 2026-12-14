#!/usr/bin/env python3
"""QC par gène (target_qc) + synthèse restreinte aux échantillons évaluables."""
import json
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

MIN_DEPTH = 10
KEY = ["rpoB", "katG", "fabG1", "gyrA", "embB", "pncA"]  # gènes clés de la résistance
out = Path("results/summary"); out.mkdir(parents=True, exist_ok=True)

rows = {}
for f in Path("results/tbprofiler/results").glob("*.results.json"):
    d = json.load(open(f))
    rows[d["id"]] = {t["target"]: t["median_depth"] for t in d["qc"]["target_qc"]}
depth = pd.DataFrame(rows).T.sort_index()
depth.to_csv(out / "profondeur_par_gene.tsv", sep="\t")
print("Gènes absents des cibles :", [g for g in KEY if g not in depth.columns])

key = [g for g in KEY if g in depth.columns]
ok = (depth[key].fillna(0) >= MIN_DEPTH).all(axis=1)
print(f"Évaluables (>= {MIN_DEPTH}x sur {key}) : {ok.sum()}/{len(ok)}")
print((depth[key].fillna(0) >= MIN_DEPTH).mean().round(2))

df = pd.read_csv("results/tbprofiler/collated.txt", sep="\t")
df["evaluable"] = df["sample"].map(ok).fillna(False)
df.to_csv(out / "tableau_complet_qc.tsv", sep="\t", index=False)
print(df.groupby("evaluable")["drtype"].value_counts().unstack(0).fillna(0).astype(int))

plt.figure(figsize=(9, 3.2))
(depth[key].clip(upper=300).fillna(0)).plot.box(ax=plt.gca(), color="#4C72B0")
plt.axhline(MIN_DEPTH, ls="--", c="k"); plt.ylabel("Profondeur médiane (×)")
plt.title("Profondeur par gène clé"); plt.tight_layout(); plt.savefig(out / "profondeur_genes.png", dpi=300)
