#!/usr/bin/env python3
"""Lit les XML BioSample (meta/lot_*.xml) et écrit meta/biosamples.tsv (un échantillon par ligne)."""
import glob
import xml.etree.ElementTree as ET
from collections import Counter

lignes = []
for chemin in sorted(glob.glob("meta/lot_*.xml")):
    for bs in ET.parse(chemin).getroot().iter("BioSample"):
        fiche = {"sample": bs.get("accession")}
        for a in bs.iter("Attribute"):
            nom = a.get("harmonized_name") or a.get("attribute_name")
            fiche[nom] = (a.text or "").strip()
        lignes.append(fiche)

colonnes = ["sample"] + sorted({c for l in lignes for c in l if c != "sample"})
with open("meta/biosamples.tsv", "w") as out:
    out.write("\t".join(colonnes) + "\n")
    for l in lignes:
        out.write("\t".join(l.get(c, "") for c in colonnes) + "\n")

print(len(lignes), "échantillons")
for c in colonnes[1:]:
    valeurs = Counter(l.get(c, "") for l in lignes)
    if len(valeurs) <= 12:
        print(f"{c}: {dict(valeurs)}")
    else:
        print(f"{c}: {len(valeurs)} valeurs distinctes, ex. {list(valeurs)[:3]}")
