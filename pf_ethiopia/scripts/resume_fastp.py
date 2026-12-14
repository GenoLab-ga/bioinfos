#!/usr/bin/env python3
"""Résume les rapports fastp : reads avant/après filtre, triés par nombre de reads."""
import glob
import json
import os

lignes = []
for chemin in glob.glob("qc/fastp/*.json"):
    run = os.path.basename(chemin).replace(".json", "")
    d = json.load(open(chemin))
    avant = d["summary"]["before_filtering"]["total_reads"]
    apres = d["summary"]["after_filtering"]["total_reads"]
    q30 = d["summary"]["before_filtering"]["q30_rate"]
    lignes.append((run, avant, apres, q30))

lignes.sort(key=lambda x: x[1])
print("run\treads_avant\treads_apres\tq30")
for run, avant, apres, q30 in lignes[:15]:
    print(f"{run}\t{avant}\t{apres}\t{q30:.3f}")
