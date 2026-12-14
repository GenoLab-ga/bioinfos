# Profil de résistance de M. tuberculosis à partir de données tNGS Nanopore (PRJNA1177198)

Ce dépôt contient le pipeline utilisé pour profiler la résistance aux antituberculeux dans le projet ENA/SRA PRJNA1177198, une étude indienne de séquençage ciblé (Deeplex Myc-TB, Oxford Nanopore MinION) sur des crachats et des cultures de patients tuberculeux.

## Données

277 runs ont été téléchargés depuis l'ENA et le SRA (environ 15 Go). Les lectures sont des amplicons Nanopore, avec une profondeur très variable d'un run à l'autre.

## Pipeline

1. Téléchargement et contrôle d'intégrité (`gzip -t`, nouveau téléchargement avec `prefetch` pour les fichiers tronqués).
2. Tri préalable par taux d'alignement sur H37Rv avec minimap2 (`-ax map-ont`).
3. Profilage avec TBProfiler (`--platform nanopore`, base WHO v2+) pour les runs ayant au moins 1 000 reads (50 % d'alignement) ou, pour les runs de faible qualité, au moins 5 000 reads (10 à 50 %).
4. Contrôle qualité par gène : profondeur médiane de rpoB, katG, gyrA, embB et pncA lue dans `qc.target_qc` de chaque JSON.
5. Statut par échantillon et par médicament : R si une mutation est appelée, S si le gène principal est couvert à 5x ou plus sans mutation, ND dans les autres cas.

Les scripts sont dans `scripts/` (04 à 07 pour les tableaux et figures).

## Installation

    mamba env create -f environment.yml
    conda activate tbprofiler_env
    tb-profiler update_tbdb

## Résultats

Sur 277 runs, 93 ont moins de 10 % de reads alignés (échecs de librairie), 3 sont trop courts et 179 ont été profilés. Seuls 18 de ces 179 dépassent 10x sur les cinq gènes clés.

Pour la rifampicine, 94 échantillons portent une mutation, 24 sont sensibles avec une couverture suffisante et 61 ne sont pas évaluables. Les mutations dominantes sont rpoB p.Ser450Leu (rifampicine), katG p.Ser315Thr (isoniazide) et gyrA p.Ala90Val ou p.Asp94Gly (fluoroquinolones). Parmi les échantillons assignés à une lignée, la lignée 4 est la plus fréquente (13), devant la lignée 1 (12) et la lignée 2 (7). Cette comparaison reste fragile, car 130 échantillons n'ont aucune lignée.

## Limites

- La profondeur est faible pour la majorité des runs, ce qui rend le statut sensible non fiable sans contrôle par gène.
- fabG1 et Rv0678 ne figurent pas dans les cibles de TBProfiler. La bédaquiline est donc classée non évaluée.
- L'association médicament-gène du script 06 est une approximation à un seul gène principal.
- Les appels de résistance à faible profondeur (moins de 10x) doivent être confirmés.

## Références

- Phelan et al. 2019, Genome Medicine : TBProfiler.
- Coll et al. 2014, Nature Communications : barcode des lignées.
- Catalogue des mutations de l'OMS (version 2, 2023).
