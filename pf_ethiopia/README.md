# Surveillance moléculaire de la résistance aux antipaludiques en Éthiopie (PRJNA1465284)

Pipeline de ré-analyse de 368 isolats cliniques de *Plasmodium falciparum* collectés dans sept régions d'Éthiopie et génotypés avec le panel multiplex d'amplicons PfSMARRTer (24 amplicons, Illumina 2×149 pb).

Le rapport complet, avec l'ensemble des tableaux, des figures et des limites, est dans `rapport.html` (source Quarto : `rapport.qmd`).

## Données

BioProject [PRJNA1465284](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1465284) (ENA/NCBI) : 368 runs, un par BioSample. 326 sont déposés comme « AMPLICON » et 42 comme « Targeted-Capture » ; les amorces observées en début de reads montrent que les 42 relèvent aussi du PfSMARRTer. Le panel cible 15 amplicons de résistance (*k13*, *crt*, *mdr1*, *dhfr*, *dhps*) et 9 amplicons de diversité (*ama1*, HeOME A à H).

Les FASTQ ne sont pas versionnés. Ils se retéléchargent avec `scripts/download_fastq.sh` à partir de `raw/manifest.tsv`.

## Pipeline

1. Téléchargement des FASTQ depuis l'ENA (`download_fastq.sh`).
2. Contrôle qualité avec fastp (rapport seul, Q20, longueur minimale 50 pb) et agrégation MultiQC (`qc_fastp.sh`, `resume_fastp.py`).
3. Attribution des paires à leur amplicon par correspondance exacte sur 18 pb d'amorce, amorce F en R1 et amorce R en R2 du même amplicon (`count_amplicons.py`, `classer_paires.sh`).
4. Retrait des amorces avec cutadapt, adaptateurs liés, erreur 10 %, paires sans amorce écartées (`trim_par_amplicon.sh`).
5. Alignement sur Pf3D7 (GCF_000002765.6) avec bwa-mem2 et samtools (`alignement.sh`).
6. Comptage des allèles de résistance par codon et par fragment avec pysam, Q ≥ 20 sur les trois bases (`codons_resistance.py`, `compter_codons.py`, `resume_codons.py`).
7. Inférence des haplotypes avec DADA2 sur les 9 loci de diversité, pooling « pseudo », maxEE = 2, sans suppression des chimères (`dada2_amplicon.R`, `dada2_tous.sh`), puis filtrage et masquage des positions artefactuelles (`filtrer_haplotypes.py`, `masquer_position.py`).
8. Complexité d'infection avec moire : 4 chaînes, burn-in 20 000, 3 000 itérations, deux graines indépendantes (`preparer_moire.R`, `coi_moire_long.R`, `coi_final.R`).
9. Parenté (IBD) par paire avec dcifer, COI par `getCOI` et fréquences alléliques par `calcAfreq` (`dcifer_complet.R`), puis groupes clonaux par composantes connexes (`groupes_clonaux.R`).
10. Prévalences, intervalles de Wilson, test de Fisher exact simulé et correction de Benjamini-Hochberg (`prevalence.R`, `test_regions.R`), figures (`figures.R`).

## Installation

    mamba env create -f environment.yml
    conda activate pf_ethiopia

Les packages R `moire` et `dcifer` ne sont pas disponibles sur Bioconda et s'installent depuis leurs dépôts :

    Rscript -e 'remotes::install_github("EPPIcenter/moire")'
    Rscript -e 'install.packages("dcifer")'

## Seuils

Les seuils ci-dessous sont des choix d'analyse, pas des valeurs publiées. Leur effet sur les prévalences n'a pas été testé de façon systématique.

- Statut qualité : isolat exclu si moins de 1 000 paires attribuées ; signalé « à surveiller » si le taux d'attribution est inférieur à 50 % ou si un amplicon compte moins de 100 paires.
- Génotypage d'un codon : au moins 20 fragments ; un allèle est retenu s'il atteint 10 fragments et 5 % des fragments. Pour DHPS 437, l'allèle sauvage est A (la référence 3D7 porte G).
- Haplotypes : longueur comprise entre 0,8 et 1,3 fois la longueur modale ; au moins 50 reads par locus et par isolat ; un haplotype est retenu s'il atteint 10 reads et 2 % des reads. Deux positions systématiquement bruitées sont masquées (AMA1 196, HeOME_H 1).
- Polyclonalité : moyenne des probabilités de moire sur les deux graines ; polyclonal si ≥ 0,75, monoclonal si ≤ 0,25, incertain entre les deux.
- Groupes clonaux : composantes connexes des paires avec r ≥ 0,9 et p ajustée < 0,05.

## Résultats

Après contrôle qualité, 363 isolats sur 368 ont été analysés (5 exclus pour manque de reads ; 49 signalés à surveiller).

K13 R622I est présente chez 20,6 % des isolats génotypés (IC 95 % : 16,7–25,1), avec une forte structure régionale : Tigray 65,1 %, Amhara 31,9 %, Dire Dawa 25,0 %, région Sud 0,9 %, et aucune détection en Afar, Gambela et Sidama (Fisher simulé, p < 10⁻⁵). K13 P441L (5,0 % au total) est restreinte à la région Sud, où elle atteint 15,8 %.

Les marqueurs d'antifolates sont proches de la fixation (DHFR S108N 99,7 %, N51I 97,5 % ; DHPS K540E 95,6 %, A437G 94,4 %) ; DHFR I164L et DHPS A613S sont absents. CRT K76T atteint 83,4 %.

133 isolats sont classés polyclonaux, 156 monoclonaux et 74 incertains. Les paires quasi-clonales (r ≥ 0,9) sont à 87 % intra-régionales, contre 24 % attendus sous répartition aléatoire. Les 73 porteurs de R622I se répartissent dans 48 groupes génétiques distincts, dont 36 isolats sans proche parent : la mutation n'est pas portée par une lignée unique.

## Limites

- Le panel ne compte que 9 loci de diversité, dont certains peu polymorphes : la parenté intermédiaire est mal résolue. Les délétions *pfhrp2/3* ne sont pas évaluables.
- Pas de date de collecte exploitable ni d'identifiant patient : aucune tendance temporelle, et l'indépendance des isolats ne peut pas être vérifiée.
- L'effectif par région va de 12 à 120 ; les prévalences « Total » dépendent de cette répartition et non de la population.
- Deux artefacts systématiques ont été identifiés par inspection des données et masqués (AMA1 196 A→G ; HeOME_H 1 A→G) ; leur origine n'est pas établie.
- Le statut de polyclonalité reste incertain pour environ un cinquième des isolats, et les groupes clonaux peuvent être gonflés par chaînage via des isolats polyclonaux.

## Références

- Sadler J. M. et al. (2024). Application of a new highly multiplexed amplicon sequencing tool to evaluate *Plasmodium falciparum* antimalarial resistance and relatedness in individual and pooled samples from Dschang, Cameroon. *Front Parasitol* 3:1509261. doi:10.3389/fpara.2024.1509261
- Juliano J., Sadler J. PfSMARRTer protocol v1.17. protocols.io. doi:10.17504/protocols.io.e6nvwbwy7vmk/v3
- Martin M. (2011). Cutadapt removes adapter sequences from high-throughput sequencing reads. *EMBnet.journal* 17:10–12.
- Vasimuddin M. et al. (2019). Efficient architecture-aware acceleration of BWA-MEM for multicore systems. *IEEE IPDPS*.
- Danecek P. et al. (2021). Twelve years of SAMtools and BCFtools. *GigaScience* 10:giab008.
- Callahan B. J. et al. (2016). DADA2: high-resolution sample inference from Illumina amplicon data. *Nat Methods* 13:581–583.
- Gerlovina I. et al. (2022). Dcifer: an IBD-based method to calculate genetic distance between polyclonal infections. *Genetics* 222:iyac126.
- Wilson E. B. (1927). Probable inference, the law of succession, and statistical inference. *J Am Stat Assoc* 22:209–212.
- Benjamini Y., Hochberg Y. (1995). Controlling the false discovery rate. *J R Stat Soc B* 57:289–300.
