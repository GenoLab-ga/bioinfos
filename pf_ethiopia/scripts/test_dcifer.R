#!/usr/bin/env Rscript
# Test rapide de dcifer sur 40 échantillons (les fréquences alléliques d'un si petit
# sous-ensemble ne sont pas fiables : le test sert à mesurer le temps et le format).
library(readr)
library(dplyr)
library(dcifer)

hap <- read_tsv("results/haplotypes_filtres.tsv", show_col_types = FALSE)
dlong <- hap |> select(sample_id = run, locus = amplicon, allele = haplotype)
dsmp <- formatDat(dlong, svar = "sample_id", lvar = "locus", avar = "allele")
cat("échantillons formatés :", length(dsmp), "\n")

set.seed(1)
dsub <- dsmp[sample(names(dsmp), 40)]
coi <- getCOI(dsub, lrank = 2)
cat("COI (getCOI) -> nb d'échantillons\n")
print(table(coi))
afreq <- calcAfreq(dsub, coi, tol = 1e-5)

temps <- system.time(dres <- ibdDat(dsub, coi, afreq, pval = TRUE, confint = FALSE))
print(temps)
cat("dimensions du résultat :", dim(dres), "\n")
cat("noms de la 3e dimension :", dimnames(dres)[[3]], "\n")

est <- dres[, , 1]
cat("estimations de parenté (paires) :\n")
print(summary(est[upper.tri(est)]))
