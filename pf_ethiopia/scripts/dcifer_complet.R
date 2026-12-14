#!/usr/bin/env Rscript
# Parenté (IBD) entre les 363 échantillons avec dcifer.
library(readr)
library(dplyr)
library(stringr)
library(dcifer)

hap <- read_tsv("results/haplotypes_filtres.tsv", show_col_types = FALSE)
dlong <- hap |> select(sample_id = run, locus = amplicon, allele = haplotype)
dsmp <- formatDat(dlong, svar = "sample_id", lvar = "locus", avar = "allele")
cat("échantillons :", length(dsmp), "\n")

coi <- getCOI(dsmp, lrank = 2)
afreq <- calcAfreq(dsmp, coi, tol = 1e-5)

temps <- system.time(dres <- ibdDat(dsmp, coi, afreq, pval = TRUE, confint = FALSE))
print(temps)
saveRDS(dres, "results/dcifer_dres.rds")

# Estimation et p-valeur : triangle inférieur de la matrice
est <- dres[, , "estimate"]
pv <- dres[, , "p_value"]
cat("estimations non vides : triangle inférieur", sum(!is.na(est[lower.tri(est)])),
    "| triangle supérieur", sum(!is.na(est[upper.tri(est)])), "\n")

idx <- which(lower.tri(est), arr.ind = TRUE)
noms <- names(dsmp)
paires <- tibble(sample1 = noms[idx[, 1]], sample2 = noms[idx[, 2]],
                 r = est[idx], p = pv[idx]) |>
  filter(!is.na(r)) |>
  mutate(p_adj = p.adjust(p, method = "BH"))

# Région de chaque échantillon
manifest <- read_tsv("raw/manifest.tsv", show_col_types = FALSE) |>
  select(run = run_accession, sample = sample_accession)
meta <- read_tsv("meta/biosamples.tsv", show_col_types = FALSE) |>
  select(sample, region = geo_loc_name) |>
  mutate(region = str_remove(region, "Ethiopia:"))
regions <- manifest |> left_join(meta, by = "sample") |> select(run, region)
paires <- paires |>
  left_join(rename(regions, sample1 = run, region1 = region), by = "sample1") |>
  left_join(rename(regions, sample2 = run, region2 = region), by = "sample2") |>
  mutate(meme_region = region1 == region2)

write_tsv(paires, "results/dcifer_paires.tsv")

cat("\npaires évaluées :", nrow(paires), "\n")
cat("quantiles de r (0,5 ; 0,9 ; 0,99 ; 0,999) :\n")
print(round(quantile(paires$r, c(0.5, 0.9, 0.99, 0.999)), 3))

cat("\nPaires avec r >= seuil et p ajustée < 0,05 :\n")
for (s in c(0.25, 0.5, 0.9)) {
  sig <- filter(paires, r >= s, p_adj < 0.05)
  cat("r >=", s, ":", nrow(sig), "paires | même région :", sum(sig$meme_region),
      "| régions différentes :", sum(!sig$meme_region), "\n")
}
