#!/usr/bin/env Rscript
# Test d'hétérogénéité de K13 441 et 622 entre régions (Fisher exact simulé).
library(readr)
library(dplyr)
library(stringr)

geno <- read_tsv("qc/genotypes.tsv", show_col_types = FALSE)
manifest <- read_tsv("raw/manifest.tsv", show_col_types = FALSE) |>
  select(run = run_accession, sample = sample_accession)
meta <- read_tsv("meta/biosamples.tsv", show_col_types = FALSE) |>
  select(sample, region = geo_loc_name) |>
  mutate(region = str_remove(region, "Ethiopia:"))

set.seed(1)
for (pos in c(441, 622)) {
  d <- geno |>
    filter(gene == "K13", aa_pos == pos, classe != "non_genotype") |>
    left_join(manifest, by = "run") |>
    left_join(meta, by = "sample") |>
    mutate(mutant = classe != "sauvage")
  tab <- table(d$region, d$mutant)
  cat("\n== K13", pos, "==\n")
  print(tab)
  p <- fisher.test(tab, simulate.p.value = TRUE, B = 100000)$p.value
  cat("p (Fisher simulé, 7 régions) =", format(p, digits = 3), "\n")
}
