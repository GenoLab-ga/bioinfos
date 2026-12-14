#!/usr/bin/env Rscript
# Convertit les haplotypes filtrés au format large attendu par moire.
library(readr)
library(dplyr)
library(tidyr)

hap <- read_tsv("results/haplotypes_filtres.tsv", show_col_types = FALSE)

large <- hap |>
  group_by(run, amplicon) |>
  summarise(alleles = paste(sort(unique(haplotype)), collapse = ";"), .groups = "drop") |>
  pivot_wider(names_from = amplicon, values_from = alleles) |>
  rename(sample_id = run)

write_tsv(large, "results/moire_input.tsv", na = "")
cat(nrow(large), "échantillons,", ncol(large) - 1, "loci\n")
