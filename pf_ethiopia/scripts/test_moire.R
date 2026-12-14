#!/usr/bin/env Rscript
# Test rapide de moire sur 30 échantillons.
library(readr)
library(moire)

large <- read_tsv("results/moire_input.tsv", show_col_types = FALSE)
set.seed(1)
sous <- large[sample(nrow(large), 30), ]

dat <- load_delimited_data(sous, warn_uninformative = FALSE)
cat("éléments :", names(dat), "\n")

temps <- system.time(
  res <- run_mcmc(dat, dat$is_missing, burnin = 1000, samples_per_chain = 500,
                  verbose = FALSE, seed = 1)
)
print(temps)

coi <- summarize_coi(res)
print(names(coi))
print(head(coi))
