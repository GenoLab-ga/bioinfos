#!/usr/bin/env Rscript
# COI avec moire, version longue, deux graines, comparaison détaillée.
library(readr)
library(dplyr)
library(moire)

large <- read_tsv("results/moire_input.tsv", show_col_types = FALSE)
nb_loci <- tibble(sample_id = large$sample_id,
                  loci = rowSums(!is.na(large[, -1])))
dat <- load_delimited_data(large, warn_uninformative = FALSE)

lancer <- function(graine) {
  res <- run_mcmc(dat, dat$is_missing, burnin = 20000, samples_per_chain = 3000,
                  num_chains = 4, num_cores = 4, verbose = FALSE, seed = graine)
  summarize_coi(res)
}

coi1 <- lancer(1)
write_tsv(coi1, "results/moire_coi_seed1.tsv")
coi2 <- lancer(2)
write_tsv(coi2, "results/moire_coi_seed2.tsv")
coi2 <- coi2[match(coi1$sample_id, coi2$sample_id), ]

poly1 <- coi1$prob_polyclonal > 0.5
poly2 <- coi2$prob_polyclonal > 0.5
cat("accord exact des COI médianes :", round(100 * mean(coi1$post_coi_med == coi2$post_coi_med), 1), "%\n")
cat("accord à +/- 1 :", round(100 * mean(abs(coi1$post_coi_med - coi2$post_coi_med) <= 1), 1), "%\n")
cat("accord monoclonal / polyclonal :", round(100 * mean(poly1 == poly2), 1), "%\n")
cat("Spearman des COI moyennes :", round(cor(coi1$post_coi_mean, coi2$post_coi_mean, method = "spearman"), 3), "\n")
cat("polyclonaux graine 1 :", sum(poly1), "| graine 2 :", sum(poly2), "/", nrow(coi1), "\n")

discordants <- coi1$sample_id[poly1 != poly2]
cat("\nÉchantillons discordants :", length(discordants), "\n")
cat("nb de loci genotypés chez les discordants :\n")
print(table(nb_loci$loci[match(discordants, nb_loci$sample_id)]))
cat("COI médiane (graine 1) chez les discordants :\n")
print(table(coi1$post_coi_med[poly1 != poly2]))
