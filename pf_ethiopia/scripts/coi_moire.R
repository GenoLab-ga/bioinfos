#!/usr/bin/env Rscript
# COI avec moire sur les 363 échantillons, deux graines pour vérifier la stabilité.
library(readr)
library(moire)

large <- read_tsv("results/moire_input.tsv", show_col_types = FALSE)
dat <- load_delimited_data(large)
cat("échantillons :", length(dat$sample_ids), "| loci :", length(dat$loci), "\n")

lancer <- function(graine) {
  run_mcmc(dat, dat$is_missing, burnin = 10000, samples_per_chain = 1000,
           num_chains = 4, num_cores = 4, verbose = FALSE, seed = graine)
}

temps <- system.time(res1 <- lancer(1))
print(temps)
res2 <- lancer(2)

coi1 <- summarize_coi(res1)
coi2 <- summarize_coi(res2)
coi2 <- coi2[match(coi1$sample_id, coi2$sample_id), ]

saveRDS(res1, "results/moire_mcmc.rds")
write_tsv(coi1, "results/moire_coi.tsv")

cat("\nCOI médiane (graine 1) -> nb d'échantillons\n")
print(table(coi1$post_coi_med))
cat("polyclonaux (prob > 0.5) :", sum(coi1$prob_polyclonal > 0.5), "/", nrow(coi1), "\n")
cat("accord des COI médianes graine 1 / graine 2 :",
    round(100 * mean(coi1$post_coi_med == coi2$post_coi_med), 1), "%\n")
cat("corrélation de Spearman des COI moyennes :",
    round(cor(coi1$post_coi_mean, coi2$post_coi_mean, method = "spearman"), 3), "\n")
