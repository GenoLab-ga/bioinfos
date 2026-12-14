#!/usr/bin/env Rscript
# Combine les deux graines de moire, classe les échantillons, COI par région.
library(readr)
library(dplyr)
library(stringr)

c1 <- read_tsv("results/moire_coi_seed1.tsv", show_col_types = FALSE)
c2 <- read_tsv("results/moire_coi_seed2.tsv", show_col_types = FALSE)

coi <- c1 |>
  select(sample_id, coi1 = post_coi_med, m1 = post_coi_mean, p1 = prob_polyclonal) |>
  inner_join(select(c2, sample_id, coi2 = post_coi_med, m2 = post_coi_mean, p2 = prob_polyclonal),
             by = "sample_id") |>
  mutate(prob_poly = (p1 + p2) / 2,
         coi_moyenne = (m1 + m2) / 2,
         statut = case_when(prob_poly >= 0.75 ~ "polyclonal",
                            prob_poly <= 0.25 ~ "monoclonal",
                            TRUE ~ "incertain"))

# Métadonnées : région de chaque échantillon
manifest <- read_tsv("raw/manifest.tsv", show_col_types = FALSE) |>
  select(sample_id = run_accession, sample = sample_accession)
meta <- read_tsv("meta/biosamples.tsv", show_col_types = FALSE) |>
  select(sample, region = geo_loc_name) |>
  mutate(region = str_remove(region, "Ethiopia:"))
coi <- coi |> left_join(manifest, by = "sample_id") |> left_join(meta, by = "sample")
write_tsv(coi, "results/coi_final.tsv")

# 1) Les discordants ont-ils une probabilité proche de 0,5 ?
discordants <- filter(coi, (p1 > 0.5) != (p2 > 0.5))
cat("Probabilité moyenne de polyclonalité chez les", nrow(discordants), "discordants :\n")
print(summary(discordants$prob_poly))

# 2) Répartition des statuts
cat("\nStatuts :\n")
print(table(coi$statut))

# 3) Proportion de polyclonaux par région (probabilité moyenne > 0,5), Wilson 95 %
z <- 1.96
reg <- coi |>
  group_by(region) |>
  summarise(n = n(), polyclonaux = sum(prob_poly > 0.5),
            coi_moyenne = round(mean(coi_moyenne), 2), .groups = "drop") |>
  mutate(p = polyclonaux / n,
         centre = (p + z^2 / (2 * n)) / (1 + z^2 / n),
         demi = z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n),
         pct = round(100 * p, 1),
         ic_bas = round(100 * pmax(0, centre - demi), 1),
         ic_haut = round(100 * (centre + demi), 1)) |>
  select(region, n, polyclonaux, pct, ic_bas, ic_haut, coi_moyenne)
cat("\nPolyclonalité par région :\n")
print(reg, n = Inf)
write_tsv(reg, "results/coi_par_region.tsv")
