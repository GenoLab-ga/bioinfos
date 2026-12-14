#!/usr/bin/env Rscript
# Prévalence des marqueurs de résistance par région, intervalles de Wilson à 95 %.
library(readr)
library(dplyr)
library(ggplot2)
library(stringr)
library(tibble)

# 1) Données : génotypes, correspondance run -> échantillon, métadonnées
geno <- read_tsv("qc/genotypes.tsv", show_col_types = FALSE)
manifest <- read_tsv("raw/manifest.tsv", show_col_types = FALSE) |>
  select(run = run_accession, sample = sample_accession)
meta <- read_tsv("meta/biosamples.tsv", show_col_types = FALSE) |>
  select(sample, region = geo_loc_name) |>
  mutate(region = str_remove(region, "Ethiopia:"))

# 2) Marqueurs retenus
marqueurs <- tribble(
  ~gene,  ~aa_pos, ~marqueur,
  "K13",  441,     "K13 P441L",
  "K13",  622,     "K13 R622I",
  "CRT",  76,      "CRT K76T",
  "MDR1", 86,      "MDR1 N86Y",
  "MDR1", 184,     "MDR1 Y184F",
  "DHFR", 51,      "DHFR N51I",
  "DHFR", 59,      "DHFR C59R",
  "DHFR", 108,     "DHFR S108N",
  "DHPS", 437,     "DHPS A437G",
  "DHPS", 540,     "DHPS K540E",
  "DHPS", 581,     "DHPS A581G"
)

d <- geno |>
  filter(classe != "non_genotype") |>
  inner_join(marqueurs, by = c("gene", "aa_pos")) |>
  left_join(manifest, by = "run") |>
  left_join(meta, by = "sample")

# 3) On ajoute une copie "Total" pour avoir la prévalence globale
d <- bind_rows(d, mutate(d, region = "Total"))

# 4) Prévalence et intervalle de Wilson (z = 1,96)
z <- 1.96
res <- d |>
  group_by(marqueur, region) |>
  summarise(n = n(),
            mutant_ou_mixte = sum(classe != "sauvage"),
            mixte = sum(classe == "mixte"),
            .groups = "drop") |>
  mutate(p = mutant_ou_mixte / n,
         centre = (p + z^2 / (2 * n)) / (1 + z^2 / n),
         demi = z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n),
         pct = round(100 * p, 1),
         ic_bas = round(100 * pmax(0, centre - demi), 1),
         ic_haut = round(100 * (centre + demi), 1)) |>
  select(marqueur, region, n, mutant_ou_mixte, mixte, pct, ic_bas, ic_haut)

write_tsv(res, "results/prevalence_par_region.tsv")
print(filter(res, region == "Total"), n = Inf)

# 5) Figure : prévalence par région, un panneau par marqueur
res$region <- factor(res$region, levels = rev(c("Total", sort(setdiff(unique(res$region), "Total")))))
g <- ggplot(res, aes(x = pct, y = region)) +
  geom_pointrange(aes(xmin = ic_bas, xmax = ic_haut), size = 0.3) +
  facet_wrap(~marqueur, scales = "free_x", ncol = 4) +
  labs(x = "Prévalence (%) avec IC de Wilson à 95 %", y = NULL) +
  theme_bw(base_size = 9) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
ggsave("results/prevalence_par_region.pdf", g, width = 11, height = 6)
ggsave("results/prevalence_par_region.png", g, width = 11, height = 6, dpi = 300)
