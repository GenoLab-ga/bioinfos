#!/usr/bin/env Rscript
# Groupes clonaux (paires dcifer r >= 0,9 et p ajustée < 0,05) et mutants K13.
library(readr)
library(dplyr)
library(tidyr)

paires <- read_tsv("results/dcifer_paires.tsv", show_col_types = FALSE)
coi <- read_tsv("results/coi_final.tsv", show_col_types = FALSE) |>
  select(sample_id, statut, region)

# Mutants K13 441 et 622 (mutant pur ou mixte)
k13 <- read_tsv("qc/genotypes.tsv", show_col_types = FALSE) |>
  filter(gene == "K13", aa_pos %in% c(441, 622), classe %in% c("mutant", "mixte")) |>
  mutate(marqueur = paste0("K13_", aa_pos), val = 1) |>
  select(sample_id = run, marqueur, val) |>
  distinct() |>
  pivot_wider(names_from = marqueur, values_from = val, values_fill = 0)

# Composantes connexes (union-find)
composantes <- function(noeuds, a, b) {
  parent <- seq_along(noeuds)
  trouver <- function(i) {
    while (parent[i] != i) i <- parent[i]
    i
  }
  ia <- match(a, noeuds)
  ib <- match(b, noeuds)
  for (k in seq_along(ia)) {
    ra <- trouver(ia[k])
    rb <- trouver(ib[k])
    if (ra != rb) parent[rb] <- ra
  }
  sapply(seq_along(noeuds), trouver)
}

# Détail des groupes (taille >= 2) contenant au moins un mutant du marqueur m
detail <- function(tab, m) {
  tab |>
    group_by(groupe) |>
    summarise(taille = first(taille), mutants = sum(.data[[m]]),
              regions = paste(names(table(region)), table(region), collapse = ", "),
              statuts = paste(names(table(statut)), table(statut), collapse = ", "),
              .groups = "drop") |>
    filter(mutants > 0, taille >= 2) |>
    arrange(desc(mutants))
}

analyser <- function(echantillons, titre) {
  sig <- paires |>
    filter(r >= 0.9, p_adj < 0.05, sample1 %in% echantillons, sample2 %in% echantillons)
  tab <- tibble(sample_id = echantillons,
                groupe = composantes(echantillons, sig$sample1, sig$sample2)) |>
    left_join(coi, by = "sample_id") |>
    left_join(k13, by = "sample_id") |>
    mutate(K13_441 = coalesce(K13_441, 0), K13_622 = coalesce(K13_622, 0)) |>
    add_count(groupe, name = "taille")

  cat("\n==", titre, "==\n")
  cat("échantillons :", nrow(tab),
      "| groupes de taille >= 2 :", n_distinct(tab$groupe[tab$taille >= 2]),
      "| échantillons dans un groupe :", sum(tab$taille >= 2), "\n")
  cat("tailles des 8 plus grands groupes :",
      head(sort(table(tab$groupe), decreasing = TRUE), 8), "\n")

  for (m in c("K13_622", "K13_441")) {
    mut <- filter(tab, .data[[m]] == 1)
    cat("\n", m, ": mutants =", nrow(mut), "| groupes distincts =", n_distinct(mut$groupe),
        "| mutants isolés (groupe de taille 1) =", sum(mut$taille == 1), "\n")
    print(select(detail(tab, m), groupe, taille, mutants, regions, statuts), n = 12, width = Inf)
  }
}

analyser(coi$sample_id, "Tous les échantillons")
analyser(coi$sample_id[coi$statut != "polyclonal"], "Monoclonaux + incertains (sans polyclonaux)")
analyser(coi$sample_id[coi$statut == "monoclonal"], "Monoclonaux seulement")
