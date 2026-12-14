#!/usr/bin/env Rscript
# Figures finales : couverture des amplicons, polyclonalité par région, matrice de parenté.
library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)

ordre_regions <- c("Tigray", "Amhara", "Afar", "Dire Dawa", "Sidama", "South Region", "Gambela")
resistance <- c("K13_A", "K13_B", "K13_C", "K13_F", "K13_G", "CRT", "MDR1_86", "MDR1_184",
                "MDR1_1246", "DHFR_51_59", "DHFR_108_164", "DHPS_437", "DHPS_540",
                "DHPS_581", "DHPS_613")
diversite <- c("AMA1", paste0("HeOME_", LETTERS[1:8]))

coi <- read_tsv("results/coi_final.tsv", show_col_types = FALSE)

sauver <- function(g, nom, largeur, hauteur) {
  ggsave(sprintf("results/figures/%s.png", nom), g, width = largeur, height = hauteur, dpi = 300)
  ggsave(sprintf("results/figures/%s.pdf", nom), g, width = largeur, height = hauteur)
}

# ---- Figure 1 : couverture par amplicon ----
comptes <- read_tsv("qc/amplicon_counts.tsv", show_col_types = FALSE) |>
  filter(run %in% coi$sample_id) |>
  select(run, all_of(c(resistance, diversite))) |>
  pivot_longer(-run, names_to = "amplicon", values_to = "paires") |>
  mutate(amplicon = factor(amplicon, levels = c(resistance, diversite)),
         type = ifelse(amplicon %in% resistance, "Résistance", "Diversité"))

g1 <- ggplot(comptes, aes(x = amplicon, y = paires + 1, fill = type)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.3) +
  geom_hline(yintercept = 100, linetype = "dashed", linewidth = 0.3) +
  scale_y_log10() +
  scale_fill_manual(values = c("Résistance" = "#0072B2", "Diversité" = "#E69F00"), name = NULL) +
  labs(x = NULL, y = "Paires de reads par échantillon (échelle log)") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1), legend.position = "top")
sauver(g1, "fig1_couverture_amplicons", 8, 4.5)

# ---- Figure 2 : polyclonalité par région ----
b <- coi |>
  count(region, statut) |>
  group_by(region) |>
  mutate(etiquette = paste0(region, "\n(n=", sum(n), ")")) |>
  ungroup()
niveaux <- unique(b$etiquette[match(ordre_regions, b$region)])
b$etiquette <- factor(b$etiquette, levels = niveaux)
b$statut <- factor(b$statut, levels = c("monoclonal", "incertain", "polyclonal"))

g2 <- ggplot(b, aes(x = etiquette, y = n, fill = statut)) +
  geom_col(position = "fill", width = 0.75) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = c(monoclonal = "#0072B2", incertain = "grey70", polyclonal = "#D55E00"),
                    name = "Statut moire") +
  labs(x = NULL, y = "Part des échantillons") +
  theme_bw(base_size = 10)
sauver(g2, "fig2_polyclonalite_par_region", 7, 4)

# ---- Figure 3 : matrice de parenté (IBD) ----
paires <- read_tsv("results/dcifer_paires.tsv", show_col_types = FALSE)

# Groupes clonaux (composantes connexes des paires r >= 0,9 significatives)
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
sig <- filter(paires, r >= 0.9, p_adj < 0.05)

# Statut K13 de chaque échantillon
k13 <- read_tsv("qc/genotypes.tsv", show_col_types = FALSE) |>
  filter(gene == "K13", aa_pos %in% c(441, 622), classe %in% c("mutant", "mixte")) |>
  distinct(run, aa_pos) |>
  mutate(m = ifelse(aa_pos == 622, "R622I", "P441L")) |>
  group_by(run) |>
  summarise(k13 = paste(sort(unique(m)), collapse = "+"), .groups = "drop") |>
  rename(sample_id = run)

ordre <- coi |>
  select(sample_id, region) |>
  mutate(groupe = composantes(sample_id, sig$sample1, sig$sample2)) |>
  left_join(k13, by = "sample_id") |>
  mutate(k13 = coalesce(k13, "sauvage"),
         region = factor(region, levels = ordre_regions)) |>
  arrange(region, groupe, sample_id) |>
  mutate(pos = row_number())

bornes <- ordre |>
  group_by(region) |>
  summarise(fin = max(pos), milieu = (min(pos) + max(pos)) / 2, .groups = "drop")

# r affiché seulement pour les paires significatives, symétrisé
s <- paires |> mutate(r_aff = ifelse(p_adj < 0.05, r, 0)) |> select(sample1, sample2, r_aff)
longue <- bind_rows(s, select(s, sample1 = sample2, sample2 = sample1, r_aff)) |>
  left_join(select(ordre, sample1 = sample_id, pos1 = pos), by = "sample1") |>
  left_join(select(ordre, sample2 = sample_id, pos2 = pos), by = "sample2")

g3 <- ggplot() +
  geom_raster(data = longue, aes(x = pos1, y = pos2, fill = r_aff)) +
  geom_point(data = ordre, aes(x = -7, y = pos, colour = k13), shape = 15, size = 0.7) +
  geom_point(data = ordre, aes(x = pos, y = -7, colour = k13), shape = 15, size = 0.7) +
  geom_vline(xintercept = bornes$fin + 0.5, linewidth = 0.2, colour = "grey40") +
  geom_hline(yintercept = bornes$fin + 0.5, linewidth = 0.2, colour = "grey40") +
  scale_fill_gradient(low = "white", high = "#08306B", limits = c(0, 1), na.value = "white",
                      name = "IBD (r)\n(paires significatives)") +
  scale_colour_manual(values = c(sauvage = "grey85", R622I = "#D55E00", P441L = "#0072B2",
                                 "P441L+R622I" = "#CC79A7"), name = "K13") +
  scale_x_continuous(breaks = bornes$milieu, labels = bornes$region) +
  scale_y_continuous(breaks = bornes$milieu, labels = bornes$region) +
  coord_fixed() +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
sauver(g3, "fig3_matrice_parente", 8, 7.5)

cat("Figures écrites dans results/figures/ :\n")
print(list.files("results/figures"))
