# FIGURES ####
# One self-contained block per figure: data prep, plot object, ggsave. Edit any block alone.
# Style: ggplot2, theme_pub() (theme_bw, 14 pt bold axis titles, 12 pt bold axis text), earthtone
# palette (pal$pal.earthtones) via scale_color_earth() / scale_fill_earth() where it fits.
# Inputs: rebuilt objects in data/physeq/, stats tables in output/stats/ (run 07-12 first).

## packages ####
library(tidyverse)
library(phyloseq)
library(vegan)
library(ape)
library(patchwork)

## functions ####
source("./R/functions.R")
dir.create("./output/figs", showWarnings = FALSE, recursive = TRUE)

## shared data ####
ps <- readRDS("./data/physeq/spore_pools.RDS")
tree <- readRDS("./data/phylogeny/AMF_study_species_tree.rds")
meta <- pool_metadata(ps, tree) %>%
  mutate(treatment_label = factor(ifelse(treatment == "sterile", "Surface-sterilized", "Unsterilized"),
                                  levels = c("Unsterilized", "Surface-sterilized")),
         family = factor(family, levels = c("Acaulosporaceae", "Archaeosporaceae", "Gigasporaceae", "Glomeraceae", "Entrophosporaceae")))
set_labels <- c(raw_unsterilized = "Unsterilized pools", raw_sterilized = "Sterilized pools",
                episporic = "Episporic", endosporic = "Endosporic")
set_levels <- names(set_labels)

# Figures 1-3 are drawn for weighted UniFrac (primary; file suffix _wunifrac) and Bray-Curtis
# (supplementary comparison; suffix _bray). Each block loops over fig_distances; the distance name
# is printed as a caption so the two versions cannot be confused.
fig_distances <- c(wunifrac = "Weighted UniFrac", bray = "Bray-Curtis")

# FIGURE 1: ordination of raw spore pools by host family and treatment ####
# PCoA of all 150 pools; colour = AMF family, panel = treatment. Shows that host identity structures
# the community and that sterilization barely changes it.
bac_tree <- load_bacterial_tree()
for (dn in names(fig_distances)) {
  d1 <- community_dist(ps, dn, tree = bac_tree)
  pcoa1 <- cmdscale(d1, k = 2, eig = TRUE)
  var1 <- round(100 * pcoa1$eig[1:2] / sum(pcoa1$eig[pcoa1$eig > 0]), 1)
  fig1_data <- meta %>%
    select(sample_id, family, treatment_label, isolate) %>%
    mutate(PC1 = pcoa1$points[sample_id, 1], PC2 = pcoa1$points[sample_id, 2])
  fig1 <- ggplot(fig1_data, aes(x = PC1, y = PC2, color = family)) +
    geom_point(size = 2.5, alpha = 0.85) +
    stat_ellipse(aes(group = family), linewidth = 0.6, show.legend = FALSE) +
    facet_wrap(~ treatment_label) +
    scale_color_earth(name = "AMF family") +
    labs(x = paste0("PCoA 1 (", var1[1], "%)"), y = paste0("PCoA 2 (", var1[2], "%)"), caption = fig_distances[[dn]]) +
    theme_pub() +
    theme(legend.text = element_text(face = "italic"))
  ggsave(paste0("./output/figs/Fig1_ordination_family_treatment_", dn, ".png"), fig1, width = 10, height = 5, dpi = 300)
}

# FIGURE 2: partition of community variation by set ####
# Adjusted R2 fractions with 95% isolate cluster-bootstrap CIs, from output/stats/10b_partition_CIs.csv
# (estimates identical to 09_partition.csv). Negative adjusted R2 values are shown as they are.
fraction_labels <- c(isolate_within_species = "Isolate within species", species_beyond_phylogeny_traits = "Species beyond phylogeny and traits",
                     phylogeny_unique = "Phylogeny (unique)", traits_unique = "Traits (unique)")
for (dn in names(fig_distances)) {
  fig2_data <- read_csv("./output/stats/10b_partition_CIs.csv", show_col_types = FALSE) %>%
    filter(distance == dn, fraction %in% names(fraction_labels)) %>%
    mutate(set = factor(set_labels[set], levels = set_labels),
           fraction = factor(fraction_labels[fraction], levels = fraction_labels))
  fig2 <- ggplot(fig2_data, aes(x = set, y = 100 * estimate, fill = fraction)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    geom_errorbar(aes(ymin = 100 * ci_low, ymax = 100 * ci_high), position = position_dodge(width = 0.8), width = 0.25, linewidth = 0.5) +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    scale_fill_earth(name = NULL) +
    labs(x = NULL, y = "Variation explained (adjusted R², %)", caption = fig_distances[[dn]]) +
    theme_pub() +
    theme(legend.position = "top")
  ggsave(paste0("./output/figs/Fig2_variation_partition_", dn, ".png"), fig2, width = 9, height = 5.5, dpi = 300)
}

# FIGURE 3: spore trait effects by set, and compartment contrasts ####
# A: partial R2 of heavy ornamentation and wall investment (unrestricted) with 95% bootstrap CIs
#    (10b_trait_partial_R2_CIs.csv) and permutation P labels (10_trait_tests.csv).
# B: label-swap contrasts (observed difference vs null 95% interval) for heavy ornamentation and
#    isolate-within-species fractions, from output/stats/09_compartment_contrasts.csv.
for (dn in names(fig_distances)) {
  tt <- read_csv("./output/stats/10_trait_tests.csv", show_col_types = FALSE) %>%
    filter(distance == dn, strata == "none",
           test %in% c("heavy ornamentation (>= 2 um) vs rest", "wall investment (with heavy ornamentation)")) %>%
    mutate(trait = ifelse(grepl("^heavy", test), "Heavy ornamentation (≥ 2 µm)", "Wall investment"),
           set_raw = set, set = factor(set_labels[set], levels = set_labels),
           label = ifelse(P < 0.001, "P < 0.001", sprintf("P = %.3f", P))) %>%
    left_join(read_csv("./output/stats/10b_trait_partial_R2_CIs.csv", show_col_types = FALSE) %>%
                filter(distance == dn, strata == "none") %>% select(set_raw = set, test, ci_low, ci_high),
              by = c("set_raw", "test"))
  fig3a <- ggplot(tt, aes(x = set, y = 100 * partial_R2, fill = trait)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7) +
    geom_errorbar(aes(ymin = 100 * ci_low, ymax = 100 * ci_high), position = position_dodge(width = 0.8), width = 0.25, linewidth = 0.5) +
    geom_text(aes(label = label, y = 100 * ci_high + 0.3), position = position_dodge(width = 0.8), size = 3.2, fontface = "bold") +
    scale_fill_manual(values = pal$pal.earthtones[c(2, 4)], name = NULL) +
    scale_x_discrete(labels = function(x) str_replace(x, " pools", "\npools")) +
    labs(x = NULL, y = "Partial R² (%)") +
    theme_pub() +
    theme(legend.position = "top")
  cc <- read_csv("./output/stats/09_compartment_contrasts.csv", show_col_types = FALSE) %>%
    filter(distance == dn, fraction %in% c("heavy_ornamentation_unique", "isolate_within_species")) %>%
    mutate(fraction = ifelse(fraction == "heavy_ornamentation_unique", "Heavy ornamentation", "Isolate within species"),
           comparison = factor(comparison, levels = c("raw unsterilized - raw sterilized", "episporic - endosporic"),
                               labels = c("Unsterilized − sterilized", "Episporic − endosporic")),
           label = ifelse(P_two_sided < 0.001, "P < 0.001", sprintf("P = %.3f", P_two_sided)))
  fig3b <- ggplot(cc, aes(x = comparison, color = fraction)) +
    geom_hline(yintercept = 0, linetype = 2, color = "grey50") +
    geom_errorbar(aes(ymin = 100 * null_q025, ymax = 100 * null_q975), width = 0.25, position = position_dodge(width = 0.6), linewidth = 0.8) +
    geom_point(aes(y = 100 * observed), size = 3.5, position = position_dodge(width = 0.6)) +
    geom_text(aes(y = 100 * observed, label = label), position = position_dodge(width = 0.6), hjust = -0.25, size = 3.2, fontface = "bold", show.legend = FALSE) +
    scale_color_manual(values = pal$pal.earthtones[c(2, 1)], name = NULL) +
    labs(x = NULL, y = "Difference in adjusted R² (%)\n(observed vs label-swap null 95% interval)") +
    theme_pub() +
    theme(legend.position = "top")
  fig3 <- fig3a + fig3b + plot_annotation(tag_levels = "A", caption = fig_distances[[dn]]) & theme(plot.tag = element_text(face = "bold", size = 16))
  ggsave(paste0("./output/figs/Fig3_trait_effects_and_contrasts_", dn, ".png"), fig3, width = 13, height = 5.5, dpi = 300)
}

# FIGURE 4: Ca. Glomeribacter gigasporarum and Mycoplasmatales across isolates ####
# Per isolate (ordered by the AMF phylogeny) and treatment: mean relative abundance of CaGg and of
# Mycoplasmatales (candidate CaMg). Computed from the unfiltered object so NEON soils can be added.
raw <- readRDS("./data/physeq_objects/16S_V3V4_physeq_object_species.RDS")
meta_csv <- read_csv("./data/metadata/sporosphere_metadata.csv", show_col_types = FALSE) %>% as.data.frame()
row.names(meta_csv) <- meta_csv$sample_id
sample_data(raw) <- sample_data(meta_csv[sample_names(raw), ])
otu_raw <- otu_matrix(raw)
tax_raw <- as.data.frame(as(tax_table(raw), "matrix"))
cagg_asvs <- rownames(tax_raw)[tax_raw$Genus %in% "Candidatus Glomeribacter"]
myco_asvs <- rownames(tax_raw)[tax_raw$Order %in% "Mycoplasmatales"]
tip_order <- tree$tip.label[tree$edge[tree$edge[, 2] <= Ntip(tree), 2]]
fig4_data <- microbiome::meta(raw) %>%
  filter(treatment %in% c("sterile", "unsterile"), sample_id %in% sample_names(ps)) %>%
  mutate(total = rowSums(otu_raw[sample_id, ]),
         `Ca. Glomeribacter` = 100 * rowSums(otu_raw[sample_id, cagg_asvs, drop = FALSE]) / total,
         Mycoplasmatales = 100 * rowSums(otu_raw[sample_id, myco_asvs, drop = FALSE]) / total,
         genus_species = paste(genus, species, sep = "_")) %>%
  group_by(genus_species, g_spp, family, isolate, treatment) %>%
  summarise(across(c(`Ca. Glomeribacter`, Mycoplasmatales), mean), .groups = "drop") %>%
  pivot_longer(c(`Ca. Glomeribacter`, Mycoplasmatales), names_to = "taxon", values_to = "pct") %>%
  mutate(species_order = match(genus_species, tip_order),
         isolate = fct_reorder(isolate, species_order),
         treatment = factor(ifelse(treatment == "sterile", "Surface-sterilized", "Unsterilized"), levels = c("Unsterilized", "Surface-sterilized")),
         family = factor(family, levels = levels(meta$family)))
fig4 <- ggplot(fig4_data, aes(x = treatment, y = isolate)) +
  geom_point(aes(size = pct, color = family), alpha = 0.9) +
  geom_point(data = filter(fig4_data, pct == 0), shape = 4, size = 1.5, color = "grey60") +
  facet_wrap(~ taxon) +
  scale_size_area(max_size = 9, name = "Mean relative\nabundance (%)") +
  scale_color_earth(name = "AMF family") +
  labs(x = NULL, y = "AMF isolate (ordered by phylogeny)") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.text = element_text(face = "italic"))
ggsave("./output/figs/Fig4_endobacteria_by_isolate.png", fig4, width = 9, height = 9, dpi = 300)

# FIGURE 5: spore pools do not resemble their own substrate ####
# A: rank of the matched bulk soil among all soils, per pool (1 = most similar), from 08_own_soil_rank_by_pool.csv.
# B: share of each pool's reads from taxa not detected in any bulk soil, by treatment, from 08_not_in_soil_share_by_pool.csv.
own <- read_csv("./output/stats/08_own_soil_rank_by_pool.csv", show_col_types = FALSE) %>%
  mutate(treatment = factor(ifelse(treatment == "sterile", "Surface-sterilized", "Unsterilized"), levels = c("Unsterilized", "Surface-sterilized")))
n_soils <- max(own$rank_own_soil, 26)
fig5a <- ggplot(own, aes(x = rank_own_soil, fill = treatment)) +
  geom_histogram(binwidth = 1, boundary = 0.5, color = "white", position = "stack") +
  geom_vline(xintercept = (n_soils + 1) / 2, linetype = 2, color = "grey40") +
  scale_fill_manual(values = pal$pal.earthtones[c(2, 1)], name = NULL) +
  labs(x = "Rank of matched soil among all bulk soils\n(1 = most similar to the pool)", y = "Spore pools") +
  theme_pub() +
  theme(legend.position = "top")
nis <- read_csv("./output/stats/08_not_in_soil_share_by_pool.csv", show_col_types = FALSE) %>%
  mutate(treatment = factor(ifelse(treatment == "sterile", "Surface-sterilized", "Unsterilized"), levels = c("Unsterilized", "Surface-sterilized")))
fig5b <- ggplot(nis, aes(x = treatment, y = 100 * not_in_soil_read_share, fill = treatment)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.9) +
  geom_point(position = position_jitter(width = 0.12, height = 0, seed = 666), size = 1.4, alpha = 0.5) +
  scale_fill_manual(values = pal$pal.earthtones[c(2, 1)], guide = "none") +
  labs(x = NULL, y = "Reads from taxa not detected\nin any bulk soil (%)") +
  theme_pub()
fig5 <- fig5a + fig5b + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 16))
ggsave("./output/figs/Fig5_substrate_resemblance.png", fig5, width = 11, height = 5, dpi = 300)

# FIGURE S1: neutral model summary ####
# Mean share of rarefied reads from above-neutral, neutral, below-neutral and not-in-source taxa,
# by depth and treatment (version A), from 12_neutral_fit_summary.csv.
nm <- read_csv("./output/stats/12_neutral_fit_summary.csv", show_col_types = FALSE) %>%
  transmute(depth, treatment = factor(ifelse(treatment == "sterile", "Surface-sterilized", "Unsterilized"), levels = c("Unsterilized", "Surface-sterilized")),
            `Above neutral` = above_reads_A_mean, `Below neutral` = below_reads_A_mean, `Not in source` = not_in_source_reads_mean,
            Neutral = 1 - above_reads_A_mean - below_reads_A_mean - not_in_source_reads_mean) %>%
  pivot_longer(-c(depth, treatment), names_to = "class", values_to = "share") %>%
  mutate(class = factor(class, levels = c("Above neutral", "Neutral", "Below neutral", "Not in source")))
figS1 <- ggplot(nm, aes(x = factor(depth), y = 100 * share, fill = class)) +
  geom_col(width = 0.7) +
  facet_wrap(~ treatment) +
  scale_fill_earth(name = NULL) +
  labs(x = "Rarefaction depth (reads per pool)", y = "Share of reads (%)") +
  theme_pub() +
  theme(legend.position = "top")
ggsave("./output/figs/FigS1_neutral_model_read_shares.png", figS1, width = 9, height = 5, dpi = 300)

# FIGURE S2: alpha diversity by sample set ####
# Richness and Shannon diversity (mean of 100 rarefactions to 1,000 reads; output/stats/08c_alpha_by_sample.csv)
# for bulk soil, whole-spore (unsterilized) and sterilized pools, and the endemic compartments.
alpha_sets <- c(soil = "Bulk soil", unsterilized = "Unsterilized\npools", sterilized = "Sterilized\npools",
                episporic = "Endemic\nepisporic", endosporic = "Endemic\nendosporic")
figS2_data <- read_csv("./output/stats/08c_alpha_by_sample.csv", show_col_types = FALSE) %>%
  filter(depth == 1000) %>%
  pivot_longer(c(richness, shannon), names_to = "metric") %>%
  mutate(set = factor(alpha_sets[set], levels = alpha_sets),
         metric = factor(ifelse(metric == "richness", "Richness (ASVs)", "Shannon diversity (H)"),
                         levels = c("Richness (ASVs)", "Shannon diversity (H)")))
figS2 <- ggplot(figS2_data, aes(x = set, y = value, fill = set)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.7) +
  ggbeeswarm::geom_quasirandom(size = 1.2, alpha = 0.6, width = 0.25) +
  facet_wrap(~ metric, scales = "free_y") +
  scale_fill_manual(values = pal$pal.earthtones[c(4, 2, 1, 3, 5)], guide = "none") +
  labs(x = NULL, y = NULL, caption = "Rarefied to 1,000 reads (100 draws); samples below 1,000 reads omitted") +
  theme_pub()
ggsave("./output/figs/FigS2_alpha_diversity_by_set.png", figS2, width = 11, height = 5, dpi = 300)

# FIGURE S3: paired isolate contrasts in alpha diversity ####
# Isolate means (1,000 reads) joined by isolate for unsterilized vs sterilized pools and endemic
# episporic vs endosporic; Hodges-Lehmann median difference [95% CI] and Wilcoxon P from
# output/stats/08c_alpha_paired_contrasts.csv in each panel title.
pc <- read_csv("./output/stats/08c_alpha_paired_contrasts.csv", show_col_types = FALSE) %>% filter(depth == 1000)
figS3_data <- read_csv("./output/stats/08c_alpha_by_sample.csv", show_col_types = FALSE) %>%
  filter(depth == 1000, set != "soil") %>%
  pivot_longer(c(richness, shannon), names_to = "metric") %>%
  group_by(set, isolate, family, metric) %>% summarise(value = mean(value), .groups = "drop") %>%
  mutate(contrast = ifelse(set %in% c("unsterilized", "sterilized"), "unsterilized - sterilized", "episporic - endosporic")) %>%
  group_by(contrast, metric, isolate) %>% filter(n() == 2) %>% ungroup() %>%
  left_join(pc %>% select(contrast, metric, hl_median_difference, hl_ci_low, hl_ci_high, P), by = c("contrast", "metric")) %>%
  mutate(panel = sprintf("%s: %s\nHL difference %.2f [%.2f, %.2f], P = %s",
                         ifelse(metric == "richness", "Richness", "Shannon"),
                         ifelse(contrast == "unsterilized - sterilized", "unsterilized vs sterilized", "episporic vs endosporic"),
                         hl_median_difference, hl_ci_low, hl_ci_high, ifelse(P < 0.001, "< 0.001", sprintf("%.3f", P))),
         set = factor(str_to_sentence(set), levels = c("Unsterilized", "Sterilized", "Episporic", "Endosporic")),
         family = factor(family, levels = levels(meta$family)))
figS3 <- ggplot(figS3_data, aes(x = set, y = value, group = isolate, color = family)) +
  geom_line(alpha = 0.5) +
  geom_point(size = 2) +
  facet_wrap(~ panel, scales = "free", nrow = 1) +
  scale_color_earth(name = "AMF family") +
  labs(x = NULL, y = NULL) +
  theme_pub() +
  theme(legend.text = element_text(face = "italic"), strip.text = element_text(size = 9))
ggsave("./output/figs/FigS3_alpha_paired_contrasts.png", figS3, width = 15, height = 5, dpi = 300)

# FIGURE S4: same-origin isolate pairs against matched reference pairs ####
# Mean between-isolate community distance of each focal pair (large point) against its matched
# reference pairs (grey points; same-site pairs never enter a reference set), with the focal pair's
# percentile among its references (lower = more similar), from output/stats/18_focal_pairs.csv and
# 18_focal_pair_references.csv. Drawn for weighted UniFrac (primary) and Bray-Curtis. SC705 / SC707
# is absent from the endosporic panel (SC707-24 has no endosporic community).
for (dn in names(fig_distances)) {
  pair_levels <- c("Same accession (MN408A-28 / -29)", "Same site and species (VA103A / VA105B)",
                   "Same site, different family (SC705 / SC707)", "Same field station (MN408A-28 / MN410A)",
                   "Same field station (MN408A-29 / MN410A)")
  fp <- read_csv("./output/stats/18_focal_pairs.csv", show_col_types = FALSE) %>%
    filter(distance == dn) %>%
    mutate(set = factor(set_labels[set], levels = set_labels), pair = factor(pair, levels = rev(pair_levels)),
           label = sprintf("%.0f%%", 100 * percentile_in_reference))
  rp <- read_csv("./output/stats/18_focal_pair_references.csv", show_col_types = FALSE) %>%
    filter(distance == dn) %>%
    mutate(set = factor(set_labels[set], levels = set_labels), pair = factor(pair, levels = rev(pair_levels)))
  figS4 <- ggplot(rp, aes(x = community_distance, y = pair)) +
    geom_boxplot(outlier.shape = NA, fill = NA, color = "grey60", width = 0.5) +
    geom_point(color = "grey55", alpha = 0.5, size = 1.2, position = position_jitter(height = 0.12, seed = 666)) +
    geom_point(data = fp, color = pal$pal.earthtones[1], size = 4) +
    geom_text(data = fp, aes(label = label), nudge_y = 0.38, size = 3.5, fontface = "bold") +
    facet_wrap(~ set, nrow = 1) +
    labs(x = paste0("Mean between-isolate distance (", fig_distances[[dn]], ")"), y = NULL,
         caption = paste0(fig_distances[[dn]], ". Label: focal-pair percentile among matched reference pairs (lower = more similar).")) +
    theme_pub() +
    theme(axis.text.y = element_text(size = 10))
  ggsave(paste0("./output/figs/FigS4_origin_pairs_", dn, ".png"), figS4, width = 16, height = 5, dpi = 300)
}
