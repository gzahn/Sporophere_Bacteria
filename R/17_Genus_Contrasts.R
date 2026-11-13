# GENUS CONTRASTS AND TOP-50 STACKED BARS FOR CO-AUTHORS (not paper analyses) ####
# Decision 2026-11-11 (for Lily). Which bacterial genera stand out between the key factor levels of the
# study, and what do the top genera look like isolate by isolate? Screening tables to guide follow-up on
# particular genera, not differential-abundance modelling.
#
# Input: the genus-label tables of R/15 (labels use the best available name when SILVA assigns no genus).
# Unit: the AMF isolate. Each isolate's value is the mean relative abundance over its pools in a set
# (output/stats/coauthor/15_genus_by_isolate_and_set.csv; absent genera are filled with 0).
# eps = 1e-4 (0.01%) is added before log2, as in R/15, so taxa absent from one side get a finite ratio.
#
# Contrasts (each tested over genera detected in >= 3 isolates in the sets compared; BH FDR within a
# contrast and set):
#   1. episporic vs endosporic        paired by isolate: log2((epi + eps) / (endo + eps)); Hodges-Lehmann
#                                     estimate, 95% CI and Wilcoxon signed-rank P
#   2. unsterilized vs sterilized     paired by isolate, as above
#   3. heavy ornamentation vs rest    4 vs 24 isolates, in the whole-spore (unsterilized), episporic and
#                                     endosporic sets: HL shift in log2(RA + eps), 95% CI, Wilcoxon
#                                     rank-sum P (low power with 4 heavily ornamented isolates)
#   4. wall investment                Spearman rho across the 28 isolates, same three sets; approximate
#                                     95% CI by Fisher z
#   5. spores vs bulk substrate       merged from R/15 (15_spore_vs_soil_enrichment_general.csv)
# Isolates of the same species are treated as independent replicates of a trait value (AGENTS.md).
# "Only in" flags mark genera detected in >= 3 isolates in one level and in none of the other, which the
# paired tests cannot rank well (zeros tie).
#
# Outputs: output/stats/coauthor/17_genus_contrasts_long.csv (every genus x contrast x set),
#          17_genus_standouts.csv (one row per genus that stands out, or is in the top 50),
#          17_genus_standouts_columns.csv (column guide),
#          output/figs/coauthor/17_top50_genera_stacked_by_isolate.png (+ the plotted data as CSV).

## packages ####
library(tidyverse)
library(phyloseq)

## functions ####
source("./R/functions.R")
set.seed(666)
eps <- 1e-4
min_isolates <- 3

## data ####
by_iso <- read_csv("./output/stats/coauthor/15_genus_by_isolate_and_set.csv", show_col_types = FALSE)
label_tax <- read_csv("./output/stats/coauthor/15_genus_label_taxonomy.csv", show_col_types = FALSE)
top50 <- read_csv("./output/stats/coauthor/15_top50_genera.csv", show_col_types = FALSE)
spore_soil <- read_csv("./output/stats/coauthor/15_spore_vs_soil_enrichment_general.csv", show_col_types = FALSE)
ps <- readRDS("./data/physeq/spore_pools.RDS")
amf_tree <- readRDS("./data/phylogeny/AMF_study_species_tree.rds")
iso <- pool_metadata(ps, amf_tree) %>%
  distinct(isolate, g_spp, family, orn_high, trait_orn_height_mean, trait_investment_mean)
stopifnot(nrow(iso) == 28, !anyDuplicated(iso$isolate))

# isolate x genus matrix of mean relative abundance for one set (zeros filled). Only isolates that HAVE the
# set get a row (2026-11-12: under the corrected labels SC707-24 has an empty endosporic community; an
# empty community has no relative abundances, so it is left out of that set's tests rather than set to 0)
ra_matrix <- function(s) {
  x <- by_iso %>% filter(set == s) %>% select(isolate, genus_label, mean_rel_abund) %>%
    pivot_wider(names_from = genus_label, values_from = mean_rel_abund, values_fill = 0)
  M <- as.matrix(x[, -1]); rownames(M) <- x$isolate
  M[intersect(iso$isolate, rownames(M)), , drop = FALSE]
}
sets <- c("unsterilized", "sterilized", "episporic", "endosporic")
mats <- setNames(lapply(sets, ra_matrix), sets)
all_genera <- sort(unique(unlist(lapply(mats, colnames))))
mats <- lapply(mats, function(M) { out <- matrix(0, nrow(M), length(all_genera), dimnames = list(rownames(M), all_genera))
  out[, colnames(M)] <- M; out })

# CONTRASTS ####
## paired: level a vs level b within isolate ####
paired_contrast <- function(a, b, name) {
  k <- intersect(rownames(mats[[a]]), rownames(mats[[b]]))  # isolates with both sets
  A <- mats[[a]][k, , drop = FALSE]; B <- mats[[b]][k, , drop = FALSE]
  map_dfr(all_genera, function(g) {
    x <- A[, g]; y <- B[, g]
    n_a <- sum(x > 0); n_b <- sum(y > 0)
    base <- tibble(contrast = name, set = paste(a, "vs", b), genus_label = g,
                   level_1 = a, level_2 = b, isolates_level_1 = n_a, isolates_level_2 = n_b,
                   mean_ra_level_1 = mean(x), mean_ra_level_2 = mean(y))
    if (sum((x > 0) | (y > 0)) < min_isolates) return(base %>% mutate(tested = FALSE))
    d <- log2((x + eps) / (y + eps))
    if (all(d == 0)) return(base %>% mutate(tested = FALSE))
    w <- suppressWarnings(wilcox.test(d, conf.int = TRUE, exact = FALSE))
    base %>% mutate(tested = TRUE, effect = unname(w$estimate), ci_low = w$conf.int[1], ci_high = w$conf.int[2],
                    effect_type = "HL log2 ratio (level 1 / level 2)", statistic = unname(w$statistic),
                    statistic_type = "Wilcoxon signed-rank V", P = w$p.value)
  })
}
## isolate-level trait: heavy ornamentation (rank-sum) and wall investment (Spearman) ####
trait_contrast <- function(s) {
  M <- mats[[s]]
  im <- iso[match(rownames(M), iso$isolate), ]  # trait values matched to the isolates present in this set
  map_dfr(all_genera, function(g) {
    v <- M[, g]; l <- log2(v + eps); n_det <- sum(v > 0)
    heavy <- im$orn_high == 1
    b1 <- tibble(contrast = "heavy ornamentation vs rest", set = s, genus_label = g,
                 level_1 = "heavy (>= 2 um)", level_2 = "rest", isolates_level_1 = sum(v[heavy] > 0),
                 isolates_level_2 = sum(v[!heavy] > 0), mean_ra_level_1 = mean(v[heavy]), mean_ra_level_2 = mean(v[!heavy]))
    b2 <- tibble(contrast = "wall investment", set = s, genus_label = g, level_1 = "wall investment (rank)", level_2 = NA_character_,
                 isolates_level_1 = n_det, isolates_level_2 = NA_integer_, mean_ra_level_1 = mean(v), mean_ra_level_2 = NA_real_)
    if (n_det < min_isolates) return(bind_rows(b1, b2) %>% mutate(tested = FALSE))
    w <- suppressWarnings(wilcox.test(l[heavy], l[!heavy], conf.int = TRUE, exact = FALSE))
    ct <- suppressWarnings(cor.test(l, im$trait_investment_mean, method = "spearman", exact = FALSE))
    r <- unname(ct$estimate); z <- atanh(r); se <- 1 / sqrt(length(v) - 3)
    bind_rows(
      b1 %>% mutate(tested = TRUE, effect = unname(w$estimate), ci_low = w$conf.int[1], ci_high = w$conf.int[2],
                    effect_type = "HL shift in log2(RA), heavy - rest", statistic = unname(w$statistic),
                    statistic_type = "Wilcoxon rank-sum W", P = w$p.value),
      b2 %>% mutate(tested = TRUE, effect = r, ci_low = tanh(z - 1.96 * se), ci_high = tanh(z + 1.96 * se),
                    effect_type = "Spearman rho with wall investment", statistic = unname(ct$statistic),
                    statistic_type = "Spearman S", P = ct$p.value))
  })
}

long <- bind_rows(
  paired_contrast("episporic", "endosporic", "episporic vs endosporic"),
  paired_contrast("unsterilized", "sterilized", "unsterilized vs sterilized"),
  map_dfr(c("unsterilized", "episporic", "endosporic"), trait_contrast)
) %>%
  group_by(contrast, set) %>%
  mutate(FDR = ifelse(tested, p.adjust(ifelse(tested, P, NA), "BH"), NA_real_)) %>%
  ungroup() %>%
  # Two tiers. "standout": FDR < 0.05 with the CI excluding 0. "candidate": unadjusted P < 0.01, CI
  # excluding 0 and, for ratio contrasts, at least a two-fold difference (|log2| >= 1); a screening tier
  # for follow-up, not a finding. "Only in" flags apply to the paired contrasts; for heavy ornamentation
  # (4 vs 24 isolates) only "only in heavy" is meaningful (>= 3 of the 4 heavy isolates, none of the rest).
  mutate(dir = case_when(tested & ci_low > 0 ~ 1, tested & ci_high < 0 ~ -1, TRUE ~ 0),
         big = contrast == "wall investment" | abs(effect) >= 1,
         where = case_when(contrast == "wall investment" & dir > 0 ~ "increases with wall investment",
                           contrast == "wall investment" & dir < 0 ~ "decreases with wall investment",
                           dir > 0 ~ paste("higher in", level_1), dir < 0 ~ paste("higher in", level_2)),
         paired = contrast %in% c("episporic vs endosporic", "unsterilized vs sterilized"),
         call = case_when(
           tested & dir != 0 & FDR < 0.05 ~ paste0("standout: ", where),
           tested & dir != 0 & P < 0.01 & big ~ paste0("candidate: ", where, " (P < 0.01, uncorrected)"),
           paired & isolates_level_1 >= min_isolates & isolates_level_2 == 0 ~ paste("only in", level_1),
           paired & isolates_level_2 >= min_isolates & isolates_level_1 == 0 ~ paste("only in", level_2),
           contrast == "heavy ornamentation vs rest" & isolates_level_1 >= min_isolates & isolates_level_2 == 0 ~
             "only in heavily ornamented isolates",
           tested ~ "not distinguishable",
           TRUE ~ "not tested (fewer than 3 isolates)")) %>%
  select(-dir, -big, -where, -paired) %>%
  left_join(label_tax, by = "genus_label") %>%
  relocate(contrast, set, genus_label, call, effect, ci_low, ci_high, P, FDR)
write_csv(long, "./output/stats/coauthor/17_genus_contrasts_long.csv")

# STANDOUTS: one row per genus ####
short <- c("episporic vs endosporic" = "epi_vs_endo", "unsterilized vs sterilized" = "unst_vs_ster",
           "heavy ornamentation vs rest" = "heavy_orn", "wall investment" = "wall_inv")
wide <- long %>%
  mutate(key = ifelse(grepl(" vs ", set), short[contrast], paste(short[contrast], set, sep = "_"))) %>%
  select(genus_label, key, effect, ci_low, ci_high, FDR, call) %>%
  pivot_wider(names_from = key, values_from = c(effect, ci_low, ci_high, FDR, call), names_glue = "{key}_{.value}")
ss <- spore_soil %>% transmute(genus_label, spore_vs_substrate_effect = hl_log2_ratio, spore_vs_substrate_ci_low = ci_low,
                               spore_vs_substrate_ci_high = ci_high, spore_vs_substrate_FDR = FDR,
                               spore_vs_substrate_call = category, spore_only = spore_only,
                               negative_controls_detected, share_of_control_reads)
spore_prev <- colSums((mats$unsterilized + mats$sterilized) > 0)
overall <- tibble(genus_label = all_genera,
                  mean_ra_spore_pools = (colMeans(mats$unsterilized) + colMeans(mats$sterilized)) / 2,
                  isolates_detected_on_spores = unname(spore_prev[all_genera]))
call_cols <- grep("_call$", names(wide), value = TRUE)
standouts <- overall %>%
  left_join(label_tax, by = "genus_label") %>%
  left_join(top50 %>% select(genus_label, top50_rank = rank), by = "genus_label") %>%
  left_join(wide, by = "genus_label") %>% left_join(ss, by = "genus_label") %>%
  rowwise() %>%
  mutate(n_contrasts_flagged = sum(!is.na(c_across(all_of(call_cols))) &
                                     !c_across(all_of(call_cols)) %in% c("not distinguishable", "not tested (fewer than 3 isolates)")) +
           (spore_vs_substrate_call %in% "spore-enriched" | spore_vs_substrate_call %in% "soil-enriched" | spore_only %in% TRUE),
         flags = paste(na.omit(c(
           c_across(all_of(call_cols))[!c_across(all_of(call_cols)) %in% c("not distinguishable", "not tested (fewer than 3 isolates)", NA)],
           if (spore_vs_substrate_call %in% c("spore-enriched", "soil-enriched")) paste0(spore_vs_substrate_call, " vs substrate"),
           if (spore_only %in% TRUE) "spore-only (no substrate)")), collapse = "; ")) %>%
  ungroup() %>%
  filter(n_contrasts_flagged > 0 | !is.na(top50_rank)) %>%
  mutate(why_listed = case_when(n_contrasts_flagged > 0 & !is.na(top50_rank) ~ "stands out; top 50",
                                n_contrasts_flagged > 0 ~ "stands out", TRUE ~ "top 50 by abundance")) %>%
  arrange(desc(n_contrasts_flagged), desc(mean_ra_spore_pools)) %>%
  relocate(genus_label, why_listed, n_contrasts_flagged, flags, mean_ra_spore_pools, isolates_detected_on_spores, top50_rank,
           Phylum, Class, Order, Family, genus_assigned, n_asvs)
write_csv(standouts, "./output/stats/coauthor/17_genus_standouts.csv")

guide <- tribble(
  ~column, ~meaning,
  "genus_label", "Genus, or the best available name when SILVA assigns none (rank in brackets)",
  "why_listed", "Stands out in at least one contrast, is in the top 50 genera by abundance, or both",
  "n_contrasts_flagged", "Number of contrasts in which the genus is flagged: standout (FDR < 0.05, CI excluding 0), candidate (P < 0.01 uncorrected, CI excluding 0, at least two-fold), only in one level, or spore-enriched or spore-only vs substrate",
  "flags", "Plain-language list of those flags",
  "mean_ra_spore_pools", "Mean relative abundance over isolates (average of unsterilized and sterilized pool means)",
  "isolates_detected_on_spores", "Isolates (of 28) with the genus in any spore pool",
  "top50_rank", "Rank among the 50 most abundant genera on spores (blank if not in the top 50)",
  "*_effect / *_ci_low / *_ci_high", "Effect and 95% CI. Paired contrasts (epi_vs_endo, unst_vs_ster) and spore_vs_substrate: Hodges-Lehmann log2 ratio (positive = higher in the first level). heavy_orn_*: HL shift in log2 relative abundance, heavy minus rest. wall_inv_*: Spearman rho with wall investment",
  "*_FDR", "Benjamini-Hochberg adjusted P within the contrast and set",
  "*_call", "standout: ... (FDR < 0.05) / candidate: ... (P < 0.01, uncorrected; screening only) / only in a level / not distinguishable / not tested (fewer than 3 isolates)",
  "heavy_orn_<set>, wall_inv_<set>", "Set = unsterilized (whole spore), episporic or endosporic",
  "spore_vs_substrate_*", "From R/15: spores vs the isolate's own bulk substrate, paired by isolate (24 isolates)",
  "spore_only", "On spores of 3 or more isolates and in no substrate",
  "negative_controls_detected, share_of_control_reads", "Detection in the 4 sequencing negative controls (contamination check)")
write_csv(guide, "./output/stats/coauthor/17_genus_standouts_columns.csv")

# STACKED BARS: TOP 50 GENERA BY ISOLATE ####
# One bar per isolate and set; the top 50 genera (mean relative abundance across spore pools, R/15) in
# colour, everything else as grey "Other"; each bar sums to 1. Panels: rows = whole spore, episporic,
# endosporic; columns = heavy ornamentation vs low or smooth. Isolates ordered by wall investment
# within each column. Colours are grouped by phylum (one hue per phylum, shades within it).
plot_sets <- c(unsterilized = "Whole spore (unsterilized)", episporic = "Endemic episporic", endosporic = "Endemic endosporic")
top <- top50 %>% mutate(Phylum = replace_na(Phylum, "Unassigned"))
phyla <- top %>% count(Phylum, wt = mean_ra_spore_pools, sort = TRUE) %>% pull(Phylum)
base_cols <- setNames(colorspace::qualitative_hcl(length(phyla), palette = "Dark 3"), phyla)
# interleave shades (1, k+1, 2, k+2, ...) so neighbouring genera of one phylum contrast in the stack
interleave <- function(n) { k <- ceiling(n / 2); as.vector(rbind(seq_len(k), k + seq_len(k)))[seq_len(2 * k)] %>% .[. <= n] }
genus_cols <- top %>% arrange(match(Phylum, phyla), desc(mean_ra_spore_pools)) %>% group_by(Phylum) %>%
  mutate(col = if (n() == 1) base_cols[Phylum[1]] else
    colorRampPalette(c(colorspace::darken(base_cols[Phylum[1]], 0.35), base_cols[Phylum[1]],
                       colorspace::lighten(base_cols[Phylum[1]], 0.55)))(n())[interleave(n())]) %>% ungroup()
legend_lab <- setNames(paste0(genus_cols$genus_label, "  [", genus_cols$Phylum, "]"), genus_cols$genus_label)
fill_vals <- c(setNames(genus_cols$col, genus_cols$genus_label), Other = "grey80")

sp_lab <- function(g) sub("^(\\w+)_", "\\1. ", g)
iso_lab <- iso %>% mutate(orn_group = ifelse(orn_high == 1, "Heavy\n(≥ 2 µm)", "Low or smooth ornamentation (< 2 µm)"),
                          x = paste0(sp_lab(g_spp), " ", isolate, "  (", formatC(trait_investment_mean, format = "f", digits = 2), ")")) %>%
  arrange(orn_group, trait_investment_mean)
bars <- map_dfr(names(plot_sets), function(s) {
  M <- mats[[s]]
  tibble(set = s, isolate = rep(rownames(M), ncol(M)), genus_label = rep(colnames(M), each = nrow(M)), ra = as.vector(M))
}) %>%
  mutate(genus = ifelse(genus_label %in% top$genus_label, genus_label, "Other")) %>%
  group_by(set, isolate, genus) %>% summarise(ra = sum(ra), .groups = "drop") %>%
  left_join(iso_lab, by = "isolate") %>%
  mutate(set = factor(plot_sets[set], levels = plot_sets),
         genus = factor(genus, levels = c(genus_cols$genus_label, "Other")),
         x = factor(x, levels = iso_lab$x),
         orn_group = factor(orn_group, levels = sort(unique(iso_lab$orn_group))))
stopifnot(all(abs(bars %>% group_by(set, isolate) %>% summarise(t = sum(ra), .groups = "drop") %>% pull(t) - 1) < 1e-8))
write_csv(bars %>% select(set, isolate, g_spp, family, orn_group, trait_investment_mean, genus, ra),
          "./output/stats/coauthor/17_top50_genera_stacked_by_isolate.csv")

fig <- ggplot(bars, aes(x = x, y = ra, fill = genus)) +
  geom_col(width = 0.85, colour = NA) +
  facet_grid(set ~ orn_group, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = fill_vals, labels = c(legend_lab, Other = "Other genera"), name = "Genus [phylum]") +
  scale_y_continuous(expand = c(0, 0), breaks = c(0, 0.5, 1)) +
  labs(x = "AMF isolate (wall investment), ordered by wall investment within each ornamentation group",
       y = "Relative abundance") +
  guides(fill = guide_legend(ncol = 2, keyheight = grid::unit(0.38, "cm"), keywidth = grid::unit(0.5, "cm"))) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 9, face = "italic"),
        legend.text = element_text(size = 8), panel.grid = element_blank(), panel.spacing = grid::unit(0.8, "lines"),
        strip.text.y = element_text(size = 11))
ggsave("./output/figs/coauthor/17_top50_genera_stacked_by_isolate.png", fig, width = 18, height = 12, dpi = 300)
