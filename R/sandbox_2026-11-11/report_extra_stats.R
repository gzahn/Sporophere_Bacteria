# Effect sizes and CIs that the pipeline does not yet write, for the co-author report (2026-11-11 sandbox).
# Read-only with respect to the pipeline: inputs are data/physeq/ objects and output/stats/ tables;
# outputs go to output/sandbox_2026-11-11/ only. Same functions, seed and jackknife as R/08, R/08b, R/10b.
# These belong in the pipeline eventually (R/08, R/08b, R/10, R/12); until then the report cites this file.
# Run from the repository root: Rscript R/sandbox_2026-11-11/report_extra_stats.R

library(tidyverse)
library(phyloseq)
library(vegan)
source("./R/functions.R")
set.seed(666)
out <- "./output/sandbox_2026-11-11"
bac_tree <- load_bacterial_tree()
methods <- c("wunifrac", "bray", "jaccard", "uunifrac")
dist_of <- function(M, method) {
  if (method %in% c("wunifrac", "uunifrac")) {
    M <- M[, colnames(M) %in% bac_tree$tip.label, drop = FALSE]
    return(unifrac_dist(M, bac_tree, weighted = method == "wunifrac"))
  }
  if (method == "bray") vegdist(M / rowSums(M), "bray") else vegdist((M > 0) * 1, "jaccard", binary = TRUE)
}
hl <- function(x, y) { w <- wilcox.test(x, y, paired = TRUE, conf.int = TRUE, exact = FALSE)
  tibble(estimate = unname(w$estimate), ci_low = w$conf.int[1], ci_high = w$conf.int[2], V = unname(w$statistic), P = w$p.value) }

ps <- readRDS("./data/physeq/spore_pools.RDS")
amf_tree <- readRDS("./data/phylogeny/AMF_study_species_tree.rds")
meta <- pool_metadata(ps, amf_tree)
otu <- otu_matrix(ps)
stopifnot(identical(rownames(otu), meta$sample_id))

# 1. Isolate R2 on all 151 pools and the dispersion difference, jackknife CIs ####
all_pools <- map_dfr(methods, function(meth) {
  d <- dist_of(otu, meth); D <- as.matrix(d)
  r2 <- partial_r2_term(gower_center(d), meta, "isolate")
  jk <- sapply(jack_rows(meta$isolate), function(k) partial_r2_term(gower_subset(D, k), meta[k, ], "isolate"))
  disp <- function(idx) { b <- betadisper(as.dist(D[idx, idx]), meta$treatment[idx])
    mean(b$distances[meta$treatment[idx] == "sterile"]) - mean(b$distances[meta$treatment[idx] == "unsterile"]) }
  d0 <- disp(seq_len(nrow(meta)))
  jd <- sapply(jack_rows(meta$isolate), disp)
  bind_rows(
    tibble(analysis = "isolate R2, all pools", set = "all_pools", distance = meth, estimate = r2) %>% bind_cols(jack_summary(r2, jk)),
    tibble(analysis = "dispersion, sterilized - unsterilized distance to centroid", set = "all_pools", distance = meth, estimate = d0) %>%
      bind_cols(jack_summary(d0, jd))
  )
})

# 2. Substrate tests (R/08b) as partial R2 with jackknife CIs, weighted UniFrac ####
soil <- readRDS("./data/physeq/bulk_soil.RDS")
soil_otu <- otu_matrix(soil); soil_iso <- as.character(soil@sam_data$isolate); rownames(soil_otu) <- soil_iso
soil_pcoa <- cmdscale(vegdist(soil_otu / rowSums(soil_otu), "bray"), k = 3)
soil_axes <- data.frame(isolate = rownames(soil_pcoa), soil_PC1 = soil_pcoa[, 1], soil_PC2 = soil_pcoa[, 2], soil_PC3 = soil_pcoa[, 3])
soil_cols <- paste0("soil_PC", 1:3)
smeta <- meta %>% filter(isolate %in% soil_iso) %>% left_join(soil_axes, by = "isolate")
sets <- list(
  episporic = otu_matrix(readRDS("./data/physeq/compartments/episporic.RDS")),
  endosporic = otu_matrix(readRDS("./data/physeq/compartments/endosporic.RDS")),
  raw_unsterilized = otu[meta$treatment == "unsterile", ],
  raw_sterilized = otu[meta$treatment == "sterile", ])
sets <- lapply(sets, function(M) { M <- M[rownames(M) %in% smeta$sample_id, ]; M[rowSums(M) > 0, colSums(M) > 0] })
sub_specs <- list(
  "soil" = list(term = soil_cols, fixed = character(0)),
  "soil | phylogeny + traits" = list(term = soil_cols, fixed = c(phylo_cols, trait_cols)),
  "isolate | soil" = list(term = "isolate", fixed = soil_cols),
  "isolate | species + soil" = list(term = "isolate", fixed = c(soil_cols, "g_spp")))
substrate <- map_dfr(names(sets), function(k) {
  M <- sets[[k]]; m <- smeta[match(rownames(M), smeta$sample_id), ]
  d <- dist_of(M, "wunifrac"); D <- as.matrix(d); g <- gower_center(d)
  map_dfr(names(sub_specs), function(sn) {
    sp <- sub_specs[[sn]]
    est <- partial_r2_term(g, m, sp$term, fixed = sp$fixed)
    jk <- sapply(jack_rows(m$isolate), function(kk) partial_r2_term(gower_subset(D, kk), m[kk, ], sp$term, fixed = sp$fixed))
    tibble(analysis = paste("substrate test:", sn), set = k, distance = "wunifrac", estimate = est) %>% bind_cols(jack_summary(est, jk))
  })
})
# check against the R/08b table (same quantity, SS_term / SS_total)
chk <- read_csv("./output/stats/08b_substrate_tests.csv", show_col_types = FALSE) %>% filter(distance == "wunifrac")
chk_map <- c("soil (soil axes shuffled among isolates)" = "soil", "soil | phylogeny + traits (soil axes shuffled among isolates)" = "soil | phylogeny + traits",
             "isolate | soil (free permutation)" = "isolate | soil", "isolate | species + soil (pools permuted within species)" = "isolate | species + soil")
cmp <- chk %>% mutate(analysis = paste("substrate test:", chk_map[test])) %>% select(set, analysis, partial_R2) %>%
  left_join(substrate, by = c("set", "analysis"))
stopifnot(max(abs(cmp$partial_R2 - cmp$estimate)) < 1e-8)

# 3. Wilcoxon tests without HL estimates (R/08, R/12) ####
nis <- read_csv("./output/stats/08_not_in_soil_share_by_pool.csv", show_col_types = FALSE) %>%
  group_by(isolate, treatment) %>% summarise(s = mean(not_in_soil_read_share), .groups = "drop") %>%
  pivot_wider(names_from = treatment, values_from = s) %>% drop_na()
neu <- read_csv("./output/stats/12_neutral_pool_shares.csv", show_col_types = FALSE) %>% filter(depth == 1000) %>%
  group_by(isolate, treatment) %>% summarise(above = mean(above_share), nis = mean(not_in_source_share), .groups = "drop") %>%
  pivot_wider(names_from = treatment, values_from = c(above, nis)) %>% drop_na()
wil <- bind_rows(
  hl(nis$sterile, nis$unsterile) %>% mutate(analysis = "reads not in any substrate, sterilized - unsterilized", n = nrow(nis)),
  hl(neu$above_sterile, neu$above_unsterile) %>% mutate(analysis = "neutral model above-neutral share, sterilized - unsterilized (1,000 reads)", n = nrow(neu)),
  hl(neu$nis_sterile, neu$nis_unsterile) %>% mutate(analysis = "neutral model not-in-source share, sterilized - unsterilized (1,000 reads)", n = nrow(neu)))

# 4. Sterilization efficacy: group difference with t interval (same linear model as R/10) ####
eff <- read_csv("./output/stats/10_sterilization_efficacy_by_isolate.csv", show_col_types = FALSE)
efficacy <- map_dfr(c("sterilization_effect_wunifrac", "sterilization_effect", "episporic_read_share"), function(v) {
  f <- lm(eff[[v]] ~ eff$orn_high); ci <- confint(f)[2, ]
  tibble(analysis = paste("efficacy, heavy - other:", v), estimate = coef(f)[[2]], ci_low = ci[[1]], ci_high = ci[[2]],
         t = summary(f)$coefficients[2, 3], df = f$df.residual) })

# 5. Trait-phylogeny correlations: Fisher-z CIs ####
cors <- read_csv("./output/stats/09_trait_phylogeny_correlations.csv", show_col_types = FALSE) %>%
  mutate(ci_low = tanh(atanh(r) - qnorm(0.975) / sqrt(n_species - 3)), ci_high = tanh(atanh(r) + qnorm(0.975) / sqrt(n_species - 3)),
         t = r * sqrt((n_species - 2) / (1 - r^2)), df = n_species - 2)

# 6. Own soil ranked first: binomial CI; matched-soil overlap HL (R/08 pairing) ####
ro <- read_csv("./output/stats/08_own_soil_rank_summary.csv", show_col_types = FALSE)
b <- binom.test(ro$pools_own_soil_ranked_first, ro$pools)
po <- read_csv("./output/stats/08_substrate_overlap_by_pool.csv", show_col_types = FALSE) %>%
  group_by(isolate, treatment) %>% summarise(a = mean(asv_overlap), r = mean(read_overlap), .groups = "drop") %>%
  pivot_wider(names_from = treatment, values_from = c(a, r)) %>% drop_na()
misc <- bind_rows(
  tibble(analysis = "own substrate ranked first, proportion", estimate = unname(b$estimate), ci_low = b$conf.int[1], ci_high = b$conf.int[2], n = ro$pools),
  hl(po$a_unsterile, po$a_sterile) %>% mutate(analysis = "share of pool ASVs in own substrate, unsterilized - sterilized", n = nrow(po)),
  hl(po$r_unsterile, po$r_sterile) %>% mutate(analysis = "share of pool reads in own substrate, unsterilized - sterilized", n = nrow(po)))

res <- bind_rows(all_pools, substrate, wil, efficacy, misc)
write_csv(res, file.path(out, "report_extra_stats.csv"))
write_csv(cors, file.path(out, "report_trait_phylogeny_correlation_CIs.csv"))

# 7. Figure: compartment contrasts under weighted UniFrac (label-swap null) ####
lab <- c(isolate_within_species = "Isolate within species", identity_total = "Identity total",
         traits_unique = "Traits (unique)", traits_total = "Traits (total)", heavy_ornamentation_unique = "Heavy ornamentation (unique)")
cc <- read_csv("./output/stats/09_compartment_contrasts.csv", show_col_types = FALSE) %>%
  filter(distance == "wunifrac", fraction %in% names(lab)) %>%
  mutate(fraction = factor(lab[fraction], levels = rev(lab)),
         comparison = recode(comparison, "episporic - endosporic" = "Episporic − endosporic",
                             "raw unsterilized - raw sterilized" = "Unsterilized − sterilized"),
         P_lab = paste0("P = ", formatC(P_two_sided, format = "f", digits = 3)))
fig <- ggplot(cc, aes(y = fraction, x = 100 * observed, colour = comparison)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = 100 * null_q025, xmax = 100 * null_q975), height = 0.25, position = position_dodge(width = 0.6)) +
  geom_point(size = 3, position = position_dodge(width = 0.6)) +
  geom_text(aes(label = P_lab), position = position_dodge(width = 0.6), vjust = -0.9, size = 3.3, show.legend = FALSE) +
  scale_colour_manual(values = c("Episporic − endosporic" = "#4E6172", "Unsterilized − sterilized" = "#D97706"), name = NULL) +
  labs(x = "Difference in adjusted R² (%)\npoint = observed, bar = label-swap null 95% interval", y = NULL,
       caption = "Weighted UniFrac; 999 relabelings") +
  theme_pub() + theme(legend.position = "top")
ggsave(file.path(out, "report_fig_compartment_contrasts.png"), fig, width = 9, height = 5.5, dpi = 300)
message("done: ", nrow(res), " rows")
