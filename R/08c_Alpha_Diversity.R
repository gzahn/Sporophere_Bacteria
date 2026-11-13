# ALPHA DIVERSITY ####
# Decision 2026-11-03. Richness (observed ASVs), Shannon H and its effective number exp(H), per sample,
# from 100 repeated rarefactions (without replacement) at 1,000 reads (primary; keeps 124 of 149 spore
# pools, 27 of 28 soils since the 2026-11-12 rebuild) and 5,000 reads (sensitivity). Samples below a depth are excluded at it.
# Sets: bulk soil, unsterilized pools (whole spore), sterilized pools, endemic episporic and endemic
# endosporic compartment pools (R/07).
# Tests (primary depth unless noted), every one with an effect size and 95% CI:
#   - paired contrasts on isolate means: unsterilized vs sterilized, episporic vs endosporic, soil vs
#     unsterilized, soil vs sterilized (Wilcoxon signed-rank; Hodges-Lehmann median difference and CI;
#     mean difference and t CI). Both depths.
#   - variance partition of each diversity metric with partition_fractions() on Euclidean distances
#     (the same identity / phylogeny / trait fractions as for composition), CIs from the
#     leave-one-isolate-out jackknife (jack_summary()).
#   - trait tests: isolate-block permutation (9,999) of each trait given the other traits and AMF
#     phylogeny, unrestricted and within family; partial R2 and the standardized coefficient (change
#     per SD of the trait), each with a jackknife CI.
# Outputs: output/stats/08c_*.csv (08c_alpha_by_sample.csv is ready for plotting; figures in R/13).

## packages ####
library(tidyverse)
library(phyloseq)
library(vegan)

## functions ####
source("./R/functions.R")
set.seed(666)
nperm <- 9999
n_rare <- 100
depths <- c(1000, 5000)

## data ####
ps <- readRDS("./data/physeq/spore_pools.RDS")
soil <- readRDS("./data/physeq/bulk_soil.RDS")
amf_tree <- readRDS("./data/phylogeny/AMF_study_species_tree.rds")
meta <- pool_metadata(ps, amf_tree)
otu <- otu_matrix(ps)
mats <- list(
  soil = otu_matrix(soil),
  unsterilized = otu[meta$treatment == "unsterile", ],
  sterilized = otu[meta$treatment == "sterile", ],
  episporic = otu_matrix(readRDS("./data/physeq/compartments/episporic.RDS")),
  endosporic = otu_matrix(readRDS("./data/physeq/compartments/endosporic.RDS"))
)
soil_isolate <- setNames(as.character(soil@sam_data$isolate), sample_names(soil))

# RAREFIED DIVERSITY PER SAMPLE ####
rarefied_alpha <- function(M, depth) {
  M <- M[rowSums(M) >= depth, , drop = FALSE]
  if (!nrow(M)) return(NULL)
  acc <- replicate(n_rare, {
    R <- rrarefy(M, depth)
    h <- diversity(R, "shannon")
    cbind(richness = rowSums(R > 0), shannon = h, exp_shannon = exp(h))
  }, simplify = "array")
  avg <- apply(acc, c(1, 2), mean)
  tibble(sample_id = rownames(M), reads = rowSums(M), richness = avg[, "richness"],
         shannon = avg[, "shannon"], exp_shannon = avg[, "exp_shannon"])
}
alpha <- map_dfr(depths, function(dp) map_dfr(names(mats), function(k) {
  rarefied_alpha(mats[[k]], dp) %>% mutate(set = k, depth = dp)
}))
iso_info <- meta %>% distinct(isolate, g_spp, genus, family)
alpha <- alpha %>%
  mutate(isolate = ifelse(set == "soil", soil_isolate[sample_id], meta$isolate[match(sample_id, meta$sample_id)])) %>%
  left_join(iso_info, by = "isolate") %>%
  relocate(set, depth, sample_id, isolate, g_spp, genus, family)
write_csv(alpha, "./output/stats/08c_alpha_by_sample.csv")

summary_by_set <- alpha %>%
  pivot_longer(c(richness, shannon, exp_shannon), names_to = "metric") %>%
  group_by(depth, set, metric) %>%
  summarise(n_samples = n(), n_isolates = n_distinct(isolate), mean = mean(value), sd = sd(value),
            median = median(value), q25 = quantile(value, 0.25), q75 = quantile(value, 0.75), .groups = "drop")
write_csv(summary_by_set, "./output/stats/08c_alpha_summary_by_set.csv")

# PAIRED CONTRASTS ON ISOLATE MEANS ####
contrasts <- list(c("unsterilized", "sterilized"), c("episporic", "endosporic"),
                  c("soil", "unsterilized"), c("soil", "sterilized"))
iso_means <- alpha %>%
  pivot_longer(c(richness, shannon, exp_shannon), names_to = "metric") %>%
  group_by(depth, set, isolate, metric) %>% summarise(value = mean(value), .groups = "drop")
paired <- map_dfr(depths, function(dp) map_dfr(c("richness", "shannon", "exp_shannon"), function(mt) map_dfr(contrasts, function(cs) {
  w <- iso_means %>% filter(depth == dp, metric == mt, set %in% cs) %>%
    pivot_wider(names_from = set, values_from = value) %>% drop_na(all_of(cs))
  x <- w[[cs[1]]]; y <- w[[cs[2]]]
  wt <- wilcox.test(x, y, paired = TRUE, conf.int = TRUE, exact = FALSE)
  tt <- t.test(x, y, paired = TRUE)
  tibble(depth = dp, metric = mt, contrast = paste(cs, collapse = " - "), n_isolates = nrow(w),
         mean_first = mean(x), mean_second = mean(y),
         hl_median_difference = unname(wt$estimate), hl_ci_low = wt$conf.int[1], hl_ci_high = wt$conf.int[2],
         mean_difference = unname(tt$estimate), mean_diff_ci_low = tt$conf.int[1], mean_diff_ci_high = tt$conf.int[2],
         isolates_first_higher = sum(x > y), V = unname(wt$statistic), P = wt$p.value)
})))
write_csv(paired, "./output/stats/08c_alpha_paired_contrasts.csv")

# PARTITION AND TRAIT TESTS (pool level, primary depth) ####
specs <- list(
  list(label = "ornamentation height, continuous", term = "trait_orn_height_mean", covars = other_trait_cols),
  list(label = "heavy ornamentation (>= 2 um) vs rest", term = "orn_high", covars = other_trait_cols),
  list(label = "ornamentation rank", term = "orn_rank", covars = other_trait_cols),
  list(label = "any ornamentation vs smooth", term = "orn_any", covars = other_trait_cols),
  list(label = "wall investment (with heavy ornamentation)", term = "trait_investment_mean", covars = c("orn_high", "trait_vol_mean", "trait_shape_median")),
  list(label = "spore volume (with heavy ornamentation)", term = "trait_vol_mean", covars = c("orn_high", "trait_shape_median", "trait_investment_mean")),
  list(label = "spore shape (with heavy ornamentation)", term = "trait_shape_median", covars = c("orn_high", "trait_vol_mean", "trait_investment_mean"))
)
# standardized coefficient of the term (code_predictor scales numeric predictors to unit SD)
std_coef <- function(y, m, sp, strata) {
  z <- function(cols) do.call(cbind, lapply(cols, function(v) code_predictor(m[[v]])))
  Tm <- z(sp$term); if (all(Tm == 0)) return(NA_real_)
  L <- if (is.null(strata)) NULL else model.matrix(~ factor(m[[strata]]))[, -1, drop = FALSE]
  X <- cbind(1, L, z(phylo_cols), z(sp$covars), Tm)
  unname(tail(qr.coef(qr(X), y), 1))
}
spore_sets <- c("unsterilized", "sterilized", "episporic", "endosporic")
pa <- alpha %>% filter(depth == depths[1], set %in% spore_sets)

alpha_partition <- list(); alpha_traits <- list()
for (k in spore_sets) for (mt in c("richness", "shannon")) {
  a <- pa %>% filter(set == k)
  m <- meta[match(a$sample_id, meta$sample_id), ]
  y <- a[[mt]]
  d <- dist(y); D <- as.matrix(d)
  est <- partition_fractions(gower_center(d), m)
  jk_rows <- jack_rows(m$isolate)
  jk <- t(sapply(jk_rows, function(keep) partition_fractions(gower_subset(D, keep), m[keep, ])))
  alpha_partition[[length(alpha_partition) + 1]] <- tibble(set = k, metric = mt, fraction = names(est), estimate = unname(est),
                                                           n_pools = nrow(a), n_isolates = n_distinct(m$isolate)) %>%
    bind_cols(jack_summary(est, jk))
  for (sp in specs) for (st in list(NULL, "family")) {
    tst <- isolate_block_permanova(d, m, sp$term, sp$covars, fixed = phylo_cols, strata = st, nperm = nperm)
    bt <- t(sapply(jk_rows, function(keep) {
      c(partial_R2 = partial_r2_term(gower_subset(D, keep), m[keep, ], sp$term, sp$covars, phylo_cols, st),
        std_coef = std_coef(y[keep], m[keep, ], sp, st))
    }))
    b0 <- std_coef(y, m, sp, st)
    ci_r2 <- jack_summary(tst$partial_R2, bt[, "partial_R2"]); ci_b <- jack_summary(b0, bt[, "std_coef"])
    alpha_traits[[length(alpha_traits) + 1]] <- tst %>%
      mutate(set = k, metric = mt, test = sp$label,
             partial_R2_ci_low = ci_r2$ci_low, partial_R2_ci_high = ci_r2$ci_high,
             std_coef = b0, std_coef_ci_low = ci_b$ci_low, std_coef_ci_high = ci_b$ci_high,
             n_jack = ci_r2$n_jack)
  }
}
alpha_partition <- bind_rows(alpha_partition)
alpha_traits <- as_tibble(bind_rows(alpha_traits)) %>% relocate(set, metric, test, strata)
write_csv(alpha_partition, "./output/stats/08c_alpha_partition.csv")
write_csv(alpha_traits, "./output/stats/08c_alpha_trait_tests.csv")

options(width = 200)
print(summary_by_set %>% filter(metric != "exp_shannon") %>% mutate(across(where(is.numeric), ~ round(.x, 2))), n = 40, width = Inf)
print(paired %>% filter(metric != "exp_shannon") %>% mutate(across(where(is.numeric), ~ signif(.x, 3))), n = 40, width = Inf)
print(alpha_partition %>% filter(fraction %in% c("identity_total", "isolate_within_species", "phylogeny_unique", "traits_unique")) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))), n = 40, width = Inf)
print(alpha_traits %>% select(set, metric, test, strata, F, partial_R2, partial_R2_ci_low, partial_R2_ci_high, std_coef, P) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))), n = 120, width = Inf)
