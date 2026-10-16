# SLOAN NEUTRAL COMMUNITY MODEL: SPORE POOLS WITH BULK SOIL AS THE SOURCE ####
# Supplement to Results section 1: if spore bacteria were a random draw from the surrounding
# substrate, their occurrence across pools should follow the Sloan neutral model with the bulk
# soils as the source pool. Fitted separately for raw sterilized and unsterilized pools.
#   Version A (Burns et al. 2016 ISME J): source p_i = mean relative abundance across all bulk soils
#     (unrarefied); occurrence frequency across rarefied spore pools; migration rate m by nonlinear
#     least squares (minpack.lm::nlsLM); 95% Wilson interval (Hmisc::binconf) classifies taxa as
#     above / neutral / below.
#   Version B (matched source): each pool's expectation uses its own pot soil; one m by maximum
#     likelihood over isolate x taxon binomial occurrences; taxa classified by aggregated z-score.
#   Taxa absent from the source cannot be modelled (expected frequency 0); they are tallied as
#     "not in source".
#   Repeated rarefaction: 25 draws at each of 1,000, 3,000 and 5,000 reads (pools below a depth
#     are dropped at that depth); results are averaged over draws.
#   Trait link: share of each pool's rarefied reads from above-neutral taxa (version A), averaged
#     over draws, tested against heavy ornamentation with isolate-block permutation.

## packages ####
library(tidyverse)
library(phyloseq)
library(vegan)
library(minpack.lm)
library(Hmisc)
library(ape)

## functions ####
source("./R/functions.R")
set.seed(666)
depths <- c(1000, 3000, 5000)
n_draws <- 25
nperm <- 9999

## data ####
ps <- readRDS("./data/physeq/spore_pools.RDS")
soil <- readRDS("./data/physeq/bulk_soil.RDS")
tree <- readRDS("./data/phylogeny/AMF_study_species_tree.rds")
meta <- pool_metadata(ps, tree)
spore_otu <- otu_matrix(ps); soil_otu <- otu_matrix(soil)
taxa <- union(colnames(spore_otu), colnames(soil_otu))
pad <- function(M) { X <- matrix(0, nrow(M), length(taxa), dimnames = list(rownames(M), taxa)); X[, colnames(M)] <- M; X }
spore_otu <- pad(spore_otu); soil_otu <- pad(soil_otu)
soil_iso <- as.character(soil@sam_data$isolate)
soil_ra <- soil_otu / rowSums(soil_otu)
p_pooled <- colMeans(soil_ra)
p_matched <- soil_ra; rownames(p_matched) <- soil_iso

rarefy_rows <- function(M, depth) {
  M <- M[rowSums(M) >= depth, , drop = FALSE]
  R <- t(apply(M, 1, function(x) { s <- sample(rep.int(seq_along(x), x), depth); tabulate(s, length(x)) }))
  dimnames(R) <- dimnames(M); R
}

# VERSION A ####
fit_sloan <- function(spp, p) {
  N <- mean(rowSums(spp)); d <- 1 / N
  keep <- p > 0
  freq <- colSums(spp[, keep, drop = FALSE] > 0) / nrow(spp); pk <- p[keep]
  fit <- nlsLM(freq ~ pbeta(d, N * m * pk, N * m * (1 - pk), lower.tail = FALSE), start = list(m = 0.1))
  m <- coef(fit)[["m"]]
  pred <- pbeta(d, N * m * pk, N * m * (1 - pk), lower.tail = FALSE)
  ci <- binconf(pred * nrow(spp), nrow(spp), alpha = 0.05, method = "wilson", return.df = TRUE)
  cls <- ifelse(freq > ci$Upper, "above", ifelse(freq < ci$Lower, "below", "neutral"))
  list(m = m, R2 = 1 - sum((freq - pred)^2) / sum((freq - mean(freq))^2), n_pools = nrow(spp),
       class = setNames(cls, names(pk)), observed = freq > 0,
       not_in_source = colnames(spp)[!keep & colSums(spp > 0) > 0], n_taxa_fit = sum(keep))
}
# VERSION B ####
fit_matched <- function(spp, pool_iso) {
  N <- mean(rowSums(spp)); d <- 1 / N
  isos <- intersect(unique(pool_iso), rownames(p_matched))
  D <- bind_rows(lapply(isos, function(i) {
    pi <- p_matched[i, ]; keep <- pi > 0; s <- spp[pool_iso == i, keep, drop = FALSE]
    data.frame(isolate = i, taxon = names(pi)[keep], p = pi[keep], k = colSums(s > 0), n = nrow(s))
  }))
  nll <- function(lm) { m <- exp(lm); P <- pbeta(d, N * m * D$p, N * m * (1 - D$p), lower.tail = FALSE)
    P <- pmin(pmax(P, 1e-12), 1 - 1e-12); -sum(dbinom(D$k, D$n, P, log = TRUE)) }
  m <- exp(optimize(nll, c(log(1e-6), log(10)))$minimum)
  D$P <- pbeta(d, N * m * D$p, N * m * (1 - D$p), lower.tail = FALSE)
  agg <- D %>% group_by(taxon) %>% summarise(O = sum(k), E = sum(n * P), V = sum(n * P * (1 - P)), .groups = "drop") %>%
    mutate(z = (O - E) / sqrt(pmax(V, 1e-12)), class = ifelse(z > 1.96, "above", ifelse(z < -1.96, "below", "neutral")))
  list(m = m, class = setNames(agg$class, agg$taxon), n_isolates = length(isos))
}

# REPEATED RAREFACTION ####
fits <- list(); classes_A <- list(); classes_B <- list(); pool_share <- list()
for (depth in depths) for (trt in c("sterile", "unsterile")) for (b in seq_len(n_draws)) {
  ids <- meta$sample_id[meta$treatment == trt]
  spp <- rarefy_rows(spore_otu[ids, , drop = FALSE], depth)
  iso <- meta$isolate[match(rownames(spp), meta$sample_id)]
  A <- fit_sloan(spp, p_pooled); B <- fit_matched(spp, iso)
  ra <- spp / depth
  above <- names(A$class)[A$class == "above"]; below <- names(A$class)[A$class == "below"]
  fits[[length(fits) + 1]] <- tibble(
    depth, treatment = trt, draw = b, pools = A$n_pools, m_A = A$m, R2_A = A$R2, taxa_fit_A = A$n_taxa_fit,
    above_taxa_A = sum(A$class == "above" & A$observed), below_taxa_A = sum(A$class == "below" & A$observed),
    neutral_taxa_A = sum(A$class == "neutral" & A$observed), not_in_source_taxa = length(A$not_in_source),
    above_reads_A = mean(rowSums(ra[, above, drop = FALSE])), below_reads_A = mean(rowSums(ra[, below, drop = FALSE])),
    not_in_source_reads = mean(rowSums(ra[, A$not_in_source, drop = FALSE])),
    m_B = B$m, above_taxa_B = sum(B$class == "above"), below_taxa_B = sum(B$class == "below"), isolates_B = B$n_isolates)
  classes_A[[length(classes_A) + 1]] <- tibble(depth, treatment = trt, draw = b, taxon = names(A$class), class = A$class)
  classes_B[[length(classes_B) + 1]] <- tibble(depth, treatment = trt, draw = b, taxon = names(B$class), class = B$class)
  pool_share[[length(pool_share) + 1]] <- tibble(depth, treatment = trt, draw = b, sample_id = rownames(ra),
                                                 above_share = rowSums(ra[, above, drop = FALSE]),
                                                 not_in_source_share = rowSums(ra[, A$not_in_source, drop = FALSE]))
}
fits <- bind_rows(fits); classes_A <- bind_rows(classes_A); classes_B <- bind_rows(classes_B); pool_share <- bind_rows(pool_share)
write_csv(fits, "./output/stats/12_neutral_fits_by_draw.csv")
fit_summary <- fits %>% group_by(depth, treatment) %>%
  summarise(across(c(pools, m_A, R2_A, taxa_fit_A, above_taxa_A, below_taxa_A, neutral_taxa_A, not_in_source_taxa,
                     above_reads_A, below_reads_A, not_in_source_reads, m_B, above_taxa_B, below_taxa_B), list(mean = mean, sd = sd)),
            .groups = "drop")
write_csv(fit_summary, "./output/stats/12_neutral_fit_summary.csv")

# per-taxon consistency and agreement between versions
tax <- as.data.frame(as(tax_table(ps), "matrix")) %>% rownames_to_column("taxon")
consistency <- classes_A %>% group_by(depth, treatment, taxon) %>%
  summarise(p_above = mean(class == "above"), p_below = mean(class == "below"), .groups = "drop") %>%
  left_join(tax %>% select(taxon, Phylum, Class, Order, Family, Genus), by = "taxon")
write_csv(consistency, "./output/stats/12_neutral_taxon_consistency_A.csv")
consistency_B <- classes_B %>% group_by(depth, treatment, taxon) %>%
  summarise(p_above = mean(class == "above"), p_below = mean(class == "below"), .groups = "drop")
write_csv(consistency_B, "./output/stats/12_neutral_taxon_consistency_B.csv")
agreement <- consistency %>% select(depth, treatment, taxon, pA = p_above) %>%
  inner_join(consistency_B %>% select(depth, treatment, taxon, pB = p_above), by = c("depth", "treatment", "taxon")) %>%
  group_by(depth, treatment) %>%
  summarise(above_A = sum(pA >= 0.8), above_B = sum(pB >= 0.8), above_both = sum(pA >= 0.8 & pB >= 0.8), .groups = "drop")
write_csv(agreement, "./output/stats/12_neutral_A_vs_B_agreement.csv")

# taxa absent from every bulk soil (not modelled): which lineages, by reads
nis_taxa <- colnames(spore_otu)[p_pooled == 0 & colSums(spore_otu) > 0]
nis_summary <- tax %>% filter(taxon %in% nis_taxa) %>%
  mutate(reads = colSums(spore_otu)[taxon]) %>%
  group_by(Phylum, Class, Order, Family, Genus) %>% summarise(asvs = n(), reads = sum(reads), .groups = "drop") %>%
  arrange(desc(reads))
write_csv(nis_summary, "./output/stats/12_not_in_source_lineages.csv")

# STERILIZED VS UNSTERILIZED (paired by isolate) AND TRAIT LINK ####
share_pool <- pool_share %>% group_by(depth, treatment, sample_id) %>%
  summarise(above_share = mean(above_share), not_in_source_share = mean(not_in_source_share), .groups = "drop") %>%
  left_join(meta %>% select(sample_id, isolate, family, g_spp, orn_high, all_of(trait_cols), all_of(phylo_cols)), by = "sample_id")
write_csv(share_pool, "./output/stats/12_neutral_pool_shares.csv")
paired <- share_pool %>% group_by(depth, isolate, treatment) %>%
  summarise(above = mean(above_share), nis = mean(not_in_source_share), .groups = "drop") %>%
  pivot_wider(names_from = treatment, values_from = c(above, nis)) %>% drop_na() %>%
  group_by(depth) %>%
  summarise(isolates = n(),
            above_sterilized = mean(above_sterile), above_unsterilized = mean(above_unsterile),
            above_V = wilcox.test(above_sterile, above_unsterile, paired = TRUE)$statistic,
            above_P = wilcox.test(above_sterile, above_unsterile, paired = TRUE)$p.value,
            not_in_source_sterilized = mean(nis_sterile), not_in_source_unsterilized = mean(nis_unsterile),
            not_in_source_V = wilcox.test(nis_sterile, nis_unsterile, paired = TRUE)$statistic,
            not_in_source_P = wilcox.test(nis_sterile, nis_unsterile, paired = TRUE)$p.value, .groups = "drop")
write_csv(paired, "./output/stats/12_neutral_sterilized_vs_unsterilized.csv")
trait_tests <- share_pool %>% group_by(depth, treatment) %>% group_modify(function(x, k) {
  x <- as.data.frame(x)
  d <- dist(x$above_share)
  bind_rows(
    isolate_block_permanova(d, x, "orn_high", other_trait_cols, fixed = phylo_cols, nperm = nperm),
    isolate_block_permanova(d, x, "orn_high", other_trait_cols, fixed = phylo_cols, strata = "family", nperm = nperm)
  ) %>% mutate(mean_share_heavily_ornamented = mean(x$above_share[x$orn_high == 1]),
               mean_share_other = mean(x$above_share[x$orn_high == 0]))
}) %>% ungroup()
write_csv(trait_tests, "./output/stats/12_neutral_trait_tests.csv")

options(width = 200)
print(fit_summary %>% select(depth, treatment, pools_mean, m_A_mean, R2_A_mean, above_reads_A_mean, not_in_source_reads_mean, m_B_mean), width = Inf)
print(paired, width = Inf)
print(trait_tests %>% select(depth, treatment, strata, F, partial_R2, P), width = Inf)
