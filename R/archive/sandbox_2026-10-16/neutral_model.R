# SLOAN NEUTRAL COMMUNITY MODEL: SPORE POOLS VS THEIR POT SOILS (sandbox, 2026-10-16) ####
# Treats INVAM bulk soil as the source pool for spore-associated bacteria and asks which
# taxa occur on spores more (above neutral) or less (below neutral) often than expected
# from their soil abundance. Fitted separately for sterilized and unsterilized RAW pools
# (no subtraction compartments).
#
# Version A (standard Sloan; Burns et al. 2016 ISME J): source p_i = mean relative abundance
#   across all bulk soils (unrarefied); occurrence frequency across rarefied spore pools;
#   migration rate m fitted by nonlinear least squares (minpack.lm::nlsLM); 95% Wilson CI on
#   predicted frequency (Hmisc::binconf) classifies taxa as above / neutral / below.
# Version B (matched source): each pool's expectation uses its OWN pot soil; one m fitted by
#   maximum likelihood over all isolate x ASV pairs (binomial occurrences). Taxa classified by
#   aggregated observed vs expected occurrences (z > 1.96 / < -1.96).
# Taxa present on spores but absent from the source cannot be modelled (expected frequency 0)
#   and are tallied separately as "not in source".
# Repeated rarefaction: 25 draws at each of 1000, 3000, 5000 reads; pools below a depth are
#   dropped at that depth.
# Trait link: per pool, share of rarefied reads from above-neutral taxa (version A), averaged
#   over draws; tested against traits with isolate-block permutation (Euclidean distance on
#   the share = univariate PERMANOVA).
#
# Inputs (read only): data/physeq_objects/clean_physeq_object.RDS,
#   data/physeq_objects/clean_invam_bulk_soil_physeq_object.RDS, data/metadata/sporosphere_metadata.csv
# Soil isolate names are corrected in memory from the metadata CSV; saved objects are not modified.
# Outputs: output/sandbox_2026-10-16/

suppressMessages({
  library(tidyverse); library(phyloseq); library(vegan); library(minpack.lm); library(Hmisc)
})
set.seed(20261016)
out_dir <- "./output/sandbox_2026-10-16"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
depths <- c(1000, 3000, 5000)
n_draws <- 25
nperm <- 1999

# DATA ####
ps <- readRDS("./data/physeq_objects/clean_physeq_object.RDS")
soil <- readRDS("./data/physeq_objects/clean_invam_bulk_soil_physeq_object.RDS")
meta_csv <- read_csv("./data/metadata/sporosphere_metadata.csv", show_col_types = FALSE) %>% as.data.frame()
row.names(meta_csv) <- meta_csv$sample_id
sample_data(soil) <- sample_data(meta_csv[sample_names(soil), ])  # corrected isolate names (memory only)

spore_otu <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) spore_otu <- t(spore_otu)
soil_otu <- as(otu_table(soil), "matrix"); if (taxa_are_rows(soil)) soil_otu <- t(soil_otu)
taxa <- union(colnames(spore_otu), colnames(soil_otu))
pad <- function(M) { X <- matrix(0, nrow(M), length(taxa), dimnames = list(rownames(M), taxa)); X[, colnames(M)] <- M; X }
spore_otu <- pad(spore_otu); soil_otu <- pad(soil_otu)
meta <- microbiome::meta(ps) %>% mutate(isolate = as.character(isolate),
                                         orn_high = as.numeric(trait_orn_height_mean >= 2))
soil_meta <- microbiome::meta(soil) %>% mutate(isolate = as.character(isolate))
soil_ra <- soil_otu / rowSums(soil_otu)
p_pooled <- colMeans(soil_ra)                                 # version A source
p_matched <- soil_ra; rownames(p_matched) <- soil_meta$isolate  # version B sources (one soil per isolate)

rarefy_rows <- function(M, depth) {
  M <- M[rowSums(M) >= depth, , drop = FALSE]
  R <- t(apply(M, 1, function(x) { s <- sample(rep.int(seq_along(x), x), depth); tabulate(s, length(x)) }))
  dimnames(R) <- dimnames(M); R
}

# VERSION A: standard Sloan fit ####
fit_sloan <- function(spp, p) {
  N <- mean(rowSums(spp)); d <- 1 / N
  keep <- p > 0
  freq <- colSums(spp[, keep, drop = FALSE] > 0) / nrow(spp); pk <- p[keep]
  fit <- nlsLM(freq ~ pbeta(d, N * m * pk, N * m * (1 - pk), lower.tail = FALSE), start = list(m = 0.1))
  m <- coef(fit)[["m"]]
  pred <- pbeta(d, N * m * pk, N * m * (1 - pk), lower.tail = FALSE)
  ci <- binconf(pred * nrow(spp), nrow(spp), alpha = 0.05, method = "wilson", return.df = TRUE)
  cls <- ifelse(freq > ci$Upper, "above", ifelse(freq < ci$Lower, "below", "neutral"))
  observed <- freq > 0
  not_in_source <- colnames(spp)[!keep & colSums(spp > 0) > 0]
  list(m = m, R2 = 1 - sum((freq - pred)^2) / sum((freq - mean(freq))^2), N = N, n_pools = nrow(spp),
       class = setNames(cls, names(pk)), observed = observed, not_in_source = not_in_source,
       n_taxa_fit = sum(keep))
}

# VERSION B: matched-source maximum likelihood ####
fit_matched <- function(spp, pool_iso) {
  N <- mean(rowSums(spp)); d <- 1 / N
  isos <- intersect(unique(pool_iso), rownames(p_matched))
  # occurrences k and trials n per isolate x taxon, restricted to taxa present in that isolate's soil
  rows <- lapply(isos, function(i) {
    pi <- p_matched[i, ]; keep <- pi > 0
    s <- spp[pool_iso == i, keep, drop = FALSE]
    data.frame(isolate = i, taxon = names(pi)[keep], p = pi[keep], k = colSums(s > 0), n = nrow(s))
  })
  D <- bind_rows(rows)
  nll <- function(lm) {
    m <- exp(lm); P <- pbeta(d, N * m * D$p, N * m * (1 - D$p), lower.tail = FALSE)
    P <- pmin(pmax(P, 1e-12), 1 - 1e-12)
    -sum(dbinom(D$k, D$n, P, log = TRUE))
  }
  opt <- optimize(nll, c(log(1e-6), log(10)))
  m <- exp(opt$minimum)
  D$P <- pbeta(d, N * m * D$p, N * m * (1 - D$p), lower.tail = FALSE)
  agg <- D %>% group_by(taxon) %>% summarise(O = sum(k), E = sum(n * P), V = sum(n * P * (1 - P)), .groups = "drop") %>%
    mutate(z = (O - E) / sqrt(pmax(V, 1e-12)), class = ifelse(z > 1.96, "above", ifelse(z < -1.96, "below", "neutral")))
  list(m = m, class = setNames(agg$class, agg$taxon), n_isolates = length(isos))
}

# RUN REPEATED RAREFACTION ####
results <- list(); classes_A <- list(); classes_B <- list(); pool_share <- list()
for (depth in depths) for (trt in c("sterile", "unsterile")) for (b in seq_len(n_draws)) {
  ids <- meta$sample_id[meta$treatment == trt]
  spp <- rarefy_rows(spore_otu[ids, , drop = FALSE], depth)
  iso <- meta$isolate[match(rownames(spp), meta$sample_id)]
  A <- fit_sloan(spp, p_pooled)
  B <- fit_matched(spp, iso)
  ra <- spp / depth
  above <- names(A$class)[A$class == "above"]; below <- names(A$class)[A$class == "below"]
  results[[length(results) + 1]] <- tibble(
    depth, treatment = trt, draw = b, pools = A$n_pools, m_A = A$m, R2_A = A$R2,
    taxa_fit_A = A$n_taxa_fit,
    above_taxa_A = sum(A$class == "above" & A$observed), below_taxa_A = sum(A$class == "below" & A$observed),
    neutral_taxa_A = sum(A$class == "neutral" & A$observed), not_in_source_taxa = length(A$not_in_source),
    above_reads_A = mean(rowSums(ra[, above, drop = FALSE])), below_reads_A = mean(rowSums(ra[, below, drop = FALSE])),
    not_in_source_reads = mean(rowSums(ra[, A$not_in_source, drop = FALSE])),
    m_B = B$m, above_taxa_B = sum(B$class == "above"), below_taxa_B = sum(B$class == "below"),
    isolates_B = B$n_isolates
  )
  classes_A[[length(classes_A) + 1]] <- tibble(depth, treatment = trt, draw = b, taxon = names(A$class), class = A$class)
  classes_B[[length(classes_B) + 1]] <- tibble(depth, treatment = trt, draw = b, taxon = names(B$class), class = B$class)
  pool_share[[length(pool_share) + 1]] <- tibble(depth, treatment = trt, draw = b, sample_id = rownames(ra),
                                                 above_share = rowSums(ra[, above, drop = FALSE]),
                                                 not_in_source_share = rowSums(ra[, A$not_in_source, drop = FALSE]))
}
results <- bind_rows(results); classes_A <- bind_rows(classes_A); classes_B <- bind_rows(classes_B); pool_share <- bind_rows(pool_share)
write_csv(results, file.path(out_dir, "neutral_fits_by_draw.csv"))

# SUMMARIES ####
fit_summary <- results %>% group_by(depth, treatment) %>%
  summarise(across(c(pools, m_A, R2_A, above_taxa_A, below_taxa_A, neutral_taxa_A, not_in_source_taxa,
                     above_reads_A, below_reads_A, not_in_source_reads, m_B, above_taxa_B, below_taxa_B),
                   list(mean = mean, sd = sd)), .groups = "drop")
write_csv(fit_summary, file.path(out_dir, "neutral_fit_summary.csv"))

# per-taxon consistency: share of draws in which a taxon is above / below neutral (version A)
tax <- as.data.frame(as(tax_table(ps), "matrix")) %>% rownames_to_column("taxon")
consistency <- classes_A %>% group_by(depth, treatment, taxon) %>%
  summarise(p_above = mean(class == "above"), p_below = mean(class == "below"), .groups = "drop") %>%
  left_join(tax %>% select(taxon, Phylum, Family, Genus), by = "taxon")
write_csv(consistency, file.path(out_dir, "neutral_taxon_consistency_A.csv"))
consistency_B <- classes_B %>% group_by(depth, treatment, taxon) %>%
  summarise(p_above = mean(class == "above"), p_below = mean(class == "below"), .groups = "drop")
write_csv(consistency_B, file.path(out_dir, "neutral_taxon_consistency_B.csv"))

# agreement between versions A and B on consistently above-neutral taxa (>= 80% of draws)
agreement <- consistency %>% select(depth, treatment, taxon, pA = p_above) %>%
  inner_join(consistency_B %>% select(depth, treatment, taxon, pB = p_above), by = c("depth", "treatment", "taxon")) %>%
  group_by(depth, treatment) %>%
  summarise(above_A = sum(pA >= 0.8), above_B = sum(pB >= 0.8), above_both = sum(pA >= 0.8 & pB >= 0.8), .groups = "drop")
write_csv(agreement, file.path(out_dir, "neutral_A_vs_B_agreement.csv"))

# which genera dominate the consistently above-neutral taxa (version A, depth 3000)
top_above <- consistency %>% filter(depth == 3000, p_above >= 0.8) %>%
  count(treatment, Phylum, Genus, sort = TRUE) %>% group_by(treatment) %>% slice_head(n = 15) %>% ungroup()
write_csv(top_above, file.path(out_dir, "neutral_top_above_genera_3000.csv"))

# not-in-source taxa: which genera (are CaGg / Mycoplasmatales here?)
nis_taxa <- colnames(spore_otu)[p_pooled == 0 & colSums(spore_otu > 0) > 0]
nis_summary <- tax %>% filter(taxon %in% nis_taxa) %>%
  mutate(reads = colSums(spore_otu)[taxon]) %>%
  group_by(Phylum, Order, Genus) %>% summarise(asvs = n(), reads = sum(reads), .groups = "drop") %>% arrange(desc(reads))
write_csv(nis_summary, file.path(out_dir, "neutral_not_in_source_taxa.csv"))

# STERILE VS UNSTERILE: per-pool shares, averaged over draws, paired by isolate ####
share_pool <- pool_share %>% group_by(depth, treatment, sample_id) %>%
  summarise(above_share = mean(above_share), not_in_source_share = mean(not_in_source_share), .groups = "drop") %>%
  left_join(meta %>% select(sample_id, isolate, family, genus, orn_high, trait_orn_height_mean,
                            trait_vol_mean, trait_shape_median, trait_investment_mean), by = "sample_id")
write_csv(share_pool, file.path(out_dir, "neutral_pool_shares.csv"))
paired <- share_pool %>% group_by(depth, isolate, treatment) %>%
  summarise(above_share = mean(above_share), nis = mean(not_in_source_share), .groups = "drop") %>%
  pivot_wider(names_from = treatment, values_from = c(above_share, nis)) %>% drop_na() %>%
  group_by(depth) %>%
  summarise(isolates = n(),
            above_sterile = mean(above_share_sterile), above_unsterile = mean(above_share_unsterile),
            above_V = wilcox.test(above_share_sterile, above_share_unsterile, paired = TRUE)$statistic,
            above_P = wilcox.test(above_share_sterile, above_share_unsterile, paired = TRUE)$p.value,
            nis_sterile = mean(nis_sterile), nis_unsterile = mean(nis_unsterile),
            nis_V = wilcox.test(nis_sterile, nis_unsterile, paired = TRUE)$statistic,
            nis_P = wilcox.test(nis_sterile, nis_unsterile, paired = TRUE)$p.value, .groups = "drop")
write_csv(paired, file.path(out_dir, "neutral_sterile_vs_unsterile.csv"))

# TRAITS: isolate-block permutation on the above-neutral share ####
# (self-contained copy of the pool-level isolate-block PERMANOVA; functions.R on main is untouched)
isolate_block_permanova <- function(dist, meta, term, covars = character(0), strata = NULL, nperm = 1999, seed = 666) {
  set.seed(seed); n <- nrow(meta)
  D2 <- as.matrix(dist)^2; C <- diag(n) - 1 / n; G <- -0.5 * C %*% D2 %*% C; SST <- sum(diag(G))
  ssfit <- function(X) sum(diag(qr.fitted(qr(X), G)))
  vars <- c(term, covars)
  iso <- meta[!duplicated(meta$isolate), c("isolate", vars, strata), drop = FALSE]
  L <- if (is.null(strata)) matrix(nrow = n, ncol = 0) else model.matrix(~ factor(meta[[strata]]))[, -1, drop = FALSE]
  code <- function(x) { x <- as.numeric(x); if (sd(x) > 0) scale(x) else matrix(0, length(x), 1) }
  stat <- function(ip) {
    m <- ip[match(meta$isolate, ip$isolate), , drop = FALSE]
    Tm <- do.call(cbind, lapply(term, function(v) code(m[[v]])))
    Zm <- if (length(covars)) do.call(cbind, lapply(covars, function(v) code(m[[v]]))) else matrix(nrow = n, ncol = 0)
    full <- cbind(1, L, Tm, Zm); red <- cbind(1, L, Zm); ff <- ssfit(full); fr <- ssfit(red)
    dfT <- qr(full)$rank - qr(red)$rank; dfR <- n - qr(full)$rank
    c(F = ((ff - fr) / dfT) / ((SST - ff) / dfR), R2 = (ff - fr) / SST, dfT = dfT, dfR = dfR)
  }
  s0 <- stat(iso); grp <- if (is.null(strata)) rep(1, nrow(iso)) else as.character(iso[[strata]])
  nullF <- replicate(nperm, { idx <- seq_len(nrow(iso)); for (g in unique(grp)) { w <- which(grp == g); if (length(w) > 1) idx[w] <- w[sample.int(length(w))] }
    p <- iso; p[, vars] <- iso[idx, vars]; stat(p)[["F"]] })
  tibble(term = paste(term, collapse = "+"), strata = ifelse(is.null(strata), "none", strata), df_term = s0[["dfT"]],
         df_resid = s0[["dfR"]], F = s0[["F"]], partial_R2 = s0[["R2"]], P = (sum(nullF >= s0[["F"]] - 1e-12) + 1) / (nperm + 1))
}
traits <- c("trait_vol_mean", "trait_shape_median", "trait_investment_mean")
trait_tests <- share_pool %>% group_by(depth, treatment) %>% group_modify(function(x, k) {
  x <- as.data.frame(x); x$family <- as.character(x$family)
  d <- dist(x$above_share)
  bind_rows(
    isolate_block_permanova(d, x, "orn_high", traits, nperm = nperm),
    isolate_block_permanova(d, x, "orn_high", traits, strata = "family", nperm = nperm),
    isolate_block_permanova(d, x, "trait_investment_mean", c("orn_high", traits[1:2]), nperm = nperm),
    isolate_block_permanova(d, x, "trait_investment_mean", c("orn_high", traits[1:2]), strata = "family", nperm = nperm)
  ) %>% mutate(mean_share_heavy = mean(x$above_share[x$orn_high == 1]), mean_share_other = mean(x$above_share[x$orn_high == 0]),
               pools = nrow(x))
}) %>% ungroup()
write_csv(trait_tests, file.path(out_dir, "neutral_trait_tests.csv"))

print(fit_summary %>% select(depth, treatment, pools_mean, m_A_mean, m_A_sd, R2_A_mean, above_taxa_A_mean, below_taxa_A_mean,
                             above_reads_A_mean, below_reads_A_mean, not_in_source_reads_mean, m_B_mean), width = Inf)
print(agreement); print(paired, width = Inf); print(trait_tests, width = Inf)
