# SUBSTRATE CONTROL: IS THE HOST SIGNAL A BACKGROUND-SOIL ARTIFACT? ####
# Decisions 2026-11-03. Two analyses, over the isolates with a bulk-substrate library (all 28 since the
# 2026-11-12 rebuild on corrected labels; WV222-21's library is shallow, 629 reads).
#
# 1. Spore-vs-soil scale bar. How different are spores from the substrate they grew in, compared with
#    how different sterilized and unsterilized pools are from each other? PERMANOVA on the spore pools
#    + matched soils with sample type tested given isolate (permutations within isolate). Comparisons:
#    spores vs soil, soil vs unsterilized, soil vs sterilized, unsterilized vs sterilized.
#    Distances: Bray-Curtis and Jaccard are primary HERE because the bacterial tree covers only the
#    spore-pool ASVs (88% of soil reads since the 2026-11-12 rebuild); UniFrac versions use tree-covered ASVs only and are labelled.
#
# 2. Substrate as a component of the variance partition. Each isolate's soil community is summarized
#    as PCoA axes 1-3 of Bray-Curtis among the soils and entered as an isolate-level predictor,
#    alongside AMF phylogeny, traits, species and isolate (partition_fractions()):
#      soil_total                      = adj(Soil)
#      soil_unique                     = adj(Soil + P + T) - adj(P + T)
#      identity_total                  = adj(I)               (26-isolate subset)
#      identity_beyond_soil            = adj(I) - adj(Soil)
#      isolate_within_species          = adj(I) - adj(S)
#      isolate_within_species_beyond_soil = adj(I) - adj(S + Soil)
#    Tests: soil (shuffled among isolates; alone and given phylogeny + traits), isolate after soil
#    (free permutation of pools), isolate after species + soil (pools permuted within species).
#    Four community sets x four distances (weighted UniFrac primary). 95% CIs from the
#    leave-one-isolate-out jackknife (jack_rows(), jack_summary()) for every effect size.

## packages ####
library(tidyverse)
library(phyloseq)
library(vegan)
library(permute)

## functions ####
source("./R/functions.R")
set.seed(666)
nperm <- 9999
bac_tree <- load_bacterial_tree()

## data ####
ps <- readRDS("./data/physeq/spore_pools.RDS")
soil <- readRDS("./data/physeq/bulk_soil.RDS")
amf_tree <- readRDS("./data/phylogeny/AMF_study_species_tree.rds")
meta <- pool_metadata(ps, amf_tree)
otu <- otu_matrix(ps)
soil_otu <- otu_matrix(soil)
soil_iso <- as.character(soil@sam_data$isolate)
rownames(soil_otu) <- soil_iso
stopifnot(!anyDuplicated(soil_iso))

dist_of <- function(M, method, tree_only = FALSE) {
  if (method %in% c("wunifrac", "uunifrac")) {
    M <- M[, colnames(M) %in% bac_tree$tip.label, drop = FALSE]
    return(unifrac_dist(M, bac_tree, weighted = method == "wunifrac"))
  }
  if (method == "bray") vegdist(M / rowSums(M), "bray") else vegdist((M > 0) * 1, "jaccard", binary = TRUE)
}
methods <- c("wunifrac", "bray", "jaccard", "uunifrac")

# 1. SPORE-VS-SOIL SCALE BAR ####
keep <- meta$isolate %in% soil_iso
taxa <- union(colnames(otu), colnames(soil_otu))
pad <- function(m) { out <- matrix(0, nrow(m), length(taxa), dimnames = list(rownames(m), taxa)); out[, colnames(m)] <- m; out }
combo <- rbind(pad(otu[keep, ]), pad(soil_otu))
combo <- combo[, colSums(combo) > 0]
cmeta <- data.frame(sample = rownames(combo),
                    isolate = c(meta$isolate[keep], soil_iso),
                    type = c(ifelse(meta$treatment[keep] == "sterile", "sterilized", "unsterilized"), rep("soil", length(soil_iso))))
cmeta$is_soil <- as.numeric(cmeta$type == "soil")
tree_read_share <- tibble(type = cmeta$type, share = rowSums(combo[, colnames(combo) %in% bac_tree$tip.label]) / rowSums(combo)) %>%
  group_by(type) %>% summarise(mean_share_of_reads_on_tree = mean(share), .groups = "drop")

comparisons <- list(
  "spores vs soil" = list(rows = rep(TRUE, nrow(cmeta)), term = "is_soil"),
  "soil vs unsterilized" = list(rows = cmeta$type %in% c("soil", "unsterilized"), term = "type"),
  "soil vs sterilized" = list(rows = cmeta$type %in% c("soil", "sterilized"), term = "type"),
  "unsterilized vs sterilized" = list(rows = cmeta$type %in% c("unsterilized", "sterilized"), term = "type")
)
# marginal R2 of the type term given isolate (for the jackknife)
type_r2 <- function(g, iso, x) {
  ssfit <- function(X) sum(diag(qr.fitted(qr(X), g$G)))
  I <- model.matrix(~ factor(iso))
  X <- code_predictor(x)
  (ssfit(cbind(I, X)) - ssfit(I)) / g$SST
}
scale_bar <- map_dfr(methods, function(meth) {
  D_all <- as.matrix(dist_of(combo, meth))
  map_dfr(names(comparisons), function(cn) {
    cp <- comparisons[[cn]]
    sm <- cmeta[cp$rows, ]
    D <- D_all[cp$rows, cp$rows]
    sm$x <- sm[[cp$term]]
    # marginal test of sample type given isolate; type is row 1, Residual row 3
    a <- withr::with_seed(666, adonis2(as.dist(D) ~ x + isolate, data = sm, by = "margin",
                                       permutations = how(blocks = factor(sm$isolate), nperm = nperm)))
    jk <- sapply(jack_rows(sm$isolate), function(keep) type_r2(gower_subset(D, keep), sm$isolate[keep], sm$x[keep]))
    tibble(distance = meth, comparison = cn, n_samples = nrow(sm), df_term = a$Df[1], df_resid = a$Df[3],
           F = a$F[1], R2 = a$R2[1], P = a$`Pr(>F)`[1]) %>%
      bind_cols(jack_summary(a$R2[1], jk)) %>%
      mutate(note = ifelse(meth %in% c("wunifrac", "uunifrac"), "tree-covered ASVs only (soil reads partly excluded)", ""))
  })
})
write_csv(scale_bar, "./output/stats/08b_spore_vs_soil.csv")
write_csv(tree_read_share, "./output/stats/08b_tree_read_share_by_type.csv")

# 2. SUBSTRATE IN THE VARIANCE PARTITION ####
## soil composition axes (isolate-level predictor) ####
soil_pcoa <- cmdscale(vegdist(soil_otu / rowSums(soil_otu), "bray"), k = 3, eig = TRUE)
soil_axes <- as.data.frame(soil_pcoa$points); names(soil_axes) <- paste0("soil_PC", 1:3)
soil_axes$isolate <- rownames(soil_pcoa$points)
soil_cols <- paste0("soil_PC", 1:3)
soil_var <- tibble(soil_axes_variance_explained = sum(soil_pcoa$eig[1:3]) / sum(soil_pcoa$eig[soil_pcoa$eig > 0]))
write_csv(soil_var, "./output/stats/08b_soil_axes_variance.csv")

smeta <- meta %>% filter(isolate %in% soil_iso) %>% left_join(soil_axes, by = "isolate")
stopifnot(!anyNA(smeta$soil_PC1))
sets <- list(
  episporic = otu_matrix(readRDS("./data/physeq/compartments/episporic.RDS")),
  endosporic = otu_matrix(readRDS("./data/physeq/compartments/endosporic.RDS")),
  raw_unsterilized = otu[meta$treatment == "unsterile", ],
  raw_sterilized = otu[meta$treatment == "sterile", ]
)
sets <- lapply(sets, function(M) { M <- M[rownames(M) %in% smeta$sample_id, ]; M[rowSums(M) > 0, colSums(M) > 0] })

substrate_fractions <- function(g, m) {
  z <- function(cols) do.call(cbind, lapply(cols, function(v) code_predictor(m[[v]])))
  a <- function(...) adjusted_r2(cbind(...), g)
  So <- z(soil_cols); P <- z(phylo_cols); Tr <- z(trait_cols)
  S <- code_predictor(m$g_spp); I <- code_predictor(m$isolate)
  aSo <- a(So); aI <- a(I); aS <- a(S); aPT <- a(P, Tr)
  c(soil_total = aSo, soil_unique = a(So, P, Tr) - aPT, identity_total = aI, identity_beyond_soil = aI - aSo,
    isolate_within_species = aI - aS, isolate_within_species_beyond_soil = aI - a(S, So))
}

run_distance <- function(meth) withr::with_seed(666, {
  out_f <- list(); out_t <- list()
  for (k in names(sets)) {
    M <- sets[[k]]; m <- smeta[match(rownames(M), smeta$sample_id), ]
    d <- dist_of(M, meth); D <- as.matrix(d)
    est <- substrate_fractions(gower_center(d), m)
    jk <- t(sapply(jack_rows(m$isolate), function(keep) substrate_fractions(gower_subset(D, keep), m[keep, ])))
    out_f[[k]] <- tibble(set = k, distance = meth, fraction = names(est), estimate = unname(est),
                         n_pools = nrow(M), n_isolates = n_distinct(m$isolate)) %>%
      bind_cols(jack_summary(est, jk))
    a_iso <- adonis2(d ~ soil_PC1 + soil_PC2 + soil_PC3 + isolate, data = m, by = "terms", permutations = nperm)
    a_iws <- adonis2(d ~ soil_PC1 + soil_PC2 + soil_PC3 + g_spp + isolate, data = m, by = "terms",
                     permutations = how(blocks = factor(m$g_spp), nperm = nperm))
    out_t[[k]] <- bind_rows(
      isolate_block_permanova(d, m, soil_cols, nperm = nperm) %>% mutate(test = "soil (soil axes shuffled among isolates)"),
      isolate_block_permanova(d, m, soil_cols, fixed = c(phylo_cols, trait_cols), nperm = nperm) %>%
        mutate(test = "soil | phylogeny + traits (soil axes shuffled among isolates)"),
      tibble(term = "isolate", covariates = "soil_PC1-3", fixed = "", strata = "none",
             df_term = a_iso$Df[4], df_resid = a_iso$Df[5], F = a_iso$F[4], partial_R2 = a_iso$R2[4], P = a_iso$`Pr(>F)`[4],
             n_pools = nrow(M), nperm = nperm, test = "isolate | soil (free permutation)"),
      tibble(term = "isolate", covariates = "soil_PC1-3 + g_spp", fixed = "", strata = "species blocks",
             df_term = a_iws$Df[5], df_resid = a_iws$Df[6], F = a_iws$F[5], partial_R2 = a_iws$R2[5], P = a_iws$`Pr(>F)`[5],
             n_pools = nrow(M), nperm = nperm, test = "isolate | species + soil (pools permuted within species)")
    ) %>% mutate(set = k, distance = meth)
  }
  list(fractions = bind_rows(out_f), tests = bind_rows(out_t))
})
res <- parallel::mclapply(methods, run_distance, mc.cores = length(methods), mc.set.seed = FALSE)
stopifnot(!any(sapply(res, inherits, "try-error")))
substrate_partition <- bind_rows(lapply(res, `[[`, "fractions"))
substrate_tests <- as_tibble(bind_rows(lapply(res, `[[`, "tests"))) %>% relocate(set, distance, test)
write_csv(substrate_partition, "./output/stats/08b_substrate_partition.csv")
write_csv(substrate_tests, "./output/stats/08b_substrate_tests.csv")

options(width = 200)
print(scale_bar %>% mutate(across(where(is.numeric), ~ round(.x, 4))), n = 40, width = Inf)
print(substrate_partition %>% filter(distance %in% c("wunifrac", "bray")) %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = 60, width = Inf)
print(substrate_tests %>% mutate(across(where(is.numeric), ~ round(.x, 4))) %>% select(set, distance, test, df_term, df_resid, F, partial_R2, P), n = 80, width = Inf)
