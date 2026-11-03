# ASSEMBLY DRIVERS: HOST IDENTITY, PHYLOGENY AND SPORE TRAITS BY COMPARTMENT ####
# Central question: do spore traits meaningfully contribute to the assembly of the spore
# microbiome in concert with host identity and phylogeny, and does this differ between the
# episporic and endosporic compartments?
#
# Four community sets: episporic, endosporic (locked compartments, R/07), and the raw unsterilized
# and sterilized pools (no subtraction). Distances: weighted UniFrac (primary, decision 2026-11-02),
# Bray-Curtis, Jaccard and unweighted UniFrac (supplementary).
# Soil rule: --soil_rule=paired (default, primary) or --soil_rule=any (supplementary; compartments
# and the label-swap null use taxa from any INVAM bulk soil; outputs under supplement/any_soil/).
# See run_pipeline.sh.
#
# Partition of composition (adjusted R2 of distance-based models):
#   P = AMF phylogeny (PCoA axes 1-3 of cophenetic distances among species)
#   T = the four TraitAM traits (ornamentation height, volume, shape, wall investment; continuous)
#   S = AMF species identity; I = isolate identity (I nests S; S nests P and T)
#   traits unique = adj(P+T) - adj(P); phylogeny unique = adj(P+T) - adj(T);
#   shared = adj(P) + adj(T) - adj(P+T); species beyond P+T = adj(S) - adj(P+T);
#   isolate within species = adj(I) - adj(S); identity total = adj(I)
#   plus, from the heavy-ornamentation framework used in R/10:
#   heavy ornamentation unique = adj(P + other traits + heavy orn) - adj(P + other traits)
#   wall investment unique     = adj(P + heavy orn + volume + shape + investment) - adj(without investment)
# Tests:
#   traits | phylogeny: pseudo-F with trait values shuffled among isolates, phylogeny held fixed
#   phylogeny | traits: phylogeny axes shuffled among isolates, traits held fixed
#   isolate | species: pools permuted within species; isolate (total): free permutation
# Compartment contrast: for each fraction, episporic - endosporic (and raw unsterilized - sterilized)
#   against a label-swap null: sterilized/unsterilized labels shuffled within isolate, compartments
#   rebuilt with the locked rules, fractions recomputed (999 relabelings; two-sided P).
# Trait-phylogeny correlations: Pearson correlations between each TraitAM trait and AMF phylogeny
#   PCoA axes 1-3 across the 17 species (one value per species), with cor.test P values.

## packages ####
library(tidyverse)
library(phyloseq)
library(vegan)
library(permute)
library(ape)

## functions ####
source("./R/functions.R")
rule <- soil_rule_arg()
bac_tree <- load_bacterial_tree()
set.seed(666)
nperm <- 9999
n_swap <- 999

## data ####
ps <- readRDS("./data/physeq/spore_pools.RDS")
soil <- readRDS("./data/physeq/bulk_soil.RDS")
tree <- readRDS("./data/phylogeny/AMF_study_species_tree.rds")
comp <- list(episporic = readRDS(file.path(rule$comp, "episporic.RDS")),
             endosporic = readRDS(file.path(rule$comp, "endosporic.RDS")))
meta <- pool_metadata(ps, tree)
otu <- otu_matrix(ps)
soil_taxa <- soil_taxa_for_rule(soil, meta$isolate, rule$rule)

raw_sets <- function(trt) {
  u <- otu[trt == "unsterile", ]; s <- otu[trt == "sterile", ]
  list(raw_unsterilized = u[rowSums(u) > 0, colSums(u) > 0], raw_sterilized = s[rowSums(s) > 0, colSums(s) > 0])
}
sets <- c(lapply(comp, otu_matrix), raw_sets(meta$treatment))

# TRAIT-PHYLOGENY CORRELATIONS ####
# Are spore traits proxies for AMF ancestry? One row per species (traits are species-level values).
# Independent of the soil rule and the distance, so written only in the primary (paired) run.
species_traits <- meta %>% distinct(g_spp, .keep_all = TRUE) %>% select(g_spp, all_of(trait_cols), orn_high, all_of(phylo_cols))
trait_phylo_cor <- expand_grid(trait = c(trait_cols, "orn_high"), axis = phylo_cols) %>%
  mutate(test = map2(trait, axis, ~ cor.test(species_traits[[.x]], species_traits[[.y]], method = "pearson")),
         r = map_dbl(test, "estimate"), P = map_dbl(test, "p.value"), n_species = nrow(species_traits)) %>%
  select(-test)
if (rule$rule == "paired") {
  write_csv(trait_phylo_cor, "./output/stats/09_trait_phylogeny_correlations.csv")
  write_csv(tibble(phylo_axes_variance_explained = attr(meta, "phylo_var_explained")), "./output/stats/09_phylogeny_axes_variance.csv")
}

# PARTITION ####
design <- function(m) {
  z <- function(cols) do.call(cbind, lapply(cols, function(v) code_predictor(m[[v]])))
  list(P = z(phylo_cols), T = z(trait_cols), O = z(other_trait_cols), H = z("orn_high"),
       S = code_predictor(m$g_spp), I = code_predictor(m$isolate))
}
fraction_names <- c("traits_unique", "phylogeny_unique", "shared_phylogeny_traits", "species_beyond_phylogeny_traits",
                    "isolate_within_species", "identity_total", "traits_total", "phylogeny_total",
                    "heavy_ornamentation_unique", "wall_investment_unique")
partition <- function(M, method) {
  m <- meta[match(rownames(M), meta$sample_id), ]
  g <- gower_center(community_dist_matrix(M, method)); X <- design(m)
  a <- function(...) adjusted_r2(cbind(...), g)
  aP <- a(X$P); aT <- a(X$T); aPT <- a(X$P, X$T); aS <- a(X$S); aI <- a(X$I)
  no_inv <- setdiff(other_trait_cols, "trait_investment_mean")
  aPOH <- a(X$P, X$O, X$H); aPO <- a(X$P, X$O)
  aPH_all <- a(X$P, X$H, X$O)
  aPH_noinv <- a(X$P, X$H, do.call(cbind, lapply(no_inv, function(v) code_predictor(m[[v]]))))
  c(traits_unique = aPT - aP, phylogeny_unique = aPT - aT, shared_phylogeny_traits = aP + aT - aPT,
    species_beyond_phylogeny_traits = aS - aPT, isolate_within_species = aI - aS, identity_total = aI,
    traits_total = aT, phylogeny_total = aP,
    heavy_ornamentation_unique = aPOH - aPO, wall_investment_unique = aPH_all - aPH_noinv)
}
# distance on a count matrix (community_dist works on phyloseq objects)
community_dist_matrix <- function(M, method) {
  if (method == "wunifrac") return(unifrac_dist(M, bac_tree, weighted = TRUE))
  if (method == "uunifrac") return(unifrac_dist(M, bac_tree, weighted = FALSE))
  if (method == "bray") vegdist(M / rowSums(M), "bray") else vegdist((M > 0) * 1, "jaccard", binary = TRUE)
}

# One distance: partition fractions plus tests for set k.
partition_tests_one <- function(meth, k) {
  M <- sets[[k]]; m <- meta[match(rownames(M), meta$sample_id), ]
  d <- community_dist_matrix(M, meth)
  part <- c(set = k, distance = meth, partition(M, meth),
            n_pools = nrow(M), n_isolates = n_distinct(m$isolate), n_species = n_distinct(m$g_spp))
  a_I <- adonis2(d ~ g_spp + isolate, data = m, by = "terms", permutations = how(blocks = m$g_spp, nperm = nperm))
  a_tot <- adonis2(d ~ isolate, data = m, permutations = nperm)
  tst <- bind_rows(
    isolate_block_permanova(d, m, trait_cols, fixed = phylo_cols, nperm = nperm) %>%
      mutate(test = "traits | phylogeny (traits shuffled among isolates)"),
    isolate_block_permanova(d, m, phylo_cols, fixed = trait_cols, nperm = nperm) %>%
      mutate(test = "phylogeny | traits (phylogeny shuffled among isolates)"),
    tibble(term = "isolate", covariates = "g_spp", fixed = "", strata = "species blocks",
           df_term = a_I$Df[2], df_resid = a_I$Df[3], F = a_I$F[2], partial_R2 = a_I$R2[2], P = a_I$`Pr(>F)`[2],
           n_pools = nrow(M), nperm = nperm, test = "isolate | species (pools permuted within species)"),
    tibble(term = "isolate", covariates = "", fixed = "", strata = "none",
           df_term = a_tot$Df[1], df_resid = a_tot$Df[2], F = a_tot$F[1], partial_R2 = a_tot$R2[1], P = a_tot$`Pr(>F)`[1],
           n_pools = nrow(M), nperm = nperm, test = "isolate (total identity; free permutation)")
  ) %>% mutate(set = k, distance = meth)
  list(partition = part, tests = tst)
}

# COMPARTMENT CONTRASTS (label-swap null) ####
contrast_fractions <- function(trt, meth) {
  cc <- derive_compartments(otu, meta$isolate, trt, soil_taxa, classify = FALSE)
  r <- raw_sets(trt)
  c(derived = partition(cc$ecto, meth) - partition(cc$endo, meth),
    raw = partition(r$raw_unsterilized, meth) - partition(r$raw_sterilized, meth))
}
p2 <- function(o, nl) min(1, 2 * min((sum(nl >= o - 1e-12) + 1) / (length(nl) + 1), (sum(nl <= o + 1e-12) + 1) / (length(nl) + 1)))
contrast_one <- function(meth) {
  obs <- contrast_fractions(meta$treatment, meth)
  null <- t(replicate(n_swap, {
    trt <- meta$treatment
    for (i in unique(meta$isolate)) { r <- which(meta$isolate == i); trt[r] <- sample(meta$treatment[r]) }
    contrast_fractions(trt, meth)
  }))
  tibble(
    comparison = ifelse(grepl("^derived", names(obs)), "episporic - endosporic", "raw unsterilized - raw sterilized"),
    fraction = sub("^(derived|raw)\\.", "", names(obs)), distance = meth,
    observed = unname(obs), null_median = apply(null, 2, median),
    null_q025 = apply(null, 2, quantile, 0.025), null_q975 = apply(null, 2, quantile, 0.975),
    P_two_sided = mapply(p2, obs, split(null, col(null))), n_relabelings = n_swap)
}

# RUN BY DISTANCE GROUP ####
# Partition + tests for every set, then the label-swap contrasts. Three groups, each in its own
# random-number stream seeded at 666, run in parallel (forked; mc.set.seed = FALSE so the seed set
# inside each group is the only one that matters): Bray-Curtis + Jaccard (one shared stream, as
# before the UniFrac metrics were added, so those results are unchanged), weighted UniFrac (primary)
# and unweighted UniFrac.
run_group <- function(methods) withr::with_seed(666, {
  pt <- list()
  for (meth in methods) for (k in names(sets)) pt[[length(pt) + 1]] <- partition_tests_one(meth, k)
  list(partitions = lapply(pt, `[[`, "partition"), tests = lapply(pt, `[[`, "tests"),
       contrasts = bind_rows(lapply(methods, contrast_one)))
})
groups <- parallel::mclapply(list(c("bray", "jaccard"), "wunifrac", "uunifrac"), run_group,
                             mc.cores = 3, mc.set.seed = FALSE)
stopifnot(!any(sapply(groups, inherits, "try-error")))
partitions <- bind_rows(lapply(unlist(lapply(groups, `[[`, "partitions"), recursive = FALSE), function(x) as_tibble(as.list(x)))) %>%
  mutate(across(-c(set, distance), as.numeric))
tests <- as_tibble(bind_rows(unlist(lapply(groups, `[[`, "tests"), recursive = FALSE))) %>% relocate(set, distance, test)
contrasts <- bind_rows(lapply(groups, `[[`, "contrasts"))
write_csv(partitions, file.path(rule$stats, "09_partition.csv"))
write_csv(tests, file.path(rule$stats, "09_partition_tests.csv"))
write_csv(contrasts, file.path(rule$stats, "09_compartment_contrasts.csv"))

options(width = 200)
print(partitions %>% mutate(across(where(is.numeric), ~ round(.x, 3))), width = Inf)
print(tests %>% mutate(across(where(is.numeric), ~ round(.x, 3))) %>% select(set, distance, test, df_term, df_resid, F, partial_R2, P), n = 100, width = Inf)
print(contrasts %>% mutate(across(where(is.numeric), ~ round(.x, 4))), n = 120, width = Inf)
