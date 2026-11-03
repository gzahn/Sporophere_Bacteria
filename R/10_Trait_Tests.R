# SPORE TRAIT TESTS ####
# Results section 2 detail: which spore traits are associated with bacterial composition, in which
# community set, and how robust that is.
# Framework (AGENTS.md): pool-level PERMANOVA; each trait term tested given the other traits and
# AMF phylogeny (PCoA axes 1-3, held fixed); trait values shuffled among isolates, unrestricted and
# within AMF family (family in the model). Isolates are independent trait replicates.
# Ornamentation is framed as heavy (>= 2 um) vs rest, the natural gap in observed values; the other
# codings (continuous, three-class, rank, any-vs-smooth) are reported for completeness.
#   - trait tests on the four sets (episporic, endosporic, raw unsterilized, raw sterilized), Bray
#   - presence-absence (Jaccard) for heavy ornamentation and wall investment
#   - leave-one-ornamented-isolate-out sensitivity (heavy ornamentation, wall investment)
#   - sterilization-efficacy tests: was sterilization less effective on heavily ornamented spores?
# Distances: weighted UniFrac (primary, decision 2026-11-02) and Bray-Curtis get the full trait grid,
# drop-one and the sterilization-effect test; Jaccard and unweighted UniFrac get the reduced grid
# (heavy ornamentation and wall investment; episporic and raw unsterilized). The UniFrac sections run
# last, in their own seeded stream, so the Bray-Curtis/Jaccard results are unchanged by them.
# "three-class: low (<= 1 um) vs smooth" is flagged exploratory = TRUE in 10_trait_tests.csv
# (decision 2026-11-03: in need of more careful study; supplementary at most).
# Soil rule: --soil_rule=paired (default, primary) or --soil_rule=any (supplementary; outputs under
# output/stats/supplement/any_soil/). See run_pipeline.sh.

## packages ####
library(tidyverse)
library(phyloseq)
library(vegan)
library(ape)

## functions ####
source("./R/functions.R")
rule <- soil_rule_arg()
bac_tree <- load_bacterial_tree()
set.seed(666)
nperm <- 9999        # primary tests
nperm_sens <- 1999   # leave-one-out sensitivity

## data ####
ps <- readRDS("./data/physeq/spore_pools.RDS")
soil <- readRDS("./data/physeq/bulk_soil.RDS")
tree <- readRDS("./data/phylogeny/AMF_study_species_tree.rds")
meta <- pool_metadata(ps, tree)
otu <- otu_matrix(ps)
sets <- list(
  episporic = otu_matrix(readRDS(file.path(rule$comp, "episporic.RDS"))),
  endosporic = otu_matrix(readRDS(file.path(rule$comp, "endosporic.RDS"))),
  raw_unsterilized = otu[meta$treatment == "unsterile", ],
  raw_sterilized = otu[meta$treatment == "sterile", ]
)
sets <- lapply(sets, function(M) M[rowSums(M) > 0, colSums(M) > 0])
dist_of <- function(M, method) if (method == "wunifrac") unifrac_dist(M, bac_tree, TRUE) else if (method == "uunifrac") unifrac_dist(M, bac_tree, FALSE) else if (method == "bray") vegdist(M / rowSums(M), "bray") else vegdist((M > 0) * 1, "jaccard", binary = TRUE)
meta_of <- function(M) meta[match(rownames(M), meta$sample_id), ]

# TRAIT TESTS ####
specs <- list(
  list(label = "heavy ornamentation (>= 2 um) vs rest", term = "orn_high", covars = other_trait_cols),
  list(label = "wall investment (with heavy ornamentation)", term = "trait_investment_mean", covars = c("orn_high", "trait_vol_mean", "trait_shape_median")),
  list(label = "spore volume (with heavy ornamentation)", term = "trait_vol_mean", covars = c("orn_high", "trait_shape_median", "trait_investment_mean")),
  list(label = "spore shape (with heavy ornamentation)", term = "trait_shape_median", covars = c("orn_high", "trait_vol_mean", "trait_investment_mean")),
  list(label = "ornamentation height, continuous", term = "trait_orn_height_mean", covars = other_trait_cols),
  list(label = "three-class: heavy vs smooth", term = "orn_high", covars = c("orn_low", other_trait_cols)),
  list(label = "three-class: low (<= 1 um) vs smooth", term = "orn_low", covars = c("orn_high", other_trait_cols)),
  list(label = "ornamentation rank", term = "orn_rank", covars = other_trait_cols),
  list(label = "any ornamentation vs smooth", term = "orn_any", covars = other_trait_cols)
)
run_spec <- function(M, method, sp, strata, np) {
  isolate_block_permanova(dist_of(M, method), meta_of(M), sp$term, sp$covars, fixed = phylo_cols,
                          strata = strata, nperm = np) %>%
    mutate(test = sp$label, distance = method)
}
trait_tests <- list()
for (k in names(sets)) for (sp in specs) for (st in list(NULL, "family")) {
  trait_tests[[length(trait_tests) + 1]] <- run_spec(sets[[k]], "bray", sp, st, nperm) %>% mutate(set = k)
}
for (k in c("episporic", "raw_unsterilized")) for (sp in specs[1:2]) for (st in list(NULL, "family")) {
  trait_tests[[length(trait_tests) + 1]] <- run_spec(sets[[k]], "jaccard", sp, st, nperm) %>% mutate(set = k)
}
trait_tests <- as_tibble(bind_rows(trait_tests)) %>% relocate(set, distance, test, strata)

# LEAVE-ONE-ORNAMENTED-ISOLATE-OUT ####
orn_isolates <- meta %>% filter(orn > 0) %>% distinct(isolate, g_spp, orn) %>% arrange(orn)
drop_one <- list()
for (i in c("none", orn_isolates$isolate)) for (k in c("episporic", "raw_unsterilized")) {
  M <- sets[[k]]
  if (i != "none") M <- M[meta_of(M)$isolate != i, ]
  for (sp in specs[1:2]) for (st in list(NULL, "family")) {
    drop_one[[length(drop_one) + 1]] <- run_spec(M, "bray", sp, st, nperm_sens) %>% mutate(set = k, dropped = i)
  }
}
drop_one <- as_tibble(bind_rows(drop_one)) %>%
  left_join(orn_isolates %>% rename(dropped = isolate, dropped_species = g_spp, dropped_ornamentation = orn), by = "dropped") %>%
  relocate(set, dropped, dropped_species, dropped_ornamentation, test, strata)

# STERILIZATION EFFICACY ####
# If ornamentation sheltered bacteria from hypochlorite, heavily ornamented isolates should show
# (A) a smaller within-isolate sterilization effect on composition and (B) a smaller share of their
# unsterilized reads removed by sterilization (classified episporic). Permutation test on the
# regression slope (heavily ornamented vs other isolates), free and within family; two-sided.
soil_taxa <- soil_taxa_for_rule(soil, meta$isolate, rule$rule)
comp <- derive_compartments(otu, meta$isolate, meta$treatment, soil_taxa, classify = FALSE)
ra <- otu / rowSums(otu)
iso <- meta %>% distinct(isolate, .keep_all = TRUE) %>% select(isolate, family, orn_high)
efficacy <- map_dfr(iso$isolate, function(i) {
  r <- which(meta$isolate == i); s <- r[meta$treatment[r] == "sterile"]; u <- r[meta$treatment[r] == "unsterile"]
  D <- as.matrix(vegdist(ra[r, ], "bray")); dimnames(D) <- list(r, r)
  within <- c(D[as.character(s), as.character(s)][upper.tri(diag(length(s)))],
              D[as.character(u), as.character(u)][upper.tri(diag(length(u)))])
  ecto_rows <- rownames(comp$ecto) %in% meta$sample_id[u]
  tibble(isolate = i,
         sterilization_effect = mean(D[as.character(s), as.character(u)]) - mean(within),
         episporic_read_share = sum(comp$ecto[ecto_rows, ]) / sum(otu[u, ]))
}) %>% left_join(iso, by = "isolate")
perm_slope <- function(y, x, fam, within_family, B = nperm) {
  ok <- is.finite(y); y <- y[ok]; x <- x[ok]; fam <- fam[ok]
  tstat <- function(xx) summary(lm(y ~ xx))$coefficients[2, 3]
  t0 <- tstat(x)
  nl <- replicate(B, {
    xx <- x
    if (within_family) { for (g in unique(fam)) { w <- which(fam == g); if (length(w) > 1) xx[w] <- x[w][sample.int(length(w))] } }
    else xx <- sample(x)
    tstat(xx)
  })
  c(t = t0, df = length(y) - 2, P = (sum(abs(nl) >= abs(t0) - 1e-12) + 1) / (B + 1))
}
efficacy_tests <- map_dfr(c("sterilization_effect", "episporic_read_share"), function(v) {
  a <- perm_slope(efficacy[[v]], efficacy$orn_high, efficacy$family, FALSE)
  b <- perm_slope(efficacy[[v]], efficacy$orn_high, efficacy$family, TRUE)
  tibble(metric = v,
         mean_heavily_ornamented = mean(efficacy[[v]][efficacy$orn_high == 1]),
         mean_other = mean(efficacy[[v]][efficacy$orn_high == 0]),
         n_heavily_ornamented = sum(efficacy$orn_high == 1), n_other = sum(efficacy$orn_high == 0),
         t = a[["t"]], df = a[["df"]], P = a[["P"]], P_within_family = b[["P"]])
})

# UNIFRAC ####
# Weighted UniFrac (primary): the full trait grid on all four sets, unrestricted and within family,
# leave-one-ornamented-isolate-out, and the sterilization-effect test (metric A with weighted UniFrac
# in place of Bray-Curtis; metric B, the episporic read share, does not depend on the distance).
# Unweighted UniFrac: the reduced grid used for Jaccard.
uf <- withr::with_seed(666, {
  tt <- list()
  for (k in names(sets)) for (sp in specs) for (st in list(NULL, "family")) {
    tt[[length(tt) + 1]] <- run_spec(sets[[k]], "wunifrac", sp, st, nperm) %>% mutate(set = k)
  }
  for (k in c("episporic", "raw_unsterilized")) for (sp in specs[1:2]) for (st in list(NULL, "family")) {
    tt[[length(tt) + 1]] <- run_spec(sets[[k]], "uunifrac", sp, st, nperm) %>% mutate(set = k)
  }
  d1 <- list()
  for (i in c("none", orn_isolates$isolate)) for (k in c("episporic", "raw_unsterilized")) {
    M <- sets[[k]]
    if (i != "none") M <- M[meta_of(M)$isolate != i, ]
    for (sp in specs[1:2]) for (st in list(NULL, "family")) {
      d1[[length(d1) + 1]] <- run_spec(M, "wunifrac", sp, st, nperm_sens) %>% mutate(set = k, dropped = i)
    }
  }
  eff <- map_dfr(iso$isolate, function(i) {
    r <- which(meta$isolate == i); s <- r[meta$treatment[r] == "sterile"]; u <- r[meta$treatment[r] == "unsterile"]
    D <- as.matrix(unifrac_dist(otu[r, ], bac_tree, TRUE)); dimnames(D) <- list(r, r)
    within <- c(D[as.character(s), as.character(s)][upper.tri(diag(length(s)))],
                D[as.character(u), as.character(u)][upper.tri(diag(length(u)))])
    tibble(isolate = i, sterilization_effect_wunifrac = mean(D[as.character(s), as.character(u)]) - mean(within))
  })
  y <- eff$sterilization_effect_wunifrac; x <- iso$orn_high[match(eff$isolate, iso$isolate)]
  fam <- iso$family[match(eff$isolate, iso$isolate)]
  a <- perm_slope(y, x, fam, FALSE); b <- perm_slope(y, x, fam, TRUE)
  eff_test <- tibble(metric = "sterilization_effect_wunifrac",
                     mean_heavily_ornamented = mean(y[x == 1]), mean_other = mean(y[x == 0]),
                     n_heavily_ornamented = sum(x == 1), n_other = sum(x == 0),
                     t = a[["t"]], df = a[["df"]], P = a[["P"]], P_within_family = b[["P"]])
  list(trait_tests = as_tibble(bind_rows(tt)), drop_one = as_tibble(bind_rows(d1)), efficacy = eff, efficacy_test = eff_test)
})

# EXPORT ####
trait_tests <- bind_rows(trait_tests, uf$trait_tests %>% relocate(set, distance, test, strata)) %>%
  mutate(exploratory = test == "three-class: low (<= 1 um) vs smooth")
drop_one <- bind_rows(drop_one, uf$drop_one %>%
  left_join(orn_isolates %>% rename(dropped = isolate, dropped_species = g_spp, dropped_ornamentation = orn), by = "dropped") %>%
  relocate(set, dropped, dropped_species, dropped_ornamentation, test, strata))
efficacy <- efficacy %>% left_join(uf$efficacy, by = "isolate")
efficacy_tests <- bind_rows(efficacy_tests, uf$efficacy_test)
write_csv(trait_tests, file.path(rule$stats, "10_trait_tests.csv"))
write_csv(drop_one, file.path(rule$stats, "10_drop_one_isolate.csv"))
write_csv(efficacy, file.path(rule$stats, "10_sterilization_efficacy_by_isolate.csv"))
write_csv(efficacy_tests, file.path(rule$stats, "10_sterilization_efficacy_tests.csv"))

options(width = 200)
print(trait_tests %>% mutate(across(where(is.numeric), ~ round(.x, 3))) %>% select(set, distance, test, strata, df_term, df_resid, F, partial_R2, P), n = 300, width = Inf)
print(efficacy_tests, width = Inf)
