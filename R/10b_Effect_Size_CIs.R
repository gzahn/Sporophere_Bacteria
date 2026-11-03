# EFFECT-SIZE CONFIDENCE INTERVALS ####
# Decision 2026-11-03: every result is reported with an effect size and a 95% CI. This script adds
# leave-one-isolate-out jackknife CIs (jack_summary(); estimate +/- t * jackknife SE, with the
# jackknife bias reported beside each estimate) to the effect sizes of R/08, R/09 and R/10.
# Distances are computed once per set; each replicate drops one isolate's pools from the full matrix.
# The same isolate is dropped from every set in a replicate, so differences between sets get valid CIs.
#   - 09 partition fractions (adjusted R2), every set and distance
#   - surface - interior differences in each fraction: episporic - endosporic and raw unsterilized -
#     raw sterilized, computed on the same replicate (the label-swap null in R/09 gives their P values)
#   - 09 partition tests: partial R2 of traits | phylogeny, phylogeny | traits, isolate | species, isolate
#   - 10 trait tests: partial R2 of every trait specification (same grids as R/10)
#   - 08 sterilization: partial R2 of treatment given isolate (all pools)
# Point estimates are checked against output/stats/09_partition.csv and 10_trait_tests.csv.

## packages ####
library(tidyverse)
library(phyloseq)
library(vegan)

## functions ####
source("./R/functions.R")
set.seed(666)
bac_tree <- load_bacterial_tree()

## data ####
ps <- readRDS("./data/physeq/spore_pools.RDS")
amf_tree <- readRDS("./data/phylogeny/AMF_study_species_tree.rds")
meta <- pool_metadata(ps, amf_tree)
otu <- otu_matrix(ps)
raw_sets <- function(trt) {
  u <- otu[trt == "unsterile", ]; s <- otu[trt == "sterile", ]
  list(raw_unsterilized = u[rowSums(u) > 0, colSums(u) > 0], raw_sterilized = s[rowSums(s) > 0, colSums(s) > 0])
}
sets <- c(list(episporic = otu_matrix(readRDS("./data/physeq/compartments/episporic.RDS")),
               endosporic = otu_matrix(readRDS("./data/physeq/compartments/endosporic.RDS"))),
          raw_sets(meta$treatment))
sets[1:2] <- lapply(sets[1:2], function(M) M[rowSums(M) > 0, colSums(M) > 0])
dist_of <- function(M, method) {
  if (method == "wunifrac") return(unifrac_dist(M, bac_tree, TRUE))
  if (method == "uunifrac") return(unifrac_dist(M, bac_tree, FALSE))
  if (method == "bray") vegdist(M / rowSums(M), "bray") else vegdist((M > 0) * 1, "jaccard", binary = TRUE)
}

# trait specifications, as in R/10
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
trait_grid <- function(meth, k) {
  full <- meth %in% c("wunifrac", "bray")
  if (full) specs else if (k %in% c("episporic", "raw_unsterilized")) specs[1:2] else list()
}
# partial R2 of the 09 partition tests
ssfit <- function(g, X) sum(diag(qr.fitted(qr(X), g$G)))
test_effects <- function(g, m) {
  S <- code_predictor(m$g_spp); I <- code_predictor(m$isolate)
  c("traits | phylogeny" = partial_r2_term(g, m, trait_cols, fixed = phylo_cols),
    "phylogeny | traits" = partial_r2_term(g, m, phylo_cols, fixed = trait_cols),
    "isolate | species" = (ssfit(g, cbind(1, S, I)) - ssfit(g, cbind(1, S))) / g$SST,
    "isolate" = (ssfit(g, cbind(1, I)) - ssfit(g, matrix(1, nrow(m), 1))) / g$SST)
}
trait_effects <- function(g, m, meth, k) {
  out <- c()
  for (sp in trait_grid(meth, k)) for (st in list(NULL, "family")) {
    out[paste(sp$label, ifelse(is.null(st), "none", st), sep = " || ")] <- partial_r2_term(g, m, sp$term, sp$covars, phylo_cols, st)
  }
  out
}

isolates <- sort(unique(meta$isolate))

run_distance <- function(meth) {
  Ds <- lapply(sets, function(M) as.matrix(dist_of(M, meth)))
  ms <- lapply(sets, function(M) meta[match(rownames(M), meta$sample_id), ])
  stat_set <- function(k, drop = NULL) {
    m <- ms[[k]]; D <- Ds[[k]]
    keep <- which(m$isolate != ifelse(is.null(drop), "", drop))
    g <- gower_subset(D, keep); m <- m[keep, ]
    list(fr = partition_fractions(g, m), te = test_effects(g, m), tr = trait_effects(g, m, meth, k))
  }
  set_names <- setNames(names(sets), names(sets))
  est <- lapply(set_names, stat_set)
  jk <- lapply(setNames(isolates, isolates), function(i) lapply(set_names, stat_set, drop = i))
  # sterilization: treatment | isolate, all pools
  Dall <- as.matrix(dist_of(otu, meth))
  ster <- function(keep) {
    g <- gower_subset(Dall, keep); I <- model.matrix(~ factor(meta$isolate[keep])); Tr <- code_predictor(meta$treatment[keep])
    (ssfit(g, cbind(I, Tr)) - ssfit(g, I)) / g$SST
  }
  ster_est <- ster(seq_len(nrow(meta)))
  ster_jk <- sapply(jack_rows(meta$isolate), ster)

  summarise_part <- function(part) {
    map_dfr(names(sets), function(k) {
      e <- est[[k]][[part]]
      if (!length(e)) return(NULL)
      reps <- do.call(rbind, lapply(jk, function(b) b[[k]][[part]][names(e)]))
      tibble(set = k, distance = meth, effect = names(e), estimate = unname(e)) %>% bind_cols(jack_summary(e, reps))
    })
  }
  diffs <- map_dfr(list(c("episporic", "endosporic"), c("raw_unsterilized", "raw_sterilized")), function(pr) {
    e <- est[[pr[1]]]$fr - est[[pr[2]]]$fr
    reps <- do.call(rbind, lapply(jk, function(b) b[[pr[1]]]$fr - b[[pr[2]]]$fr))
    tibble(comparison = paste(pr, collapse = " - "), distance = meth, fraction = names(e), estimate = unname(e)) %>%
      bind_cols(jack_summary(e, reps))
  })
  list(fractions = summarise_part("fr") %>% rename(fraction = effect),
       tests = summarise_part("te") %>% rename(test = effect),
       traits = summarise_part("tr") %>% separate(effect, c("test", "strata"), sep = " \\|\\| "),
       diffs = diffs,
       sterilization = tibble(distance = meth, effect = "treatment | isolate (all pools)", estimate = ster_est) %>%
         bind_cols(jack_summary(ster_est, ster_jk)))
}
res <- parallel::mclapply(c("wunifrac", "bray", "jaccard", "uunifrac"), run_distance, mc.cores = 4, mc.set.seed = FALSE)
stopifnot(!any(sapply(res, inherits, "try-error")))
pick <- function(x) bind_rows(lapply(res, `[[`, x))
fractions <- pick("fractions"); tests <- pick("tests"); traits <- pick("traits"); diffs <- pick("diffs"); ster <- pick("sterilization")

# CHECK POINT ESTIMATES AGAINST R/09 AND R/10 ####
p09 <- read_csv("./output/stats/09_partition.csv", show_col_types = FALSE) %>%
  pivot_longer(-c(set, distance, n_pools, n_isolates, n_species), names_to = "fraction", values_to = "published")
chk1 <- fractions %>% inner_join(p09, by = c("set", "distance", "fraction"))
p10 <- read_csv("./output/stats/10_trait_tests.csv", show_col_types = FALSE) %>% select(set, distance, test, strata, published = partial_R2)
chk2 <- traits %>% inner_join(p10, by = c("set", "distance", "test", "strata"))
p09t <- read_csv("./output/stats/09_partition_tests.csv", show_col_types = FALSE) %>%
  mutate(test = sub(" \\(.*$", "", test)) %>% select(set, distance, test, published = partial_R2)
chk3 <- tests %>% inner_join(p09t, by = c("set", "distance", "test"))
stopifnot(nrow(chk1) == nrow(fractions), max(abs(chk1$estimate - chk1$published)) < 1e-8,
          nrow(chk2) == nrow(traits), max(abs(chk2$estimate - chk2$published)) < 1e-8,
          nrow(chk3) == nrow(tests), max(abs(chk3$estimate - chk3$published)) < 1e-8)

write_csv(fractions, "./output/stats/10b_partition_CIs.csv")
write_csv(diffs, "./output/stats/10b_partition_contrast_CIs.csv")
write_csv(tests, "./output/stats/10b_partition_test_effect_CIs.csv")
write_csv(traits, "./output/stats/10b_trait_partial_R2_CIs.csv")
write_csv(ster, "./output/stats/10b_sterilization_R2_CIs.csv")

options(width = 200)
print(fractions %>% filter(distance == "wunifrac") %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = 50, width = Inf)
print(diffs %>% filter(distance == "wunifrac") %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = 30, width = Inf)
print(ster %>% mutate(across(where(is.numeric), ~ round(.x, 4))), width = Inf)
