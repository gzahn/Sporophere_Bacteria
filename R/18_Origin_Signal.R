# REMNANT ORIGIN SIGNAL ####
# Does anything of an isolate's field origin survive 4 to 29 pot-culture cycles at INVAM?
# Origins, habitat, climate, accession year and pot generations come from
# data/metadata/isolate_origins.csv (INVAM accession records; the number after the dash in an
# INVAM code counts pot-culture cycles, https://invam.ku.edu/code-names). A null result is the
# expected outcome; the test exists because reviewers will ask whether origin, rather than host
# identity, explains the isolate signal.
#
# Same framework as R/09 and R/10: pool-level distance models, isolate-level predictors, isolate-block
# permutation (all pools of an isolate move together), 9,999 permutations, leave-one-isolate-out
# jackknife CIs on partial R2. Weighted UniFrac is primary, Bray-Curtis supplementary. Four sets:
# endemic episporic and endosporic (paired soil rule, R/07) and the raw unsterilized and sterilized pools.
#
# Tests
#   1. Within-species origin (primary). Region of origin given species, region labels shuffled among
#      isolates within species. Species holds phylogeny and traits constant, so only the five species
#      whose isolates differ in region carry information (A. morrowiae, A. koskei, Gi. albida,
#      Ra. verrucosa; Gi. gigantea and Ce. pellucida isolates share a region). Secondary predictor:
#      warm (tropical/subtropical) vs other climate. The number of distinct within-species relabelings
#      is small, so the smallest attainable P is reported with each test. Effect size is compared
#      with the isolate-within-species partial R2 from the same model (how much of it origin covers).
#   2. Geography given phylogeny and traits. Origin coordinates as 3D Cartesian coordinates on the unit
#      sphere (an exact Euclidean embedding: chord distance is monotone in great-circle distance),
#      shuffled among isolates; AMF phylogeny axes 1-3 and the four traits held fixed. Sensitivity run
#      on isolates located to county level or finer. Secondary: distance-decay regression on isolate
#      pairs (mean between-isolate community distance ~ log(1 + km) + AMF cophenetic distance + trait
#      distance; geographic matrix permuted by isolate, one-sided for decay).
#   3. Same-origin pairs (descriptive). Mean between-isolate distance of each focal pair, as a
#      percentile of a matched reference set of isolate pairs (lower = more similar).
#   4. Habitat and climate (exploratory). Habitat group (isolates with known habitat) and warm climate,
#      each given phylogeny and traits, shuffled among isolates.
#   5. Time in culture. Pot generations given species (shuffled within species) and given phylogeny
#      and traits (unrestricted); accession year as the alternative explanation; whether spore pools
#      share more reads with their own substrate as generations accumulate. Interactions between
#      generations and origin terms are not tested: generations vary too little within species.

## packages ####
library(tidyverse)
library(phyloseq)
library(vegan)
library(ape)

## functions ####
source("./R/functions.R")
bac_tree <- load_bacterial_tree()
set.seed(666)
nperm <- 9999
distances <- c("wunifrac", "bray")

## data ####
ps <- readRDS("./data/physeq/spore_pools.RDS")
amf_tree <- readRDS("./data/phylogeny/AMF_study_species_tree.rds")
comp <- list(episporic = readRDS("./data/physeq/compartments/episporic.RDS"),
             endosporic = readRDS("./data/physeq/compartments/endosporic.RDS"))
origins <- read_csv("./data/metadata/isolate_origins.csv", show_col_types = FALSE)
meta <- pool_metadata(ps, amf_tree)
otu <- otu_matrix(ps)

# origin table must cover every isolate and agree on family
stopifnot(setequal(origins$isolate, unique(meta$isolate)))
fam_check <- distinct(meta, isolate, family) %>% left_join(origins, by = "isolate", suffix = c("", "_origin"))
stopifnot(all(fam_check$family == fam_check$family_origin))

# isolate-level origin predictors joined to pools
to_xyz <- function(lat, lon) {
  la <- lat * pi / 180; lo <- lon * pi / 180
  cbind(geo_x = cos(la) * cos(lo), geo_y = cos(la) * sin(lo), geo_z = sin(la))
}
origins <- origins %>%
  mutate(habitat_known = ifelse(habitat == "Unknown", NA, habitat),
         fine_location = coord_precision %in% c("site", "town", "county")) %>%
  bind_cols(as_tibble(to_xyz(.$latitude, .$longitude)))
origin_vars <- c("region", "warm_climate", "habitat_known", "pot_generations", "invam_year",
                 "geo_x", "geo_y", "geo_z", "fine_location", "latitude", "longitude", "coord_precision", "invam_accession")
meta <- left_join(meta, select(origins, isolate, all_of(origin_vars)), by = "isolate")
geo_cols <- c("geo_x", "geo_y", "geo_z")

raw_sets <- function(trt) {
  u <- otu[trt == "unsterile", ]; s <- otu[trt == "sterile", ]
  list(raw_unsterilized = u[rowSums(u) > 0, colSums(u) > 0], raw_sterilized = s[rowSums(s) > 0, colSums(s) > 0])
}
sets <- c(lapply(comp, otu_matrix), raw_sets(meta$treatment))

community_dist_matrix <- function(M, method) {
  if (method == "wunifrac") return(unifrac_dist(M, bac_tree, weighted = TRUE))
  vegdist(M / rowSums(M), "bray")
}

# number of distinct relabelings of `term` among isolates (within strata); 1 / this is the smallest attainable P
n_relabelings <- function(m, term, strata = NULL) {
  iso <- m[!duplicated(m$isolate), , drop = FALSE]
  lab <- do.call(paste, c(lapply(term, function(v) iso[[v]]), sep = "|"))
  grp <- if (is.null(strata)) rep("all", nrow(iso)) else iso[[strata]]
  prod(sapply(split(lab, grp), function(l) exp(lfactorial(length(l)) - sum(lfactorial(table(l))))))
}

# one test: permutation P (isolate_block_permanova) plus jackknife CI on partial R2.
# `keep` restricts the pools (e.g. isolates with known habitat); distances are subset, not recomputed.
run_test <- function(D, m, label, term, fixed = character(0), strata = NULL, keep = rep(TRUE, nrow(m))) {
  m <- m[keep, , drop = FALSE]; D <- D[keep, keep, drop = FALSE]
  d <- as.dist(D)
  res <- isolate_block_permanova(d, m, term, fixed = fixed, strata = strata, nperm = nperm)
  g <- gower_center(d)
  jr <- jack_rows(m$isolate)
  reps <- sapply(jr, function(idx) partial_r2_term(gower_subset(D, idx), m[idx, , drop = FALSE], term, fixed = fixed, strata = strata))
  # computed outside mutate(): `term` and `strata` are also column names of `res`
  nr <- n_relabelings(m, term, strata)
  out <- bind_cols(as_tibble(res), jack_summary(res$partial_R2, reps)) %>%
    mutate(test = label, n_isolates = n_distinct(m$isolate), n_relabelings = nr, min_attainable_P = 1 / max(1, nr))
  # isolate-within-species partial R2 in the same pools: the variation origin could at most explain
  if (identical(strata, "g_spp")) out$isolate_within_species_R2 <- partial_r2_term(g, m, "isolate", strata = "g_spp")
  out
}

# isolate x isolate matrix of mean between-isolate pool distances
isolate_dist <- function(D, m) {
  u <- sort(unique(m$isolate))
  B <- matrix(0, length(u), length(u), dimnames = list(u, u))
  for (i in seq_along(u)) for (j in seq_along(u)) if (i != j)
    B[i, j] <- mean(D[m$isolate == u[i], m$isolate == u[j], drop = FALSE])
  B
}
great_circle_km <- function(lat, lon) {
  la <- lat * pi / 180; lo <- lon * pi / 180
  a <- outer(la, la, function(x, y) sin((y - x) / 2)^2) +
    outer(la, la, function(x, y) cos(x) * cos(y)) * outer(lo, lo, function(x, y) sin((y - x) / 2)^2)
  a[a > 1] <- 1   # rounding guard (pmin() would drop the matrix dimensions)
  2 * 6371 * asin(sqrt(a))
}

# isolate-level tables used by tests 2 and 3
iso_tab <- meta %>% distinct(isolate, .keep_all = TRUE) %>% arrange(isolate)
km_all <- great_circle_km(iso_tab$latitude, iso_tab$longitude); dimnames(km_all) <- list(iso_tab$isolate, iso_tab$isolate)
amf_coph <- cophenetic(amf_tree)
phy_all <- amf_coph[iso_tab$genus_species, iso_tab$genus_species]; dimnames(phy_all) <- dimnames(km_all)
trait_all <- as.matrix(dist(scale(iso_tab[, trait_cols]))); dimnames(trait_all) <- dimnames(km_all)
# pairs from the same site (same coordinates located to county or finer); excluded from reference sets
same_site_all <- (km_all < 1) & outer(iso_tab$fine_location, iso_tab$fine_location, "&")

# TESTS 1, 2, 4, 5 (distance models) ####
model_tests <- list(); decay <- list(); pairs_long <- list()
for (meth in distances) for (k in names(sets)) {
  M <- sets[[k]]; m <- meta[match(rownames(M), meta$sample_id), ]
  D <- as.matrix(community_dist_matrix(M, meth))
  has_year <- !is.na(m$invam_year)
  model_tests[[length(model_tests) + 1]] <- bind_rows(
    run_test(D, m, "1. region | species (within-species shuffle)", "region", strata = "g_spp"),
    run_test(D, m, "1. warm climate | species (within-species shuffle)", "warm_climate", strata = "g_spp"),
    run_test(D, m, "2. geography | phylogeny + traits", geo_cols, fixed = c(phylo_cols, trait_cols)),
    run_test(D, m, "2. geography | phylogeny + traits (county or finer)", geo_cols, fixed = c(phylo_cols, trait_cols),
             keep = m$fine_location),
    run_test(D, m, "4. habitat | phylogeny + traits (exploratory)", "habitat_known", fixed = c(phylo_cols, trait_cols),
             keep = !is.na(m$habitat_known)),
    run_test(D, m, "4. warm climate | phylogeny + traits (exploratory)", "warm_climate", fixed = c(phylo_cols, trait_cols)),
    run_test(D, m, "5. pot generations | species (within-species shuffle)", "pot_generations", strata = "g_spp"),
    run_test(D, m, "5. pot generations | phylogeny + traits", "pot_generations", fixed = c(phylo_cols, trait_cols)),
    run_test(D, m, "5. accession year | species (within-species shuffle)", "invam_year", strata = "g_spp", keep = has_year)
  ) %>% mutate(set = k, distance = meth)

  # isolate pairs: mean between-isolate distance with geography, phylogeny and trait distances
  B <- isolate_dist(D, m); u <- rownames(B)
  ut <- which(upper.tri(B), arr.ind = TRUE)
  it <- iso_tab[match(u, iso_tab$isolate), ]
  pairs_long[[length(pairs_long) + 1]] <- tibble(
    set = k, distance = meth, isolate_1 = u[ut[, 1]], isolate_2 = u[ut[, 2]], community_distance = B[ut],
    km = km_all[u, u][ut], amf_cophenetic = phy_all[u, u][ut], trait_distance = trait_all[u, u][ut],
    same_accession = it$invam_accession[ut[, 1]] == it$invam_accession[ut[, 2]],
    same_site = same_site_all[u, u][ut],
    same_species = it$g_spp[ut[, 1]] == it$g_spp[ut[, 2]],
    same_genus = it$genus[ut[, 1]] == it$genus[ut[, 2]],
    family_1 = it$family[ut[, 1]], family_2 = it$family[ut[, 2]],
    fine_location_both = it$fine_location[ut[, 1]] & it$fine_location[ut[, 2]])

  # distance-decay regression on isolate pairs (secondary to the test 2 model)
  z <- function(x) as.numeric(scale(x))
  lt <- lower.tri(B)
  y <- z(B[lt]); Xp <- z(phy_all[u, u][lt]); Xt <- z(trait_all[u, u][lt]); G <- log1p(km_all[u, u])
  coef_geo <- function(Gm) coef(lm(y ~ z(Gm[lt]) + Xp + Xt))[2]
  obs <- coef_geo(G)
  set.seed(666)
  null <- replicate(nperm, { p <- sample(length(u)); coef_geo(G[p, p]) })
  fit <- lm(y ~ z(G[lt]) + Xp + Xt)
  decay[[length(decay) + 1]] <- tibble(set = k, distance = meth, n_isolates = length(u), n_pairs = sum(lt),
    std_coef_log_km = unname(obs), std_coef_amf_cophenetic = unname(coef(fit)[3]), std_coef_trait_distance = unname(coef(fit)[4]),
    model_R2 = summary(fit)$r.squared, P_decay_one_sided = (sum(null >= obs - 1e-12) + 1) / (nperm + 1), nperm = nperm)
}
model_tests <- bind_rows(model_tests) %>%
  mutate(share_of_isolate_within_species = partial_R2 / isolate_within_species_R2) %>%
  relocate(set, distance, test) %>% relocate(nperm, .after = last_col())
decay <- bind_rows(decay)
pairs_long <- bind_rows(pairs_long)

# TEST 3: SAME-ORIGIN PAIRS ####
# Each focal pair against a matched reference set (same-site pairs never enter a reference set):
#   same accession (MN408A-28/29)    vs conspecific pairs from different accessions
#   same site, same species (VA103A/VA105B) vs conspecific pairs from different sites
#   same site, different families (SC705/SC707) vs Acaulosporaceae x Gigasporaceae pairs from different sites
#   same field station, different genera (MN408A/MN410A) vs heterogeneric Gigasporaceae pairs from different sites
focal <- tribble(
  ~pair, ~isolate_1, ~isolate_2, ~reference,
  "Same accession (MN408A-28 / -29)", "MN408A-28", "MN408A-29", "conspecific, different accession",
  "Same site and species (VA103A / VA105B)", "VA103A-24", "VA105B-16", "conspecific, different site",
  "Same site, different family (SC705 / SC707)", "SC705-13", "SC707-24", "Acaulosporaceae x Gigasporaceae, different site",
  "Same field station (MN408A-28 / MN410A)", "MN408A-28", "MN410A-5", "Gigasporaceae, different genus, different site",
  "Same field station (MN408A-29 / MN410A)", "MN408A-29", "MN410A-5", "Gigasporaceae, different genus, different site")
in_ref <- function(p, reference) switch(reference,
  "conspecific, different accession" = p$same_species & !p$same_accession,
  "conspecific, different site" = p$same_species & !p$same_site & !p$same_accession,
  "Acaulosporaceae x Gigasporaceae, different site" = !p$same_site &
    ((p$family_1 == "Acaulosporaceae" & p$family_2 == "Gigasporaceae") | (p$family_1 == "Gigasporaceae" & p$family_2 == "Acaulosporaceae")),
  "Gigasporaceae, different genus, different site" = !p$same_site & !p$same_genus & p$family_1 == "Gigasporaceae" & p$family_2 == "Gigasporaceae")
pair_key <- function(a, b) paste(pmin(a, b), pmax(a, b))
focal_pairs <- list(); reference_pairs <- list()
for (meth in distances) for (k in names(sets)) for (f in seq_len(nrow(focal))) {
  p <- filter(pairs_long, set == k, distance == meth)
  key <- pair_key(focal$isolate_1[f], focal$isolate_2[f])
  hit <- p[pair_key(p$isolate_1, p$isolate_2) == key, ]
  if (nrow(hit) == 0) next   # an isolate is missing from this set (SC707-24 has no endosporic community)
  ref <- p[in_ref(p, focal$reference[f]) & pair_key(p$isolate_1, p$isolate_2) != key, ]
  focal_pairs[[length(focal_pairs) + 1]] <- tibble(
    set = k, distance = meth, pair = focal$pair[f], isolate_1 = focal$isolate_1[f], isolate_2 = focal$isolate_2[f],
    reference = focal$reference[f], community_distance = hit$community_distance,
    n_reference = nrow(ref), reference_median = median(ref$community_distance),
    percentile_in_reference = mean(ref$community_distance <= hit$community_distance),
    P_more_similar = (sum(ref$community_distance <= hit$community_distance) + 1) / (nrow(ref) + 1),
    percentile_all_pairs = mean(p$community_distance[pair_key(p$isolate_1, p$isolate_2) != key] <= hit$community_distance),
    n_all_pairs = nrow(p) - 1)
  reference_pairs[[length(reference_pairs) + 1]] <- ref %>% mutate(pair = focal$pair[f], reference = focal$reference[f])
}
focal_pairs <- bind_rows(focal_pairs)
reference_pairs <- bind_rows(reference_pairs) %>% select(set, distance, pair, reference, isolate_1, isolate_2, community_distance)

# TEST 5 (substrate convergence): do spores share more reads with their own soil after more cycles? ####
# Isolate means of the share of pool reads from taxa in the matched bulk soil (R/08). WV222-21 is
# excluded: its soil library (629 reads) is too shallow for a real overlap. Spearman across isolates,
# plus a within-species test (generations shuffled among isolates within species, species in the model).
overlap <- read_csv("./output/stats/08_substrate_overlap_by_pool.csv", show_col_types = FALSE) %>%
  filter(isolate != "WV222-21") %>%
  group_by(isolate, treatment) %>% summarise(read_overlap = mean(read_overlap), .groups = "drop") %>%
  left_join(distinct(meta, isolate, g_spp, pot_generations, invam_year), by = "isolate")
within_species_slope <- function(dd, x) {
  b <- function(xx) coef(lm(dd$read_overlap ~ factor(dd$g_spp) + xx))[["xx"]]
  obs <- b(dd[[x]])
  set.seed(666)
  null <- replicate(nperm, { xx <- dd[[x]]; for (s in unique(dd$g_spp)) { r <- which(dd$g_spp == s); if (length(r) > 1) xx[r] <- xx[r][sample.int(length(r))] }; b(xx) })
  c(slope = obs, P = (sum(abs(null) >= abs(obs) - 1e-12) + 1) / (nperm + 1))
}
convergence <- overlap %>% group_by(treatment) %>% group_modify(function(dd, ...) {
  ct <- suppressWarnings(cor.test(dd$read_overlap, dd$pot_generations, method = "spearman"))
  ws <- within_species_slope(dd, "pot_generations")
  tibble(n_isolates = nrow(dd), spearman_rho = unname(ct$estimate), spearman_P = ct$p.value,
         within_species_slope_per_generation = ws[["slope"]], within_species_P = ws[["P"]], nperm = nperm)
}) %>% ungroup()
gen_year <- with(distinct(meta, isolate, pot_generations, invam_year) %>% filter(!is.na(invam_year)),
                 suppressWarnings(cor.test(pot_generations, invam_year, method = "spearman")))
generation_year <- tibble(n_isolates = sum(!is.na(distinct(meta, isolate, invam_year)$invam_year)),
                          spearman_rho = unname(gen_year$estimate), P = gen_year$p.value)

# WRITE ####
write_csv(model_tests, "./output/stats/18_origin_tests.csv")
write_csv(decay, "./output/stats/18_distance_decay.csv")
write_csv(pairs_long, "./output/stats/18_isolate_pair_distances.csv")
write_csv(focal_pairs, "./output/stats/18_focal_pairs.csv")
write_csv(reference_pairs, "./output/stats/18_focal_pair_references.csv")
write_csv(convergence, "./output/stats/18_substrate_convergence.csv")
write_csv(generation_year, "./output/stats/18_generations_vs_year.csv")

options(width = 220)
print(model_tests %>% mutate(across(where(is.numeric), ~ signif(.x, 3))) %>%
        select(set, distance, test, df_term, df_resid, partial_R2, ci_low, ci_high, P, min_attainable_P, n_isolates, share_of_isolate_within_species),
      n = Inf, width = Inf)
print(decay %>% mutate(across(where(is.numeric), ~ signif(.x, 3))), width = Inf)
print(focal_pairs %>% mutate(across(where(is.numeric), ~ signif(.x, 3))) %>%
        select(set, distance, pair, community_distance, n_reference, reference_median, percentile_in_reference, P_more_similar, percentile_all_pairs),
      n = Inf, width = Inf)
print(convergence, width = Inf); print(generation_year)
