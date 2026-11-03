# HOST AND COMPARTMENT STRUCTURE ####
# Results section 1: what the spore microbiome looks like, how much surface sterilization changes
# it, and whether it resembles the substrate the spores grew in.
#   - descriptives
#   - raw sterilized vs unsterilized pools (before compartment assignment)
#   - substrate overlap: share of pool ASVs/reads detected in the matched bulk soil
#   - substrate resemblance: is a pool more similar to its own pot soil than to other pots'?
#     share of reads from taxa not detected in any bulk soil; sterilized vs unsterilized, paired
#   - host specificity of episporic vs endosporic communities (Fidelity, host = AMF species; computed
#     for the record, not reported)
# Distances: weighted UniFrac (primary, decision 2026-11-02), Bray-Curtis, Jaccard, unweighted UniFrac.
# The UniFrac tests run in their own seeded stream (withr::with_seed) after the Bray-Curtis/Jaccard
# tests, so adding them leaves every other result in this script unchanged.

## packages ####
library(tidyverse)
library(phyloseq)
library(vegan)
library(permute)
library(Fidelity)

## functions ####
source("./R/functions.R")
bac_tree <- load_bacterial_tree()
set.seed(666)
nperm <- 9999

## data ####
ps <- readRDS("./data/physeq/spore_pools.RDS")
soil <- readRDS("./data/physeq/bulk_soil.RDS")
episporic <- readRDS("./data/physeq/compartments/episporic.RDS")
endosporic <- readRDS("./data/physeq/compartments/endosporic.RDS")
combined <- readRDS("./data/physeq/compartments/combined.RDS")
qc <- readRDS("./output/QC_Stats.RDS")
dir.create("./output/stats", showWarnings = FALSE, recursive = TRUE)

meta <- pool_metadata(ps)
otu <- otu_matrix(ps)
soil_otu <- otu_matrix(soil)
soil_iso <- as.character(soil@sam_data$isolate)

# DESCRIPTIVES ####
descriptives <- tibble(
  libraries_sequenced = nrow(qc),
  reads_after_primer_trimming = sum(qc[, 1]),
  reads_after_quality_filtering = sum(qc[, 2]),
  spore_pools = nsamples(ps),
  sterilized_pools = sum(meta$treatment == "sterile"),
  unsterilized_pools = sum(meta$treatment == "unsterile"),
  isolates = n_distinct(meta$isolate),
  species = n_distinct(meta$g_spp),
  genera = n_distinct(meta$genus),
  families = n_distinct(meta$family),
  asvs = ntaxa(ps),
  median_reads_per_pool = median(sample_sums(ps)),
  min_reads_per_pool = min(sample_sums(ps)),
  max_reads_per_pool = max(sample_sums(ps)),
  bulk_soil_samples = nsamples(soil),
  isolates_with_soil = n_distinct(soil_iso),
  episporic_pools = nsamples(episporic), episporic_asvs = ntaxa(episporic),
  endosporic_pools = nsamples(endosporic), endosporic_asvs = ntaxa(endosporic)
)
write_csv(descriptives, "./output/stats/08_descriptives.csv")

# RAW STERILIZED VS UNSTERILIZED POOLS ####
# Treatment varies within isolate, so permutations are restricted within isolate.
# The isolate effect itself is tested with free permutation.
raw_test_one <- function(meth) {
  d <- community_dist(ps, meth, tree = bac_tree)
  a <- adonis2(d ~ isolate + treatment, data = meta, by = "margin",
               permutations = how(blocks = meta$isolate, nperm = nperm))
  bd <- betadisper(d, meta$treatment)
  pt <- permutest(bd, permutations = how(blocks = meta$isolate, nperm = nperm))
  a_iso <- adonis2(d ~ isolate, data = meta, permutations = nperm)
  tibble(
    distance = meth,
    test = c("treatment (permutations within isolate)", "dispersion by treatment", "isolate (free permutation)"),
    df_term = c(a$Df[2], pt$tab$Df[1], a_iso$Df[1]),
    df_resid = c(a$Df[3], pt$tab$Df[2], a_iso$Df[2]),
    F = c(a$F[2], pt$tab$F[1], a_iso$F[1]),
    R2 = c(a$R2[2], NA, a_iso$R2[1]),
    P = c(a$`Pr(>F)`[2], pt$tab$`Pr(>F)`[1], a_iso$`Pr(>F)`[1]),
    note = c("", sprintf("mean distance to centroid: sterilized %.3f, unsterilized %.3f",
                         mean(bd$distances[meta$treatment == "sterile"]),
                         mean(bd$distances[meta$treatment == "unsterile"])), "")
  )
}
raw_tests <- map_dfr(c("bray", "jaccard"), raw_test_one)
raw_tests <- bind_rows(raw_tests, withr::with_seed(666, map_dfr(c("wunifrac", "uunifrac"), raw_test_one)))
write_csv(raw_tests, "./output/stats/08_raw_sterilized_vs_unsterilized.csv")

# SUBSTRATE OVERLAP ####
# Share of a pool's ASVs (and reads) that occur (> 1 read) in the isolate's matched bulk soil,
# averaged per isolate x treatment; paired Wilcoxon across isolates with a soil profile.
soil_taxa <- soil_taxa_by_isolate(soil, meta$isolate)
pool_overlap <- meta %>%
  filter(isolate %in% soil_iso) %>%
  select(sample_id, isolate, treatment) %>%
  rowwise() %>%
  mutate(asv_overlap = mean(colnames(otu)[otu[sample_id, ] > 0] %in% soil_taxa[[isolate]]),
         read_overlap = sum(otu[sample_id, colnames(otu) %in% soil_taxa[[isolate]]]) / sum(otu[sample_id, ])) %>%
  ungroup()
write_csv(pool_overlap, "./output/stats/08_substrate_overlap_by_pool.csv")
overlap_iso <- pool_overlap %>%
  group_by(isolate, treatment) %>%
  summarise(asv_overlap = mean(asv_overlap), read_overlap = mean(read_overlap), .groups = "drop") %>%
  pivot_wider(names_from = treatment, values_from = c(asv_overlap, read_overlap)) %>%
  drop_na()
w_asv <- wilcox.test(overlap_iso$asv_overlap_unsterile, overlap_iso$asv_overlap_sterile, paired = TRUE)
w_read <- wilcox.test(overlap_iso$read_overlap_unsterile, overlap_iso$read_overlap_sterile, paired = TRUE)
overlap_tests <- tibble(
  metric = c("share of ASVs detected in matched soil", "share of reads from taxa detected in matched soil"),
  isolates = nrow(overlap_iso),
  mean_unsterilized = c(mean(overlap_iso$asv_overlap_unsterile), mean(overlap_iso$read_overlap_unsterile)),
  mean_sterilized = c(mean(overlap_iso$asv_overlap_sterile), mean(overlap_iso$read_overlap_sterile)),
  isolates_unsterilized_higher = c(sum(overlap_iso$asv_overlap_unsterile > overlap_iso$asv_overlap_sterile),
                                   sum(overlap_iso$read_overlap_unsterile > overlap_iso$read_overlap_sterile)),
  V = c(w_asv$statistic, w_read$statistic),
  P = c(w_asv$p.value, w_read$p.value)
)
write_csv(overlap_tests, "./output/stats/08_substrate_overlap_tests.csv")

# SUBSTRATE RESEMBLANCE ####
## own-soil rank: share of each pool's reads from taxa detected (> 1 read) in each of the bulk soils ####
present <- soil_otu > 1
common <- intersect(colnames(otu), colnames(present))
ra <- otu / rowSums(otu)
share <- ra[, common] %*% t(present[, common] * 1)   # pools x soils
colnames(share) <- soil_iso
own_rank <- meta %>%
  filter(isolate %in% soil_iso) %>%
  select(sample_id, isolate, treatment) %>%
  rowwise() %>%
  mutate(share_own_soil = share[sample_id, isolate],
         share_best_other_soil = max(share[sample_id, colnames(share) != isolate]),
         rank_own_soil = rank(-share[sample_id, ])[[which(colnames(share) == isolate)]]) %>%
  ungroup()
write_csv(own_rank, "./output/stats/08_own_soil_rank_by_pool.csv")
own_rank_summary <- tibble(
  pools = nrow(own_rank), soils = length(soil_iso),
  median_share_own_soil = median(own_rank$share_own_soil),
  median_share_best_other_soil = median(own_rank$share_best_other_soil),
  median_rank_own_soil = median(own_rank$rank_own_soil),
  pools_own_soil_ranked_first = sum(own_rank$rank_own_soil == 1),
  expected_by_chance = nrow(own_rank) / length(soil_iso),
  binomial_P = binom.test(sum(own_rank$rank_own_soil == 1), nrow(own_rank), 1 / length(soil_iso), alternative = "greater")$p.value
)
write_csv(own_rank_summary, "./output/stats/08_own_soil_rank_summary.csv")

## taxa not detected in any bulk soil ####
in_any_soil <- colnames(otu) %in% colnames(soil_otu)[colSums(soil_otu) > 0]
not_in_soil_share <- rowSums(otu[, !in_any_soil, drop = FALSE]) / rowSums(otu)
nis_pool <- tibble(sample_id = meta$sample_id, isolate = meta$isolate, treatment = meta$treatment,
                   not_in_soil_read_share = not_in_soil_share)
write_csv(nis_pool, "./output/stats/08_not_in_soil_share_by_pool.csv")
iso_pa <- rowsum((otu[, !in_any_soil, drop = FALSE] > 0) * 1, meta$isolate) > 0
prevalence <- colSums(iso_pa)
reads_nis <- colSums(otu[, !in_any_soil, drop = FALSE])
nis_paired <- nis_pool %>%
  group_by(isolate, treatment) %>% summarise(share = mean(not_in_soil_read_share), .groups = "drop") %>%
  pivot_wider(names_from = treatment, values_from = share) %>% drop_na()
w_nis <- wilcox.test(nis_paired$sterile, nis_paired$unsterile, paired = TRUE)
nis_summary <- tibble(
  asvs_not_in_any_soil = sum(!in_any_soil & colSums(otu) > 0),
  share_of_spore_reads = sum(reads_nis) / sum(otu),
  median_pool_share = median(not_in_soil_share),
  share_of_those_reads_from_asvs_in_3plus_isolates = sum(reads_nis[prevalence >= 3]) / sum(reads_nis),
  share_of_those_reads_from_asvs_in_10plus_isolates = sum(reads_nis[prevalence >= 10]) / sum(reads_nis),
  isolates_with_mean_share_over_0.25 = sum(tapply(not_in_soil_share, meta$isolate, mean) > 0.25),
  isolates_paired = nrow(nis_paired),
  mean_sterilized = mean(nis_paired$sterile), mean_unsterilized = mean(nis_paired$unsterile),
  isolates_sterilized_higher = sum(nis_paired$sterile > nis_paired$unsterile),
  V = w_nis$statistic, P = w_nis$p.value
)
write_csv(nis_summary, "./output/stats/08_not_in_soil_summary.csv")

# HOST SPECIFICITY (FIDELITY) ####
# groups = host (AMF species). One run on both compartments, so every taxon gets a single
# host-specificity score; compartments are compared on a common scale, paired by isolate.
fid <- Fidelity_physeq(combined, groups = "g_spp", n.perm = 999)
fid_pools <- pool_metadata(combined) %>%
  select(sample_id, isolate, location) %>%
  inner_join(fid$community_index %>% select(sample_id, community_index), by = "sample_id") %>%
  filter(is.finite(community_index))
write_csv(fid_pools, "./output/stats/08_host_specificity_by_pool.csv")
fid_iso <- fid_pools %>%
  group_by(isolate, location) %>% summarise(ci = mean(community_index), .groups = "drop") %>%
  pivot_wider(names_from = location, values_from = ci) %>% drop_na()
w_fid <- wilcox.test(fid_iso$Endosporic, fid_iso$Episporic, paired = TRUE)
fidelity_tests <- tibble(
  taxa_retained = fid$process_summary$n_taxa_end,
  occurrence_cutoff = fid$process_summary$occurrence_cutoff,
  mean_episporic = mean(fid_pools$community_index[fid_pools$location == "Episporic"]),
  mean_endosporic = mean(fid_pools$community_index[fid_pools$location == "Endosporic"]),
  isolates = nrow(fid_iso),
  isolates_endosporic_higher = sum(fid_iso$Endosporic > fid_iso$Episporic),
  V = w_fid$statistic, P = w_fid$p.value
)
write_csv(fidelity_tests, "./output/stats/08_host_specificity_fidelity.csv")
write_csv(fid$taxon_index, "./output/stats/08_host_specificity_taxon_index.csv")

list(descriptives = descriptives, raw = raw_tests, overlap = overlap_tests,
     own_soil = own_rank_summary, not_in_soil = nis_summary, fidelity = fidelity_tests)
