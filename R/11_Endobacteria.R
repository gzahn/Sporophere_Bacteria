# ENDOBACTERIA ####
# Results section 3: recognized AMF endobacteria below the spore surface.
#   - Ca. Glomeribacter gigasporarum (CaGg): occurrence by pool, host and treatment, including
#     NEON soils and negative controls; per-ASV genotypes; V4 region for comparison with V4 datasets
#   - co-occurrence of CaGg with Mycoplasmatales (candidate Ca. Moeniiplasma, CaMg)
#   - differential abundance between compartments (corncob, bacterial genus level, controlling for
#     AMF genus); reported even when null
# The comparison with Lastovetsky et al. 2024 reads uses R/11b_download_lastovetsky_sra.sh and
# R/11c_compare_cagg_v4.py (see the end of this script).

## packages ####
library(tidyverse)
library(phyloseq)
library(corncob)

## functions ####
source("./R/functions.R")
set.seed(666)

## data ####
# the unfiltered species-level object includes NEON soils and negative controls
raw <- readRDS("./data/physeq_objects/16S_V3V4_physeq_object_species.RDS")
meta_csv <- read_csv("./data/metadata/sporosphere_metadata.csv", show_col_types = FALSE) %>% as.data.frame()
row.names(meta_csv) <- meta_csv$sample_id
sample_data(raw) <- sample_data(meta_csv[sample_names(raw), ])
combined <- readRDS("./data/physeq/compartments/combined.RDS")
clean_pools <- nsamples(readRDS("./data/physeq/spore_pools.RDS"))

otu <- otu_matrix(raw)
tax <- as.data.frame(as(tax_table(raw), "matrix"))
cagg <- rownames(tax)[tax$Genus %in% "Candidatus Glomeribacter"]
myco <- rownames(tax)[tax$Order %in% "Mycoplasmatales"]
meta <- microbiome::meta(raw) %>%
  mutate(total = rowSums(otu[sample_id, ]),
         cagg = rowSums(otu[sample_id, cagg, drop = FALSE]),
         myco = rowSums(otu[sample_id, myco, drop = FALSE]))

# CaGg OCCURRENCE ####
cagg_occurrence <- meta %>%
  filter(cagg > 0) %>%
  transmute(sample_id, seqcoast_id, g_spp, family, isolate, treatment, total_reads = total,
            cagg_reads = cagg, cagg_pct = 100 * cagg / total, mycoplasmatales_pct = 100 * myco / total) %>%
  arrange(treatment, family, g_spp)
write_csv(cagg_occurrence, "./output/stats/11_cagg_occurrence.csv")
cagg_summary <- tibble(
  cagg_asvs = length(cagg),
  species_calls = paste(unique(na.omit(tax$Species[tax$Genus %in% "Candidatus Glomeribacter"])), collapse = ";"),
  negative_controls = sum(meta$treatment == "negative_ctl"),
  negative_control_reads = sum(otu[meta$treatment == "negative_ctl", cagg]),
  spore_pools_positive = sum(meta$cagg > 0 & meta$treatment %in% c("sterile", "unsterile")),
  spore_pools_total = clean_pools,
  isolates_positive = n_distinct(meta$isolate[meta$cagg > 0 & meta$treatment %in% c("sterile", "unsterile")]),
  gigaspora_isolates = n_distinct(meta$isolate[meta$genus %in% "Gigaspora" & meta$treatment %in% c("sterile", "unsterile")]),
  gigaspora_pools = sum(meta$genus %in% "Gigaspora" & meta$treatment %in% c("sterile", "unsterile") & meta$total > 0),
  gigaspora_pools_positive = sum(meta$cagg > 0 & meta$genus %in% "Gigaspora"),
  neon_samples_positive = sum(meta$cagg > 0 & meta$treatment == "NEON")
)
write_csv(cagg_summary, "./output/stats/11_cagg_summary.csv")

# CaGg GENOTYPES ####
geno <- otu[meta$sample_id[meta$cagg > 0], cagg, drop = FALSE]
colnames(geno) <- paste0("CaGg_ASV", seq_along(cagg))
write.csv(geno, "./output/stats/11_cagg_asv_by_sample.csv")
cagg_dist <- adist(cagg); dimnames(cagg_dist) <- list(colnames(geno), colnames(geno))
write.csv(cagg_dist, "./output/stats/11_cagg_asv_pairwise_differences.csv")
v4 <- sapply(cagg, function(s) { m <- regexpr("GTGCCAGC[AC]GCCGCGGTAA", s); if (m < 0) NA else substring(s, m + attr(m, "match.length")) })
cagg_v4 <- tibble(id = colnames(geno), total_reads = colSums(otu[, cagg]), full_length = nchar(cagg),
                  v4_length = nchar(v4), v4 = unname(v4))
write_tsv(cagg_v4, "./output/stats/11_cagg_v4.tsv")
v4_groups <- split(cagg_v4$id, cagg_v4$v4)
write_csv(tibble(v4_group = seq_along(v4_groups), asvs = map_chr(v4_groups, paste, collapse = ";"),
                 reads = map_dbl(v4_groups, ~ sum(cagg_v4$total_reads[cagg_v4$id %in% .x]))),
          "./output/stats/11_cagg_v4_groups.csv")

# CaGg x MYCOPLASMATALES CO-OCCURRENCE ####
spore <- meta %>% filter(treatment %in% c("sterile", "unsterile"), total >= 1000)
tab <- table(CaGg = spore$cagg > 0, Mycoplasmatales = spore$myco > 0)
ft <- fisher.test(tab)
cooccurrence <- tibble(
  pools_at_least_1000_reads = nrow(spore),
  cagg_positive = sum(spore$cagg > 0),
  cagg_positive_with_mycoplasmatales = sum(spore$cagg > 0 & spore$myco > 0),
  mycoplasmatales_positive_pools = sum(spore$myco > 0),
  mycoplasmatales_positive_isolates = n_distinct(spore$isolate[spore$myco > 0]),
  isolates = n_distinct(spore$isolate),
  mycoplasmatales_asvs_all_samples = length(myco),
  mycoplasmatales_asvs_spore_pools = sum(colSums(otu[spore$sample_id, myco, drop = FALSE]) > 0),
  odds_ratio = unname(ft$estimate), ci_low = ft$conf.int[1], ci_high = ft$conf.int[2], P = ft$p.value
)
write_csv(cooccurrence, "./output/stats/11_cagg_mycoplasmatales_cooccurrence.csv")

# DIFFERENTIAL ABUNDANCE BETWEEN COMPARTMENTS ####
# Beta-binomial models at bacterial genus level (taxa present in >= 10% of pools), location as
# the test variable with AMF genus as a covariate. ASV-level models fail with separation on these
# compartments. Within an isolate an ASV sits in only one compartment by construction, so this asks
# which compartment a genus is assigned to across isolates.
combined_genus <- tax_glom(combined, "Genus")
combined_genus <- filter_taxa(combined_genus, function(x) sum(x > 0) >= 0.1 * length(x), prune = TRUE)
da <- differentialTest(
  formula = ~ location + genus, phi.formula = ~ 1,
  formula_null = ~ genus, phi.formula_null = ~ 1,
  test = "Wald", boot = FALSE, data = combined_genus, fdr_cutoff = 0.05
)
sig <- da$significant_taxa
da_sig <- if (length(sig) == 0) {
  tibble(taxon = NA_character_, genus = "none significant at FDR 0.05", genera_tested = ntaxa(combined_genus))
} else tibble(
  taxon = sig,
  genus = as.character(as(tax_table(combined_genus), "matrix")[sig, "Genus"]),
  location_estimate = map_dbl(da$significant_models, ~ .x$coefficients["mu.locationEpisporic", 1]),
  location_se = map_dbl(da$significant_models, ~ .x$coefficients["mu.locationEpisporic", 2]),
  t = map_dbl(da$significant_models, ~ .x$coefficients["mu.locationEpisporic", 3]),
  P = map_dbl(da$significant_models, ~ .x$coefficients["mu.locationEpisporic", 4]),
  P_fdr = da$p_fdr[sig], genera_tested = ntaxa(combined_genus)
)
write_csv(da_sig, "./output/stats/11_differential_abundance_genus.csv")

# COMPARISON WITH LASTOVETSKY ET AL. 2024 ####
# From the repository root (needs the 144 MB of forward reads; see 11b):
#   bash R/11b_download_lastovetsky_sra.sh
#   python3 -I R/11c_compare_cagg_v4.py output/stats/11_cagg_v4.tsv data/raw/lastovetsky2024_sra \
#     > output/stats/11_lastovetsky2024_comparison.txt
list(summary = cagg_summary, occurrence = cagg_occurrence, cooccurrence = cooccurrence, differential = da_sig)
