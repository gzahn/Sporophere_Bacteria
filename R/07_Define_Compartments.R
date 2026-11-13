# DEFINE SPOROSPHERE COMPARTMENTS ####
# Builds the episporic and endosporic community objects using the locked definitions
# in AGENTS.md. For each isolate:
#   endosporic <- sterile_taxa minus matched_soil_taxa
#   episporic  <- (unsterile_taxa minus matched_soil_taxa) minus endosporic
# Soil taxa = ASVs with > 1 read in that isolate's matched INVAM bulk-soil sample.
# ASVs found in both sterile and unsterile pools stay endosporic. These are operational
# sequencing categories; the endosporic fraction includes bacteria embedded in spore
# walls as well as cytoplasmic bacteria.
# Replaces the pre-rebuild R/07 (git tag pre-tidy-2026-11-03, R/archive/), which applied the soil
# filter to sterile pools only (soil taxa found inside spores leaked into the episporic set).
# Both compartments are the "endemic" communities: not detected in the isolate's matched bulk soil.
#
# Soil rule (decision 2026-11-03): run with no argument (or --soil_rule=paired) for the primary
# compartments. --soil_rule=any removes taxa with > 1 read in ANY INVAM bulk soil; it is a
# supplementary sensitivity analysis only and writes to data/physeq/compartments/supplement/any_soil/
# and output/stats/supplement/any_soil/. See run_pipeline.sh.

## packages ####
library(tidyverse)
library(phyloseq)

## functions ####
source("./R/functions.R")
rule <- soil_rule_arg()

## data ####
ps <- readRDS("./data/physeq/spore_pools.RDS")
invam <- readRDS("./data/physeq/bulk_soil.RDS")

otu <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) otu <- t(otu)
meta <- microbiome::meta(ps)
meta$isolate <- as.character(meta$isolate)

## soil taxa per isolate ####
# Implementation decisions (Geoff, 2026-10-16): soil taxon = > 1 read in the matched bulk soil;
# detected in a pool = >= 1 read; < 100-read ASV filter applied after assignment; isolates whose soil
# library failed are kept with no soil exclusion (since the 2026-11-12 rebuild, in effect WV222-21 only:
# 629 reads; NC302C-12 and VA103A-24 were exceptions only under the scrambled labels).
soil_taxa <- soil_taxa_for_rule(invam, meta$isolate, rule$rule)

## derive compartments (shared function in functions.R; also used by the label-swap null) ####
comp <- derive_compartments(otu, meta$isolate, meta$treatment, soil_taxa)
asv_class <- as_tibble(comp$classification)

## build compartment objects ####
as_compartment_ps <- function(m, label) {
  x <- phyloseq(otu_table(m, taxa_are_rows = FALSE), sample_data(ps), tax_table(ps))
  x@sam_data$location <- label
  x
}
endo_ps <- as_compartment_ps(comp$endo, "Endosporic")
ecto_ps <- as_compartment_ps(comp$ecto, "Episporic")
full_ps <- merge_phyloseq(ecto_ps, endo_ps)

## export ####
saveRDS(endo_ps, file.path(rule$comp, "endosporic.RDS"))
saveRDS(ecto_ps, file.path(rule$comp, "episporic.RDS"))
saveRDS(full_ps, file.path(rule$comp, "combined.RDS"))
write_csv(asv_class, file.path(rule$stats, "07_compartment_ASV_classification.csv"))

## summaries ####
asv_class %>%
  count(isolate, compartment) %>%
  pivot_wider(names_from = compartment, values_from = n, values_fill = 0) %>%
  write_csv(file.path(rule$stats, "07_compartment_ASV_summary_by_isolate.csv"))
summary_global <- data.frame(
  object = c("episporic", "endosporic"),
  pools = c(nsamples(ecto_ps), nsamples(endo_ps)),
  asvs = c(ntaxa(ecto_ps), ntaxa(endo_ps)),
  reads = c(sum(sample_sums(ecto_ps)), sum(sample_sums(endo_ps))),
  isolates_with_soil = sum(lengths(soil_taxa) > 0)
)
write_csv(summary_global, file.path(rule$stats, "07_compartment_summary_global.csv"))

## soil-removal accounting ####
# Per isolate and treatment: ASVs present in the spore pools and reads, and how many of each are
# soil taxa under this rule (removed before compartment assignment and the 100-read filter).
removed <- map_dfr(unique(meta$isolate), function(i) {
  r <- which(meta$isolate == i)
  map_dfr(c("sterile", "unsterile"), function(trt) {
    s <- colSums(otu[r[meta$treatment[r] == trt], , drop = FALSE])
    soil <- colnames(otu) %in% soil_taxa[[i]]
    tibble(isolate = i, treatment = trt, asvs_present = sum(s > 0), asvs_soil = sum(s > 0 & soil),
           reads = sum(s), reads_soil = sum(s[soil]))
  })
})
write_csv(removed, file.path(rule$stats, "07_soil_removal_by_isolate.csv"))
summary_global
