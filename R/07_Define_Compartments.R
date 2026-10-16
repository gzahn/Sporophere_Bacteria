# DEFINE SPOROSPHERE COMPARTMENTS ####
# Builds the episporic and endosporic community objects using the locked definitions
# in AGENTS.md. For each isolate:
#   endosporic <- sterile_taxa minus matched_soil_taxa
#   episporic  <- (unsterile_taxa minus matched_soil_taxa) minus endosporic
# Soil taxa = ASVs with > 1 read in that isolate's matched INVAM bulk-soil sample.
# ASVs found in both sterile and unsterile pools stay endosporic. These are operational
# sequencing categories; the endosporic fraction includes bacteria embedded in spore
# walls as well as cytoplasmic bacteria.
# Replaces R/archive/07_Core_Sporosphere_Microbiome_pre-rebuild.R, which applied the soil
# filter to sterile pools only (soil taxa found inside spores leaked into the episporic set).

## packages ####
library(tidyverse)
library(phyloseq)

## functions ####
source("./R/functions.R")

## data ####
ps <- readRDS("./data/physeq/spore_pools.RDS")
invam <- readRDS("./data/physeq/bulk_soil.RDS")

otu <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) otu <- t(otu)
meta <- microbiome::meta(ps)
meta$isolate <- as.character(meta$isolate)

## soil taxa per isolate ####
# Implementation decisions (Geoff, 2026-10-16): soil taxon = > 1 read in the matched bulk soil;
# detected in a pool = >= 1 read; < 100-read ASV filter applied after assignment; the two isolates
# whose soil libraries failed (NC302C-12, VA103A-24: 7 and 23 reads) are kept with no soil exclusion.
soil_taxa <- soil_taxa_by_isolate(invam, meta$isolate)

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
dir.create("./data/physeq/compartments", showWarnings = FALSE, recursive = TRUE)
dir.create("./output/stats", showWarnings = FALSE, recursive = TRUE)
saveRDS(endo_ps, "./data/physeq/compartments/endosporic.RDS")
saveRDS(ecto_ps, "./data/physeq/compartments/episporic.RDS")
saveRDS(full_ps, "./data/physeq/compartments/combined.RDS")
write_csv(asv_class, "./output/stats/07_compartment_ASV_classification.csv")

## summaries ####
asv_class %>%
  count(isolate, compartment) %>%
  pivot_wider(names_from = compartment, values_from = n, values_fill = 0) %>%
  write_csv("./output/stats/07_compartment_ASV_summary_by_isolate.csv")
summary_global <- data.frame(
  object = c("episporic", "endosporic"),
  pools = c(nsamples(ecto_ps), nsamples(endo_ps)),
  asvs = c(ntaxa(ecto_ps), ntaxa(endo_ps)),
  reads = c(sum(sample_sums(ecto_ps)), sum(sample_sums(endo_ps))),
  isolates_with_soil = sum(lengths(soil_taxa) > 0)
)
write_csv(summary_global, "./output/stats/07_compartment_summary_global.csv")
summary_global
