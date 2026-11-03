# SANDBOX: BUILD COMPARTMENTS UNDER A SOIL RULE ####
# Copy of R/07_Define_Compartments.R with two changes: the soil-taxa list comes from
# soil_taxa_for_rule() (paired = R/07 unchanged; any = taxa with > 1 read in any INVAM bulk soil),
# and objects/tables are written to output/sandbox_2026-11-02/<rule>_soil/ instead of data/physeq/
# and output/stats/.
# usage: Rscript R/sandbox_2026-11-02/build_compartments.R --soil_rule=paired|any

## packages ####
library(tidyverse)
library(phyloseq)

## functions ####
source("./R/functions.R")
source("./R/sandbox_2026-11-02/sandbox_helpers.R")
args <- parse_args()
out <- sandbox_out(args$soil_rule)

## data ####
ps <- readRDS("./data/physeq/spore_pools.RDS")
invam <- readRDS("./data/physeq/bulk_soil.RDS")

otu <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) otu <- t(otu)
meta <- microbiome::meta(ps)
meta$isolate <- as.character(meta$isolate)

## soil taxa per isolate ####
soil_taxa <- soil_taxa_for_rule(invam, meta$isolate, args$soil_rule)

## derive compartments (shared function in functions.R) ####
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
saveRDS(endo_ps, file.path(out, "endosporic.RDS"))
saveRDS(ecto_ps, file.path(out, "episporic.RDS"))
saveRDS(full_ps, file.path(out, "combined.RDS"))
write_csv(asv_class, file.path(out, "07_compartment_ASV_classification.csv"))

## summaries ####
asv_class %>%
  count(isolate, compartment) %>%
  pivot_wider(names_from = compartment, values_from = n, values_fill = 0) %>%
  write_csv(file.path(out, "07_compartment_ASV_summary_by_isolate.csv"))
summary_global <- data.frame(
  object = c("episporic", "endosporic"),
  pools = c(nsamples(ecto_ps), nsamples(endo_ps)),
  asvs = c(ntaxa(ecto_ps), ntaxa(endo_ps)),
  reads = c(sum(sample_sums(ecto_ps)), sum(sample_sums(endo_ps))),
  isolates_with_soil = sum(lengths(soil_taxa) > 0)
)
write_csv(summary_global, file.path(out, "07_compartment_summary_global.csv"))

## soil-removal accounting (sandbox addition) ####
# How many ASV x isolate occurrences and reads in spore pools are removed as soil taxa, by treatment.
removed <- map_dfr(unique(meta$isolate), function(i) {
  r <- which(meta$isolate == i)
  map_dfr(c("sterile", "unsterile"), function(trt) {
    rr <- r[meta$treatment[r] == trt]
    s <- colSums(otu[rr, , drop = FALSE])
    soil <- colnames(otu) %in% soil_taxa[[i]]
    tibble(isolate = i, treatment = trt, asvs_present = sum(s > 0), asvs_soil = sum(s > 0 & soil),
           reads = sum(s), reads_soil = sum(s[soil]))
  })
})
write_csv(removed, file.path(out, "07_soil_removal_by_isolate.csv"))
summary_global
