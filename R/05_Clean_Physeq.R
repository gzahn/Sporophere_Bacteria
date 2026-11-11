# SETUP ####

## packages ####
library(tidyverse)
library(phyloseq)
library(Biostrings)
library(ShortRead)

## functions ####
source("./R/functions.R")

## load data ####
ps <- readRDS("./data/physeq_objects/16S_V3V4_physeq_object_species.RDS")

## refresh sample data from the metadata sheet ####
# The physeq object stores a copy of the metadata from when 04 was run. Re-attaching
# it here means corrections to sporosphere_metadata.csv (e.g., the 2026-10-16 fix of
# bulk-soil isolate names WV220-22 -> WV270-22 and HA150-15 -> HA150A-15) always
# propagate, without needing to rebuild the ASV table.
meta <- read_csv("./data/metadata/sporosphere_metadata.csv", show_col_types = FALSE) %>%
  as.data.frame()
row.names(meta) <- meta$sample_id
stopifnot(all(sample_names(ps) %in% row.names(meta)))
sample_data(ps) <- sample_data(meta[sample_names(ps), ])

## sanity checks
ps
ps@tax_table[,7] %>% unname %>% unique
sample_names(ps)
ps@tax_table[1,] %>% unname
taxa_sums(ps) %>% summary 
summary(sample_sums(ps))

## remove ambiguous taxa ####
# remove taxa with missing phylum
ps <- 
  ps %>% 
  subset_taxa(!is.na(Phylum))

# remove chloroplasts (SILVA 138.2 puts "Chloroplast" at Order) and mitochondria (Family).
# subset_taxa() drops rows where the test is NA, so `Order != "Chloroplast"` would also remove
# every ASV unclassified at that rank (~4,100 ASVs before the 2026-11-04 fix). %in% never
# returns NA, so unclassified ASVs are kept.
n_before <- ntaxa(ps)
n_chloro <- sum(tax_table(ps)[, "Order"] %in% "Chloroplast")
n_mito <- sum(tax_table(ps)[, "Family"] %in% "Mitochondria")
ps <- subset_taxa(ps, !(Order %in% "Chloroplast"))
ps <- subset_taxa(ps, !(Family %in% "Mitochondria"))
# fail loudly if anything other than chloroplasts and mitochondria was removed
stopifnot(ntaxa(ps) == n_before - n_chloro - n_mito)
message("Removed ", n_chloro, " chloroplast and ", n_mito, " mitochondrial ASVs; ", ntaxa(ps), " remain")


## remove bad samples ####
# remove samples with fewer than 100 ASV observations
ps <- 
  ps %>% 
  subset_samples(sample_sums(ps) > 100)

# remove negative control samples (all controls are kept in the ASV table by R/02 for reporting;
# decontam used the extraction blanks and spore-extraction controls, 2026-11-11)
ps <- 
  ps %>% 
  subset_samples(treatment != "negative_ctl")

## data wrangling in metadata ####

# check G-spp names
as.character(na.omit(ps@sam_data$g_spp %>% unique))
# make them a factor (by ornamentation level, for now)
ps@sam_data$g_spp <- factor(ps@sam_data$g_spp,
                            levels = ps@sam_data$g_spp[order(ps@sam_data$trait_orn_height_mean)] %>% 
                              unique %>% 
                              na.omit %>% 
                              as.character())
# same for family
ps@sam_data$family <- factor(ps@sam_data$family,
                            levels = ps@sam_data$family[order(ps@sam_data$trait_orn_height_mean)] %>% 
                              unique %>% 
                              na.omit %>% 
                              as.character())
# same for genus
ps@sam_data$genus <- factor(ps@sam_data$genus,
                             levels = ps@sam_data$genus[order(ps@sam_data$trait_orn_height_mean)] %>% 
                               unique %>% 
                               na.omit %>% 
                               as.character())
# same for order
ps@sam_data$order <- factor(ps@sam_data$order,
                             levels = ps@sam_data$order[order(ps@sam_data$trait_orn_height_mean)] %>% 
                               unique %>% 
                               na.omit %>% 
                               as.character())
# same for isolate
ps@sam_data$isolate <- factor(ps@sam_data$isolate,
                             levels = ps@sam_data$isolate[order(ps@sam_data$trait_orn_height_mean)] %>% 
                               unique %>% 
                               na.omit %>% 
                               as.character())



## split physeq ####

# INVAM bulk soil
invam <- 
  ps %>% 
  subset_samples(treatment == "invam_bulk_soil")
invam <- 
  invam %>% 
  subset_taxa(taxa_sums(invam) > 0)

# NEON soil for checking later
neon <- 
  ps %>% 
  subset_samples(treatment == "NEON")
neon <- 
  neon %>% 
  subset_taxa(taxa_sums(neon) > 0)

# Main study samples
ps <- 
  ps %>% 
  subset_samples(treatment %in% c("unsterile","sterile"))
ps <- 
  ps %>% 
  subset_taxa(taxa_sums(ps) > 0)

# EXPORT ####
# Rebuilt objects live in data/physeq/ (pre-rebuild objects: git tag pre-tidy-2026-11-03, data/archive/)
dir.create("./data/physeq", showWarnings = FALSE)
saveRDS(ps, "./data/physeq/spore_pools.RDS")
saveRDS(invam, "./data/physeq/bulk_soil.RDS")
saveRDS(neon, "./data/physeq/neon_soil.RDS")
