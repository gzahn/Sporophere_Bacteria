# SETUP ####

## packages ####
library(tidyverse)
library(dada2)
library(phyloseq)

## functions ####
source("./R/functions.R")

## paths ####
asv_table_dir <- "./data/ASV_Tables"

# find the asv table file
asv_tables <- list.files(asv_table_dir,full.names = TRUE, pattern = "_ASV_Table.RDS")
stopifnot(length(asv_tables) == 1)

# taxonomy tables and output paths, paired BY NAME (bug fixed 2026-11-11: tables were listed with
# list.files(), alphabetically assign_species / genus / species, and paired by position with outputs
# named genus / species / assigned_species, so objects could be saved under another table's name)
# (assigned_species dropped 2026-11-12 with the addSpecies() step in R/03)
tax_suffix <- c(genus = "_genus_Taxonomy_Table.RDS", species = "_species_Taxonomy_Table.RDS")
tax_tables <- setNames(str_replace(asv_tables, "_ASV_Table.RDS", tax_suffix), names(tax_suffix))
stopifnot(all(file.exists(tax_tables)))
dir.create("./data/physeq_objects", showWarnings = FALSE)
out_paths <- setNames(paste0(asv_tables %>% str_remove("_ASV_Table.RDS") %>% str_replace("ASV_Tables", "physeq_objects"),
                             "_physeq_object_", names(tax_suffix), ".RDS"), names(tax_suffix))

# DATA ####

# get metadata
meta <- read_csv("./data/metadata/sporosphere_metadata.csv")

# filter metadata to match remaining samples (contaminant ASVs were removed in R/02, ASVs with
# fewer than 100 reads before taxonomy in R/03; negative controls are kept for reporting)
asv <- readRDS(asv_tables)
dim(asv)
lost_samples_metadata <- meta %>% dplyr::filter(sample_id %ni% row.names(asv))
saveRDS(lost_samples_metadata,"./output/lost_samples_metadata.RDS")
meta <- meta %>% dplyr::filter(sample_id %in% row.names(asv))
stopifnot(setequal(meta$sample_id, row.names(asv)))

# BUILD PS OBJECTS ####
for(k in names(tax_tables)){

  # load taxonomy table
  taxa <- readRDS(tax_tables[[k]])

  # set up physeq components; ASV rows ordered to the metadata BY NAME (they were previously
  # renamed by position with meta$sample_id[1:nsamples(otu)])
  otu <- otu_table(asv[meta$sample_id, , drop = FALSE], taxa_are_rows = FALSE)
  met <- sample_data(meta)
  sample_names(met) <- meta$sample_id
  stopifnot(identical(sample_names(otu), meta$sample_id))
  tax <- tax_table(taxa)

  # build physeq object
  physeq <- phyloseq(otu,
                     met,
                     tax
  )

  # save physeq object
  saveRDS(physeq,out_paths[[k]])

}


