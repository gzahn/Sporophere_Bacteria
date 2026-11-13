# SETUP ####

## packages ####
library(tidyverse)
library(dada2)
library(ShortRead)
library(Biostrings)

## functions ####
source("./R/functions.R")

# worker cap (2026-11-11): filterAndTrim forks one R process per worker, each holding reads in memory;
# using every core exhausted the 30 GB workstation and crashed the desktop. Override with SPORO_THREADS.
sporo_threads <- as.integer(Sys.getenv("SPORO_THREADS", "8"))

# get taxonomy database files
genus_db <- "./data/taxonomy/silva_nr99_v138.2_toGenus_trainset.fa.gz"
species_db <- "./data/taxonomy/silva_nr99_v138.2_toSpecies_trainset.fa.gz"

# get possible asv table files
asv_tables <- list.files("./data/ASV_Tables",full.names = TRUE,pattern = "_ASV_Table.RDS")
# hard stops (2026-11-11): one ASV table, and both SILVA 138.2 files present (Zenodo 14169026)
stopifnot(length(asv_tables) == 1, file.exists(genus_db), file.exists(species_db))
asv <- readRDS(asv_tables)

# remove ASVs that don't have at least 100 observations
asv_thinned <- asv[,which(colSums(asv) >= 100)]


if(file.exists(genus_db)){
      outfile <- str_replace(asv_tables,"_ASV","_genus_Taxonomy")
      
      tax_genus <- assign_taxonomy_to_asv_table(asv.table=asv_thinned,
                                          tax.database=genus_db,
                                          multithread=sporo_threads,
                                          random.seed=666,
                                          try.rc = TRUE,
                                          min.boot=70)
      # export as RDS
      saveRDS(tax_genus,outfile)
      
    } else {warning("Genus Taxonomic databases do not exist as specified.")}

if(file.exists(species_db)){
  outfile <- str_replace(asv_tables,"_ASV","_species_Taxonomy")
  
  tax_species <- assign_taxonomy_to_asv_table(asv.table=asv_thinned,
                                            tax.database=species_db,
                                            multithread=sporo_threads,
                                            random.seed=666,
                                            try.rc = TRUE,
                                            min.boot=70)
  # export as RDS
  saveRDS(tax_species,outfile)
  
} else {warning("Species Taxonomic databases do not exist as specified.")}

# addSpecies() exact-match step removed (Geoff, 2026-11-12): bacterial species assignments from
# V3-V4 are not trustworthy, and on the full 16,195-ASV set it exceeded the 18 GB job memory cap.
