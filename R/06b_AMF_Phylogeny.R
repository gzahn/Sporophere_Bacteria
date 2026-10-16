# AMF PHYLOGENY FOR THE STUDY SPECIES ####
# Extracts the 17 study species from the TraitAM reference phylogeny (Chaudhary et al. 2025;
# FinalTree_Oct2023.tre, Dryad file 3985005) and saves the pruned tree. Used by 09-10 as PCoA axes
# of cophenetic distance (AMF phylogenetic structure) and by 13 to order isolates in figures.
# (R/06_Add_Phylogeny.R builds the BACTERIAL ASV tree; it needs an external MAFFT file that is
# not in the repository, and its output is not used by the publication analyses.)

## packages ####
library(tidyverse)
library(phyloseq)
library(ape)

## data ####
if (!file.exists("./data/FinalTree_Oct2023.tre")) {
  download.file("https://datadryad.org/downloads/file_stream/3985005", "./data/FinalTree_Oct2023.tre", method = "wget")
}
ps <- readRDS("./data/physeq/spore_pools.RDS")

## read the BEAST tree (strip annotations) ####
x <- readLines("./data/FinalTree_Oct2023.tre")
tree_string <- x[grepl("^    TREE 1 =", x)]
tree_string <- sub("^.*?=\\s*", "", tree_string)
tree_string <- gsub("\\[&[^]]*\\]", "", tree_string)
amf_tree <- read.tree(text = tree_string)
amf_tree$node.label <- NULL

## prune to study species ####
study_species <- unique(paste(ps@sam_data$genus, ps@sam_data$species, sep = "_"))
tip_matches <- sapply(study_species, function(sp) grep(paste0("^", sp, "_"), amf_tree$tip.label, value = TRUE))
stopifnot(all(lengths(tip_matches) == 1))
amf_subtree <- keep.tip(amf_tree, unname(unlist(tip_matches)))
amf_subtree$tip.label <- names(tip_matches)[match(amf_subtree$tip.label, unlist(tip_matches))]
stopifnot(setequal(amf_subtree$tip.label, study_species))

## export ####
dir.create("./data/phylogeny", showWarnings = FALSE)
saveRDS(amf_subtree, "./data/phylogeny/AMF_study_species_tree.rds")
write.tree(amf_subtree, "./data/phylogeny/AMF_study_species_tree.nwk")
amf_subtree
