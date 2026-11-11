# Reference profiles for matching SRA runs to samples by sequence content (2026-11-11 sandbox).
# Every sample in the unfiltered species-level object (spore pools, soils, NEON, controls) as counts
# per 100-bp ASV prefix (the first 100 bases after the 341F primer). Writes a long TSV.
suppressMessages({library(phyloseq); library(dplyr)})
source("./R/functions.R")
raw <- readRDS("./data/physeq_objects/16S_V3V4_physeq_object_species.RDS")
M <- otu_matrix(raw)
stopifnot(all(grepl("^[ACGT]+$", colnames(M))))
pref <- substr(colnames(M), 1, 100)
G <- t(rowsum(t(M), pref))                       # samples x prefixes
idx <- which(G > 0, arr.ind = TRUE)
out <- data.frame(sample_id = rownames(G)[idx[, 1]], prefix = colnames(G)[idx[, 2]], count = G[idx])
write.table(out, "./output/sandbox_2026-11-11/sra_match/reference_prefix_profiles.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat("samples", nrow(G), "prefixes", ncol(G), "ASVs", ncol(M), "min ASV length", min(nchar(colnames(M))), "\n")
cat("starts:", paste(names(sort(table(substr(colnames(M), 1, 8)), decreasing = TRUE))[1:3], collapse = " "), "\n")
