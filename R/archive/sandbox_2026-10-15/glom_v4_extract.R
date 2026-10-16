# Extract the V4 region (sequence after the 515F primer site) of every Ca. Glomeribacter ASV,
# so our V3-V4 ASVs can be compared with V4-only datasets (Lastovetsky et al. 2024).
# Output: ./R/sandbox_2026-10-15/glom_v4.tsv. Run from repo root.
suppressMessages(library(phyloseq))
raw <- readRDS("data/physeq_objects/16S_V3V4_physeq_object_species.RDS")
g <- taxa_names(raw)[raw@tax_table[, "Genus"] %in% "Candidatus Glomeribacter"]
O <- as(otu_table(raw), "matrix"); if (taxa_are_rows(raw)) O <- t(O)
v4 <- sapply(g, function(s) { m <- regexpr("GTGCCAGC[AC]GCCGCGGTAA", s); if (m < 0) NA else substring(s, m + attr(m, "match.length")) })
out <- data.frame(id = paste0("Glom_ASV", seq_along(g)), total_reads = colSums(O[, g]), v4_len = nchar(v4), v4 = v4)
write.table(out, "./R/sandbox_2026-10-15/glom_v4.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
