# Ca. Glomeribacter detail: per-ASV reads by sample (incl. NEON and negative controls),
# SeqCoast tube order / extraction date around positives (cross-contamination check; later resolved
# by Geoff with the SeqCoast plate map: positives are not plate neighbours).
suppressMessages({library(phyloseq); library(dplyr)})
raw <- readRDS("data/physeq_objects/16S_V3V4_physeq_object_species.RDS")
meta <- read.csv("data/metadata/sporosphere_metadata.csv")
g <- taxa_names(raw)[raw@tax_table[, "Genus"] %in% "Candidatus Glomeribacter"]
O <- as(otu_table(raw), "matrix"); if (taxa_are_rows(raw)) O <- t(O)
gl <- data.frame(sample_id = rownames(O), glom = rowSums(O[, g, drop = FALSE]), total = rowSums(O))
d <- meta %>% select(seqcoast_id, sample_id, g_spp, isolate, treatment, extraction_date, extracted_by) %>%
  left_join(gl, by = "sample_id") %>% mutate(pct = round(100 * glom / total, 2))
pos <- d$seqcoast_id[!is.na(d$glom) & d$glom > 0]
print(d %>% filter(seqcoast_id %in% unlist(lapply(pos, function(p) (p - 4):(p + 4)))) %>% arrange(seqcoast_id), row.names = FALSE)
cat("Glomeribacter reads in negative controls:", sum(O[raw@sam_data$treatment == "negative_ctl", g]), "\n")
