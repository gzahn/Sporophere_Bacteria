# Is each spore pool more similar to its own pot soil than to the other pots' soils? (sandbox, 2026-10-16)
# For each pool: share of its reads from ASVs detected (> 1 read) in each of the 26 soils; rank of the matched soil.
suppressMessages({library(tidyverse); library(phyloseq)})
ps <- readRDS("./data/physeq_objects/clean_physeq_object.RDS")
soil <- readRDS("./data/physeq_objects/clean_invam_bulk_soil_physeq_object.RDS")
mc <- read_csv("./data/metadata/sporosphere_metadata.csv", show_col_types = FALSE) %>% as.data.frame(); row.names(mc) <- mc$sample_id
sample_data(soil) <- sample_data(mc[sample_names(soil), ])
so <- as(otu_table(soil), "matrix"); if (taxa_are_rows(soil)) so <- t(so)
sp <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) sp <- t(sp)
meta <- microbiome::meta(ps) %>% mutate(isolate = as.character(isolate))
soil_iso <- as.character(soil@sam_data$isolate)
cat("soil samples:", nrow(so), "| unique soil isolates:", length(unique(soil_iso)), "\n")
cat("reads in soils from taxa ALSO found on any spore pool:", round(sum(so[, colnames(so) %in% colnames(sp)[colSums(sp) > 0]]) / sum(so), 3), "\n")
present <- so > 1
sp_ra <- sp / rowSums(sp)
common <- intersect(colnames(sp_ra), colnames(present))
share <- sp_ra[, common] %*% t(present[, common] * 1)   # pools x soils: share of pool reads in taxa detected in that soil
colnames(share) <- soil_iso
res <- meta %>% filter(isolate %in% soil_iso) %>% rowwise() %>%
  mutate(own = share[sample_id, isolate],
         best_other = max(share[sample_id, colnames(share) != isolate]),
         rank_own = rank(-share[sample_id, ])[[which(colnames(share) == isolate)]]) %>% ungroup()
cat(sprintf("pools: %d | median share of reads in own-soil taxa: %.3f | median best other soil: %.3f\n", nrow(res), median(res$own), median(res$best_other)))
cat("rank of own soil among 26 (1 = most similar):\n"); print(summary(res$rank_own))
cat(sprintf("own soil ranked first in %d of %d pools (expected by chance: %.1f)\n", sum(res$rank_own == 1), nrow(res), nrow(res) / 26))
cat("\nper-soil: reads, taxa detected (>1 read), and median share of ALL pools explained (soil-wide coverage):\n")
print(tibble(soil = soil_iso, reads = rowSums(so), taxa = rowSums(present), median_share_all_pools = apply(share, 2, median)) %>% arrange(reads), n = 30)
