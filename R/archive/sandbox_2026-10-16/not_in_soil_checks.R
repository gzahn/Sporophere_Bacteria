# Follow-up to neutral_model.R (sandbox, 2026-10-16): spore ASVs absent from every bulk soil.
#  1. Is absence explained by low soil sequencing depth?
#  2. Are not-in-soil taxa widespread across isolates or concentrated in a few?
#  3. Sterile vs unsterile share of not-in-soil reads (paired by isolate; fixes the summarise bug)
#  4. Share of reads from taxa absent from the MATCHED soil only (vs absent from all soils)
suppressMessages({library(tidyverse); library(phyloseq)})
O <- "./output/sandbox_2026-10-16"
ps <- readRDS("./data/physeq_objects/clean_physeq_object.RDS")
soil <- readRDS("./data/physeq_objects/clean_invam_bulk_soil_physeq_object.RDS")
mc <- read_csv("./data/metadata/sporosphere_metadata.csv", show_col_types = FALSE) %>% as.data.frame(); row.names(mc) <- mc$sample_id
sample_data(soil) <- sample_data(mc[sample_names(soil), ])
so <- as(otu_table(soil), "matrix"); if (taxa_are_rows(soil)) so <- t(so)
sp <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) sp <- t(sp)
meta <- microbiome::meta(ps) %>% mutate(isolate = as.character(isolate))
soil_iso <- as.character(soil@sam_data$isolate)
in_any_soil <- colnames(sp) %in% colnames(so)[colSums(so) > 0]

cat("== 1. Sequencing depth\n")
cat("soil reads per sample:\n"); print(summary(rowSums(so)))
cat("spore reads per pool:\n"); print(summary(rowSums(sp)))
nis_share <- rowSums(sp[, !in_any_soil, drop = FALSE]) / rowSums(sp)
cat(sprintf("not-in-any-soil share of reads per pool: median %.3f (IQR %.3f-%.3f)\n", median(nis_share), quantile(nis_share, .25), quantile(nis_share, .75)))
# would deeper soil sequencing find them? relationship between soil depth and the share of the
# matched isolate's spore reads not found in its own soil
matched <- meta %>% filter(isolate %in% soil_iso) %>% rowwise() %>%
  mutate(not_in_matched = { st <- colnames(so)[colSums(so[soil_iso == isolate, , drop = FALSE]) > 0]
                            sum(sp[sample_id, !colnames(sp) %in% st]) / sum(sp[sample_id, ]) },
         soil_depth = sum(so[soil_iso == isolate, ])) %>% ungroup()
ct <- cor.test(log10(matched$soil_depth), matched$not_in_matched, method = "spearman")
cat(sprintf("not in MATCHED soil: median share %.3f; Spearman rho with log soil depth = %.2f, P = %.3g (n = %d pools)\n",
            median(matched$not_in_matched), ct$estimate, ct$p.value, nrow(matched)))

cat("\n== 2. Prevalence of not-in-soil ASVs across isolates\n")
iso_pa <- rowsum((sp[, !in_any_soil, drop = FALSE] > 0) * 1, meta$isolate) > 0
prev <- colSums(iso_pa)
cat("isolates per not-in-soil ASV:\n"); print(table(cut(prev, c(0, 1, 2, 5, 10, 28), labels = c("1", "2", "3-5", "6-10", "11-28"))))
rd <- colSums(sp[, !in_any_soil, drop = FALSE])
cat(sprintf("share of not-in-soil READS from ASVs found in >= 3 isolates: %.3f; in >= 10 isolates: %.3f\n",
            sum(rd[prev >= 3]) / sum(rd), sum(rd[prev >= 10]) / sum(rd)))
iso_share <- tibble(isolate = meta$isolate, share = nis_share) %>% group_by(isolate) %>% summarise(share = mean(share))
cat(sprintf("isolates with mean not-in-soil share > 0.25: %d of %d\n", sum(iso_share$share > 0.25), nrow(iso_share)))

cat("\n== 3. Sterile vs unsterile (paired by isolate)\n")
pr <- tibble(isolate = meta$isolate, treatment = meta$treatment, share = nis_share) %>%
  group_by(isolate, treatment) %>% summarise(share = mean(share), .groups = "drop") %>%
  pivot_wider(names_from = treatment, values_from = share) %>% drop_na()
w <- wilcox.test(pr$sterile, pr$unsterile, paired = TRUE)
cat(sprintf("isolates %d; mean share sterile %.3f, unsterile %.3f; sterile higher in %d; Wilcoxon V = %.0f, P = %.4f\n",
            nrow(pr), mean(pr$sterile), mean(pr$unsterile), sum(pr$sterile > pr$unsterile), w$statistic, w$p.value))
write_csv(tibble(sample_id = meta$sample_id, isolate = meta$isolate, treatment = meta$treatment, not_in_any_soil_share = nis_share),
          file.path(O, "not_in_soil_share_by_pool.csv"))
