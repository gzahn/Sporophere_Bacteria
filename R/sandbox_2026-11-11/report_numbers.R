# Numbers for the report.md refresh after the 2026-11-09 run (2026-11-11 sandbox; read-only).
suppressMessages({library(tidyverse); library(phyloseq)})
s <- "output/stats/"
ps <- readRDS("data/physeq/spore_pools.RDS"); soil <- readRDS("data/physeq/bulk_soil.RDS")
d <- sample_sums(ps); cat("raw pools", length(d), "median", median(d), "range", range(d), "under1000", sum(d < 1000), "\n")
sd <- sample_sums(soil); so <- as(otu_table(soil), "matrix"); if (taxa_are_rows(soil)) so <- t(so)
cat("soils", length(sd), ">=1000 reads", sum(sd >= 1000), "taxa>1read<=45:", sum(rowSums(so > 1) <= 45), "\n")
cat("soils under 1000:", paste(names(sd)[sd < 1000], sd[sd < 1000]), "\n")
for (cmp in c("episporic", "endosporic")) { x <- sample_sums(readRDS(paste0("data/physeq/compartments/", cmp, ".RDS")))
  cat(cmp, "pools", length(x), "under1000", sum(x < 1000), "min", min(x), "\n") }
by_iso <- read.csv(paste0(s, "07_compartment_ASV_summary_by_isolate.csv")); print(head(by_iso, 2))
# overlap HL CIs (same pairing as R/08)
po <- read.csv(paste0(s, "08_substrate_overlap_by_pool.csv"))
oi <- po |> group_by(isolate, treatment) |> summarise(a = mean(asv_overlap), r = mean(read_overlap), .groups = "drop") |>
  pivot_wider(names_from = treatment, values_from = c(a, r)) |> drop_na()
for (v in c("a", "r")) { w <- wilcox.test(oi[[paste0(v, "_unsterile")]], oi[[paste0(v, "_sterile")]], paired = TRUE, conf.int = TRUE, exact = FALSE)
  cat("overlap", v, "HL", signif(w$estimate, 3), "CI", signif(w$conf.int, 3), "\n") }
ro <- read.csv(paste0(s, "08_own_soil_rank_summary.csv")); b <- binom.test(ro$pools_own_soil_ranked_first, ro$pools)
cat("own-first", ro$pools_own_soil_ranked_first, "/", ro$pools, signif(b$estimate, 3), "CI", signif(b$conf.int, 3), "expected", signif(1/ro$soils, 3), "\n")
# jackknife bias, 3.9
pc <- read.csv(paste0(s, "10b_partition_CIs.csv")); print(pc |> filter(set == "endosporic", distance == "wunifrac", fraction == "isolate_within_species") |> select(estimate, jack_bias))
sp <- read.csv(paste0(s, "08b_substrate_partition.csv")); print(sp |> filter(set == "endosporic", distance == "wunifrac", grepl("isolate_within_species", fraction)) |> select(fraction, estimate, jack_bias))
print(read.csv(paste0(s, "08b_spore_vs_soil.csv")) |> select(distance, comparison, n_samples, df_term, df_resid, F, R2, P, ci_low, ci_high) |> mutate(across(where(is.numeric), ~signif(.x, 3))))
