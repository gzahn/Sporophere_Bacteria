# Numbers for report.md / results list after the from-raw rebuild on corrected sample labels
# (2026-11-12 sandbox; read-only on pipeline outputs). Output: output/sandbox_2026-11-12/report_numbers.txt
suppressMessages({library(tidyverse); library(phyloseq)})
options(width = 250, pillar.sigfig = 4, dplyr.print_max = 300, tibble.width = Inf)
s <- "output/stats/"; r <- function(f) read.csv(paste0(s, f))
sink("output/sandbox_2026-11-12/report_numbers.txt")
h <- function(x) cat("\n\n########", x, "########\n")
f3 <- function(d) mutate(d, across(where(is.numeric), ~signif(.x, 3)))

h("pool depths / soils / compartments")
ps <- readRDS("data/physeq/spore_pools.RDS"); d <- sample_sums(ps)
cat("pools", length(d), "median", median(d), "range", range(d), "under1000", sum(d < 1000), "\n")
print(table(ps@sam_data$treatment))
for (cmp in c("episporic", "endosporic")) { x <- sample_sums(readRDS(paste0("data/physeq/compartments/", cmp, ".RDS")))
  cat(cmp, "pools", sum(x > 0), "under1000", sum(x > 0 & x < 1000), "isolates", length(unique(ps@sam_data$isolate[match(names(x)[x > 0], sample_names(ps))])), "\n") }

h("sterilization R/08 + 10b + efficacy"); print(f3(r("08_raw_sterilized_vs_unsterilized.csv")))
print(f3(r("10b_sterilization_R2_CIs.csv"))); print(f3(r("10_sterilization_efficacy_tests.csv")))
h("report_extra_stats (sandbox 2026-11-11 script, rerun on new data)")
print(f3(read.csv("output/sandbox_2026-11-11/report_extra_stats.csv")))
print(f3(read.csv("output/sandbox_2026-11-11/report_trait_phylogeny_correlation_CIs.csv")))

h("partition (09) with CIs (10b)")
pc <- r("10b_partition_CIs.csv")
print(f3(pc %>% select(set, distance, fraction, estimate, ci_low, ci_high) %>% arrange(distance, fraction, set)))
h("partition tests (09) with effect CIs (10b)")
pt <- r("09_partition_tests.csv") %>% left_join(r("10b_partition_test_effect_CIs.csv") %>% select(set, distance, test, ci_low, ci_high), by = c("set", "distance", "test"))
print(f3(pt %>% select(set, distance, test, df_term, df_resid, F, partial_R2, ci_low, ci_high, P) %>% arrange(distance, test, set)))
h("compartment contrasts (09) with CIs (10b)")
cc <- r("09_compartment_contrasts.csv") %>% left_join(r("10b_partition_contrast_CIs.csv") %>% select(comparison, distance, fraction, ci_low, ci_high), by = c("comparison", "distance", "fraction"))
print(f3(cc %>% select(comparison, distance, fraction, observed, ci_low, ci_high, null_q025, null_q975, P_two_sided) %>% arrange(fraction, distance, comparison)))

h("trait tests (10) with CIs (10b)")
tt <- r("10_trait_tests.csv") %>% left_join(r("10b_trait_partial_R2_CIs.csv") %>% select(set, distance, test, strata, ci_low, ci_high), by = c("set", "distance", "test", "strata"))
print(f3(tt %>% select(set, distance, test, strata, df_term, df_resid, F, partial_R2, ci_low, ci_high, P, exploratory) %>% arrange(distance, test, strata, set)))
h("drop one (10)")
print(f3(r("10_drop_one_isolate.csv") %>% group_by(distance, set, test, strata) %>% summarise(n = n(), maxP = max(P), n_above_05 = sum(P > 0.05), .groups = "drop")))
h("trait-phylogeny correlations"); print(f3(r("09_trait_phylogeny_correlations.csv")))

h("substrate 08b"); print(f3(r("08b_spore_vs_soil.csv") %>% select(-note)))
print(f3(r("08b_substrate_tests.csv") %>% select(set, distance, test, df_term, df_resid, F, partial_R2, P) %>% arrange(distance, test, set)))
print(f3(r("08b_substrate_partition.csv") %>% select(set, distance, fraction, estimate, ci_low, ci_high) %>% arrange(distance, fraction, set)))
h("substrate resemblance 08"); print(f3(r("08_substrate_overlap_tests.csv"))); print(f3(r("08_own_soil_rank_summary.csv")))
print(f3(r("08_not_in_soil_summary.csv")))
po <- r("08_substrate_overlap_by_pool.csv")
oi <- po |> group_by(isolate, treatment) |> summarise(a = mean(asv_overlap), r = mean(read_overlap), .groups = "drop") |>
  pivot_wider(names_from = treatment, values_from = c(a, r)) |> drop_na()
for (v in c("a", "r")) { w <- wilcox.test(oi[[paste0(v, "_unsterile")]], oi[[paste0(v, "_sterile")]], paired = TRUE, conf.int = TRUE, exact = FALSE)
  cat("overlap", v, "n", nrow(oi), "HL", signif(w$estimate, 3), "CI", signif(w$conf.int, 3), "P", signif(w$p.value, 3), "\n") }
ro <- r("08_own_soil_rank_summary.csv"); b <- binom.test(ro$pools_own_soil_ranked_first, ro$pools)
cat("own-first", ro$pools_own_soil_ranked_first, "/", ro$pools, signif(b$estimate, 3), "CI", signif(b$conf.int, 3), "expected", signif(1/ro$soils, 3), "\n")
rk <- r("08_own_soil_rank_by_pool.csv"); print(summary(rk$rank_own_soil)); print(table(rk$rank_own_soil <= 3))
h("soil removal by treatment (07)")
print(r("07_soil_removal_by_isolate.csv") %>% group_by(treatment) %>% summarise(across(c(asvs_present, asvs_soil, reads, reads_soil), sum)) %>%
  mutate(asv_pct = 100 * asvs_soil / asvs_present, read_pct = 100 * reads_soil / reads))
print(r("07_compartment_ASV_summary_by_isolate.csv"))

h("neutral 12"); print(f3(r("12_neutral_fit_summary.csv") %>% select(depth, treatment, pools_mean, m_A_mean, R2_A_mean, R2_A_sd, above_reads_A_mean, below_reads_A_mean, not_in_source_reads_mean)))
print(f3(r("12_neutral_sterilized_vs_unsterilized.csv"))); print(f3(r("12_neutral_trait_tests.csv") %>% select(depth, treatment, df_term, df_resid, F, partial_R2, P)))

h("alpha 08c"); print(f3(r("08c_alpha_paired_contrasts.csv")))
print(f3(r("08c_alpha_summary_by_set.csv") %>% filter(depth == 1000)))
print(f3(r("08c_alpha_partition.csv") %>% filter(fraction %in% c("identity_total", "isolate_within_species", "traits_unique")) %>% select(set, metric, fraction, estimate, ci_low, ci_high, n_pools, n_isolates)))
at <- r("08c_alpha_trait_tests.csv"); print(f3(at %>% summarise(maxR2 = max(partial_R2), minP = min(P), maxF = max(F))))
print(f3(at %>% filter(P < 0.1) %>% select(set, metric, test, strata, df_term, df_resid, F, partial_R2, partial_R2_ci_low, partial_R2_ci_high, P)))
print(r("08c_alpha_by_sample.csv") %>% filter(depth == 1000) %>% count(set))

h("endobacteria 11"); print(r("11_cagg_summary.csv")); print(r("11_cagg_mycoplasmatales_cooccurrence.csv")); print(r("11_cagg_v4_groups.csv"))
print(r("11_cagg_occurrence.csv")); cat(readLines("output/stats/11_lastovetsky2024_comparison.txt"), sep = "\n")

h("genera 15/17")
ge <- read.csv("output/stats/coauthor/15_spore_vs_soil_enrichment_general.csv"); print(names(ge))
sink(); print(names(ge)); sink("output/sandbox_2026-11-12/report_numbers.txt", append = TRUE)
h("any-soil supplement (14)")
for (f in list.files("output/stats/supplement", pattern = "\\.(csv|md)$", full.names = TRUE)) cat(f, "\n")
sink()
