# SUPPLEMENT: SOIL-RULE SENSITIVITY AND EXPLORATORY RESULTS ####
# Compares the primary compartments (paired soil rule: ASVs with > 1 read in the isolate's matched
# bulk soil removed) with the supplementary any-soil rule (ASVs with > 1 read in ANY of the 26 INVAM
# bulk soils removed) across all four distances. Decision 2026-11-03: paired rule for all main
# reporting; any-soil results kept for the Supplement and Discussion only.
# Also collects every "three-class: low (<= 1 um) vs smooth" result (exploratory; decision 2026-11-03).
# Inputs: output/stats/ (07, 09, 10; primary run) and output/stats/supplement/any_soil/ (the
# --soil_rule=any runs of 07, 09, 10). Run after both; see run_pipeline.sh.
# Outputs (output/stats/supplement/):
#   14_soil_rule_comparison.csv  long table, one row per result x statistic: paired | any | difference
#   14_soil_rule_comparison.md   condensed, formatted main results
#   14_exploratory_low_vs_smooth.csv
# Distance order: weighted UniFrac (primary), Bray-Curtis, Jaccard, unweighted UniFrac.

## packages ####
library(tidyverse)

dirs <- c(paired = "./output/stats", any = "./output/stats/supplement/any_soil")
base <- "./output/stats/supplement"
rd <- function(rule, f) read_csv(file.path(dirs[[rule]], f), show_col_types = FALSE)
both <- function(f) bind_rows(rd("paired", f) %>% mutate(soil_rule = "paired"), rd("any", f) %>% mutate(soil_rule = "any"))
dist_levels <- c(wunifrac = "Weighted UniFrac", bray = "Bray-Curtis", jaccard = "Jaccard", uunifrac = "Unweighted UniFrac")
set_levels <- c("episporic", "endosporic", "raw_unsterilized", "raw_sterilized")

# CHECK ####
# Raw sterilized/unsterilized pools do not depend on the soil rule; their results must be identical
# in the two runs (catches a mismatched or stale supplementary run).
# For 09_partition_tests the adonis2 P values (isolate rows) are excluded: adonis2 draws from the
# global random-number stream, which the differently sized any-soil compartments advance differently
# before the raw sets are reached, so those P values differ by permutation noise only.
raw_same <- function(f, drop_cols = character(0)) {
  x <- both(f) %>% filter(grepl("^raw", set)) %>% select(-any_of(drop_cols))
  isTRUE(all.equal(as.data.frame(x %>% filter(soil_rule == "paired") %>% select(-soil_rule)),
                   as.data.frame(x %>% filter(soil_rule == "any") %>% select(-soil_rule)), check.attributes = FALSE))
}
stopifnot(raw_same("09_partition.csv"), raw_same("09_partition_tests.csv", drop_cols = "P"), raw_same("10_trait_tests.csv"))

# LONG COMPARISON TABLE ####
## compartment sizes ####
sizes <- both("07_compartment_summary_global.csv") %>%
  pivot_longer(c(pools, asvs, reads, isolates_with_soil), names_to = "statistic") %>%
  transmute(section = "1 compartment size", set = object, distance = "none", result = "compartment", strata = "",
            statistic, soil_rule, value)
removed <- both("07_soil_removal_by_isolate.csv") %>%
  group_by(soil_rule, treatment) %>%
  summarise(asv_occurrences_removed_share = sum(asvs_soil) / sum(asvs_present),
            reads_removed_share = sum(reads_soil) / sum(reads), .groups = "drop") %>%
  pivot_longer(-c(soil_rule, treatment), names_to = "statistic") %>%
  transmute(section = "1 compartment size", set = paste0(treatment, " pools"), distance = "none",
            result = "removed as soil taxa (before 100-read filter)", strata = "", statistic, soil_rule, value)

## partition fractions (adjusted R2) ####
partition <- both("09_partition.csv") %>%
  pivot_longer(-c(set, distance, soil_rule, n_pools, n_isolates, n_species), names_to = "result") %>%
  transmute(section = "2 partition (adjusted R2)", set, distance, result, strata = "", statistic = "adj_R2", soil_rule, value)

## partition tests ####
ptests <- both("09_partition_tests.csv") %>%
  select(set, distance, test, strata, soil_rule, df_term, df_resid, F, partial_R2, P, n_pools) %>%
  pivot_longer(c(df_term, df_resid, F, partial_R2, P, n_pools), names_to = "statistic") %>%
  transmute(section = "3 partition tests", set, distance, result = test, strata, statistic, soil_rule, value)

## trait tests ####
ttests <- both("10_trait_tests.csv") %>%
  select(set, distance, test, strata, soil_rule, df_term, df_resid, F, partial_R2, P, n_pools) %>%
  pivot_longer(c(df_term, df_resid, F, partial_R2, P, n_pools), names_to = "statistic") %>%
  transmute(section = "4 trait tests", set, distance, result = test, strata, statistic, soil_rule, value)

## compartment contrasts (label-swap null) ####
contrasts <- both("09_compartment_contrasts.csv") %>%
  select(comparison, fraction, distance, soil_rule, observed, null_q025, null_q975, P_two_sided) %>%
  pivot_longer(c(observed, null_q025, null_q975, P_two_sided), names_to = "statistic") %>%
  transmute(section = "5 compartment contrasts", set = comparison, distance, result = fraction, strata = "",
            statistic, soil_rule, value)

## drop-one sensitivity: largest P after dropping any one ornamented isolate ####
drop_one <- both("10_drop_one_isolate.csv") %>%
  filter(dropped != "none") %>%
  group_by(set, distance, test, strata, soil_rule) %>%
  summarise(max_P = max(P), n_drops_P_above_0.05 = sum(P > 0.05), .groups = "drop") %>%
  pivot_longer(c(max_P, n_drops_P_above_0.05), names_to = "statistic") %>%
  transmute(section = "6 drop-one sensitivity", set, distance, result = test, strata, statistic, soil_rule, value)

## sterilization efficacy ####
efficacy <- both("10_sterilization_efficacy_tests.csv") %>%
  pivot_longer(c(mean_heavily_ornamented, mean_other, t, P, P_within_family), names_to = "statistic") %>%
  transmute(section = "7 sterilization efficacy", set = "isolates",
            distance = case_when(grepl("wunifrac", metric) ~ "wunifrac", metric == "sterilization_effect" ~ "bray", TRUE ~ "none"),
            result = sub("_wunifrac$", "", metric), strata = "", statistic, soil_rule, value)

comparison <- bind_rows(sizes, removed, partition, ptests, ttests, contrasts, drop_one, efficacy) %>%
  pivot_wider(names_from = soil_rule, values_from = value) %>%
  mutate(difference = any - paired,
         distance = factor(distance, c(names(dist_levels), "none"))) %>%
  arrange(section, distance) %>%
  mutate(distance = as.character(distance))
write_csv(comparison, file.path(base, "14_soil_rule_comparison.csv"))

# CONDENSED MARKDOWN TABLE ####
f3 <- function(x) formatC(x, format = "f", digits = 3)
fp <- function(p) ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3))
fmt_test <- function(F, df1, df2, R2, P) sprintf("F(%d,%d) = %.2f, R² = %.3f, P = %s", as.integer(df1), as.integer(df2), F, R2, fp(P))
wide_test <- function(x) {
  x %>% select(section, set, distance, result, strata, statistic, paired, any) %>%
    pivot_longer(c(paired, any), names_to = "soil_rule") %>%
    pivot_wider(names_from = statistic, values_from = value) %>%
    mutate(cell = fmt_test(F, df_term, df_resid, partial_R2, P)) %>%
    select(set, distance, result, strata, soil_rule, cell) %>%
    pivot_wider(names_from = soil_rule, values_from = cell)
}
md_table <- function(df, cols) {
  df <- df %>% mutate(distance = dplyr::recode(distance, !!!dist_levels))
  c(paste0("| ", paste(cols, collapse = " | "), " |"), paste0("|", strrep("---|", length(cols))),
    apply(df[, cols], 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")), "")
}
ord <- function(df) df %>% mutate(o1 = match(set, set_levels), o2 = match(distance, names(dist_levels))) %>% arrange(o1, o2) %>% select(-o1, -o2)

md <- c("# Soil-rule comparison (supplementary; R/14)", "",
        "Paired = ASVs with > 1 read in the isolate's matched bulk soil removed (locked rule, R/07).",
        "Any = ASVs with > 1 read in any of the 26 INVAM bulk soils removed, for every isolate.",
        "Raw sterilized and unsterilized pools do not depend on the soil rule (validated identical) and are not repeated here.",
        "Full results in 14_soil_rule_comparison.csv.", "")

md <- c(md, "## Compartment sizes", "",
        md_table(sizes %>% pivot_wider(names_from = soil_rule, values_from = value) %>%
                   mutate(paired = format(paired, big.mark = ","), any = format(any, big.mark = ",")),
                 c("set", "statistic", "paired", "any")),
        md_table(removed %>% pivot_wider(names_from = soil_rule, values_from = value) %>%
                   mutate(paired = f3(paired), any = f3(any)), c("set", "statistic", "paired", "any")))

frac_keep <- c("identity_total", "isolate_within_species", "species_beyond_phylogeny_traits", "phylogeny_unique",
               "traits_unique", "heavy_ornamentation_unique", "wall_investment_unique")
md <- c(md, "## Partition of composition (adjusted R²)", "",
        md_table(comparison %>% filter(section == "2 partition (adjusted R2)", set %in% c("episporic", "endosporic"), result %in% frac_keep) %>%
                   mutate(result = factor(result, frac_keep)) %>% ord() %>% arrange(match(set, set_levels), match(distance, names(dist_levels)), result) %>%
                   mutate(result = as.character(result), paired = f3(paired), any = f3(any), difference = f3(difference)),
                 c("set", "distance", "result", "paired", "any", "difference")))

md <- c(md, "## Partition tests", "",
        md_table(wide_test(comparison %>% filter(section == "3 partition tests", set %in% c("episporic", "endosporic"))) %>% ord(),
                 c("set", "distance", "result", "paired", "any")))

trait_keep <- c("heavy ornamentation (>= 2 um) vs rest", "wall investment (with heavy ornamentation)",
                "spore volume (with heavy ornamentation)", "spore shape (with heavy ornamentation)", "three-class: low (<= 1 um) vs smooth")
md <- c(md, "## Trait tests (each trait given the other traits and AMF phylogeny; traits shuffled among isolates)", "",
        md_table(wide_test(comparison %>% filter(section == "4 trait tests", set %in% c("episporic", "endosporic"), result %in% trait_keep)) %>%
                   ord() %>% mutate(strata = ifelse(strata == "none", "unrestricted", "within family")),
                 c("set", "distance", "result", "strata", "paired", "any")))

md <- c(md, "## Compartment contrasts, episporic − endosporic (label-swap null, 999 relabelings)", "",
        md_table(comparison %>% filter(section == "5 compartment contrasts", set == "episporic - endosporic", result %in% frac_keep) %>%
                   select(distance, result, statistic, paired, any) %>%
                   pivot_longer(c(paired, any), names_to = "soil_rule") %>%
                   pivot_wider(names_from = statistic, values_from = value) %>%
                   mutate(cell = sprintf("%+.3f [%+.3f, %+.3f], P = %s", observed, null_q025, null_q975, fp(P_two_sided))) %>%
                   select(distance, result, soil_rule, cell) %>% pivot_wider(names_from = soil_rule, values_from = cell) %>%
                   arrange(match(distance, names(dist_levels)), match(result, frac_keep)),
                 c("distance", "result", "paired", "any")))

md <- c(md, "## Drop-one sensitivity (largest P after dropping any one ornamented isolate; drops with P > 0.05)", "",
        md_table(comparison %>% filter(section == "6 drop-one sensitivity", set == "episporic") %>%
                   select(set, distance, result, strata, statistic, paired, any) %>%
                   pivot_longer(c(paired, any), names_to = "soil_rule") %>%
                   pivot_wider(names_from = statistic, values_from = value) %>%
                   mutate(cell = sprintf("%s (%d)", fp(max_P), as.integer(n_drops_P_above_0.05))) %>%
                   select(set, distance, result, strata, soil_rule, cell) %>% pivot_wider(names_from = soil_rule, values_from = cell) %>%
                   ord() %>% mutate(strata = ifelse(strata == "none", "unrestricted", "within family")),
                 c("set", "distance", "result", "strata", "paired", "any")))

md <- c(md, "## Sterilization efficacy (heavily ornamented vs other isolates)", "",
        md_table(comparison %>% filter(section == "7 sterilization efficacy") %>%
                   select(distance, result, statistic, paired, any) %>%
                   pivot_longer(c(paired, any), names_to = "soil_rule") %>%
                   pivot_wider(names_from = statistic, values_from = value) %>%
                   mutate(cell = sprintf("%.3f vs %.3f, P = %s (within family %s)", mean_heavily_ornamented, mean_other, fp(P), fp(P_within_family))) %>%
                   select(distance, result, soil_rule, cell) %>% pivot_wider(names_from = soil_rule, values_from = cell),
                 c("distance", "result", "paired", "any")))

writeLines(md, file.path(base, "14_soil_rule_comparison.md"))
cat("wrote", file.path(base, "14_soil_rule_comparison.csv"), "and .md\n")

# EXPLORATORY: LOW (<= 1 um) VS SMOOTH ORNAMENTATION ####
# Every result for this coding, both soil rules, all distances and sets (decision 2026-11-03:
# exploratory, in need of more careful study; supplementary at most).
both("10_trait_tests.csv") %>%
  filter(test == "three-class: low (<= 1 um) vs smooth") %>%
  mutate(distance = factor(distance, names(dist_levels)), set = factor(set, set_levels)) %>%
  arrange(soil_rule != "paired", set, distance, strata) %>%
  select(soil_rule, set, distance, test, strata, term, covariates, fixed, df_term, df_resid, F, partial_R2, P, n_pools, nperm) %>%
  write_csv(file.path(base, "14_exploratory_low_vs_smooth.csv"))
cat("wrote", file.path(base, "14_soil_rule_comparison.csv"), ".md and 14_exploratory_low_vs_smooth.csv\n")
