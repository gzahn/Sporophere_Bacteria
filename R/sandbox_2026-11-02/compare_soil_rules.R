# SANDBOX 2026-11-02: COMPARE SOIL RULES (paired vs any bulk soil) ACROSS FOUR DISTANCES ####
# Reads the outputs of build_compartments.R, assembly_drivers.R and trait_tests.R for both soil
# rules and builds a side-by-side table of the main results.
#   1. Validation: paired-rule Bray-Curtis/Jaccard results must equal output/stats/07, 09, 10;
#      raw-pool results must be identical under both soil rules. The script stops if either fails.
#   2. soil_rule_comparison.csv: long table, one row per result x statistic, paired | any | difference.
#   3. soil_rule_comparison.md: condensed, formatted version of the main results.
# Distance order: weighted UniFrac (candidate primary), Bray-Curtis, Jaccard, unweighted UniFrac.

## packages ####
library(tidyverse)

base <- "./output/sandbox_2026-11-02"
rd <- function(rule, f) read_csv(file.path(base, paste0(rule, "_soil"), f), show_col_types = FALSE)
both <- function(f) bind_rows(rd("paired", f) %>% mutate(soil_rule = "paired"), rd("any", f) %>% mutate(soil_rule = "any"))
both_tags <- function(stem) bind_rows(lapply(c("bray_jaccard", "wunifrac", "uunifrac"), function(t) both(paste0(stem, "_", t, ".csv"))))
dist_levels <- c(wunifrac = "Weighted UniFrac", bray = "Bray-Curtis", jaccard = "Jaccard", uunifrac = "Unweighted UniFrac")
set_levels <- c("episporic", "endosporic", "raw_unsterilized", "raw_sterilized")

# VALIDATION ####
same_table <- function(a, b) isTRUE(all.equal(as.data.frame(a), as.data.frame(b), tolerance = 1e-10, check.attributes = FALSE))
stats <- function(f) read_csv(file.path("./output/stats", f), show_col_types = FALSE)
checks <- tibble(
  check = c("07 summary", "09 partition", "09 partition tests", "09 compartment contrasts",
            "10 trait tests", "10 drop-one", "10 sterilization efficacy"),
  ok = c(same_table(rd("paired", "07_compartment_summary_global.csv"), stats("07_compartment_summary_global.csv")),
         same_table(rd("paired", "09_partition_bray_jaccard.csv"), stats("09_partition.csv")),
         same_table(rd("paired", "09_partition_tests_bray_jaccard.csv"), stats("09_partition_tests.csv")),
         same_table(rd("paired", "09_compartment_contrasts_bray_jaccard.csv"), stats("09_compartment_contrasts.csv")),
         same_table(rd("paired", "10_trait_tests.csv"), stats("10_trait_tests.csv")),
         same_table(rd("paired", "10_drop_one_isolate.csv"), stats("10_drop_one_isolate.csv")),
         same_table(rd("paired", "10_sterilization_efficacy_tests.csv"), stats("10_sterilization_efficacy_tests.csv")))
)
raw_same <- function(f, filt) {
  x <- both(f) %>% filter({{ filt }})
  same_table(x %>% filter(soil_rule == "paired") %>% select(-soil_rule), x %>% filter(soil_rule == "any") %>% select(-soil_rule))
}
checks <- bind_rows(checks, tibble(
  check = c("raw sets identical across rules: partition", "raw sets identical across rules: trait tests (Bray)",
            "raw sets identical across rules: trait tests (UniFrac)"),
  ok = c(all(sapply(c("bray_jaccard", "wunifrac", "uunifrac"), function(t) raw_same(paste0("09_partition_", t, ".csv"), grepl("^raw", set)))),
         raw_same("10_trait_tests.csv", grepl("^raw", set)),
         raw_same("10_trait_tests_unifrac.csv", grepl("^raw", set)))
))
write_csv(checks, file.path(base, "validation_checks.csv"))
print(checks)
if (!all(checks$ok)) stop("Validation failed; see validation_checks.csv")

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
partition <- both_tags("09_partition") %>%
  pivot_longer(-c(set, distance, soil_rule, n_pools, n_isolates, n_species), names_to = "result") %>%
  transmute(section = "2 partition (adjusted R2)", set, distance, result, strata = "", statistic = "adj_R2", soil_rule, value)

## partition tests ####
ptests <- both_tags("09_partition_tests") %>%
  select(set, distance, test, strata, soil_rule, df_term, df_resid, F, partial_R2, P, n_pools) %>%
  pivot_longer(c(df_term, df_resid, F, partial_R2, P, n_pools), names_to = "statistic") %>%
  transmute(section = "3 partition tests", set, distance, result = test, strata, statistic, soil_rule, value)

## trait tests ####
ttests <- bind_rows(both("10_trait_tests.csv"), both("10_trait_tests_unifrac.csv")) %>%
  select(set, distance, test, strata, soil_rule, df_term, df_resid, F, partial_R2, P, n_pools) %>%
  pivot_longer(c(df_term, df_resid, F, partial_R2, P, n_pools), names_to = "statistic") %>%
  transmute(section = "4 trait tests", set, distance, result = test, strata, statistic, soil_rule, value)

## compartment contrasts (label-swap null) ####
contrasts <- both_tags("09_compartment_contrasts") %>%
  select(comparison, fraction, distance, soil_rule, observed, null_q025, null_q975, P_two_sided) %>%
  pivot_longer(c(observed, null_q025, null_q975, P_two_sided), names_to = "statistic") %>%
  transmute(section = "5 compartment contrasts", set = comparison, distance, result = fraction, strata = "",
            statistic, soil_rule, value)

## drop-one sensitivity: largest P after dropping any one ornamented isolate ####
drop_one <- bind_rows(both("10_drop_one_isolate.csv"), both("10_drop_one_isolate_wunifrac.csv")) %>%
  filter(dropped != "none") %>%
  group_by(set, distance, test, strata, soil_rule) %>%
  summarise(max_P = max(P), n_drops_P_above_0.05 = sum(P > 0.05), .groups = "drop") %>%
  pivot_longer(c(max_P, n_drops_P_above_0.05), names_to = "statistic") %>%
  transmute(section = "6 drop-one sensitivity", set, distance, result = test, strata, statistic, soil_rule, value)

## sterilization efficacy ####
efficacy <- bind_rows(both("10_sterilization_efficacy_tests.csv"), both("10_sterilization_efficacy_tests_wunifrac.csv")) %>%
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
write_csv(comparison, file.path(base, "soil_rule_comparison.csv"))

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

md <- c("# Soil-rule comparison (sandbox 2026-11-02)", "",
        "Paired = ASVs with > 1 read in the isolate's matched bulk soil removed (locked rule, R/07).",
        "Any = ASVs with > 1 read in any of the 26 INVAM bulk soils removed, for every isolate.",
        "Raw sterilized and unsterilized pools do not depend on the soil rule (validated identical) and are not repeated here.",
        "Full results in soil_rule_comparison.csv.", "")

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

writeLines(md, file.path(base, "soil_rule_comparison.md"))
cat("wrote", file.path(base, "soil_rule_comparison.csv"), "and .md\n")
