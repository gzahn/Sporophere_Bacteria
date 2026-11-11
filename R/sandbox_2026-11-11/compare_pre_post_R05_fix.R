# Before/after comparison of the R/05 taxonomy-filter fix + new ME tree (2026-11-11 sandbox).
# "Old" = tables at git HEAD (commit a04d396: 9,741 ASVs, NJ tree); "new" = tables on disk from the
# 2026-11-09 run (13,266 ASVs, Treeline ME TN93+F tree, 10 rounds). Read-only with respect to the
# pipeline: writes only to output/sandbox_2026-11-11/.
# Run from the repository root: Rscript R/sandbox_2026-11-11/compare_pre_post_R05_fix.R

library(tidyverse)

outdir <- "./output/sandbox_2026-11-11"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

read_old <- function(path) {
  txt <- system2("git", c("show", paste0("HEAD:", path)), stdout = TRUE)
  read.csv(text = paste(txt, collapse = "\n"), check.names = FALSE, stringsAsFactors = FALSE)
}
read_new <- function(path) read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)

# keys identify a row; every other numeric column is compared
tables <- list(
  "07_compartment_summary_global"       = "object",
  "08_descriptives"                     = character(0),
  "08_raw_sterilized_vs_unsterilized"   = c("distance", "test"),
  "08_substrate_overlap_tests"          = "metric",
  "08_not_in_soil_summary"              = character(0),
  "08_own_soil_rank_summary"            = character(0),
  "08b_spore_vs_soil"                   = c("distance", "comparison"),
  "08b_substrate_partition"             = c("set", "distance", "fraction"),
  "08b_substrate_tests"                 = c("set", "distance", "test", "strata"),
  "08c_alpha_paired_contrasts"          = c("depth", "metric", "contrast"),
  "08c_alpha_partition"                 = c("set", "metric", "fraction"),
  "08c_alpha_trait_tests"               = c("set", "metric", "test", "strata"),
  "09_partition"                        = c("set", "distance"),
  "09_partition_tests"                  = c("set", "distance", "test", "strata"),
  "09_compartment_contrasts"            = c("comparison", "fraction", "distance"),
  "10_trait_tests"                      = c("set", "distance", "test", "strata"),
  "10_sterilization_efficacy_tests"     = "metric",
  "10b_partition_CIs"                   = c("set", "distance", "fraction"),
  "10b_partition_contrast_CIs"          = c("comparison", "distance", "fraction"),
  "10b_partition_test_effect_CIs"       = c("set", "distance", "test"),
  "10b_trait_partial_R2_CIs"            = c("set", "distance", "test", "strata"),
  "10b_sterilization_R2_CIs"            = c("distance", "effect"),
  "11_cagg_summary"                     = character(0),
  "11_cagg_mycoplasmatales_cooccurrence" = character(0),
  "12_neutral_fit_summary"              = c("depth", "treatment"),
  "12_neutral_sterilized_vs_unsterilized" = "depth",
  "supplement/14_soil_rule_comparison"  = c("section", "set", "distance", "result", "strata", "statistic"),
  "supplement/14_exploratory_low_vs_smooth" = NULL # keys guessed below
)

long_numeric <- function(df, keys) {
  df <- df |> mutate(.row = row_number())
  keys <- intersect(keys, names(df))
  num <- setdiff(names(df)[vapply(df, is.numeric, logical(1))], c(keys, ".row"))
  df <- if (length(keys)) {
    df |>
      mutate(across(all_of(keys), as.character)) |>
      unite(".key", all_of(keys), sep = " | ", remove = TRUE, na.rm = FALSE)
  } else {
    mutate(df, .key = "all")
  }
  df |>
    select(.key, .row, all_of(num)) |>
    pivot_longer(all_of(num), names_to = "column", values_to = "value")
}

cmp <- map_dfr(names(tables), function(tb) {
  path <- file.path("output/stats", paste0(tb, ".csv"))
  old <- read_old(path); new <- read_new(path)
  keys <- tables[[tb]]
  if (is.null(keys)) keys <- names(old)[!vapply(old, is.numeric, logical(1))]
  o <- long_numeric(old, keys); n <- long_numeric(new, keys)
  # duplicate keys (should not happen) fall back to row order
  by <- if (anyDuplicated(o[c(".key", "column")])) c(".key", "column", ".row") else c(".key", "column")
  full_join(select(o, -any_of(if (length(by) == 2) ".row")), select(n, -any_of(if (length(by) == 2) ".row")),
            by = by, suffix = c("_old", "_new")) |>
    mutate(table = tb) |>
    rename(key = .key)
}) |>
  mutate(diff = value_new - value_old) |>
  select(table, key, column, old = value_old, new = value_new, diff)

write.csv(cmp, file.path(outdir, "compare_all_numeric.csv"), row.names = FALSE)

# P values that cross 0.05 in either direction (tests only)
p_cross <- cmp |>
  filter(column %in% c("P", "P_two_sided", "P_within_family", "binomial_P", "above_P", "not_in_source_P"),
         !is.na(old), !is.na(new), (old < 0.05) != (new < 0.05))
write.csv(p_cross, file.path(outdir, "compare_P_crossing_0.05.csv"), row.names = FALSE)

# rows present in only one version
unmatched <- cmp |> filter(is.na(old) | is.na(new)) |> distinct(table, key)
write.csv(unmatched, file.path(outdir, "compare_unmatched_rows.csv"), row.names = FALSE)

message("rows compared: ", nrow(cmp), "; P crossing 0.05: ", nrow(p_cross), "; unmatched keys: ", nrow(unmatched))
