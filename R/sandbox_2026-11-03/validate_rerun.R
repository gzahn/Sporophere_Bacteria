# SANDBOX 2026-11-03: VALIDATE THE PIPELINE RERUN AFTER ADDING UNIFRAC AND THE SOIL-RULE ARGUMENT ####
# Expectations:
#   (1) every Bray-Curtis / Jaccard result, and every table that does not involve distances, equals
#       the pre-change outputs (a snapshot of output/stats/ taken before the scripts were edited);
#   (2) every weighted / unweighted UniFrac result equals the 2026-11-02 sandbox run;
#   (3) the --soil_rule=any outputs equal the 2026-11-02 sandbox any-soil run.
# usage: Rscript R/sandbox_2026-11-03/validate_rerun.R <baseline stats dir>
# Writes output/sandbox_2026-11-03/validation_checks.csv and stops if any check fails.

library(tidyverse)
baseline <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(dir.exists(baseline))
sb <- "./output/sandbox_2026-11-02"
out <- "./output/sandbox_2026-11-03"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

rd <- function(p) read_csv(p, show_col_types = FALSE)
same <- function(a, b) isTRUE(all.equal(as.data.frame(a), as.data.frame(b), tolerance = 1e-12, check.attributes = FALSE))
checks <- list()
add <- function(check, ok) checks[[length(checks) + 1]] <<- tibble(check = check, ok = ok)

# (1a) tables untouched by the change: byte-identical
untouched <- setdiff(list.files(baseline, pattern = "\\.(csv|tsv|txt)$"),
                     c("08_raw_sterilized_vs_unsterilized.csv", "09_partition.csv", "09_partition_tests.csv",
                       "09_compartment_contrasts.csv", "10_trait_tests.csv", "10_drop_one_isolate.csv",
                       "10_sterilization_efficacy_by_isolate.csv", "10_sterilization_efficacy_tests.csv"))
for (f in untouched) add(paste("unchanged:", f),
                         unname(tools::md5sum(file.path(baseline, f)) == tools::md5sum(file.path("./output/stats", f))))

# (1b) Bray-Curtis / Jaccard rows of the extended tables equal the baseline
bj <- function(x) x %>% filter(distance %in% c("bray", "jaccard"))
add("08 raw tests: bray/jaccard = baseline", same(bj(rd("./output/stats/08_raw_sterilized_vs_unsterilized.csv")), rd(file.path(baseline, "08_raw_sterilized_vs_unsterilized.csv"))))
for (f in c("09_partition.csv", "09_partition_tests.csv", "09_compartment_contrasts.csv", "10_drop_one_isolate.csv"))
  add(paste(f, ": bray/jaccard = baseline"), same(bj(rd(file.path("./output/stats", f))), rd(file.path(baseline, f))))
add("10_trait_tests: bray/jaccard = baseline",
    same(bj(rd("./output/stats/10_trait_tests.csv")) %>% select(-exploratory), rd(file.path(baseline, "10_trait_tests.csv"))))
add("10 efficacy tests: original rows = baseline",
    same(rd("./output/stats/10_sterilization_efficacy_tests.csv") %>% filter(metric != "sterilization_effect_wunifrac"),
         rd(file.path(baseline, "10_sterilization_efficacy_tests.csv"))))
add("10 efficacy by isolate: original columns = baseline",
    same(rd("./output/stats/10_sterilization_efficacy_by_isolate.csv") %>% select(-sterilization_effect_wunifrac),
         rd(file.path(baseline, "10_sterilization_efficacy_by_isolate.csv"))))
add("10 exploratory flag marks exactly the low-vs-smooth rows",
    with(rd("./output/stats/10_trait_tests.csv"), all(exploratory == (test == "three-class: low (<= 1 um) vs smooth"))))

# (2, 3) UniFrac rows equal the sandbox; any-soil outputs equal the sandbox any-soil run
for (rule in c("paired", "any")) {
  new <- if (rule == "paired") "./output/stats" else "./output/stats/supplement/any_soil"
  s <- file.path(sb, paste0(rule, "_soil"))
  for (stem in c("09_partition", "09_partition_tests", "09_compartment_contrasts")) {
    x <- rd(file.path(new, paste0(stem, ".csv")))
    for (m in c("wunifrac", "uunifrac"))
      add(sprintf("%s %s: %s = sandbox", rule, stem, m), same(x %>% filter(distance == m), rd(file.path(s, sprintf("%s_%s.csv", stem, m)))))
    if (rule == "any") add(sprintf("any %s: bray/jaccard = sandbox", stem), same(bj(x), rd(file.path(s, paste0(stem, "_bray_jaccard.csv")))))
  }
  tt <- rd(file.path(new, "10_trait_tests.csv"))
  add(sprintf("%s 10_trait_tests: UniFrac = sandbox", rule),
      same(tt %>% filter(grepl("unifrac", distance)) %>% select(-exploratory), rd(file.path(s, "10_trait_tests_unifrac.csv"))))
  d1 <- rd(file.path(new, "10_drop_one_isolate.csv"))
  add(sprintf("%s 10_drop_one: wunifrac = sandbox", rule), same(d1 %>% filter(distance == "wunifrac"), rd(file.path(s, "10_drop_one_isolate_wunifrac.csv"))))
  et <- rd(file.path(new, "10_sterilization_efficacy_tests.csv"))
  add(sprintf("%s 10 efficacy test: wunifrac = sandbox", rule),
      same(et %>% filter(metric == "sterilization_effect_wunifrac"), rd(file.path(s, "10_sterilization_efficacy_tests_wunifrac.csv"))))
  eb <- rd(file.path(new, "10_sterilization_efficacy_by_isolate.csv"))
  add(sprintf("%s 10 efficacy by isolate: wunifrac = sandbox", rule),
      same(eb %>% select(isolate, sterilization_effect_wunifrac),
           rd(file.path(s, "10_sterilization_efficacy_by_isolate_wunifrac.csv")) %>% select(isolate, sterilization_effect_wunifrac)))
  if (rule == "any") {
    add("any 10_trait_tests: bray/jaccard = sandbox", same(bj(tt) %>% select(-exploratory), rd(file.path(s, "10_trait_tests.csv"))))
    add("any 10_drop_one: bray = sandbox", same(bj(d1), rd(file.path(s, "10_drop_one_isolate.csv"))))
    for (f in c("07_compartment_summary_global.csv", "07_compartment_ASV_summary_by_isolate.csv", "07_soil_removal_by_isolate.csv"))
      add(paste("any", f, "= sandbox"), same(rd(file.path(new, f)), rd(file.path(s, f))))
  }
}

# 08 UniFrac raw tests: sanity only (new; no earlier version to compare with)
r8 <- rd("./output/stats/08_raw_sterilized_vs_unsterilized.csv")
add("08 raw tests: wunifrac and uunifrac rows present", all(c("wunifrac", "uunifrac") %in% r8$distance) && nrow(r8) == 12)

checks <- bind_rows(checks)
write_csv(checks, file.path(out, "validation_checks.csv"))
print(checks, n = Inf)
cat(sum(checks$ok), "of", nrow(checks), "checks passed\n")
if (!all(checks$ok)) stop("Validation failed")
