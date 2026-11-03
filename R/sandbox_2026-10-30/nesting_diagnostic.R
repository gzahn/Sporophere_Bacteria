# NESTING DIAGNOSTIC (sandbox, 2026-10-30) ####
# Question from the co-author discussion: can the compartments be "progressive", with the
# unsterilized pools as the whole spore and the sterilized pools nested inside it?
# Before rerun, 38% of isolate x ASV pairs occur only in sterilized pools, which breaks nesting.
# This script asks why (option C) and draws the union-based partition (option A) as an illustration.
#   C1  nesting vs abundance threshold, isolate level (does the mismatch live in the rare tail?)
#   C2  pairwise pool detection, same vs cross treatment, depth-matched (is it replicate noise?)
#   C3  what the sterile-only taxa are (depth dependence, spread across isolates, genera)
#   A   whole = sterile U unsterile per isolate; endo = sterile; epi = whole minus endo; soil overlaid
# Nothing here overwrites saved objects or stats; outputs go to output/sandbox_2026-10-30/.

## packages ####
library(tidyverse)
library(phyloseq)
library(vegan)
library(patchwork)

## functions ####
source("./R/functions.R")

set.seed(666)
out_dir <- "./output/sandbox_2026-10-30"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## data ####
ps <- readRDS("./data/physeq/spore_pools.RDS")
invam <- readRDS("./data/physeq/bulk_soil.RDS")

otu <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) otu <- t(otu)
meta <- microbiome::meta(ps)
meta$isolate <- as.character(meta$isolate)
meta$treatment <- as.character(meta$treatment)
tax <- as.data.frame(as(tax_table(ps), "matrix"))

# same soil definition as R/07 (> 1 read in matched bulk soil), used only to overlay soil in part A
soil_taxa <- soil_taxa_by_isolate(invam, meta$isolate)

isolates <- unique(meta$isolate)

## C1: nesting vs abundance threshold ####
# The query side is filtered by relative abundance within that isolate x treatment; the other
# side counts any read as a detection, which is the most generous test of nesting.
thresholds <- c(0, 1e-4, 1e-3, 1e-2)

c1 <- map_dfr(isolates, function(i) {
  r <- meta$isolate == i
  st <- colSums(otu[r & meta$treatment == "sterile", , drop = FALSE])
  un <- colSums(otu[r & meta$treatment == "unsterile", , drop = FALSE])
  map_dfr(thresholds, function(th) {
    q_st <- st > 0 & st / sum(st) >= th
    q_un <- un > 0 & un / sum(un) >= th
    data.frame(isolate = i, threshold = th,
               n_pools_st = sum(r & meta$treatment == "sterile"),
               n_pools_un = sum(r & meta$treatment == "unsterile"),
               st_asvs = sum(q_st), un_asvs = sum(q_un),
               st_in_un_asv = mean(un[q_st] > 0),
               un_in_st_asv = mean(st[q_un] > 0),
               st_in_un_reads = sum(st[q_st & un > 0]) / sum(st[q_st]),
               un_in_st_reads = sum(un[q_un & st > 0]) / sum(un[q_un]))
  })
})
write_csv(c1, file.path(out_dir, "C1_nesting_by_threshold_by_isolate.csv"))

c1_summary <- c1 |>
  group_by(threshold) |>
  summarise(isolates = n(),
            median_st_asvs = median(st_asvs),
            across(c(st_in_un_asv, un_in_st_asv, st_in_un_reads, un_in_st_reads),
                   list(median = ~median(.x, na.rm = TRUE), q25 = ~quantile(.x, 0.25, na.rm = TRUE),
                        q75 = ~quantile(.x, 0.75, na.rm = TRUE)))) |>
  as.data.frame()
write_csv(c1_summary, file.path(out_dir, "C1_nesting_by_threshold_summary.csv"))

## C2: pairwise pool detection, same vs cross treatment ####
# For every pair of pools within an isolate, rarefy both to the pair's lower depth and ask what
# fraction of pool p's ASVs (above a threshold in p) are detected in pool q. If sterile-unsterile
# pairs match about as well as sterile-sterile and unsterile-unsterile pairs, the nesting failure
# is replicate-level detection noise, not a sterilization effect. 20 rarefactions per pair.
n_rare <- 20
min_pair_depth <- 1000

pairs <- map_dfr(isolates, function(i) {
  s <- rownames(meta)[meta$isolate == i]
  if (length(s) < 2) return(NULL)
  cmb <- t(combn(s, 2))
  data.frame(isolate = i, p = cmb[, 1], q = cmb[, 2])
})
pairs$type <- paste(meta[pairs$p, "treatment"], meta[pairs$q, "treatment"], sep = "-")
pairs$type <- recode(pairs$type, "unsterile-sterile" = "sterile-unsterile")
pairs$depth <- pmin(rowSums(otu)[pairs$p], rowSums(otu)[pairs$q])
pairs <- pairs[pairs$depth >= min_pair_depth, ]

c2 <- map_dfr(seq_len(nrow(pairs)), function(k) {
  x <- otu[c(pairs$p[k], pairs$q[k]), , drop = FALSE]
  map_dfr(seq_len(n_rare), function(b) {
    y <- rrarefy(x, pairs$depth[k])
    map_dfr(thresholds, function(th) {
      # both directions, so each pool serves once as the query
      map_dfr(1:2, function(d) {
        a <- y[d, ]; o <- y[3 - d, ]
        qa <- a > 0 & a / sum(a) >= th
        data.frame(rep = b, threshold = th, direction = d,
                   query_treatment = meta[rownames(y)[d], "treatment"],
                   asv_detected = mean(o[qa] > 0),
                   reads_detected = sum(a[qa & o > 0]) / sum(a[qa]))
      })
    })
  }) |>
    group_by(threshold, direction, query_treatment) |>
    summarise(asv_detected = mean(asv_detected, na.rm = TRUE),
              reads_detected = mean(reads_detected, na.rm = TRUE), .groups = "drop") |>
    mutate(isolate = pairs$isolate[k], type = pairs$type[k], depth = pairs$depth[k])
})
write_csv(c2, file.path(out_dir, "C2_pairwise_detection_by_pair.csv"))

c2_summary <- c2 |>
  mutate(comparison = case_when(type == "sterile-sterile" ~ "sterile in sterile",
                                type == "unsterile-unsterile" ~ "unsterile in unsterile",
                                query_treatment == "sterile" ~ "sterile in unsterile",
                                TRUE ~ "unsterile in sterile")) |>
  group_by(threshold, comparison) |>
  summarise(pair_directions = n(),
            median_asv_detected = median(asv_detected, na.rm = TRUE),
            median_reads_detected = median(reads_detected, na.rm = TRUE), .groups = "drop") |>
  as.data.frame()
write_csv(c2_summary, file.path(out_dir, "C2_pairwise_detection_summary.csv"))

# Within-isolate test: sterile-query detection in unsterile pools vs in other sterile pools,
# paired by isolate (isolate means), ASV-weighted, no threshold. Wilcoxon signed rank.
c2_test <- c2 |>
  filter(query_treatment == "sterile", type %in% c("sterile-sterile", "sterile-unsterile")) |>
  group_by(threshold, isolate, type) |>
  summarise(asv_detected = mean(asv_detected, na.rm = TRUE), .groups = "drop") |>
  pivot_wider(names_from = type, values_from = asv_detected) |>
  drop_na() |>
  group_by(threshold) |>
  summarise(isolates = n(),
            median_same = median(`sterile-sterile`), median_cross = median(`sterile-unsterile`),
            isolates_cross_lower = sum(`sterile-unsterile` < `sterile-sterile`),
            P = wilcox.test(`sterile-unsterile`, `sterile-sterile`, paired = TRUE)$p.value) |>
  as.data.frame()
write_csv(c2_test, file.path(out_dir, "C2_same_vs_cross_test.csv"))

## C3: what the sterile-only taxa are ####
# Per sterile pool: share of reads from ASVs never detected in the isolate's unsterile pools,
# against library depth. Low-biomass contamination predicts a higher share in shallow libraries.
st_only_share <- map_dfr(isolates, function(i) {
  un <- colSums(otu[meta$isolate == i & meta$treatment == "unsterile", , drop = FALSE])
  s <- rownames(meta)[meta$isolate == i & meta$treatment == "sterile"]
  data.frame(isolate = i, sample = s, depth = rowSums(otu[s, , drop = FALSE]),
             st_only_reads = rowSums(otu[s, un == 0, drop = FALSE]) / rowSums(otu[s, , drop = FALSE]))
})
write_csv(st_only_share, file.path(out_dir, "C3_sterile_only_share_by_pool.csv"))
ct <- cor.test(log10(st_only_share$depth), st_only_share$st_only_reads, method = "spearman", exact = FALSE)

# Isolate x ASV classification (no soil step, no read filter), reused by part A
cls <- map_dfr(isolates, function(i) {
  st <- colSums(otu[meta$isolate == i & meta$treatment == "sterile", , drop = FALSE])
  un <- colSums(otu[meta$isolate == i & meta$treatment == "unsterile", , drop = FALSE])
  keep <- st > 0 | un > 0
  data.frame(isolate = i, asv = colnames(otu)[keep], st_reads = st[keep], un_reads = un[keep],
             soil = colnames(otu)[keep] %in% soil_taxa[[i]],
             soil_tested = length(soil_taxa[[i]]) > 0)
}) |>
  mutate(region = case_when(st_reads > 0 & un_reads > 0 ~ "both",
                            st_reads > 0 ~ "sterile only", TRUE ~ "unsterile only"))

# Spread: in how many isolates does each sterile-only ASV occur (as sterile-only)?
spread <- cls |> filter(region == "sterile only") |> count(asv, name = "isolates_sterile_only")
c3_summary <- data.frame(
  sterile_pools = nrow(st_only_share),
  median_sterile_only_read_share = median(st_only_share$st_only_reads),
  rho_depth = unname(ct$estimate), P_depth = ct$p.value,
  sterile_only_pairs = sum(cls$region == "sterile only"),
  sterile_only_asvs = nrow(spread),
  share_asvs_in_1_isolate = mean(spread$isolates_sterile_only == 1),
  share_asvs_in_5plus_isolates = mean(spread$isolates_sterile_only >= 5),
  median_reads_per_sterile_only_pair = median(cls$st_reads[cls$region == "sterile only"]),
  median_reads_per_shared_pair_sterile_side = median(cls$st_reads[cls$region == "both"]))
write_csv(c3_summary, file.path(out_dir, "C3_sterile_only_summary.csv"))

# Genera carrying the sterile-only reads
c3_genera <- cls |>
  filter(region == "sterile only") |>
  mutate(genus = coalesce(tax[asv, "Genus"], paste0("(unassigned ", tax[asv, "Family"], ")"))) |>
  group_by(genus) |>
  summarise(reads = sum(st_reads), isolates = n_distinct(isolate), asvs = n_distinct(asv)) |>
  mutate(share_of_sterile_only_reads = reads / sum(reads)) |>
  arrange(desc(reads)) |>
  slice_head(n = 25) |>
  as.data.frame()
write_csv(c3_genera, file.path(out_dir, "C3_sterile_only_top_genera.csv"))

## A: union-based partition, illustration only ####
# whole = sterile U unsterile (per isolate); endo = sterile; epi = whole minus endo.
# Regions of the sterile / unsterile / soil diagram, as isolate x ASV pairs and read shares.
# Isolates without a usable soil library (soil_tested FALSE) are left out of the soil-overlay counts.
a_regions <- cls |>
  filter(soil_tested) |>
  mutate(set = paste0(ifelse(st_reads > 0, "S", ""), ifelse(un_reads > 0, "U", ""), ifelse(soil, "+soil", ""))) |>
  group_by(set) |>
  summarise(pairs = n(), reads = sum(st_reads + un_reads)) |>
  mutate(share_pairs = pairs / sum(pairs), share_reads = reads / sum(reads)) |>
  as.data.frame()
write_csv(a_regions, file.path(out_dir, "A_union_regions_pooled.csv"))

a_by_isolate <- cls |>
  group_by(isolate) |>
  summarise(whole_asvs = n(),
            endo_asvs = sum(st_reads > 0),
            epi_asvs = sum(region == "unsterile only"),
            shared_asvs = sum(region == "both"),
            soil_asvs = sum(soil),
            unsterile_pools_alone_share_of_whole = mean(un_reads > 0)) |>
  as.data.frame()
write_csv(a_by_isolate, file.path(out_dir, "A_union_by_isolate.csv"))

## figures ####
region_cols <- c("sterile only" = pal$pal.earthtones[3], "both" = pal$pal.earthtones[1],
                 "unsterile only" = pal$pal.earthtones[2])

# Fig 1: per-isolate partition of the union (ASV count and read share), ordered by sterile-only share
f1_dat <- cls |>
  group_by(isolate, region) |>
  summarise(asvs = n(), reads = sum(st_reads + un_reads), .groups = "drop") |>
  group_by(isolate) |>
  mutate(`ASV share` = asvs / sum(asvs), `Read share` = reads / sum(reads)) |>
  ungroup()
iso_order <- f1_dat |> filter(region == "sterile only") |> arrange(`ASV share`) |> pull(isolate)
f1_dat <- f1_dat |>
  pivot_longer(c(`ASV share`, `Read share`), names_to = "weight", values_to = "share") |>
  mutate(isolate = factor(isolate, levels = union(iso_order, unique(isolate))),
         region = factor(region, levels = c("sterile only", "both", "unsterile only")))
f1 <- ggplot(f1_dat, aes(x = share, y = isolate, fill = region)) +
  geom_col(width = 0.85) +
  facet_wrap(~weight) +
  scale_fill_manual(values = region_cols, name = NULL) +
  scale_x_continuous(expand = c(0, 0), labels = scales::percent) +
  labs(x = "Share of the isolate's whole-spore union", y = NULL) +
  theme_pub() +
  theme(legend.position = "top", axis.text.y = element_text(size = 8, face = "plain"))
ggsave(file.path(out_dir, "A_union_partition_by_isolate.png"), f1, width = 10, height = 8, dpi = 300)

# Fig 2: nesting vs threshold (C1, isolate level) and same vs cross treatment detection (C2)
f2a_dat <- c1 |>
  select(isolate, threshold, `Sterile ASVs found in unsterile` = st_in_un_asv,
         `Sterile reads from ASVs found in unsterile` = st_in_un_reads) |>
  pivot_longer(-c(isolate, threshold)) |>
  mutate(threshold = factor(threshold, labels = c("any", "0.01%", "0.1%", "1%")))
f2a <- ggplot(f2a_dat, aes(x = threshold, y = value, fill = name)) +
  geom_boxplot(outlier.size = 0.8) +
  scale_fill_manual(values = pal$pal.earthtones[c(3, 1)], name = NULL) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(x = "Minimum relative abundance in sterilized pools", y = "Nested in unsterilized pools",
       title = "Isolate level, all pools") +
  theme_pub() + theme(legend.position = "bottom", legend.direction = "vertical")

f2b_dat <- c2 |>
  mutate(comparison = case_when(type == "sterile-sterile" ~ "sterile in sterile",
                                type == "unsterile-unsterile" ~ "unsterile in unsterile",
                                query_treatment == "sterile" ~ "sterile in unsterile",
                                TRUE ~ "unsterile in sterile"),
         threshold = factor(threshold, labels = c("any", "0.01%", "0.1%", "1%")))
f2b <- ggplot(f2b_dat, aes(x = threshold, y = asv_detected, fill = comparison)) +
  geom_boxplot(outlier.size = 0.6) +
  scale_fill_manual(values = pal$pal.earthtones[c(3, 4, 1, 2)], name = NULL) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(x = "Minimum relative abundance in query pool", y = "Query ASVs detected in the other pool",
       title = "Pool pairs, depth-matched") +
  theme_pub() + theme(legend.position = "bottom", legend.direction = "vertical")
ggsave(file.path(out_dir, "C_nesting_diagnostics.png"), f2a + f2b, width = 13, height = 6.5, dpi = 300)

# Fig 3: pooled sterile / unsterile / soil diagram (isolate x ASV pairs), drawn by hand
# because no Venn package is installed; circles are schematic, not area-proportional.
lab <- a_regions |> mutate(txt = paste0(scales::comma(pairs), "\n", scales::percent(share_reads, 0.1), " reads"))
get_txt <- function(s) { x <- lab$txt[lab$set == s]; if (length(x)) x else "0" }
circ <- function(x0, y0, r = 1.5, n = 200) data.frame(x = x0 + r * cos(seq(0, 2 * pi, length = n)),
                                                     y = y0 + r * sin(seq(0, 2 * pi, length = n)))
circles <- bind_rows(circ(-0.9, 0.6) |> mutate(set = "Sterilized pools"),
                     circ(0.9, 0.6) |> mutate(set = "Unsterilized pools"),
                     circ(0, -0.9) |> mutate(set = "Matched soil"))
txt <- data.frame(
  x = c(-1.6, 1.6, 0, 0, -0.9, 0.9, 0),
  y = c(1.1, 1.1, 1.3, -1.7, -0.5, -0.5, 0.05),
  label = c(get_txt("S"), get_txt("U"), get_txt("SU"), "soil-only ASVs\nnot counted",
            get_txt("S+soil"), get_txt("U+soil"), get_txt("SU+soil")))
f3 <- ggplot() +
  geom_polygon(data = circles, aes(x, y, fill = set), alpha = 0.35, colour = "grey20") +
  geom_text(data = txt, aes(x, y, label = label), size = 3.6, fontface = "bold") +
  scale_fill_manual(values = pal$pal.earthtones[c(4, 3, 2)], name = NULL) +
  coord_equal() +
  labs(caption = "Counts are isolate x ASV pairs pooled over isolates with a usable soil library;\npercentages are shares of spore reads. Union option A: whole = all spore regions, endo = sterilized circle, epi = unsterilized only.") +
  theme_void() + theme(legend.position = "top", plot.caption = element_text(hjust = 0))
ggsave(file.path(out_dir, "A_sterile_unsterile_soil_diagram.png"), f3, width = 8, height = 8, dpi = 300)

## console summary ####
print(c1_summary)
print(c2_summary)
print(c2_test)
print(c3_summary)
print(head(c3_genera, 15))
print(a_regions)
