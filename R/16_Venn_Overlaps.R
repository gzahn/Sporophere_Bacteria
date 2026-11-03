# VENN DIAGRAMS: OVERLAP OF STERILIZED POOLS, UNSTERILIZED POOLS AND MATCHED SOIL (co-authors) ####
# Decision 2026-11-03. For each isolate, three ASV sets with the locked detection rules:
#   Unsterilized = detected (>= 1 read) in any of the isolate's unsterilized pools
#   Sterilized   = detected (>= 1 read) in any of its sterilized pools
#   Soil         = > 1 read in its matched bulk soil (empty for VA103A-24 and NC302C-12)
# Region counts are ASVs; read shares are the spore-pool reads (soil reads for the soil-only region)
# falling in each region. In these terms, before the 100-read filter, the endemic endosporic
# community = Sterilized minus Soil, and the endemic episporic community = Unsterilized only.
# Overall diagrams: (a) summed over isolates (isolate x ASV occurrences) and (b) the global union
# (an ASV counted once if detected in any pool or soil of that type).
# Drawn with ggplot2 (no Venn package needed). Outputs: output/stats/coauthor/16_*.csv,
# output/figs/coauthor/16_*.png

## packages ####
library(tidyverse)
library(phyloseq)

## functions ####
source("./R/functions.R")
dir.create("./output/stats/coauthor", showWarnings = FALSE, recursive = TRUE)
dir.create("./output/figs/coauthor", showWarnings = FALSE, recursive = TRUE)

## data ####
ps <- readRDS("./data/physeq/spore_pools.RDS")
soil <- readRDS("./data/physeq/bulk_soil.RDS")
meta <- pool_metadata(ps)
otu <- otu_matrix(ps)
soil_otu <- otu_matrix(soil)
soil_iso <- as.character(soil@sam_data$isolate)
soil_taxa <- soil_taxa_by_isolate(soil, meta$isolate)

region_names <- c("U", "S", "Soil", "U&S", "U&Soil", "S&Soil", "U&S&Soil")
region_of <- function(u, s, so) {
  r <- rep(NA_character_, length(u))
  r[u & !s & !so] <- "U"; r[!u & s & !so] <- "S"; r[!u & !s & so] <- "Soil"
  r[u & s & !so] <- "U&S"; r[u & !s & so] <- "U&Soil"; r[!u & s & so] <- "S&Soil"; r[u & s & so] <- "U&S&Soil"
  r
}
taxa <- union(colnames(otu), colnames(soil_otu))
spore_reads_all <- setNames(rep(0, length(taxa)), taxa)

# PER ISOLATE ####
per_isolate <- map_dfr(sort(unique(meta$isolate)), function(i) {
  r <- which(meta$isolate == i)
  u_reads <- spore_reads_all; s_reads <- spore_reads_all
  u_reads[colnames(otu)] <- colSums(otu[r[meta$treatment[r] == "unsterile"], , drop = FALSE])
  s_reads[colnames(otu)] <- colSums(otu[r[meta$treatment[r] == "sterile"], , drop = FALSE])
  so_reads <- spore_reads_all
  if (i %in% soil_iso) so_reads[colnames(soil_otu)] <- soil_otu[which(soil_iso == i), ]
  u <- u_reads > 0; s <- s_reads > 0; so <- names(u) %in% soil_taxa[[i]]
  reg <- region_of(u, s, so)
  tibble(isolate = i, region = reg, spore_reads = u_reads + s_reads, soil_reads = so_reads) %>%
    filter(!is.na(region)) %>%
    group_by(isolate, region) %>%
    summarise(asvs = n(), spore_reads = sum(spore_reads), soil_reads = sum(soil_reads), .groups = "drop") %>%
    complete(isolate, region = region_names, fill = list(asvs = 0, spore_reads = 0, soil_reads = 0))
}) %>%
  group_by(isolate) %>%
  mutate(asv_share = asvs / sum(asvs),
         read_share = ifelse(region == "Soil", NA, spore_reads / sum(spore_reads)),
         has_soil = isolate %in% soil_iso) %>%
  ungroup() %>%
  left_join(meta %>% distinct(isolate, g_spp, family), by = "isolate")
write_csv(per_isolate, "./output/stats/coauthor/16_venn_regions_by_isolate.csv")

# OVERALL ####
summed <- per_isolate %>% filter(has_soil) %>% group_by(region) %>%
  summarise(asvs = sum(asvs), spore_reads = sum(spore_reads), .groups = "drop") %>%
  mutate(asv_share = asvs / sum(asvs), read_share = ifelse(region == "Soil", NA, spore_reads / sum(spore_reads[region != "Soil"])),
         basis = "summed over the 26 isolates with soil (isolate x ASV occurrences)")
u_g <- spore_reads_all; s_g <- spore_reads_all
u_g[colnames(otu)] <- colSums(otu[meta$treatment == "unsterile", ]); s_g[colnames(otu)] <- colSums(otu[meta$treatment == "sterile", ])
so_g <- names(u_g) %in% colnames(soil_otu)[colSums(soil_otu > 1) > 0]
global <- tibble(region = region_of(u_g > 0, s_g > 0, so_g), spore_reads = u_g + s_g) %>%
  filter(!is.na(region)) %>% group_by(region) %>% summarise(asvs = n(), spore_reads = sum(spore_reads), .groups = "drop") %>%
  complete(region = region_names, fill = list(asvs = 0, spore_reads = 0)) %>%
  mutate(asv_share = asvs / sum(asvs), read_share = ifelse(region == "Soil", NA, spore_reads / sum(spore_reads[region != "Soil"])),
         basis = "global union (ASV counted once; soil = > 1 read in any bulk soil)")
overall <- bind_rows(summed, global)
write_csv(overall, "./output/stats/coauthor/16_venn_regions_overall.csv")

# DRAWING ####
circle <- function(x0, y0, r = 1, n = 200) tibble(x = x0 + r * cos(seq(0, 2 * pi, length.out = n)), y = y0 + r * sin(seq(0, 2 * pi, length.out = n)))
centres <- tibble(set = c("Unsterilized", "Sterilized", "Soil"), x0 = c(0, -0.6, 0.6), y0 = c(0.55, -0.45, -0.45))
circles <- centres %>% rowwise() %>% mutate(pts = list(circle(x0, y0))) %>% unnest(pts)
label_xy <- tibble(region = region_names,
                   x = c(0, -1.15, 1.15, -0.62, 0.62, 0, 0),
                   y = c(1.15, -0.85, -0.85, 0.2, 0.2, -0.95, -0.12))
set_cols <- c(Unsterilized = pal$pal.earthtones[2], Sterilized = pal$pal.earthtones[1], Soil = pal$pal.earthtones[4])
venn_layers <- function(lab) list(
  geom_polygon(data = circles, aes(x, y, group = set, fill = set), alpha = 0.25, color = "grey30", linewidth = 0.4, inherit.aes = FALSE),
  geom_text(data = lab, aes(x, y, label = label), size = 3, lineheight = 0.9, inherit.aes = FALSE),
  scale_fill_manual(values = set_cols, name = NULL),
  coord_equal(), theme_void(base_size = 11),
  theme(legend.position = "bottom", strip.text = element_text(face = "bold.italic", size = 8))
)
fmt <- function(d) d %>% left_join(label_xy, by = "region") %>%
  mutate(label = ifelse(is.na(read_share), sprintf("%d\n(%.0f%%)", as.integer(asvs), 100 * asv_share),
                        sprintf("%d\n%.0f%% ASVs\n%.0f%% reads", as.integer(asvs), 100 * asv_share, 100 * read_share)))

## overall (two panels) ####
ov <- fmt(overall) %>% mutate(panel = ifelse(grepl("^summed", basis), "Summed over isolates", "Global union"))
p_ov <- ggplot() + venn_layers(ov) + facet_wrap(~ panel) +
  labs(title = "Bacterial ASVs in unsterilized pools, sterilized pools and bulk soil",
       caption = "Counts = ASVs; read shares are of spore-pool reads. Unsterilized-only = endemic episporic; Sterilized not in soil = endemic endosporic (before the 100-read filter).")
ggsave("./output/figs/coauthor/16_venn_overall.png", p_ov, width = 12, height = 6.5, dpi = 250, bg = "white")

## per isolate (facets) ####
pi_lab <- fmt(per_isolate) %>%
  mutate(strip = paste0(str_replace(g_spp, "_", ". "), " ", isolate, ifelse(has_soil, "", " (no soil profile)"))) %>%
  arrange(family, g_spp, isolate) %>% mutate(strip = factor(strip, levels = unique(strip)))
p_iso <- ggplot() + venn_layers(pi_lab %>% mutate(label = sprintf("%d", as.integer(asvs)))) +
  facet_wrap(~ strip, ncol = 7) +
  labs(title = "ASV overlap by AMF isolate (counts of ASVs)",
       caption = "Isolates ordered by AMF family. Soil = > 1 read in the isolate's matched bulk soil.")
ggsave("./output/figs/coauthor/16_venn_by_isolate.png", p_iso, width = 18, height = 12, dpi = 200, bg = "white")

print(overall %>% mutate(across(c(asv_share, read_share), ~ round(.x, 3))), width = Inf)
