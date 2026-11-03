# GENUS-LEVEL TABLES AND PLOTS FOR CO-AUTHORS (not paper figures) ####
# Decision 2026-11-03 (for Lily). ASVs are aggregated to a genus label. When SILVA assigns no genus,
# or only a placeholder (a code with digits, "possible genus ...", "type ...", "uncultured"), the label
# uses the best available name: the placeholder prefixed with its family, or the lowest assigned rank
# with that rank in brackets (e.g. "Haliangiaceae (family)"). Plots show the top 50 labels by mean
# relative abundance across spore pools.
# Sets: bulk soil, unsterilized pools, sterilized pools, endemic episporic, endemic endosporic.
# Outputs: output/stats/coauthor/15_*.csv, output/figs/coauthor/15_*.png

## packages ####
library(tidyverse)
library(phyloseq)

## functions ####
source("./R/functions.R")
set.seed(666)
dir.create("./output/stats/coauthor", showWarnings = FALSE, recursive = TRUE)
dir.create("./output/figs/coauthor", showWarnings = FALSE, recursive = TRUE)

## data ####
ps <- readRDS("./data/physeq/spore_pools.RDS")
soil <- readRDS("./data/physeq/bulk_soil.RDS")
meta <- pool_metadata(ps)
otu <- otu_matrix(ps)
mats <- list(
  soil = otu_matrix(soil),
  unsterilized = otu[meta$treatment == "unsterile", ],
  sterilized = otu[meta$treatment == "sterile", ],
  episporic = otu_matrix(readRDS("./data/physeq/compartments/episporic.RDS")),
  endosporic = otu_matrix(readRDS("./data/physeq/compartments/endosporic.RDS"))
)
set_levels <- names(mats)
soil_isolate <- setNames(as.character(soil@sam_data$isolate), sample_names(soil))
tax <- bind_rows(as.data.frame(as(tax_table(ps), "matrix")) %>% rownames_to_column("asv"),
                 as.data.frame(as(tax_table(soil), "matrix")) %>% rownames_to_column("asv")) %>%
  distinct(asv, .keep_all = TRUE)

# GENUS LABELS ####
ranks <- c("Phylum", "Class", "Order", "Family", "Genus")
placeholder <- function(x) !is.na(x) & (grepl("[0-9]", x) | grepl("^(possible|type |uncultured|unidentified|Subgroup)", x, ignore.case = TRUE))
best_label <- function(r) {
  g <- r[["Genus"]]
  if (!is.na(g) && !placeholder(g)) return(g)
  if (!is.na(g)) return(paste(ifelse(is.na(r[["Family"]]), r[["Order"]], r[["Family"]]), g))
  for (i in rev(seq_along(ranks))[-1]) {
    nm <- r[[ranks[i]]]
    if (!is.na(nm)) {
      if (placeholder(nm) && i > 1 && !is.na(r[[ranks[i - 1]]])) nm <- paste(r[[ranks[i - 1]]], nm)
      return(sprintf("%s (%s)", nm, tolower(ranks[i])))
    }
  }
  "Unassigned bacteria"
}
tax$genus_label <- apply(tax[, ranks], 1, function(r) best_label(as.list(r)))
label_tax <- tax %>% group_by(genus_label) %>%
  summarise(Phylum = first(Phylum), Class = first(Class), Order = first(Order), Family = first(Family),
            genus_assigned = any(!is.na(Genus) & !placeholder(Genus)), n_asvs = n(), .groups = "drop")

# LONG TABLE: SAMPLE x GENUS ####
to_genus <- function(M, set) {
  lab <- tax$genus_label[match(colnames(M), tax$asv)]
  G <- t(rowsum(t(M), lab))   # samples x genus labels
  ra <- G / rowSums(G)
  n_asv <- t(rowsum(t((M > 0) * 1), lab))
  tibble(set = set, sample_id = rep(rownames(G), ncol(G)), genus_label = rep(colnames(G), each = nrow(G)),
         reads = as.vector(G), rel_abund = as.vector(ra), n_asvs_detected = as.vector(n_asv)) %>%
    filter(reads > 0)
}
long <- map_dfr(set_levels, function(k) to_genus(mats[[k]], k)) %>%
  mutate(isolate = ifelse(set == "soil", soil_isolate[sample_id], meta$isolate[match(sample_id, meta$sample_id)])) %>%
  left_join(meta %>% distinct(isolate, g_spp, amf_family = family), by = "isolate") %>%
  left_join(label_tax, by = "genus_label") %>%
  relocate(set, sample_id, isolate, g_spp, amf_family, genus_label, Phylum, Class, Order, Family)
write_csv(long, "./output/stats/coauthor/15_genus_by_sample.csv")

# ISOLATE x SET MEANS (zeros included) ####
n_samples <- long %>% distinct(set, isolate, sample_id) %>% count(set, isolate, name = "n_samples")
by_isolate <- long %>%
  group_by(set, isolate, g_spp, amf_family, genus_label) %>%
  summarise(sum_ra = sum(rel_abund), samples_present = n(), .groups = "drop") %>%
  left_join(n_samples, by = c("set", "isolate")) %>%
  mutate(mean_rel_abund = sum_ra / n_samples) %>% select(-sum_ra) %>%
  left_join(label_tax, by = "genus_label")
write_csv(by_isolate, "./output/stats/coauthor/15_genus_by_isolate_and_set.csv")

by_set <- long %>% group_by(set, genus_label) %>% summarise(sum_ra = sum(rel_abund), samples_present = n(), .groups = "drop") %>%
  left_join(long %>% distinct(set, sample_id) %>% count(set, name = "n_samples"), by = "set") %>%
  mutate(mean_rel_abund = sum_ra / n_samples, prevalence = samples_present / n_samples) %>% select(-sum_ra) %>%
  left_join(label_tax, by = "genus_label")

# TOP 50 (mean relative abundance across all spore pools) ####
top50 <- long %>% filter(set %in% c("unsterilized", "sterilized")) %>%
  group_by(genus_label) %>% summarise(sum_ra = sum(rel_abund), .groups = "drop") %>%
  mutate(mean_ra_spore_pools = sum_ra / sum(meta$treatment %in% c("sterile", "unsterile"))) %>%
  arrange(desc(mean_ra_spore_pools)) %>% slice_head(n = 50) %>% select(-sum_ra) %>%
  left_join(label_tax, by = "genus_label") %>% mutate(rank = row_number())
write_csv(top50, "./output/stats/coauthor/15_top50_genera.csv")
write_csv(by_set %>% filter(genus_label %in% top50$genus_label), "./output/stats/coauthor/15_top50_by_set.csv")
write_csv(label_tax, "./output/stats/coauthor/15_genus_label_taxonomy.csv")

# PLOTS ####
genus_order <- top50 %>% arrange(Phylum, desc(mean_ra_spore_pools)) %>% pull(genus_label)
iso_order <- meta %>% distinct(isolate, g_spp, family) %>% arrange(family, g_spp, isolate) %>%
  mutate(lab = paste0(str_replace(g_spp, "_", ". "), " ", isolate))
set_labels <- c(soil = "Bulk soil", unsterilized = "Unsterilized pools", sterilized = "Sterilized pools",
                episporic = "Endemic episporic", endosporic = "Endemic endosporic")

## heatmap: top 50 genera x isolates, one panel per set ####
hm <- by_isolate %>% filter(genus_label %in% genus_order) %>%
  select(set, isolate, genus_label, mean_rel_abund) %>%
  complete(set = set_levels, isolate = iso_order$isolate, genus_label = genus_order, fill = list(mean_rel_abund = 0)) %>%
  mutate(set = factor(set_labels[set], levels = set_labels),
         genus_label = factor(genus_label, levels = rev(genus_order)),
         isolate = factor(iso_order$lab[match(isolate, iso_order$isolate)], levels = iso_order$lab),
         log10_ra = ifelse(mean_rel_abund > 0, log10(mean_rel_abund), NA))
p_hm <- ggplot(hm, aes(x = isolate, y = genus_label, fill = log10_ra)) +
  geom_tile(color = "white", linewidth = 0.2) +
  facet_wrap(~ set, nrow = 1) +
  scale_fill_gradientn(colours = c("#f3eee4", "#c8a96e", "#8c4b1f", "#3b1f0e"), na.value = "grey95",
                       name = "log10 mean\nrelative abundance") +
  labs(x = NULL, y = NULL, title = "Top 50 bacterial genera (by mean relative abundance in spore pools)",
       caption = "Grey = not detected (bulk soil: VA103A-24 and NC302C-12 have no soil profile). Labels in brackets give the lowest assigned rank when no genus was assigned.") +
  theme_pub(base_size = 9) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6, face = "italic"),
        axis.text.y = element_text(size = 7, face = "plain"), strip.text = element_text(face = "bold"))
ggsave("./output/figs/coauthor/15_top50_genera_heatmap_by_isolate.png", p_hm, width = 26, height = 11, dpi = 200)

## dot plot: top 50 genera x set ####
dp <- by_set %>% filter(genus_label %in% genus_order) %>%
  mutate(set = factor(set_labels[set], levels = set_labels), genus_label = factor(genus_label, levels = rev(genus_order)))
p_dot <- ggplot(dp, aes(x = set, y = genus_label, size = 100 * mean_rel_abund, color = prevalence)) +
  geom_point() +
  scale_size_area(max_size = 9, name = "Mean relative\nabundance (%)") +
  scale_color_gradient(low = "#c8a96e", high = "#3b1f0e", name = "Prevalence\n(share of samples)", limits = c(0, 1)) +
  labs(x = NULL, y = NULL, title = "Top 50 bacterial genera by sample set") +
  theme_pub(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), axis.text.y = element_text(size = 8, face = "plain"))
ggsave("./output/figs/coauthor/15_top50_genera_by_set.png", p_dot, width = 9, height = 13, dpi = 200)

cat("labels:", nrow(label_tax), "| top-50 share of spore-pool reads:",
    round(sum(top50$mean_ra_spore_pools), 3), "| top 50 with an assigned genus:", sum(top50$genus_assigned), "\n")
print(top50 %>% select(rank, genus_label, Phylum, mean_ra_spore_pools) %>% mutate(mean_ra_spore_pools = round(mean_ra_spore_pools, 4)), n = 50)
