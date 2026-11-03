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

# SPORE VS SOIL ENRICHMENT (co-author resource; decision 2026-11-03) ####
# Which bacterial genera are enriched on spores relative to the bulk substrate the spores grew in?
# Relative abundances per sample at the genus-label level, using spore pools (both treatments) and
# soils with >= 1,000 reads. eps = 1e-4 (0.01%) is added before log2 ratios so taxa absent from one
# side get a finite, conservative ratio.
#  - General: paired by isolate (isolates with a usable soil). For each isolate, log2((mean spore-pool
#    RA + eps) / (soil RA + eps)); across isolates, Hodges-Lehmann estimate with 95% CI and Wilcoxon
#    signed-rank P, BH-adjusted over the genera tested (detected in spores or soil of >= 3 isolates).
#    "spore-enriched" = FDR < 0.05 and CI above 0; "soil-enriched" = FDR < 0.05 and CI below 0.
#    The paired test loses power for taxa carried by only some isolates (zeros tie), so a separate
#    descriptive flag marks "spore-only" genera: detected on spores of >= 3 isolates and in no soil
#    (e.g. Effusibacillus, Ca. Glomeribacter); they are listed in 15_spore_only_genera.csv.
#  - Contamination check: genera detected in the 4 sequencing negative controls (unfiltered object) are
#    flagged with the number of controls and their share of control reads. Several spore-enriched
#    genera are classic reagent/skin taxa; the flag lets readers weigh them.
#  - By AMF species and AMF genus: descriptive only (one to four soils per group): mean RA on spores and
#    in the group's soils, log2 ratio of the means, prevalence in spore pools and soils.
# Not differential-abundance modelling (corncob was removed from the paper, 2026-10-20).
min_depth <- 1000
eps <- 1e-4
lab_all <- sort(unique(tax$genus_label))
genus_ra <- function(M) {
  M <- M[rowSums(M) >= min_depth, , drop = FALSE]
  G <- t(rowsum(t(M), tax$genus_label[match(colnames(M), tax$asv)]))
  out <- matrix(0, nrow(G), length(lab_all), dimnames = list(rownames(G), lab_all))
  out[, colnames(G)] <- G
  out / rowSums(out)
}
R_sp <- genus_ra(otu)
R_so <- genus_ra(mats$soil)
sp_meta <- meta[match(rownames(R_sp), meta$sample_id), ]
so_iso <- unname(soil_isolate[rownames(R_so)]); rownames(R_so) <- so_iso
iso_n <- table(sp_meta$isolate)
sp_iso <- rowsum(R_sp, sp_meta$isolate); sp_iso <- sp_iso / as.numeric(iso_n[rownames(sp_iso)])
paired_iso <- intersect(rownames(sp_iso), so_iso)
lr <- log2((sp_iso[paired_iso, ] + eps) / (R_so[paired_iso, ] + eps))
detected_iso <- colSums(sp_iso[paired_iso, ] > 0 | R_so[paired_iso, ] > 0)
tested <- names(detected_iso)[detected_iso >= 3]

general <- map_dfr(tested, function(g) {
  x <- lr[, g]
  w <- suppressWarnings(wilcox.test(x, mu = 0, conf.int = TRUE, exact = FALSE))
  tibble(genus_label = g, n_isolates = length(x), hl_log2_ratio = unname(w$estimate),
         ci_low = w$conf.int[1], ci_high = w$conf.int[2], P = w$p.value,
         isolates_spore_higher = sum(sp_iso[paired_iso, g] > R_so[paired_iso, g]),
         isolates_detected_spores = sum(sp_iso[, g] > 0), soils_detected = sum(R_so[, g] > 0),
         isolates_soil_higher = sum(sp_iso[paired_iso, g] < R_so[paired_iso, g]))
}) %>%
  mutate(FDR = p.adjust(P, "BH")) %>%
  left_join(tibble(genus_label = colnames(R_sp),
                   mean_ra_spore_pools = colMeans(R_sp),
                   mean_ra_unsterilized = colMeans(R_sp[sp_meta$treatment == "unsterile", ]),
                   mean_ra_sterilized = colMeans(R_sp[sp_meta$treatment == "sterile", ]),
                   mean_ra_soil = colMeans(R_so),
                   prevalence_spore_pools = colMeans(R_sp > 0),
                   prevalence_soils = colMeans(R_so > 0)), by = "genus_label") %>%
  left_join(label_tax, by = "genus_label") %>%
  mutate(category = case_when(FDR < 0.05 & ci_low > 0 ~ "spore-enriched",
                              FDR < 0.05 & ci_high < 0 ~ "soil-enriched",
                              TRUE ~ "not distinguishable"),
         spore_only = soils_detected == 0 & isolates_detected_spores >= 3) %>%
  arrange(desc(hl_log2_ratio)) %>%
  relocate(genus_label, category, hl_log2_ratio, ci_low, ci_high, FDR, P)
## negative controls ####
raw <- readRDS("./data/physeq_objects/16S_V3V4_physeq_object_species.RDS")
meta_csv <- read_csv("./data/metadata/sporosphere_metadata.csv", show_col_types = FALSE) %>% as.data.frame()
row.names(meta_csv) <- meta_csv$sample_id
sample_data(raw) <- sample_data(meta_csv[sample_names(raw), ])
ctl <- otu_matrix(raw)[raw@sam_data$treatment == "negative_ctl", , drop = FALSE]
raw_tax <- as.data.frame(as(tax_table(raw), "matrix"))
ctl_lab <- apply(raw_tax[colnames(ctl), ranks], 1, function(r) best_label(as.list(r)))
ctl_g <- rowsum(t(ctl), ctl_lab)   # genus labels x controls
ctl_summary <- tibble(genus_label = rownames(ctl_g), negative_controls_detected = rowSums(ctl_g > 0),
                      share_of_control_reads = rowSums(ctl_g) / sum(ctl))
general <- general %>% left_join(ctl_summary, by = "genus_label") %>%
  mutate(negative_controls_detected = replace_na(negative_controls_detected, 0L),
         share_of_control_reads = replace_na(share_of_control_reads, 0))
write_csv(general, "./output/stats/coauthor/15_spore_vs_soil_enrichment_general.csv")
write_csv(general %>% filter(spore_only) %>% arrange(desc(isolates_detected_spores), desc(mean_ra_spore_pools)),
          "./output/stats/coauthor/15_spore_only_genera.csv")

## by AMF species and AMF genus (descriptive) ####
by_group <- function(col) {
  groups <- sort(unique(sp_meta[[col]]))
  map_dfr(groups, function(gr) {
    pools <- sp_meta[[col]] == gr
    isos <- unique(sp_meta$isolate[pools])
    soils <- intersect(isos, so_iso)
    sp_mean <- colMeans(R_sp[pools, , drop = FALSE]); sp_prev <- colMeans(R_sp[pools, , drop = FALSE] > 0)
    so_mean <- if (length(soils)) colMeans(R_so[soils, , drop = FALSE]) else rep(NA_real_, length(lab_all))
    so_prev <- if (length(soils)) colMeans(R_so[soils, , drop = FALSE] > 0) else rep(NA_real_, length(lab_all))
    tibble(amf_group = gr, n_isolates = length(isos), n_spore_pools = sum(pools), n_soils = length(soils),
           genus_label = lab_all, mean_ra_spores = sp_mean, mean_ra_soil = so_mean,
           log2_ratio = log2((sp_mean + eps) / (so_mean + eps)),
           prevalence_spore_pools = sp_prev, prevalence_soils = so_prev) %>%
      filter(mean_ra_spores > 0 | (!is.na(mean_ra_soil) & mean_ra_soil > 0))
  }) %>% left_join(label_tax %>% select(genus_label, Phylum, Class, Order, Family), by = "genus_label")
}
by_species <- by_group("g_spp") %>% rename(amf_species = amf_group)
by_amf_genus <- by_group("genus") %>% rename(amf_genus = amf_group)
write_csv(by_species, "./output/stats/coauthor/15_spore_vs_soil_enrichment_by_amf_species.csv")
write_csv(by_amf_genus, "./output/stats/coauthor/15_spore_vs_soil_enrichment_by_amf_genus.csv")

# top lists: per group, the 15 genera with the highest log2 ratio among those averaging >= 0.5% on spores
top_by <- function(d, grp) d %>% filter(mean_ra_spores >= 0.005, !is.na(log2_ratio)) %>%
  group_by(across(all_of(grp))) %>% slice_max(log2_ratio, n = 15, with_ties = FALSE) %>% ungroup()
write_csv(top_by(by_species, "amf_species"), "./output/stats/coauthor/15_top_spore_enriched_by_amf_species.csv")
write_csv(top_by(by_amf_genus, "amf_genus"), "./output/stats/coauthor/15_top_spore_enriched_by_amf_genus.csv")

## plots ####
# general: the 40 genera with the largest absolute effect among those distinguishable (FDR < 0.05)
# and averaging >= 0.1% on spores or in soil
gen_plot <- general %>% filter(category != "not distinguishable" | spore_only, pmax(mean_ra_spore_pools, mean_ra_soil) >= 0.001) %>%
  slice_max(abs(hl_log2_ratio), n = 45, with_ties = FALSE) %>%
  mutate(genus_label = fct_reorder(genus_label, hl_log2_ratio),
         status = case_when(category == "spore-enriched" & spore_only ~ "spore-enriched, never in soil",
                            category == "spore-enriched" ~ "spore-enriched (FDR < 0.05)",
                            spore_only ~ "never in soil (FDR >= 0.05)", TRUE ~ category))
p_enr <- ggplot(gen_plot, aes(x = hl_log2_ratio, y = genus_label, color = Phylum)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey50") +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.3) +
  geom_point(aes(size = 100 * prevalence_spore_pools, shape = status)) +
  scale_size_area(max_size = 5, name = "Detected in\nspore pools (%)") +
  scale_shape_manual(values = c("spore-enriched, never in soil" = 17, "spore-enriched (FDR < 0.05)" = 16,
                                "never in soil (FDR >= 0.05)" = 2, "soil-enriched" = 15), name = NULL) +
  labs(x = "log2(spore / soil relative abundance), Hodges-Lehmann estimate and 95% CI", y = NULL,
       title = "Bacterial genera distinguishing spores from their bulk substrate",
       caption = sprintf("Paired by isolate (%d isolates with soil >= %d reads); FDR < 0.05 or never detected in soil; mean relative abundance >= 0.1%% on spores or in soil.",
                         length(paired_iso), min_depth)) +
  theme_pub(base_size = 10) +
  theme(axis.text.y = element_text(size = 8, face = "plain"))
ggsave("./output/figs/coauthor/15_spore_vs_soil_enrichment_general.png", p_enr, width = 11, height = 10, dpi = 200)

# by AMF species: log2 ratios for the 40 most spore-enriched genera overall
top_enriched <- general %>% filter(category == "spore-enriched") %>% slice_max(hl_log2_ratio, n = 40, with_ties = FALSE) %>% pull(genus_label)
sp_order <- meta %>% distinct(g_spp, family) %>% arrange(family, g_spp)
hm2 <- by_species %>% filter(genus_label %in% top_enriched, n_soils > 0) %>%
  mutate(genus_label = factor(genus_label, levels = rev(top_enriched)),
         amf_species = factor(str_replace(amf_species, "_", ". "), levels = str_replace(sp_order$g_spp, "_", ". ")),
         log2_ratio = ifelse(mean_ra_spores == 0, NA, log2_ratio))
p_hm2 <- ggplot(hm2, aes(x = amf_species, y = genus_label, fill = log2_ratio)) +
  geom_tile(color = "white", linewidth = 0.2) +
  scale_fill_gradient2(low = pal$pal.earthtones[1], mid = "white", high = pal$pal.earthtones[3], midpoint = 0,
                       na.value = "grey90", name = "log2(spore / soil)") +
  labs(x = NULL, y = NULL, title = "Spore-enriched genera by AMF species",
       caption = "Grey = not detected on that species' spores. Species without a usable soil profile omitted.") +
  theme_pub(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"), axis.text.y = element_text(size = 8, face = "plain"))
ggsave("./output/figs/coauthor/15_spore_enriched_by_amf_species_heatmap.png", p_hm2, width = 11, height = 10, dpi = 200)

cat("spore-only genera:", sum(general$spore_only), "| negative-control reads:", paste(rowSums(ctl), collapse = ", "), "\n")
print(general %>% filter(category == "spore-enriched" | spore_only, negative_controls_detected > 0) %>%
        transmute(genus_label, category, spore_only, controls = negative_controls_detected,
                  ctl_share = round(share_of_control_reads, 4), spore_pct = round(100 * mean_ra_spore_pools, 3)) %>%
        arrange(desc(ctl_share)), n = 30, width = Inf)
cat("isolates paired:", length(paired_iso), "| genera tested:", length(tested), "|",
    paste(names(table(general$category)), table(general$category), collapse = "; "), "\n")
print(general %>% filter(category == "spore-enriched") %>%
        transmute(genus_label, log2 = sprintf("%.1f [%.1f, %.1f]", hl_log2_ratio, ci_low, ci_high), FDR = signif(FDR, 2),
                  spore_ra = round(100 * mean_ra_spore_pools, 2), soil_ra = round(100 * mean_ra_soil, 3),
                  prev_spore = round(prevalence_spore_pools, 2), prev_soil = round(prevalence_soils, 2)), n = 40, width = Inf)
