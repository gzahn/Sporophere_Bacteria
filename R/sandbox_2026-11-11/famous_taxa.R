# "Famous" plant-associated bacteria on AMF spores (2026-11-11 sandbox; Discussion leads for Lily).
# Descriptive profiles of well-known rhizobia, plant-growth promoters / mycorrhiza-helper candidates,
# plant pathogens, nematode parasites and opportunists: where they sit (surface vs interior vs soil),
# which hosts carry them, whether one ASV recurs across isolates, negative-control detection, and the
# R/15 / R/17 genus-level screens. Not differential-abundance modelling (corncob dropped 2026-10-20).
# Reads pipeline objects and tables; writes only to output/sandbox_2026-11-11/.
# Run from the repository root: Rscript R/sandbox_2026-11-11/famous_taxa.R

library(tidyverse)
library(phyloseq)
source("./R/functions.R")
out <- "./output/sandbox_2026-11-11"

groups <- tribble(
  ~Genus, ~role,
  "Bradyrhizobium", "rhizobium (legume nodule symbiont; N fixer)",
  "Rhizobium", "rhizobium (legume nodule symbiont)",
  "Mesorhizobium", "rhizobium (legume nodule symbiont)",
  "Neorhizobium", "rhizobium (legume nodule symbiont)",
  "Phyllobacterium", "rhizobium-related root/leaf associate",
  "Devosia", "rhizobium-related; some nodulating strains",
  "Agrobacterium", "plant pathogen (crown gall) / rhizobium relative",
  "Frankia", "actinorhizal N-fixing symbiont",
  "Azospirillum", "free-living N fixer; plant-growth promoter",
  "Burkholderia-Caballeronia-Paraburkholderia", "beta-rhizobia, plant-growth promoters and pathogens; known AMF hyphosphere associates",
  "Methylobacterium", "phyllosphere / root associate",
  "Pseudomonas", "plant-growth promoter; mycorrhiza-helper candidate; some pathogens",
  "Bacillus", "plant-growth promoter; mycorrhiza-helper candidate",
  "Paenibacillus", "plant-growth promoter; well-documented AMF-associated and mycorrhiza-helper genus",
  "Streptomyces", "mycorrhiza-helper candidate; antibiotic producers; some scab pathogens",
  "Rhodococcus", "mycorrhiza-helper candidate; some plant pathogens (fasciation)",
  "Variovorax", "root associate; plant-growth promoter",
  "Massilia", "rhizosphere / hyphosphere associate",
  "Lysobacter", "antifungal biocontrol genus",
  "Ralstonia", "plant pathogen genus (bacterial wilt); also lab-reagent contaminant",
  "Curtobacterium", "plant pathogen genus (bean wilt) / endophyte",
  "Rathayibacter", "plant pathogen genus (grass gummosis)",
  "Erwinia", "plant pathogen genus (fire blight)",
  "Pantoea", "plant epiphyte / pathogen",
  "Pasteuria", "obligate endoparasite of nematodes",
  "Bdellovibrio", "bacterial predator",
  "Mycobacterium", "environmental / opportunistic",
  "Staphylococcus", "skin-associated; possible handling contaminant",
  "Candidatus Glomeribacter", "AMF endobacterium (reference)"
)

ps <- readRDS("./data/physeq/spore_pools.RDS")
soil <- readRDS("./data/physeq/bulk_soil.RDS")
amf_tree <- readRDS("./data/phylogeny/AMF_study_species_tree.rds")
meta <- pool_metadata(ps, amf_tree)
otu <- otu_matrix(ps); soil_otu <- otu_matrix(soil)
soil_iso <- as.character(soil@sam_data$isolate); rownames(soil_otu) <- soil_iso
tx <- as.data.frame(as(tax_table(ps), "matrix")); tx$asv <- rownames(tx)
ra <- otu / rowSums(otu); soil_ra <- soil_otu / rowSums(soil_otu)
cls <- read_csv("./output/stats/07_compartment_ASV_classification.csv", show_col_types = FALSE)
s15 <- read_csv("./output/stats/coauthor/15_spore_vs_soil_enrichment_general.csv", show_col_types = FALSE)
s17 <- read_csv("./output/stats/coauthor/17_genus_standouts.csv", show_col_types = FALSE)
iso_tr <- meta %>% distinct(isolate, g_spp, family, orn_high, trait_investment_mean)
ster <- meta$treatment == "sterile"; unst <- meta$treatment == "unsterile"

profile <- map_dfr(seq_len(nrow(groups)), function(i) {
  g <- groups$Genus[i]; a <- tx$asv[tx$Genus %in% g]
  if (!length(a)) return(tibble(Genus = g, role = groups$role[i], n_asvs = 0L))
  gra <- rowSums(ra[, intersect(a, colnames(ra)), drop = FALSE])
  pool_hit <- gra > 0
  iso_mean <- tapply(gra, meta$isolate, mean)
  top_iso <- sort(iso_mean, decreasing = TRUE)
  reads_by_iso <- tapply(rowSums(otu[, a, drop = FALSE]), meta$isolate, sum)
  asv_reads <- colSums(otu[, a, drop = FALSE]); asv_iso <- colSums(rowsum((otu[, a, drop = FALSE] > 0) * 1, meta$isolate) > 0)
  sa <- intersect(a, colnames(soil_ra)); sgra <- if (length(sa)) rowSums(soil_ra[, sa, drop = FALSE]) else rep(0, nrow(soil_ra))
  cc <- cls %>% filter(asv %in% a) %>% count(compartment)
  get <- function(k) { v <- cc$n[cc$compartment == k]; if (length(v)) v else 0L }
  fam <- sort(unique(meta$family[pool_hit]))
  e15 <- s15 %>% filter(genus_label == g); e17 <- s17 %>% filter(genus_label == g)
  sp <- tx %>% filter(asv %in% a, !is.na(Species)) %>% count(Species, sort = TRUE)
  tibble(Genus = g, role = groups$role[i], n_asvs = length(a), spore_reads = sum(otu[, a]),
         mean_ra_spore_pools = mean(gra), max_ra_pool = max(gra),
         pools_detected = sum(pool_hit), pools_sterilized = sum(pool_hit & ster), pools_unsterilized = sum(pool_hit & unst),
         mean_ra_sterilized = mean(gra[ster]), mean_ra_unsterilized = mean(gra[unst]),
         isolates_detected = sum(iso_mean > 0), families_detected = paste(fam, collapse = ", "),
         top_isolates = paste0(names(top_iso)[1:3], " (", formatC(100 * top_iso[1:3], format = "f", digits = 2), "%)", collapse = "; "),
         share_reads_top_isolate = max(reads_by_iso) / sum(reads_by_iso),
         top_asv_share_of_reads = max(asv_reads) / sum(asv_reads), top_asv_isolates = unname(asv_iso[which.max(asv_reads)]),
         soils_detected = sum(sgra > 0), mean_ra_soil = mean(sgra),
         occurrences_endosporic = get("endosporic"), occurrences_episporic = get("episporic"), occurrences_soil_removed = get("soil"),
         species_calls = paste0(sp$Species, " (", sp$n, ")", collapse = "; "),
         spore_vs_soil_log2 = if (nrow(e15)) e15$hl_log2_ratio else NA, spore_vs_soil_ci_low = if (nrow(e15)) e15$ci_low else NA,
         spore_vs_soil_ci_high = if (nrow(e15)) e15$ci_high else NA, spore_vs_soil_FDR = if (nrow(e15)) e15$FDR else NA,
         spore_only = if (nrow(e15)) e15$spore_only else NA,
         negative_controls_detected = if (nrow(e15)) e15$negative_controls_detected else NA,
         r17_flags = if (nrow(e17)) e17$flags else "",
         epi_vs_endo_log2 = if (nrow(e17)) e17$epi_vs_endo_effect else NA, epi_vs_endo_P_FDR = if (nrow(e17)) e17$epi_vs_endo_FDR else NA,
         wall_inv_rho_whole = if (nrow(e17)) e17$wall_inv_unsterilized_effect else NA,
         heavy_orn_shift_whole = if (nrow(e17)) e17$heavy_orn_unsterilized_effect else NA)
})
write_csv(profile, file.path(out, "famous_taxa_profile.csv"))

# ASV-level detail for the rhizobia, pathogens and other named taxa of interest
focus <- c("Bradyrhizobium", "Rhizobium", "Mesorhizobium", "Neorhizobium", "Agrobacterium", "Ralstonia", "Curtobacterium",
           "Rathayibacter", "Erwinia", "Pantoea", "Pasteuria", "Frankia", "Azospirillum", "Phyllobacterium")
asv_detail <- tx %>% filter(Genus %in% focus | (Genus %in% c("Streptomyces", "Paenibacillus", "Pseudomonas") & !is.na(Species))) %>%
  rowwise() %>%
  mutate(spore_reads = sum(otu[, asv]), pools = sum(otu[, asv] > 0), pools_sterilized = sum(otu[ster, asv] > 0),
         pools_unsterilized = sum(otu[unst, asv] > 0),
         isolates = paste(sort(unique(meta$isolate[otu[, asv] > 0])), collapse = "; "),
         hosts = paste(sort(unique(meta$g_spp[otu[, asv] > 0])), collapse = "; "),
         soils_detected = if (asv %in% colnames(soil_otu)) sum(soil_otu[, asv] > 1) else 0L,
         compartments = paste(cls %>% filter(asv == .env$asv) %>% count(compartment) %>% mutate(x = paste0(compartment, " ", n)) %>% pull(x), collapse = "; ")) %>%
  ungroup() %>% select(Genus, Species, spore_reads, pools, pools_sterilized, pools_unsterilized, soils_detected, compartments, hosts, isolates, Family, asv) %>%
  arrange(Genus, desc(spore_reads))
write_csv(asv_detail, file.path(out, "famous_taxa_asv_detail.csv"))
message("done")
