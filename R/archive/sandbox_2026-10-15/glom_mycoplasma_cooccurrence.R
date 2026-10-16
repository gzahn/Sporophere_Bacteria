# Co-occurrence of Ca. Glomeribacter (CaGg) with Mycoplasmatales (candidate Ca. Moeniiplasma, CaMg)
# across spore pools (>= 1000 reads) and NEON soils. Tests the Lastovetsky et al. 2018/2024 observation
# that CaGg occurs only in CaMg-positive spores. Run from repo root.
suppressMessages({library(phyloseq); library(dplyr)})
raw <- readRDS("data/physeq_objects/16S_V3V4_physeq_object_species.RDS")
O <- as(otu_table(raw), "matrix"); if (taxa_are_rows(raw)) O <- t(O)
tt <- as.data.frame(as(tax_table(raw), "matrix"))
glom <- rownames(tt)[tt$Genus %in% "Candidatus Glomeribacter"]; myco <- rownames(tt)[tt$Order %in% "Mycoplasmatales"]
m <- data.frame(sample_data(raw)); m$total <- rowSums(O[m$sample_id, ])
m$glom <- rowSums(O[m$sample_id, glom, drop = FALSE]); m$myco <- rowSums(O[m$sample_id, myco, drop = FALSE])
m <- m %>% filter(treatment %in% c("sterile", "unsterile", "NEON"), total >= 1000)
print(m %>% filter(glom > 0) %>% transmute(sample_id, g_spp, treatment, total, glom_pct = round(100 * glom / total, 2), myco_pct = round(100 * myco / total, 2)), row.names = FALSE)
sp <- m %>% filter(treatment %in% c("sterile", "unsterile"))
tab <- table(Glomeribacter = sp$glom > 0, Mycoplasmatales = sp$myco > 0); print(tab); print(fisher.test(tab))
