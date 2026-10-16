suppressMessages({library(phyloseq); library(dplyr); library(vegan)})
ps <- readRDS("data/physeq_objects/clean_physeq_object.RDS")
raw <- readRDS("data/physeq_objects/16S_V3V4_physeq_object_species.RDS")
endo <- readRDS("data/physeq_objects/endo_microbiome_ps.RDS")
ecto <- readRDS("data/physeq_objects/ecto_microbiome_ps.RDS")
m <- data.frame(ps@sam_data)
cat("== Traits by species\n")
print(m %>% distinct(g_spp, family, isolate, trait_orn_height_mean, trait_vol_mean, trait_shape_median, trait_investment_mean) %>% group_by(family, g_spp) %>% summarise(n_iso=n(), orn=paste(unique(round(trait_orn_height_mean,2)),collapse="/"), vol=paste(signif(unique(trait_vol_mean),2),collapse="/"), .groups="drop") %>% arrange(family), n=30)
# correct envfit endo, sample level
x <- microbiome::transform(endo, "pa")
ord <- ordinate(x, "PCoA", distance = phyloseq::distance(x, "jaccard", binary = TRUE))
env <- data.frame(x@sam_data)[rownames(ord$vectors), grep("^trait_", names(x@sam_data))]
set.seed(1); cat("\n== endo envfit (correct scores, sample-level)\n"); print(envfit(ord$vectors[,1:2], env, permutations = 999))
# isolate-level PERMANOVA (Jaccard on pooled presence), ornamentation + genus alternatives
iso_test <- function(p, lab){
  pa <- microbiome::transform(p, "pa"); mat <- as(otu_table(pa), "matrix"); if (taxa_are_rows(pa)) mat <- t(mat)
  iso <- as.character(pa@sam_data$isolate)
  agg <- (rowsum(mat, iso) > 0) * 1
  md <- data.frame(pa@sam_data) %>% mutate(isolate=as.character(isolate)) %>% distinct(isolate, .keep_all=TRUE)
  md <- md[match(rownames(agg), md$isolate),]
  d <- vegdist(agg, "jaccard", binary=TRUE)
  cat("\n==", lab, "isolate-level (n =", nrow(agg), ")\n")
  set.seed(1); print(adonis2(d ~ trait_orn_height_mean + trait_vol_mean + trait_shape_median + trait_investment_mean, data=md, by="margin", permutations=9999))
  set.seed(1); print(adonis2(d ~ genus, data=md, permutations=9999))
  set.seed(1); print(adonis2(d ~ trait_orn_height_mean, data=md, permutations=9999))
}
iso_test(ecto, "ECTO/surface-exclusive"); iso_test(endo, "ENDO/below-surface")
cat("\n== Mollicutes/Mycoplasmatales in clean ps\n")
tt <- as.data.frame(as(tax_table(ps),"matrix"))
print(table(tt$Order[tt$Class %in% "Bacilli" & grepl("plasma", tt$Order)], useNA="ifany"))
print(head(unique(tt[grepl("Mycoplasm|Mollicut", paste(tt$Class, tt$Order, tt$Family)), c("Class","Order","Family","Genus")]), 20))
cat("\n== Glomeribacter in raw object incl. negative controls & soil\n")
g <- which(raw@tax_table[,"Genus"] %in% "Candidatus Glomeribacter")
sub <- prune_taxa(taxa_names(raw)[g], raw); sub <- prune_samples(sample_sums(sub) > 0, sub)
otu <- as(otu_table(sub),"matrix"); if (taxa_are_rows(sub)) otu <- t(otu)
d <- data.frame(sample_data(sub))[, c("sample_id","g_spp","isolate","treatment")]
d$total_reads <- sample_sums(prune_samples(sample_names(sub), raw)); d$glom_reads <- rowSums(otu); d$n_asv <- rowSums(otu>0)
print(d[order(d$treatment, d$isolate),], row.names=FALSE)
cat("Species calls:"); print(table(sub@tax_table[,"Species"], useNA="ifany"))
cat("\nGigaspora isolates in study:\n"); print(unique(m$g_spp[m$genus=="Gigaspora"]))
