suppressMessages({library(phyloseq); library(dplyr); library(vegan)})
ps <- readRDS("data/physeq_objects/clean_physeq_object.RDS")
invam <- readRDS("data/physeq_objects/clean_invam_bulk_soil_physeq_object.RDS")
neon <- readRDS("data/physeq_objects/clean_neon_soil_physeq_object.RDS")
endo <- readRDS("data/physeq_objects/endo_microbiome_ps.RDS")
ecto <- readRDS("data/physeq_objects/ecto_microbiome_ps.RDS")
full <- readRDS("data/physeq_objects/endo_ecto_microbiomes_ps.RDS")
cat("clean ps:", nsamples(ps), "samples,", ntaxa(ps), "ASVs\n")
print(table(ps@sam_data$treatment))
m <- data.frame(ps@sam_data)
cat("isolates:", length(unique(m$isolate)), " species:", length(unique(m$g_spp)), " genera:", length(unique(m$genus)), "\n")
cat("invam soil samples:", nsamples(invam), " isolates w/ soil:", length(intersect(unique(invam@sam_data$isolate), unique(m$isolate))), "\n")
cat("NEON samples:", nsamples(neon), "\n")
cat("endo:", nsamples(endo), "samples", ntaxa(endo), "ASVs; ecto:", nsamples(ecto), "samples", ntaxa(ecto), "ASVs; full:", nsamples(full), "\n")
cat("reps per isolate x compartment:\n"); print(table(table(paste(full@sam_data$isolate, full@sam_data$location))))
cat("ASV overlap endo/ecto (across isolates):", length(intersect(taxa_names(endo), taxa_names(ecto))), "\n")
cat("read depth summary clean spores:\n"); print(summary(sample_sums(ps)))
# trait variation within species?
tr <- m %>% distinct(g_spp, isolate, trait_orn_height_mean, trait_vol_mean)
cat("distinct trait rows:", nrow(tr), " distinct orn values:", length(unique(tr$trait_orn_height_mean)), "\n")
# envfit bug demo
x <- microbiome::transform(ecto, "pa")
ord <- ordinate(x, "PCoA", distance = phyloseq::distance(x, "jaccard", binary = TRUE))
cat("ord$values dims:", dim(ord$values), " colnames:", colnames(ord$values), "\n")
# correct envfit, sample level (still pseudoreplicated) for comparison
env <- data.frame(x@sam_data)[rownames(ord$vectors), grep("^trait_", names(x@sam_data))]
set.seed(1); print(envfit(ord$vectors[,1:2], env, permutations = 999))
# Glomeribacter / Moeniiplasma
for (g in c("Candidatus Glomeribacter","Mycoplasma","Candidatus Moeniiplasma")) {
  hits <- which(ps@tax_table[,"Genus"] %in% g)
  cat("\n==", g, ":", length(hits), "ASVs in clean ps\n")
  if (length(hits)) {
    sub <- prune_taxa(taxa_names(ps)[hits], ps); sub <- prune_samples(sample_sums(sub) > 0, sub)
    d <- data.frame(sample_data(sub)) %>% mutate(reads = sample_sums(sub)) %>% select(g_spp, isolate, treatment, reads)
    print(d %>% group_by(g_spp, isolate, treatment) %>% summarise(n_reps = n(), reads = sum(reads), .groups="drop"))
  }
}
cat("\nGenus names containing 'Glomer|Moenii|plasma':\n"); print(unique(grep("Glomer|Moenii|plasma", ps@tax_table[,"Genus"], value=TRUE)))
