suppressMessages({library(phyloseq); library(dplyr); library(vegan)})
endo <- readRDS("data/physeq_objects/endo_microbiome_ps.RDS")
ecto <- readRDS("data/physeq_objects/ecto_microbiome_ps.RDS")
iso_ab <- function(p, lab){
  ra <- transform_sample_counts(p, function(x) x/sum(x)); mat <- as(otu_table(ra),"matrix"); if (taxa_are_rows(ra)) mat <- t(mat)
  iso <- as.character(p@sam_data$isolate); agg <- rowsum(mat, iso)/as.vector(table(iso)[rownames(rowsum(mat, iso))])
  md <- data.frame(p@sam_data) %>% mutate(isolate=as.character(isolate)) %>% distinct(isolate,.keep_all=TRUE); md <- md[match(rownames(agg), md$isolate),]
  for (meth in c("bray","robust.aitchison")) {
    d <- vegdist(agg, meth)
    set.seed(1); a <- adonis2(d ~ trait_orn_height_mean, data=md, permutations=9999)
    set.seed(1); b <- adonis2(d ~ genus, data=md, permutations=9999)
    set.seed(1); c <- adonis2(d ~ genus + trait_orn_height_mean, data=md, by="margin", permutations=9999)
    cat(sprintf("%-8s %-17s orn alone R2=%.3f P=%.3f | genus R2=%.3f P=%.3f | orn|genus R2=%.3f P=%.3f\n", lab, meth, a$R2[1], a$`Pr(>F)`[1], b$R2[1], b$`Pr(>F)`[1], c$R2[2], c$`Pr(>F)`[2]))
  }
}
iso_ab(ecto,"ECTO"); iso_ab(endo,"ENDO")
