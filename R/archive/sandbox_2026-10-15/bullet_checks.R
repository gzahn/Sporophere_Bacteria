suppressMessages({library(phyloseq); library(dplyr); library(vegan); library(permute)})
ssfit <- function(X, G) sum(diag(qr.fitted(qr(X), G)))
B <- 1999
ecto <- readRDS("data/physeq_objects/ecto_microbiome_ps.RDS"); endo <- readRDS("data/physeq_objects/endo_microbiome_ps.RDS")
full <- readRDS("data/physeq_objects/endo_ecto_microbiomes_ps.RDS"); ps <- readRDS("data/physeq_objects/clean_physeq_object.RDS")
dmat <- function(p, meth) {
  if (meth %in% c("jaccard","sorensen")) { x <- microbiome::transform(p, "pa"); m <- as(otu_table(x),"matrix"); if (taxa_are_rows(x)) m <- t(m)
    vegdist(m, ifelse(meth=="jaccard","jaccard","bray"), binary = TRUE) }
  else { x <- transform_sample_counts(p, function(z) z/sum(z)); m <- as(otu_table(x),"matrix"); if (taxa_are_rows(x)) m <- t(m); vegdist(m, "bray") } }
# isolate-block test for an isolate-level term (cols built from isolate table)
iso_block <- function(p, meth, build, lab) {
  md <- data.frame(p@sam_data); md$isolate <- as.character(md$isolate); n <- nrow(md)
  D2 <- as.matrix(dmat(p, meth))^2; C <- diag(n) - 1/n; G <- -0.5*C%*%D2%*%C; SST <- sum(diag(G))
  iso <- md %>% distinct(isolate, .keep_all = TRUE)
  stat <- function(perm) { m <- md["isolate"] %>% left_join(data.frame(isolate = iso$isolate, iso[perm, setdiff(names(iso),"isolate")]), by="isolate")
    Xo <- build(m); X <- cbind(1, Xo); f <- ssfit(X, G); X0 <- matrix(1, n, 1)
    c(F = (f / (ncol(X)-1)) / ((SST - f)/(n - qr(X)$rank)), R2 = f/SST) }
  s0 <- stat(seq_len(nrow(iso))); set.seed(1); nl <- replicate(B, stat(sample(nrow(iso)))[1])
  pf <- adonis2(dmat(p, meth) ~ ., data = data.frame(build(md)), permutations = 999)$`Pr(>F)`[1]
  cat(sprintf("%-34s %-8s R2=%.3f  P_free=%.3f  P_isolate-block=%.3f\n", lab, meth, s0[2], pf, (sum(nl >= s0[1]-1e-12)+1)/(B+1)))
}
cat("== Bullet 8: ornamentation alone, presence-absence\n")
for (p in list(list(ecto,"ECTO"), list(endo,"ENDO"))) for (m in c("sorensen","jaccard"))
  iso_block(p[[1]], m, function(d) cbind(orn = d$trait_orn_height_mean), paste(p[[2]], "orn alone"))
cat("\n== Bullet 7: host genus (isolate-level factor)\n")
for (p in list(list(ecto,"ECTO"), list(endo,"ENDO"))) for (m in c("bray","jaccard"))
  iso_block(p[[1]], m, function(d) model.matrix(~ factor(as.character(d$genus)))[, -1, drop=FALSE], paste(p[[2]], "genus"))
cat("\n== Bullet 3a: compartment, DERIVED objects (disjoint by construction within isolate)\n")
x <- full; md <- data.frame(x@sam_data); md$isolate <- as.character(md$isolate)
pairs_same_iso <- outer(md$isolate, md$isolate, "==") & outer(md$location, md$location, "!=")
dj <- as.matrix(dmat(x, "jaccard")); cat(sprintf("Jaccard between ecto & endo pools of SAME isolate: min=%.3f mean=%.3f (1 = no shared ASVs)\n", min(dj[pairs_same_iso]), mean(dj[pairs_same_iso])))
cat("\n== Bullet 3b: compartment on RAW pools (sterile vs unsterile, before subtraction), perms within isolate\n")
for (m in c("bray","jaccard")) { r <- ps; d <- dmat(r, m); mdr <- data.frame(r@sam_data); mdr$isolate <- as.character(mdr$isolate)
  set.seed(1); a <- adonis2(d ~ isolate + treatment, data = mdr, by = "margin", permutations = how(blocks = mdr$isolate, nperm = 1999))
  bd <- betadisper(d, mdr$treatment); set.seed(1); pt <- permutest(bd, permutations = how(blocks = mdr$isolate, nperm = 1999))
  cat(sprintf("RAW %-7s treatment R2=%.3f P=%.4f | dispersion F=%.2f P=%.4f | mean dist-to-centroid: %s\n", m, a$R2[2], a$`Pr(>F)`[2], pt$tab$F[1], pt$tab$`Pr(>F)`[1],
      paste(sprintf("%s=%.3f", names(tapply(bd$distances, mdr$treatment, mean)), tapply(bd$distances, mdr$treatment, mean)), collapse=" "))) }
cat("\n== Bullet 3c: dispersion on DERIVED objects by location, blocked by isolate\n")
for (m in c("bray","jaccard")) { d <- dmat(full, m); bd <- betadisper(d, md$location); set.seed(1); pt <- permutest(bd, permutations = how(blocks = md$isolate, nperm = 1999))
  cat(sprintf("DERIVED %-7s F=%.3f P=%.4f | %s\n", m, pt$tab$F[1], pt$tab$`Pr(>F)`[1], paste(sprintf("%s=%.3f", names(tapply(bd$distances, md$location, mean)), tapply(bd$distances, md$location, mean)), collapse=" "))) }
