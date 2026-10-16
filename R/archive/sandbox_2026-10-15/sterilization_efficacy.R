suppressMessages({library(phyloseq); library(dplyr); library(vegan)})
# Was surface sterilization less effective on heavily ornamented spores?
# Isolate-level metrics (n = 28 or 24), tested against ornamentation / investment by permuting
# isolate trait values (free and within family). Two-sided P on the regression slope t.
ps <- readRDS("data/physeq_objects/clean_physeq_object.RDS")
invam <- readRDS("data/physeq_objects/clean_invam_bulk_soil_physeq_object.RDS")
ecto <- readRDS("data/physeq_objects/ecto_microbiome_ps.RDS")
OTU <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) OTU <- t(OTU)
md <- data.frame(ps@sam_data); md$isolate <- as.character(md$isolate)
INV <- as(otu_table(invam), "matrix"); if (taxa_are_rows(invam)) INV <- t(INV); inv_iso <- as.character(invam@sam_data$isolate)
RA <- OTU / rowSums(OTU)
iso <- md %>% distinct(isolate, .keep_all = TRUE) %>% transmute(isolate, family = as.character(family), g_spp = as.character(g_spp),
  orn = trait_orn_height_mean, high = as.numeric(trait_orn_height_mean >= 2), inv = trait_investment_mean)
ecto_iso <- as.character(ecto@sam_data$isolate); EC <- as(otu_table(ecto), "matrix"); if (taxa_are_rows(ecto)) EC <- t(EC)
res <- lapply(iso$isolate, function(i) {
  r <- which(md$isolate == i); s <- r[md$treatment[r] == "sterile"]; u <- r[md$treatment[r] == "unsterile"]
  out <- c()
  for (meth in c("bray","jaccard")) {
    D <- as.matrix(vegdist(if (meth == "bray") RA[r, ] else (OTU[r, ] > 0) * 1, meth, binary = meth == "jaccard")); rownames(D) <- colnames(D) <- r
    between <- mean(D[as.character(s), as.character(u)])
    within <- mean(c(D[as.character(s), as.character(s)][upper.tri(D[as.character(s), as.character(s)])], D[as.character(u), as.character(u)][upper.tri(D[as.character(u), as.character(u)])]))
    out[paste0("steril_effect_", meth)] <- if (length(s) && length(u) && is.finite(within)) between - within else NA }
  # B: share of unsterile ASVs / reads that are surface-exclusive (after the R/07 derivation)
  un_asv <- colnames(OTU)[colSums(OTU[u, , drop = FALSE]) > 0]
  ec_rows <- which(ecto_iso == i); ec_asv <- if (length(ec_rows)) colnames(EC)[colSums(EC[ec_rows, , drop = FALSE]) > 0] else character(0)
  out["surface_frac_asv"] <- length(intersect(ec_asv, un_asv)) / length(un_asv)
  out["surface_frac_reads"] <- sum(OTU[u, intersect(ec_asv, colnames(OTU))]) / sum(OTU[u, ])
  # C: share of sterile-pool reads belonging to ASVs present (>1 read) in matched bulk soil
  if (any(inv_iso == i)) { soil <- colnames(INV)[colSums(INV[inv_iso == i, , drop = FALSE]) > 1]; soil <- intersect(soil, colnames(OTU))
    out["sterile_soil_read_frac"] <- sum(OTU[s, soil]) / sum(OTU[s, ]); out["unsterile_soil_read_frac"] <- sum(OTU[u, soil]) / sum(OTU[u, ]) }
  else { out["sterile_soil_read_frac"] <- NA; out["unsterile_soil_read_frac"] <- NA }
  out })
iso <- bind_cols(iso, bind_rows(lapply(res, function(x) as.data.frame(t(x)))))
perm_t <- function(y, x, fam, strat, B = 4999) {
  ok <- is.finite(y); y <- y[ok]; x <- x[ok]; fam <- fam[ok]
  tstat <- function(xx) summary(lm(y ~ xx))$coefficients[2, 3]
  t0 <- tstat(x); set.seed(1)
  nl <- replicate(B, { xx <- x; if (strat) { for (g in unique(fam)) { w <- which(fam == g); if (length(w) > 1) xx[w] <- x[w][sample.int(length(w))] } } else xx <- sample(x); tstat(xx) })
  c(t = t0, P = (sum(abs(nl) >= abs(t0) - 1e-12) + 1)/(B + 1), n = length(y)) }
metrics <- c("steril_effect_bray","steril_effect_jaccard","surface_frac_asv","surface_frac_reads","sterile_soil_read_frac")
cat("Group means (high = >=2 um ornamentation, 4 isolates):\n")
print(iso %>% group_by(high) %>% summarise(across(all_of(c(metrics, "unsterile_soil_read_frac")), ~ round(mean(.x, na.rm = TRUE), 3)), n = n()) %>% as.data.frame())
cat("\nPermutation tests on isolate-level slopes (two-sided):\n")
for (mt in metrics) for (pred in c("high","orn","inv")) {
  a <- perm_t(iso[[mt]], iso[[pred]], iso$family, FALSE); b <- perm_t(iso[[mt]], iso[[pred]], iso$family, TRUE)
  cat(sprintf("%-24s ~ %-4s n=%2d  t=%6.2f  P_free=%.3f  P_within_family=%.3f\n", mt, pred, a["n"], a["t"], a["P"], b["P"])) }
cat("\nPer-isolate values for heavily ornamented isolates:\n")
print(iso %>% filter(orn > 0) %>% select(g_spp, isolate, orn, all_of(metrics)) %>% mutate(across(where(is.numeric), ~ round(.x, 3))) %>% arrange(orn), row.names = FALSE)
