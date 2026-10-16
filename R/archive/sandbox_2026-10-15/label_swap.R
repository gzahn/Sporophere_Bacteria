suppressMessages({library(phyloseq); library(dplyr); library(vegan)})
# LABEL-SWAP NULL for the compartment derivation (R/07 logic, reproduced on matrices).
# Shuffle sterile/unsterile labels among pools WITHIN each isolate (counts preserved),
# rebuild surface-exclusive ("ecto") and below-surface ("endo") sets, recompute statistics.
set.seed(42)
ps <- readRDS("data/physeq_objects/clean_physeq_object.RDS")
invam <- readRDS("data/physeq_objects/clean_invam_bulk_soil_physeq_object.RDS")
OTU <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) OTU <- t(OTU)
md <- data.frame(ps@sam_data); md$isolate <- as.character(md$isolate)
INV <- as(otu_table(invam), "matrix"); if (taxa_are_rows(invam)) INV <- t(INV)
inv_iso <- as.character(invam@sam_data$isolate)
soil <- lapply(setNames(unique(md$isolate), unique(md$isolate)), function(i) {
  if (!any(inv_iso == i)) return(character(0))
  s <- colSums(INV[inv_iso == i, , drop = FALSE]); names(s)[s > 1] })
derive <- function(trt) {
  E <- U <- OTU; E[] <- 0; U[] <- 0
  for (i in unique(md$isolate)) {
    r <- which(md$isolate == i); rs <- r[trt[r] == "sterile"]; ru <- r[trt[r] == "unsterile"]
    st <- colnames(OTU)[colSums(OTU[rs, , drop = FALSE]) > 0]; st <- setdiff(st, soil[[i]])
    un <- colnames(OTU)[colSums(OTU[ru, , drop = FALSE]) > 0]; un <- setdiff(un, st)
    if (!length(soil[[i]])) st <- setdiff(st, un)   # no-op branch kept for fidelity to R/07
    E[rs, st] <- OTU[rs, st]; U[ru, un] <- OTU[ru, un] }
  clean <- function(M, rows) { M <- M[rows, , drop = FALSE]; M <- M[rowSums(M) > 0, , drop = FALSE]; M <- M[, colSums(M) >= 100, drop = FALSE]; M[rowSums(M) > 0, , drop = FALSE] }
  list(endo = clean(E, which(trt == "sterile")), ecto = clean(U, which(trt == "unsterile"))) }
ssfit <- function(X, G) sum(diag(qr.fitted(qr(X), G)))
others <- c("trait_vol_mean","trait_shape_median","trait_investment_mean")
stats <- function(M) {
  m <- md[rownames(M), ]; n <- nrow(M)
  D2 <- as.matrix(vegdist(M / rowSums(M), "bray"))^2; C <- diag(n) - 1/n; G <- -0.5*C%*%D2%*%C; SST <- sum(diag(G))
  Z <- scale(as.matrix(m[, others])); hi <- as.numeric(m$trait_orn_height_mean >= 2); orn <- scale(m$trait_orn_height_mean)
  mF <- function(X, j) { ff <- ssfit(X, G); (ff - ssfit(X[, -j, drop = FALSE], G)) / ((SST - ff)/(n - qr(X)$rank)) }
  Xh <- cbind(1, hi, Z); Xc <- cbind(1, orn, Z)
  Lg <- model.matrix(~ factor(as.character(m$genus)))[, -1]; Xg <- cbind(1, Lg); fg <- ssfit(Xg, G)
  c(F_high = mF(Xh, 2), F_inv = mF(Xh, 5), F_orn_cont = mF(Xc, 2),
    F_genus = (fg/ncol(Lg)) / ((SST - fg)/(n - qr(Xg)$rank)), n = n, asv = ncol(M)) }
# dispersion difference between derived compartments (Jaccard), F statistic only
disp <- function(d) { M <- rbind(d$ecto[, , drop=FALSE] > 0, matrix(0, 0, 0)) ; NULL }
dispF <- function(d) {
  all_t <- union(colnames(d$ecto), colnames(d$endo))
  pad <- function(M) { X <- matrix(0, nrow(M), length(all_t), dimnames = list(rownames(M), all_t)); X[, colnames(M)] <- M; X }
  M <- rbind(pad(d$ecto), pad(d$endo)) > 0; g <- rep(c("ecto","endo"), c(nrow(d$ecto), nrow(d$endo)))
  bd <- betadisper(vegdist(M * 1, "jaccard", binary = TRUE), g); anova(bd)$`F value`[1] }
true_trt <- md$treatment
obs <- derive(true_trt)
saved_ecto <- readRDS("data/physeq_objects/ecto_microbiome_ps.RDS"); saved_endo <- readRDS("data/physeq_objects/endo_microbiome_ps.RDS")
cat(sprintf("Reproduction check: ecto %d pools/%d ASVs (saved %d/%d); endo %d/%d (saved %d/%d)\n",
  nrow(obs$ecto), ncol(obs$ecto), nsamples(saved_ecto), ntaxa(saved_ecto), nrow(obs$endo), ncol(obs$endo), nsamples(saved_endo), ntaxa(saved_endo)))
so_e <- stats(obs$ecto); so_n <- stats(obs$endo); so_d <- dispF(obs)
N <- 999
nul <- t(replicate(N, {
  trt <- true_trt
  for (i in unique(md$isolate)) { r <- which(md$isolate == i); trt[r] <- sample(true_trt[r]) }
  d <- derive(trt); c(stats(d$ecto), stats(d$endo), dispF(d)) }))
colnames(nul) <- c(paste0("ecto_", names(so_e)), paste0("endo_", names(so_n)), "dispF")
obsv <- c(setNames(so_e, paste0("ecto_", names(so_e))), setNames(so_n, paste0("endo_", names(so_n))), dispF = so_d)
cat(sprintf("\nLabel-swap null (%d relabelings). P = share of relabelings >= observed\n", N))
for (k in colnames(nul)) {
  q <- quantile(nul[, k], c(.05, .5, .95))
  cat(sprintf("%-16s obs=%9.3f | null median=%9.3f [5%%=%8.3f, 95%%=%8.3f] | P=%.3f\n", k, obsv[k], q[2], q[1], q[3], (sum(nul[, k] >= obsv[k] - 1e-9) + 1)/(N + 1)))
}
# surface specificity: ecto minus endo F for high ornamentation
dd <- nul[, "ecto_F_high"] - nul[, "endo_F_high"]; od <- obsv["ecto_F_high"] - obsv["endo_F_high"]
cat(sprintf("%-16s obs=%9.3f | null median=%9.3f | P=%.3f\n", "dF_high(e-n)", od, median(dd), (sum(dd >= od - 1e-9) + 1)/(N + 1)))
saveRDS(list(obs = obsv, null = nul), "./R/sandbox_2026-10-15/label_swap_results.RDS")
