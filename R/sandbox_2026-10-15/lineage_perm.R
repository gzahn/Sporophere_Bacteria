suppressMessages({library(phyloseq); library(dplyr); library(vegan)})
# Pool-level PERMANOVA pseudo-F (Gower-centred). Trait vectors are permuted among isolates
# (all pools of an isolate move together), optionally restricted within AMF family or genus.
# When restricted, the lineage factor is also in the model, so the test asks whether
# ornamentation explains variation beyond lineage.
ssfit <- function(X, G) { sum(diag(qr.fitted(qr(X), G))) }   # tr(H G)
B <- 1999
trs <- c("trait_orn_height_mean","trait_vol_mean","trait_shape_median","trait_investment_mean")
run <- function(p, lab, meth, orn_type, strat){
  pa <- if (meth == "jaccard") microbiome::transform(p, "pa") else transform_sample_counts(p, function(x) x/sum(x))
  mat <- as(otu_table(pa), "matrix"); if (taxa_are_rows(pa)) mat <- t(mat)
  md <- data.frame(pa@sam_data); md$isolate <- as.character(md$isolate); n <- nrow(md)
  md$genus <- as.character(md$genus); md$family <- as.character(md$family)
  if (orn_type == "binary") md$trait_orn_height_mean <- as.numeric(md$trait_orn_height_mean > 0)
  D2 <- as.matrix(vegdist(mat, meth, binary = meth == "jaccard"))^2
  C <- diag(n) - 1/n; G <- -0.5 * C %*% D2 %*% C; SST <- sum(diag(G))
  L <- if (strat == "none") matrix(nrow = n, ncol = 0) else model.matrix(~ factor(md[[strat]]))[, -1, drop = FALSE]
  stats <- function(m) {
    Z <- scale(as.matrix(m[, trs])); Z[is.nan(Z)] <- 0
    # orn-only model (+ lineage)
    X1 <- cbind(1, L, Z[,1]); X0 <- cbind(1, L)
    f1 <- ssfit(X1, G); F1 <- (f1 - ssfit(X0, G)) / ((SST - f1)/(n - qr(X1)$rank))
    # 4-trait marginal (+ lineage)
    Xf <- cbind(1, L, Z); ff <- ssfit(Xf, G); rdf <- n - qr(Xf)$rank; k <- ncol(L) + 1
    Fm <- sapply(1:4, function(j) (ff - ssfit(Xf[, -(k + j)], G)) / ((SST - ff)/rdf))
    c(F1, Fm, (f1 - ssfit(X0, G))/SST)
  }
  s0 <- stats(md)
  iso <- md %>% distinct(isolate, .keep_all = TRUE) %>% select(isolate, genus, family, all_of(trs))
  grp <- if (strat == "none") rep(1, nrow(iso)) else iso[[strat]]
  set.seed(1); seen <- character(0)
  nul <- replicate(B, {
    s <- iso; idx <- seq_len(nrow(s))
    for (g in unique(grp)) { w <- which(grp == g); if (length(w) > 1) idx[w] <- w[sample.int(length(w))] }
    s[, trs] <- iso[idx, trs]; seen <<- c(seen, paste(s$trait_orn_height_mean, collapse=","))
    stats(md["isolate"] %>% left_join(s[, c("isolate", trs)], by = "isolate"))[1:5]
  })
  P <- function(i) (sum(nul[i,] >= s0[i] - 1e-12) + 1)/(B + 1)
  cat(sprintf("%-5s %-7s %-10s strata=%-6s | orn alone partial R2=%.3f P=%.3f | 4-trait marginal: orn P=%.3f vol P=%.3f shape P=%.3f invest P=%.3f | unique orn nulls=%d\n",
      lab, meth, orn_type, strat, s0[6], P(1), P(2), P(3), P(4), P(5), length(unique(seen))))
}
ecto <- readRDS("data/physeq_objects/ecto_microbiome_ps.RDS"); endo <- readRDS("data/physeq_objects/endo_microbiome_ps.RDS")
for (strat in c("none","family","genus")) for (ot in c("continuous","binary")) for (m in c("bray","jaccard")) {
  run(ecto, "ECTO", m, ot, strat); run(endo, "ENDO", m, ot, strat) }
# within-lineage ornamentation variation available to the restricted tests
md <- data.frame(ecto@sam_data) %>% distinct(isolate, .keep_all = TRUE)
cat("\nOrnamentation values by family / genus (isolate level):\n")
print(md %>% group_by(family, genus) %>% summarise(n_iso = n(), orn = paste(sort(round(trait_orn_height_mean, 2)), collapse = ","), .groups = "drop") %>% as.data.frame())
