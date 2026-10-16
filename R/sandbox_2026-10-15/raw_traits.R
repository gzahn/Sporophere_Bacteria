suppressMessages({library(phyloseq); library(dplyr); library(vegan)})
# Trait tests on RAW pools (no subtraction), isolate-block permutation, Bray, 4-trait model.
ssfit <- function(X, G) sum(diag(qr.fitted(qr(X), G)))
B <- 1999; others <- c("trait_vol_mean","trait_shape_median","trait_investment_mean")
ps <- readRDS("data/physeq_objects/clean_physeq_object.RDS")
run <- function(p, lab, strat) {
  ra <- transform_sample_counts(p, function(x) x/sum(x)); M <- as(otu_table(ra), "matrix"); if (taxa_are_rows(ra)) M <- t(M)
  md <- data.frame(p@sam_data); md$isolate <- as.character(md$isolate); md$family <- as.character(md$family); n <- nrow(md)
  D2 <- as.matrix(vegdist(M, "bray"))^2; C <- diag(n) - 1/n; G <- -0.5*C%*%D2%*%C; SST <- sum(diag(G))
  L <- if (strat == "none") matrix(nrow = n, ncol = 0) else model.matrix(~ factor(md$family))[, -1, drop = FALSE]
  iso <- md %>% distinct(isolate, .keep_all = TRUE) %>% transmute(isolate, family, high = as.numeric(trait_orn_height_mean >= 2), orn = trait_orn_height_mean, across(all_of(others)))
  st <- function(s) { m <- md["isolate"] %>% left_join(s, by = "isolate")
    Z <- scale(as.matrix(m[, others])); k <- 1 + ncol(L)
    out <- c()
    for (oc in c("high","orn")) { O <- if (oc == "orn") scale(m$orn) else m$high
      X <- cbind(1, L, O, Z); ff <- ssfit(X, G); den <- (SST - ff)/(n - qr(X)$rank)
      out <- c(out, (ff - ssfit(X[, -(k+1)], G))/den, (ff - ssfit(X[, -ncol(X)], G))/den) }
    out }
  s0 <- st(iso); grp <- if (strat == "none") rep(1, nrow(iso)) else iso$family; vars <- setdiff(names(iso), c("isolate","family"))
  set.seed(1); nl <- replicate(B, { idx <- seq_len(nrow(iso)); for (g in unique(grp)) { w <- which(grp == g); if (length(w) > 1) idx[w] <- w[sample.int(length(w))] }
    s <- iso; s[, vars] <- iso[idx, vars]; st(s) })
  P <- function(i) (sum(nl[i, ] >= s0[i] - 1e-12) + 1)/(B + 1)
  cat(sprintf("%-22s strata=%-6s n=%3d | high-vs-rest P=%.3f (invest P=%.3f) | continuous orn P=%.3f (invest P=%.3f)\n", lab, strat, n, P(1), P(2), P(3), P(4)))
}
for (st in c("none","family")) {
  run(subset_samples(ps, treatment == "unsterile"), "RAW unsterile pools", st)
  run(subset_samples(ps, treatment == "sterile"), "RAW sterile pools", st)
  run(ps, "RAW all pools", st) }
