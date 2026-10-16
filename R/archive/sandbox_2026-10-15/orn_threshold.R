suppressMessages({library(phyloseq); library(dplyr); library(vegan)})
# Does community structure track the HIGH end of ornamentation?
# Pool-level PERMANOVA pseudo-F (Gower-centred). Isolate-level trait vectors (incl. derived
# ornamentation codings) are permuted among isolates, optionally within family (family in model).
# Model: ornamentation coding + volume + shape + investment (+ family). Marginal tests.
ssfit <- function(X, G) sum(diag(qr.fitted(qr(X), G)))
B <- 1999
others <- c("trait_vol_mean","trait_shape_median","trait_investment_mean")
orn_cols <- list(continuous = "orn", class3 = c("low","high"), high_vs_rest = "high", rank = "orn_rank")
run <- function(p, lab, meth, strat, coding, drop_iso = NULL){
  if (!is.null(drop_iso)) p <- prune_samples(as.character(p@sam_data$isolate) != drop_iso, p)
  pa <- if (meth == "jaccard") microbiome::transform(p, "pa") else transform_sample_counts(p, function(x) x/sum(x))
  mat <- as(otu_table(pa), "matrix"); if (taxa_are_rows(pa)) mat <- t(mat)
  md <- data.frame(pa@sam_data); md$isolate <- as.character(md$isolate); md$family <- as.character(md$family); n <- nrow(md)
  D2 <- as.matrix(vegdist(mat, meth, binary = meth == "jaccard"))^2
  C <- diag(n) - 1/n; G <- -0.5 * C %*% D2 %*% C; SST <- sum(diag(G))
  L <- if (strat == "none") matrix(nrow = n, ncol = 0) else model.matrix(~ factor(md$family))[, -1, drop = FALSE]
  iso <- md %>% distinct(isolate, .keep_all = TRUE) %>%
    transmute(isolate, family, orn = trait_orn_height_mean,
              low = as.numeric(orn > 0 & orn <= 1), high = as.numeric(orn >= 2),
              orn_rank = rank(orn), across(all_of(others)))
  oc <- orn_cols[[coding]]
  stats <- function(s) {
    m <- md["isolate"] %>% left_join(s, by = "isolate")
    O <- as.matrix(m[, oc, drop = FALSE]); Z <- scale(as.matrix(m[, others]))
    Xf <- cbind(1, L, O, Z); ff <- ssfit(Xf, G); rdf <- n - qr(Xf)$rank; den <- (SST - ff)/rdf
    k <- 1 + ncol(L)
    drop <- function(cols) (ff - ssfit(Xf[, -cols, drop = FALSE], G))
    F_orn <- drop(k + seq_along(oc)) / length(oc) / den
    F_ind <- sapply(seq_along(oc), function(j) drop(k + j) / den)       # each orn column alone (class3: low, high)
    F_inv <- drop(ncol(Xf)) / den
    c(F_orn, F_ind, F_inv, drop(k + seq_along(oc))/SST)
  }
  s0 <- stats(iso)
  grp <- if (strat == "none") rep(1, nrow(iso)) else iso$family
  vars <- setdiff(names(iso), c("isolate","family"))
  set.seed(1)
  nul <- replicate(B, { idx <- seq_len(nrow(iso)); for (g in unique(grp)) { w <- which(grp == g); if (length(w) > 1) idx[w] <- w[sample.int(length(w))] }
                        s <- iso; s[, vars] <- iso[idx, vars]; stats(s) })
  P <- function(i) (sum(nul[i,] >= s0[i] - 1e-12) + 1)/(B + 1)
  np <- length(s0)
  out <- sprintf("%-4s %-7s %-6s %-12s %-10s | orn-term partial R2=%.3f P=%.3f", lab, meth, strat, coding, ifelse(is.null(drop_iso), "all", paste0("-", drop_iso)), s0[np], P(1))
  if (coding == "class3") out <- paste0(out, sprintf(" [low vs none P=%.3f, high vs none P=%.3f]", P(2), P(3)))
  cat(out, sprintf("| invest P=%.3f\n", P(np - 1)))
}
ecto <- readRDS("data/physeq_objects/ecto_microbiome_ps.RDS"); endo <- readRDS("data/physeq_objects/endo_microbiome_ps.RDS")
cat("== PRIMARY: surface-exclusive, Bray\n")
for (st in c("none","family")) for (cd in names(orn_cols)) run(ecto, "ECTO", "bray", st, cd)
cat("\n== Without R. clarus (FL979A-12), surface-exclusive, Bray\n")
for (st in c("none","family")) for (cd in names(orn_cols)) run(ecto, "ECTO", "bray", st, cd, drop_iso = "FL979A-12")
cat("\n== Secondary: surface-exclusive Jaccard; below-surface Bray\n")
for (cd in names(orn_cols)) run(ecto, "ECTO", "jaccard", "none", cd)
for (cd in names(orn_cols)) run(endo, "ENDO", "bray", "none", cd)
