suppressMessages({library(phyloseq); library(dplyr); library(vegan)})
# Pool-level PERMANOVA (McArdle & Anderson pseudo-F from Gower-centred matrix).
# Null A ("free"): shuffle pools independently (what the current code does).
# Null B ("isolate-block"): shuffle trait values among isolates; all pools of an isolate move together.
ssfit <- function(X, G) { H <- X %*% solve(crossprod(X), t(X)); sum(H * G) }
run <- function(p, lab, meth, B = 999){
  pa <- if (meth == "jaccard") microbiome::transform(p, "pa") else transform_sample_counts(p, function(x) x/sum(x))
  mat <- as(otu_table(pa), "matrix"); if (taxa_are_rows(pa)) mat <- t(mat)
  md <- data.frame(pa@sam_data); md$isolate <- as.character(md$isolate); n <- nrow(md)
  D2 <- as.matrix(vegdist(mat, meth, binary = meth == "jaccard"))^2
  C <- diag(n) - 1/n; G <- -0.5 * C %*% D2 %*% C; SST <- sum(diag(G))
  trs <- c("trait_orn_height_mean","trait_vol_mean","trait_shape_median","trait_investment_mean")
  stats <- function(m) {
    Z <- scale(as.matrix(m[, trs])); X1 <- cbind(1, Z[,1]); Xf <- cbind(1, Z)
    f1 <- ssfit(X1, G); F1 <- f1 / ((SST - f1)/(n - 2))
    ff <- ssfit(Xf, G); rdf <- n - 5
    Fm <- sapply(1:4, function(j) (ff - ssfit(Xf[, -(j+1)], G)) / ((SST - ff)/rdf))
    c(F1, Fm, f1/SST)
  }
  s0 <- stats(md)
  iso_tr <- md %>% distinct(isolate, .keep_all = TRUE) %>% select(isolate, all_of(trs))
  set.seed(1)
  nb <- replicate(B, { s <- iso_tr; s[, trs] <- s[sample(nrow(s)), trs]; stats(md["isolate"] %>% left_join(s, by="isolate"))[1:5] })
  nf <- replicate(B, stats(md[sample(n), ])[1:5])
  P <- function(nl, i) (sum(nl[i,] >= s0[i]) + 1)/(B + 1)
  cat(sprintf("%-5s %-7s n=%d  orn alone R2=%.3f | P_free=%.3f  P_isolate=%.3f\n", lab, meth, n, s0[6], P(nf,1), P(nb,1)))
  cat("              4-trait marginal P_free:   ", paste(sprintf("%s=%.3f", c("orn","vol","shape","invest"), sapply(2:5, P, nl=nf)), collapse="  "), "\n")
  cat("              4-trait marginal P_isolate:", paste(sprintf("%s=%.3f", c("orn","vol","shape","invest"), sapply(2:5, P, nl=nb)), collapse="  "), "\n")
}
ecto <- readRDS("data/physeq_objects/ecto_microbiome_ps.RDS"); endo <- readRDS("data/physeq_objects/endo_microbiome_ps.RDS")
for (m in c("jaccard","bray")) { run(ecto, "ECTO", m); run(endo, "ENDO", m) }
