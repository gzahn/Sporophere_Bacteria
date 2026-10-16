# Consolidated statistics for the Results section (2026-10-15).
# Recomputes every reported test with full statistics (pseudo-F, df, partial R2, P).
# Pool-level PERMANOVA pseudo-F from a Gower-centred distance matrix; P from isolate-block
# permutation (trait/host values shuffled among isolates, optionally within AMF family, with
# family in the model when restricted). Run from repo root.
suppressMessages({library(phyloseq); library(dplyr); library(vegan); library(permute)})
set.seed(1); B <- 1999
ssfit <- function(X, G) sum(diag(qr.fitted(qr(X), G)))
others <- c("trait_vol_mean", "trait_shape_median", "trait_investment_mean")

prep <- function(p, meth) {
  if (meth == "bray") { x <- transform_sample_counts(p, function(z) z / sum(z)); M <- as(otu_table(x), "matrix"); if (taxa_are_rows(x)) M <- t(M); d <- vegdist(M, "bray") }
  else { x <- microbiome::transform(p, "pa"); M <- as(otu_table(x), "matrix"); if (taxa_are_rows(x)) M <- t(M); d <- vegdist(M, ifelse(meth == "jaccard", "jaccard", "bray"), binary = TRUE) }
  md <- data.frame(p@sam_data); md$isolate <- as.character(md$isolate); md$family <- as.character(md$family); md$genus <- as.character(md$genus)
  n <- nrow(md); D2 <- as.matrix(d)^2; C <- diag(n) - 1 / n; G <- -0.5 * C %*% D2 %*% C
  iso <- md %>% distinct(isolate, .keep_all = TRUE) %>%
    transmute(isolate, family, genus, orn = trait_orn_height_mean, high = as.numeric(orn >= 2),
              low = as.numeric(orn > 0 & orn <= 1), any = as.numeric(orn > 0), rank = rank(orn), across(all_of(others)))
  list(md = md, iso = iso, G = G, SST = sum(diag(G)), n = n)
}
# term: list of column names forming the tested term; covars: other columns; strat: "none"/"family"
ptest <- function(pr, term, covars = character(0), strat = "none", label = "") {
  md <- pr$md; iso <- pr$iso; G <- pr$G; SST <- pr$SST; n <- pr$n
  L <- if (strat == "none") matrix(nrow = n, ncol = 0) else model.matrix(~ factor(md$family))[, -1, drop = FALSE]
  build <- function(s) {
    m <- md["isolate"] %>% left_join(s, by = "isolate")
    cols <- function(v) if (v == "genus") model.matrix(~ factor(m$genus))[, -1, drop = FALSE] else { z <- as.numeric(m[[v]]); if (sd(z) > 0) scale(z) else z * 0 }
    Tm <- do.call(cbind, lapply(term, cols)); Zm <- if (length(covars)) do.call(cbind, lapply(covars, cols)) else matrix(nrow = n, ncol = 0)
    list(full = cbind(1, L, Tm, Zm), red = cbind(1, L, Zm), dfT = ncol(Tm)) }
  stat <- function(s) { b <- build(s); ff <- ssfit(b$full, G); fr <- ssfit(b$red, G); rdf <- n - qr(b$full)$rank
    c(F = ((ff - fr) / b$dfT) / ((SST - ff) / rdf), R2 = (ff - fr) / SST, dfT = b$dfT, dfR = rdf) }
  s0 <- stat(iso); grp <- if (strat == "none") rep(1, nrow(iso)) else iso$family
  vars <- setdiff(names(iso), c("isolate", "family"))
  nul <- replicate(B, { idx <- seq_len(nrow(iso)); for (g in unique(grp)) { w <- which(grp == g); if (length(w) > 1) idx[w] <- w[sample.int(length(w))] }
    s <- iso; s[, vars] <- iso[idx, vars]; stat(s)[1] })
  P <- (sum(nul >= s0["F"] - 1e-12) + 1) / (B + 1)
  cat(sprintf("%-58s F(%d,%d) = %.2f, partial R2 = %.3f, P = %.3f\n", label, s0["dfT"], s0["dfR"], s0["F"], s0["R2"], P))
}

ecto <- readRDS("data/physeq_objects/ecto_microbiome_ps.RDS"); endo <- readRDS("data/physeq_objects/endo_microbiome_ps.RDS")
ps <- readRDS("data/physeq_objects/clean_physeq_object.RDS")

cat("== DESCRIPTIVES\n")
qc <- readRDS("output/QC_Stats.RDS"); cat(sprintf("QC: %d libraries, %d raw reads, %d after filtering\n", nrow(qc), sum(qc[, 1]), sum(qc[, 2])))
cat(sprintf("clean spore pools: %d; ASVs %d; reads per pool median %d (range %d-%d)\n", nsamples(ps), ntaxa(ps), median(sample_sums(ps)), min(sample_sums(ps)), max(sample_sums(ps))))
cat(sprintf("ecto: %d pools, %d ASVs; endo: %d pools, %d ASVs\n", nsamples(ecto), ntaxa(ecto), nsamples(endo), ntaxa(endo)))

cat("\n== RAW POOLS: sterile vs unsterile (adonis2, permutations within isolate; betadisper)\n")
for (meth in c("bray", "jaccard")) {
  pr <- prep(ps, meth); d <- as.dist(sqrt(pmax(as.matrix(-2 * pr$G) + 0, 0))) # not used; recompute properly below
  x <- if (meth == "bray") transform_sample_counts(ps, function(z) z / sum(z)) else microbiome::transform(ps, "pa")
  M <- as(otu_table(x), "matrix"); if (taxa_are_rows(x)) M <- t(M)
  d <- if (meth == "bray") vegdist(M, "bray") else vegdist(M, "jaccard", binary = TRUE)
  md <- pr$md; a <- adonis2(d ~ isolate + treatment, data = md, by = "margin", permutations = how(blocks = md$isolate, nperm = B))
  cat(sprintf("%-8s treatment: F(%d,%d) = %.2f, R2 = %.3f, P = %.3f | isolate: F(%d,%d) = %.2f, R2 = %.3f, P = %.3f\n", meth,
              a$Df[2], a$Df[3], a$F[2], a$R2[2], a$`Pr(>F)`[2], a$Df[1], a$Df[3], a$F[1], a$R2[1], a$`Pr(>F)`[1]))
  bd <- betadisper(d, md$treatment); pt <- permutest(bd, permutations = how(blocks = md$isolate, nperm = B))
  cat(sprintf("%-8s dispersion: F(%d,%d) = %.3f, P = %.3f; mean distance to centroid sterile %.3f, unsterile %.3f\n", meth, pt$tab$Df[1], pt$tab$Df[2], pt$tab$F[1], pt$tab$`Pr(>F)`[1], mean(bd$distances[md$treatment == "sterile"]), mean(bd$distances[md$treatment == "unsterile"])))
}

cat("\n== HOST GENUS (pool level, isolate-block)\n")
for (meth in c("bray", "jaccard")) for (p in list(list(ecto, "episporic"), list(endo, "endosporic"))) ptest(prep(p[[1]], meth), "genus", label = sprintf("%s %s genus", p[[2]], meth))

cat("\n== FOUR-TRAIT MODELS (Bray): per-term marginal tests\n")
for (p in list(list(ecto, "episporic"), list(endo, "endosporic"))) { pr <- prep(p[[1]], "bray")
  for (st in c("none", "family")) for (tr in c("orn", others)) ptest(pr, tr, setdiff(c("orn", others), tr), st, sprintf("%s %s [strata=%s]", p[[2]], tr, st)) }

cat("\n== ORNAMENTATION CODINGS (episporic, Bray, four-trait model)\n")
pr <- prep(ecto, "bray")
for (st in c("none", "family")) {
  ptest(pr, "high", others, st, sprintf("high (>=2 um) vs rest [strata=%s]", st))
  ptest(pr, "trait_investment_mean", c("high", others[1:2]), st, sprintf("investment, with high in model [strata=%s]", st))
  ptest(pr, c("low", "high"), others, st, sprintf("3-class (low+high, df 2) [strata=%s]", st))
  ptest(pr, "high", c("low", others), st, sprintf("3-class: high vs none [strata=%s]", st))
  ptest(pr, "low", c("high", others), st, sprintf("3-class: low vs none [strata=%s]", st))
  ptest(pr, "rank", others, st, sprintf("rank-transformed ornamentation [strata=%s]", st))
  ptest(pr, "any", others, st, sprintf("any ornamentation vs smooth [strata=%s]", st))
}
cat("\n== ENDOSPORIC codings (Bray)\n"); pr2 <- prep(endo, "bray")
ptest(pr2, "high", others, "none", "endosporic high vs rest"); ptest(pr2, "trait_investment_mean", c("high", others[1:2]), "none", "endosporic investment")

cat("\n== PRESENCE-ABSENCE (episporic, Jaccard, four-trait model)\n"); prj <- prep(ecto, "jaccard")
ptest(prj, "high", others, "none", "Jaccard high vs rest"); ptest(prj, "orn", others, "none", "Jaccard continuous orn"); ptest(prj, "trait_investment_mean", c("high", others[1:2]), "none", "Jaccard investment")

cat("\n== WITHOUT R. CLARUS (episporic, Bray)\n")
ec2 <- prune_samples(as.character(ecto@sam_data$isolate) != "FL979A-12", ecto); pr3 <- prep(ec2, "bray")
for (st in c("none", "family")) { ptest(pr3, "high", others, st, sprintf("-R.clarus high vs rest [strata=%s]", st)); ptest(pr3, "orn", others, st, sprintf("-R.clarus continuous orn [strata=%s]", st)); ptest(pr3, "trait_investment_mean", c("high", others[1:2]), st, sprintf("-R.clarus investment [strata=%s]", st)) }

cat("\n== RAW POOLS (no subtraction), Bray, four-trait with high\n")
for (tr in c("unsterile", "sterile")) { pr4 <- prep(subset_samples(ps, treatment == tr), "bray")
  for (st in c("none", "family")) { ptest(pr4, "high", others, st, sprintf("raw %s high vs rest [strata=%s]", tr, st)); ptest(pr4, "trait_investment_mean", c("high", others[1:2]), st, sprintf("raw %s investment [strata=%s]", tr, st)) } }

cat("\n== TRAIT x PHYLOGENY correlations (n = 17 species)\n")
cm <- read.csv("output/trait_phylogeny_correlation_matrix.csv"); rownames(cm) <- colnames(cm); print(round(cm[4:7, 1:3], 2))
