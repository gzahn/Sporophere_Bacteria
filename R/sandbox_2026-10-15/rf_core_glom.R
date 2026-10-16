suppressMessages({library(phyloseq); library(dplyr); library(ranger)})
set.seed(666)
full <- readRDS("data/physeq_objects/endo_ecto_microbiomes_ps.RDS"); ps <- readRDS("data/physeq_objects/clean_physeq_object.RDS")
raw <- readRDS("data/physeq_objects/16S_V3V4_physeq_object_species.RDS")
auc <- function(y, p) { r <- rank(p); n1 <- sum(y); n0 <- sum(!y); (sum(r[y]) - n1*(n1+1)/2) / (n1*n0) }
rf_cv <- function(p, label_col, pos, lab) {
  ra <- transform_sample_counts(p, function(x) x/sum(x)); X <- as(otu_table(ra), "matrix"); if (taxa_are_rows(ra)) X <- t(X)
  X <- X[, colSums(X > 0) >= 3, drop = FALSE]; colnames(X) <- paste0("t", seq_len(ncol(X)))
  m <- data.frame(p@sam_data); y <- m[[label_col]] == pos; grp <- as.character(m$g_spp)
  pred <- rep(NA_real_, nrow(X))
  for (g in unique(grp)) { te <- grp == g
    fit <- ranger(x = X[!te, ], y = factor(y[!te]), probability = TRUE, num.trees = 500, seed = 1)
    pred[te] <- predict(fit, X[te, , drop = FALSE])$predictions[, "TRUE"] }
  acc <- mean((pred > 0.5) == y)
  # leaky version for comparison: ranger OOB (pools of same isolate can be in-bag)
  oob <- ranger(x = X, y = factor(y), probability = TRUE, num.trees = 500, seed = 1)$predictions[, "TRUE"]
  cat(sprintf("%-34s n=%d taxa=%d | leave-one-species-out AUC=%.3f acc=%.3f | leaky OOB AUC=%.3f | majority-class acc=%.3f\n",
    lab, nrow(X), ncol(X), auc(y, pred), acc, auc(y, oob), max(mean(y), 1 - mean(y)))) }
cat("== Random forest: classify compartment\n")
rf_cv(full, "location", "Ectosporic", "DERIVED ecto vs endo")
rf_cv(ps, "treatment", "unsterile", "RAW unsterile vs sterile")

cat("\n== Core richness: distribution of core counts (current R/07 definition)\n")
ce <- readRDS("output/surface_bacteria_core_membership_by_isolate_df.RDS"); cn <- readRDS("output/internal_bacteria_core_membership_by_isolate_df.RDS")
isos <- unique(as.character(ps@sam_data$isolate))
tab <- function(d) { x <- table(factor(as.character(d$isolate), levels = isos)); table(as.integer(x)) }
cat("Surface core ASVs per isolate (count -> n isolates):\n"); print(tab(ce)); cat("Internal core ASVs per isolate:\n"); print(tab(cn))
cat(sprintf("Isolates missing from saved core tables (zero core ASVs, dropped from GLMs): surface %d, internal %d\n",
  sum(!isos %in% ce$isolate), sum(!isos %in% cn$isolate)))

cat("\n== Glomeribacter: per-ASV detail\n")
g <- which(raw@tax_table[, "Genus"] %in% "Candidatus Glomeribacter")
sub <- prune_taxa(taxa_names(raw)[g], raw); sub <- prune_samples(sample_sums(sub) > 0, sub)
O <- as(otu_table(sub), "matrix"); if (taxa_are_rows(sub)) O <- t(O); colnames(O) <- paste0("Glom_ASV", seq_len(ncol(O)))
m <- data.frame(sample_data(sub)); lab <- paste(m$sample_id, ifelse(is.na(m$g_spp), "NEON", as.character(m$g_spp)), m$treatment, sep = "|")
rownames(O) <- lab; print(O[order(m$treatment, m$g_spp), colSums(O) > 0])
cat("\nNegative controls in raw object:", sum(raw@sam_data$treatment == "negative_ctl"), "samples; Glomeribacter reads in them:",
    sum(as(otu_table(prune_samples(raw@sam_data$treatment == "negative_ctl", prune_taxa(taxa_names(raw)[g], raw))), "matrix")), "\n")
cat("Pairwise mismatches among Glomeribacter ASVs present in Sg. constrictum / E. infrequens vs others:\n")
seqs <- taxa_names(sub); names(seqs) <- paste0("Glom_ASV", seq_along(seqs))
ad <- adist(seqs); dimnames(ad) <- list(names(seqs), names(seqs)); print(ad)
cat("Sequence lengths:", nchar(seqs), "\n")
cat("Species-level calls:", unique(as.character(sub@tax_table[, "Species"])), "\n")
cat("Gigaspora isolates and their pools:\n"); gm <- data.frame(ps@sam_data) %>% filter(genus == "Gigaspora") %>% count(g_spp, isolate, treatment); print(gm)
