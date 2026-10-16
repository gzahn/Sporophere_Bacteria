# HEAVY ORNAMENTATION (>= 2 um) IN THE ASSEMBLY FRAMEWORK (sandbox, 2026-10-16) ####
# Companion to assembly_drivers.R. Geoff's choices: ornamentation coded as heavy (>= 2 um) vs rest
# (the natural gap in observed trait values: 0, 0.75, 1 | 2, 2.5, 3.75, 5); isolates treated as
# independent trait units (trait values shuffled among ISOLATES, unrestricted and within family).
# Per set: unique fraction of heavy ornamentation given the other traits + phylogeny (adjusted R2),
# marginal pseudo-F test; compartment contrast of that fraction vs the 999 label-swap null.
#
# (Original header of assembly_drivers.R, for the shared compartment definitions:)
# Question: do spore traits meaningfully contribute to bacterial assembly in concert with host
# identity and phylogeny, and do these contributions differ between compartments?
#
# Compartments: locked AGENTS.md definitions, rebuilt IN MEMORY (saved objects are not touched):
#   endosporic <- sterile_taxa minus soil_taxa; episporic <- (unsterile_taxa minus soil_taxa) minus endosporic
#   soil taxon = > 1 read in matched bulk soil (isolate names corrected from metadata CSV, in memory);
#   detected in a spore pool = >= 1 read; isolates without a soil profile (NC302C-12, VA103A-24) get
#   no soil exclusion; ASVs with < 100 reads per compartment removed after assignment.
#
# Partition of composition (distance-based; adjusted R2 fractions), per compartment:
#   P = AMF phylogeny (PCoA axes 1-3 of cophenetic distances among species)
#   T = four TraitAM traits (ornamentation height, volume, shape, wall investment; continuous, pre-specified)
#   S = species identity; I = isolate identity (I nests S; S nests P and T, all species-level)
#   fractions: traits unique = adj(P+T) - adj(P); phylogeny unique = adj(P+T) - adj(T);
#              shared = adj(P) + adj(T) - adj(P+T); species beyond P+T = adj(S) - adj(P+T);
#              isolate within species = adj(I) - adj(S); total identity = adj(I)
# Tests (residual-denominator pseudo-F, permutation nulls matched to the level of each predictor):
#   traits | phylogeny and phylogeny | traits: values shuffled among SPECIES (species-block)
#   isolate | species: pools permuted within species
#   isolate (total identity): pools permuted freely
# Compartment contrast: difference in each fraction (episporic - endosporic) vs a label-swap null
#   (sterile/unsterile labels shuffled within isolate, compartments rebuilt, 999 times).
#   Raw-pool version: unsterilized - sterilized pools, labels shuffled within isolate (no rebuild).
# Distances: Bray-Curtis on relative abundance (primary); Jaccard (sensitivity).
# Outputs: output/sandbox_2026-10-16/assembly_*.csv

suppressMessages({library(tidyverse); library(phyloseq); library(vegan); library(ape)})
set.seed(20261016)
out_dir <- "./output/sandbox_2026-10-16"; dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
nperm <- 1999; n_swap <- 999

# DATA ####
ps <- readRDS("./data/physeq_objects/clean_physeq_object.RDS")
soil <- readRDS("./data/physeq_objects/clean_invam_bulk_soil_physeq_object.RDS")
mc <- read_csv("./data/metadata/sporosphere_metadata.csv", show_col_types = FALSE) %>% as.data.frame(); row.names(mc) <- mc$sample_id
sample_data(soil) <- sample_data(mc[sample_names(soil), ])
amf_tree <- readRDS("./data/AMF_study_species_tree.rds")

otu <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) otu <- t(otu)
so <- as(otu_table(soil), "matrix"); if (taxa_are_rows(soil)) so <- t(so)
soil_iso <- as.character(soil@sam_data$isolate)
pc <- pcoa(cophenetic(amf_tree))
phylo <- as.data.frame(pc$vectors[, 1:3]) %>% setNames(paste0("phylo_PC", 1:3)) %>% rownames_to_column("genus_species")
meta <- microbiome::meta(ps) %>%
  mutate(genus_species = paste(genus, species, sep = "_"),   # tree tip labels use Genus_epithet
         isolate = as.character(isolate),
         species = as.character(g_spp)) %>%
  left_join(phylo, by = "genus_species")
stopifnot(!any(is.na(meta$phylo_PC1)))
trait_cols <- c("trait_orn_height_mean", "trait_vol_mean", "trait_shape_median", "trait_investment_mean")
phylo_cols <- paste0("phylo_PC", 1:3)
soil_taxa <- sapply(unique(meta$isolate), function(i) {
  if (!any(soil_iso == i)) return(character(0))
  s <- colSums(so[soil_iso == i, , drop = FALSE]); names(s)[s > 1] }, simplify = FALSE)

# LOCKED COMPARTMENT DERIVATION (in memory) ####
derive <- function(trt) {
  endo <- ecto <- matrix(0, nrow(otu), ncol(otu), dimnames = dimnames(otu))
  for (i in unique(meta$isolate)) {
    r <- which(meta$isolate == i)
    st <- colSums(otu[r[trt[r] == "sterile"], , drop = FALSE]) > 0
    un <- colSums(otu[r[trt[r] == "unsterile"], , drop = FALSE]) > 0
    soil_i <- colnames(otu) %in% soil_taxa[[i]]
    e <- st & !soil_i; x <- un & !soil_i & !e
    rs <- r[trt[r] == "sterile"]; ru <- r[trt[r] == "unsterile"]
    endo[rs, e] <- otu[rs, e]; ecto[ru, x] <- otu[ru, x]
  }
  tidy <- function(m, rows) { m <- m[rows, , drop = FALSE]; m <- m[rowSums(m) > 0, , drop = FALSE]
    m <- m[, colSums(m) >= 100, drop = FALSE]; m[rowSums(m) > 0, , drop = FALSE] }
  list(episporic = tidy(ecto, trt == "unsterile"), endosporic = tidy(endo, trt == "sterile"))
}


# HEAVY-ORNAMENTATION FRACTION ####
meta$orn_high <- as.numeric(meta$trait_orn_height_mean >= 2)
other_traits <- c("trait_vol_mean", "trait_shape_median", "trait_investment_mean")
gower <- function(M, method) {
  d <- if (method == "bray") vegdist(M / rowSums(M), "bray") else vegdist((M > 0) * 1, "jaccard", binary = TRUE)
  n <- nrow(M); D2 <- as.matrix(d)^2; C <- diag(n) - 1 / n; G <- -0.5 * C %*% D2 %*% C
  list(G = G, SST = sum(diag(G)))
}
zc <- function(m, cols) do.call(cbind, lapply(cols, function(v) { x <- as.numeric(m[[v]]); if (sd(x) > 0) scale(x) else x * 0 }))
fam <- function(m) model.matrix(~ factor(as.character(m$family)))[, -1, drop = FALSE]
orn_stats <- function(M, method, mm = NULL, strata = FALSE, g = NULL) {
  m <- if (is.null(mm)) meta[match(rownames(M), meta$sample_id), ] else mm
  if (is.null(g)) g <- gower(M, method)
  n <- nrow(m); L <- if (strata) fam(m) else matrix(nrow = n, ncol = 0)
  ss <- function(Z) { Z <- cbind(1, Z); q <- qr(Z); c(ss = sum(diag(qr.fitted(q, g$G))), p = q$rank - 1) }
  adj <- function(s) 1 - (1 - s[["ss"]] / g$SST) * (n - 1) / (n - s[["p"]] - 1)
  red <- cbind(L, zc(m, c(phylo_cols, other_traits))); full <- cbind(red, zc(m, "orn_high"))
  sf <- ss(full); sr <- ss(red)
  c(F = ((sf[["ss"]] - sr[["ss"]]) / (sf[["p"]] - sr[["p"]])) / ((g$SST - sf[["ss"]]) / (n - sf[["p"]] - 1)),
    df_term = sf[["p"]] - sr[["p"]], df_resid = n - sf[["p"]] - 1,
    partial_R2 = (sf[["ss"]] - sr[["ss"]]) / g$SST, adj_unique = adj(sf) - adj(sr))
}
orn_test <- function(M, method, strata) {
  m <- meta[match(rownames(M), meta$sample_id), ]; g <- gower(M, method)
  o <- orn_stats(M, method, m, strata, g)
  iso <- m %>% distinct(isolate, .keep_all = TRUE)
  vars <- c("orn_high", other_traits)          # trait vector shuffled together among isolates
  grp <- if (strata) as.character(iso$family) else rep(1, nrow(iso))
  nl <- replicate(nperm, { idx <- seq_len(nrow(iso)); for (k in unique(grp)) { w <- which(grp == k); if (length(w) > 1) idx[w] <- w[sample.int(length(w))] }
    s <- iso; s[, vars] <- iso[idx, vars]; mm <- m; mm[, vars] <- s[match(m$isolate, s$isolate), vars]
    orn_stats(M, method, mm, strata, g)[["F"]] })
  c(o, P = (sum(nl >= o[["F"]] - 1e-12) + 1) / (nperm + 1))
}

true_trt <- meta$treatment
comp <- derive(true_trt)
raw <- list(unsterilized = otu[true_trt == "unsterile", ], sterilized = otu[true_trt == "sterile", ])
raw <- lapply(raw, function(M) M[rowSums(M) > 0, colSums(M) > 0])
sets <- c(comp, setNames(raw, paste0("raw_", names(raw))))

res <- list()
for (meth in c("bray", "jaccard")) for (k in names(sets)) for (st in c(FALSE, TRUE)) {
  r <- orn_test(sets[[k]], meth, st)
  res[[length(res) + 1]] <- tibble(set = k, distance = meth, strata = ifelse(st, "family", "none"), !!!as.list(r),
    mean_heavy = NA_real_)
}
res <- bind_rows(res)
write_csv(res, file.path(out_dir, "assembly_heavy_orn_tests.csv"))

# COMPARTMENT CONTRAST (label-swap null) ####
contrast <- list()
for (meth in c("bray", "jaccard")) {
  f <- function(M) orn_stats(M, meth)[["adj_unique"]]
  obs <- c(derived = f(comp$episporic) - f(comp$endosporic), raw = f(raw$unsterilized) - f(raw$sterilized))
  null <- t(replicate(n_swap, {
    trt <- true_trt
    for (i in unique(meta$isolate)) { r <- which(meta$isolate == i); trt[r] <- sample(true_trt[r]) }
    cc <- derive(trt)
    ru <- otu[trt == "unsterile", ]; ru <- ru[rowSums(ru) > 0, colSums(ru) > 0]
    rs <- otu[trt == "sterile", ]; rs <- rs[rowSums(rs) > 0, colSums(rs) > 0]
    c(derived = f(cc$episporic) - f(cc$endosporic), raw = f(ru) - f(rs))
  }))
  for (k in c("derived", "raw")) {
    nl <- null[, k]
    contrast[[length(contrast) + 1]] <- tibble(
      comparison = ifelse(k == "derived", "episporic - endosporic", "raw unsterilized - sterilized"), distance = meth,
      observed = obs[[k]], null_median = median(nl), null_q025 = quantile(nl, .025), null_q975 = quantile(nl, .975),
      P_one_sided = (sum(nl >= obs[[k]]) + 1) / (n_swap + 1),
      P_two_sided = min(1, 2 * min((sum(nl >= obs[[k]]) + 1) / (n_swap + 1), (sum(nl <= obs[[k]]) + 1) / (n_swap + 1))))
  }
}
contrast <- bind_rows(contrast)
write_csv(contrast, file.path(out_dir, "assembly_heavy_orn_contrast.csv"))
options(width = 200)
print(res %>% select(-mean_heavy) %>% mutate(across(where(is.numeric), ~ round(.x, 4))), n = 40, width = Inf)
print(contrast %>% mutate(across(where(is.numeric), ~ round(.x, 4))), width = Inf)
