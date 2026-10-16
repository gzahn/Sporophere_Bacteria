# ASSEMBLY DRIVERS BY COMPARTMENT (sandbox, 2026-10-16) ####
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

# PARTITION ####
gower <- function(M, method) {
  d <- if (method == "bray") vegdist(M / rowSums(M), "bray") else vegdist((M > 0) * 1, "jaccard", binary = TRUE)
  n <- nrow(M); D2 <- as.matrix(d)^2; C <- diag(n) - 1 / n; G <- -0.5 * C %*% D2 %*% C
  list(G = G, SST = sum(diag(G)), d = d)
}
design <- function(m) {
  z <- function(x) scale(as.numeric(x))
  list(P = do.call(cbind, lapply(phylo_cols, function(v) z(m[[v]]))),
       T = do.call(cbind, lapply(trait_cols, function(v) z(m[[v]]))),
       S = model.matrix(~ factor(m$species))[, -1, drop = FALSE],
       I = model.matrix(~ factor(m$isolate))[, -1, drop = FALSE])
}
partition <- function(M, method) {
  m <- meta[match(rownames(M), meta$sample_id), ]
  g <- gower(M, method); n <- nrow(M); X <- design(m)
  ss <- function(Z) { Z <- cbind(1, Z); q <- qr(Z); c(ss = sum(diag(qr.fitted(q, g$G))), p = q$rank - 1) }
  adj <- function(s) 1 - (1 - s[["ss"]] / g$SST) * (n - 1) / (n - s[["p"]] - 1)
  sP <- ss(X$P); sT <- ss(X$T); sPT <- ss(cbind(X$P, X$T)); sS <- ss(X$S); sI <- ss(X$I)
  c(traits_unique = adj(sPT) - adj(sP), phylogeny_unique = adj(sPT) - adj(sT),
    shared_phylo_traits = adj(sP) + adj(sT) - adj(sPT), species_beyond = adj(sS) - adj(sPT),
    isolate_within_species = adj(sI) - adj(sS), identity_total = adj(sI),
    traits_total = adj(sT), phylogeny_total = adj(sP),
    n_pools = n, n_isolates = length(unique(m$isolate)), n_species = length(unique(m$species)))
}

# permutation tests for one compartment
tests <- function(M, method) {
  m <- meta[match(rownames(M), meta$sample_id), ]
  g <- gower(M, method); n <- nrow(M)
  ssq <- function(Z) sum(diag(qr.fitted(qr(cbind(1, Z)), g$G)))
  Fmarg <- function(full, red) { ff <- ssq(full); fr <- ssq(red); dfT <- qr(cbind(1, full))$rank - qr(cbind(1, red))$rank
    dfR <- n - qr(cbind(1, full))$rank; c(F = ((ff - fr) / dfT) / ((g$SST - ff) / dfR), dfT = dfT, dfR = dfR) }
  sp <- m %>% distinct(species, .keep_all = TRUE)
  # species-block shuffle of a block of species-level columns
  shuffle_species <- function(cols) { idx <- sample(nrow(sp)); s <- sp; s[, cols] <- sp[idx, cols]
    mm <- m; mm[, cols] <- s[match(m$species, s$species), cols]; mm }
  X0 <- design(m)
  o_T <- Fmarg(cbind(X0$P, X0$T), X0$P)
  o_P <- Fmarg(cbind(X0$P, X0$T), X0$T)
  nT <- replicate(nperm, { X <- design(shuffle_species(trait_cols)); Fmarg(cbind(X$P, X$T), X$P)[["F"]] })
  nP <- replicate(nperm, { X <- design(shuffle_species(phylo_cols)); Fmarg(cbind(X$P, X$T), X$T)[["F"]] })
  a_I <- adonis2(g$d ~ species + isolate, data = m, by = "terms", permutations = how(blocks = m$species, nperm = nperm))
  a_tot <- adonis2(g$d ~ isolate, data = m, permutations = nperm)
  tibble(test = c("traits | phylogeny (species-block)", "phylogeny | traits (species-block)",
                  "isolate | species (pools within species)", "isolate (total identity, free)"),
         df_term = c(o_T[["dfT"]], o_P[["dfT"]], a_I$Df[2], a_tot$Df[1]),
         df_resid = c(o_T[["dfR"]], o_P[["dfR"]], a_I$Df[3], a_tot$Df[2]),
         F = c(o_T[["F"]], o_P[["F"]], a_I$F[2], a_tot$F[1]),
         R2 = c(NA, NA, a_I$R2[2], a_tot$R2[1]),
         P = c((sum(nT >= o_T[["F"]] - 1e-12) + 1) / (nperm + 1), (sum(nP >= o_P[["F"]] - 1e-12) + 1) / (nperm + 1),
               a_I$`Pr(>F)`[2], a_tot$`Pr(>F)`[1]))
}

# RUN ####
true_trt <- meta$treatment
comp <- derive(true_trt)
raw <- list(unsterilized = otu[true_trt == "unsterile", ], sterilized = otu[true_trt == "sterile", ])
raw <- lapply(raw, function(M) M[rowSums(M) > 0, colSums(M) > 0])

part <- list(); tst <- list()
for (meth in c("bray", "jaccard")) {
  for (k in names(comp)) { part[[length(part) + 1]] <- c(set = k, distance = meth, partition(comp[[k]], meth))
    tst[[length(tst) + 1]] <- tests(comp[[k]], meth) %>% mutate(set = k, distance = meth) }
  for (k in names(raw)) { part[[length(part) + 1]] <- c(set = paste0("raw_", k), distance = meth, partition(raw[[k]], meth))
    tst[[length(tst) + 1]] <- tests(raw[[k]], meth) %>% mutate(set = paste0("raw_", k), distance = meth) }
}
part <- bind_rows(lapply(part, function(x) as_tibble(as.list(x)))) %>% mutate(across(-c(set, distance), as.numeric))
tst <- bind_rows(tst)
write_csv(part, file.path(out_dir, "assembly_partition.csv"))
write_csv(tst, file.path(out_dir, "assembly_tests.csv"))

# COMPARTMENT CONTRAST: label-swap null ####
fr <- c("traits_unique", "phylogeny_unique", "shared_phylo_traits", "species_beyond", "isolate_within_species", "identity_total", "traits_total")
contrast <- list()
for (meth in c("bray", "jaccard")) {
  obs_d <- partition(comp$episporic, meth)[fr] - partition(comp$endosporic, meth)[fr]
  obs_r <- partition(raw$unsterilized, meth)[fr] - partition(raw$sterilized, meth)[fr]
  null <- t(replicate(n_swap, {
    trt <- true_trt
    for (i in unique(meta$isolate)) { r <- which(meta$isolate == i); trt[r] <- sample(true_trt[r]) }
    cc <- derive(trt)
    ru <- otu[trt == "unsterile", ]; ru <- ru[rowSums(ru) > 0, colSums(ru) > 0]
    rs <- otu[trt == "sterile", ]; rs <- rs[rowSums(rs) > 0, colSums(rs) > 0]
    c(partition(cc$episporic, meth)[fr] - partition(cc$endosporic, meth)[fr],
      partition(ru, meth)[fr] - partition(rs, meth)[fr])
  }))
  nd <- null[, seq_along(fr)]; nr <- null[, length(fr) + seq_along(fr)]
  p2 <- function(o, nl) min(1, 2 * min((sum(nl >= o) + 1) / (length(nl) + 1), (sum(nl <= o) + 1) / (length(nl) + 1)))
  contrast[[length(contrast) + 1]] <- bind_rows(
    tibble(comparison = "episporic - endosporic", distance = meth, fraction = fr, observed = obs_d,
           null_median = apply(nd, 2, median), null_q025 = apply(nd, 2, quantile, .025), null_q975 = apply(nd, 2, quantile, .975),
           P = mapply(p2, obs_d, split(nd, col(nd)))),
    tibble(comparison = "raw unsterilized - sterilized", distance = meth, fraction = fr, observed = obs_r,
           null_median = apply(nr, 2, median), null_q025 = apply(nr, 2, quantile, .025), null_q975 = apply(nr, 2, quantile, .975),
           P = mapply(p2, obs_r, split(nr, col(nr)))))
}
contrast <- bind_rows(contrast)
write_csv(contrast, file.path(out_dir, "assembly_compartment_contrast.csv"))

options(width = 200)
print(part %>% mutate(across(where(is.numeric), ~ round(.x, 3))), width = Inf)
print(tst %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = 40, width = Inf)
print(contrast %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = 40, width = Inf)
