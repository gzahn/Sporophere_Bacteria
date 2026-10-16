# TRAIT CHECKS FOR THE UPDATED RESULTS LIST (sandbox, 2026-10-16) ####
# One consistent framework for every trait number in the results list:
#  - locked compartments (AGENTS.md + Geoff's 2026-10-16 decisions), rebuilt in memory, plus raw pools
#  - each trait term tested given the other traits AND phylogeny (PC1-3)
#  - trait values shuffled among ISOLATES (isolates as independent trait units; Geoff's choice),
#    unrestricted and within AMF family (family in model); phylogeny held fixed as covariate
#  - Bray-Curtis primary; Jaccard for presence-absence bullets
# Tests: ornamentation codings (continuous, heavy >= 2 um, three-class heavy/low vs smooth, rank, any),
#   wall investment, and leave-one-ornamented-isolate-out for heavy ornamentation and investment.
# Outputs: output/sandbox_2026-10-16/results_list_trait_checks.csv, results_list_drop_one.csv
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


nperm <- 1999
meta <- meta %>% mutate(orn = trait_orn_height_mean, orn_high = as.numeric(orn >= 2),
                        orn_low = as.numeric(orn > 0 & orn <= 1), orn_any = as.numeric(orn > 0))
orn_rank <- meta %>% distinct(isolate, orn) %>% mutate(orn_rank = rank(orn))
meta <- left_join(meta, orn_rank %>% select(isolate, orn_rank), by = "isolate")
other_traits <- c("trait_vol_mean", "trait_shape_median", "trait_investment_mean")
all_trait_cols <- c("orn", "orn_high", "orn_low", "orn_any", "orn_rank", other_traits)

gower <- function(M, method) {
  d <- if (method == "bray") vegdist(M / rowSums(M), "bray") else vegdist((M > 0) * 1, "jaccard", binary = TRUE)
  n <- nrow(M); D2 <- as.matrix(d)^2; C <- diag(n) - 1 / n; G <- -0.5 * C %*% D2 %*% C
  list(G = G, SST = sum(diag(G)))
}
zc <- function(m, cols) if (!length(cols)) matrix(nrow = nrow(m), ncol = 0) else
  do.call(cbind, lapply(cols, function(v) { x <- as.numeric(m[[v]]); if (sd(x) > 0) scale(x) else x * 0 }))
# marginal test of `term` given `covars` (traits) + phylogeny (+ family if strata)
trait_test <- function(M, method, term, covars, strata) {
  m <- meta[match(rownames(M), meta$sample_id), ]; g <- gower(M, method); n <- nrow(m)
  L <- if (strata) model.matrix(~ factor(as.character(m$family)))[, -1, drop = FALSE] else matrix(nrow = n, ncol = 0)
  P <- zc(m, phylo_cols)
  stat <- function(mm) {
    red <- cbind(1, L, P, zc(mm, covars)); full <- cbind(red, zc(mm, term))
    qf <- qr(full); qr_ <- qr(red); ff <- sum(diag(qr.fitted(qf, g$G))); fr <- sum(diag(qr.fitted(qr_, g$G)))
    dfT <- qf$rank - qr_$rank; dfR <- n - qf$rank
    c(F = ((ff - fr) / dfT) / ((g$SST - ff) / dfR), dfT = dfT, dfR = dfR, R2 = (ff - fr) / g$SST)
  }
  s0 <- stat(m)
  iso <- m %>% distinct(isolate, .keep_all = TRUE)
  grp <- if (strata) as.character(iso$family) else rep(1, nrow(iso))
  nl <- replicate(nperm, { idx <- seq_len(nrow(iso)); for (k in unique(grp)) { w <- which(grp == k); if (length(w) > 1) idx[w] <- w[sample.int(length(w))] }
    s <- iso; s[, all_trait_cols] <- iso[idx, all_trait_cols]; mm <- m; mm[, all_trait_cols] <- s[match(m$isolate, s$isolate), all_trait_cols]
    stat(mm)[["F"]] })
  tibble(df_term = s0[["dfT"]], df_resid = s0[["dfR"]], F = s0[["F"]], partial_R2 = s0[["R2"]],
         P = (sum(nl >= s0[["F"]] - 1e-12) + 1) / (nperm + 1), n_pools = n)
}

comp <- derive(meta$treatment)
raw <- list(raw_unsterilized = otu[meta$treatment == "unsterile", ], raw_sterilized = otu[meta$treatment == "sterile", ])
raw <- lapply(raw, function(M) M[rowSums(M) > 0, colSums(M) > 0])
sets <- c(comp, raw)

specs <- list(
  list(label = "ornamentation continuous", term = "orn", covars = other_traits),
  list(label = "heavy (>= 2 um) vs rest", term = "orn_high", covars = other_traits),
  list(label = "three-class: heavy vs smooth", term = "orn_high", covars = c("orn_low", other_traits)),
  list(label = "three-class: low vs smooth", term = "orn_low", covars = c("orn_high", other_traits)),
  list(label = "rank ornamentation", term = "orn_rank", covars = other_traits),
  list(label = "any ornamentation vs smooth", term = "orn_any", covars = other_traits),
  list(label = "wall investment (with heavy orn)", term = "trait_investment_mean", covars = c("orn_high", other_traits[1:2])),
  list(label = "volume (with heavy orn)", term = "trait_vol_mean", covars = c("orn_high", other_traits[2:3])),
  list(label = "shape (with heavy orn)", term = "trait_shape_median", covars = c("orn_high", other_traits[c(1, 3)]))
)
res <- list()
for (k in names(sets)) for (sp in specs) for (st in c(FALSE, TRUE)) {
  res[[length(res) + 1]] <- trait_test(sets[[k]], "bray", sp$term, sp$covars, st) %>%
    mutate(set = k, distance = "bray", test = sp$label, strata = ifelse(st, "family", "none"))
}
for (k in c("episporic", "raw_unsterilized")) for (sp in specs[c(2, 7)]) for (st in c(FALSE, TRUE)) {
  res[[length(res) + 1]] <- trait_test(sets[[k]], "jaccard", sp$term, sp$covars, st) %>%
    mutate(set = k, distance = "jaccard", test = sp$label, strata = ifelse(st, "family", "none"))
}
res <- bind_rows(res)
write_csv(res, file.path(out_dir, "results_list_trait_checks.csv"))

# LEAVE-ONE-ORNAMENTED-ISOLATE-OUT ####
orn_iso <- meta %>% filter(orn > 0) %>% distinct(isolate, g_spp, orn) %>% arrange(orn)
drop <- list()
for (i in c("none", orn_iso$isolate)) for (k in c("episporic", "raw_unsterilized")) {
  M <- sets[[k]]
  if (i != "none") M <- M[meta$isolate[match(rownames(M), meta$sample_id)] != i, ]
  for (sp in specs[c(2, 7)]) for (st in c(FALSE, TRUE)) {
    drop[[length(drop) + 1]] <- trait_test(M, "bray", sp$term, sp$covars, st) %>%
      mutate(dropped = i, set = k, test = sp$label, strata = ifelse(st, "family", "none"))
  }
}
drop <- bind_rows(drop) %>% left_join(orn_iso %>% rename(dropped = isolate), by = "dropped")
write_csv(drop, file.path(out_dir, "results_list_drop_one.csv"))
