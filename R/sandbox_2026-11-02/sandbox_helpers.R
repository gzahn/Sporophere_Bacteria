# SANDBOX HELPERS: SOIL RULE AND UNIFRAC ####
# Shared by the 2026-11-02 sandbox scripts, which compare two soil-exclusion rules for the locked
# compartments (paired = the isolate's matched bulk soil, as in R/07; any = all 26 INVAM bulk soils)
# and add weighted and unweighted UniFrac to the Bray-Curtis and Jaccard analyses of R/09 and R/10.
# Nothing here writes outside output/sandbox_2026-11-02/.

## command-line arguments ####
# usage: Rscript script.R --soil_rule=paired|any [--methods=bray,jaccard,wunifrac,uunifrac]
parse_args <- function(defaults = list(soil_rule = "paired", methods = "bray,jaccard,wunifrac,uunifrac")) {
  a <- commandArgs(trailingOnly = TRUE)
  for (x in a) {
    kv <- strsplit(sub("^--", "", x), "=")[[1]]
    if (length(kv) == 2 && kv[1] %in% names(defaults)) defaults[[kv[1]]] <- kv[2]
  }
  stopifnot(defaults$soil_rule %in% c("paired", "any"))
  defaults$methods <- strsplit(defaults$methods, ",")[[1]]
  stopifnot(all(defaults$methods %in% c("bray", "jaccard", "wunifrac", "uunifrac")))
  defaults
}

sandbox_out <- function(soil_rule) {
  d <- file.path("./output/sandbox_2026-11-02", paste0(soil_rule, "_soil"))
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  d
}

## soil taxa under each rule ####
# paired: soil_taxa_by_isolate() unchanged (> 1 read in the isolate's matched bulk soil; the two
#   isolates with failed soil libraries get no exclusion).
# any: ASVs with > 1 read in at least one INVAM bulk-soil sample, applied to every isolate
#   (including the two with failed soil libraries). NEON soils are not used.
soil_taxa_for_rule <- function(soil, isolates, rule) {
  if (rule == "paired") return(soil_taxa_by_isolate(soil, isolates))
  so <- otu_matrix(soil)
  any_taxa <- colnames(so)[colSums(so > 1) > 0]
  sapply(unique(isolates), function(i) any_taxa, simplify = FALSE)
}

## bacterial ASV tree (fixed input) ####
# NJ tree built from the DECIPHER alignment on the MAFFT web server (R/06). Rooted, binary,
# 9,741 tips = all spore-pool ASVs, no negative branch lengths. Read from the archived physeq object.
load_bacterial_tree <- function() {
  phyloseq::phy_tree(readRDS("./data/archive/physeq_objects_pre-rebuild/clean_physeq_object_w_tree.RDS"))
}

## UniFrac on a pools x ASVs count matrix ####
# rbiom::bdiv_distmat() takes taxa as rows; normalized weighted UniFrac (proportions) or unweighted.
# The tree is pruned to the matrix's ASVs; output is reordered to the matrix's row order.
unifrac_dist <- function(M, tree, weighted) {
  M <- M[, colSums(M) > 0, drop = FALSE]
  tr <- ape::keep.tip(tree, colnames(M))
  d <- as.matrix(rbiom::bdiv_distmat(t(M), bdiv = "unifrac", weighted = weighted, normalized = TRUE,
                                     tree = tr, cpus = 2))
  as.dist(d[rownames(M), rownames(M)])
}
