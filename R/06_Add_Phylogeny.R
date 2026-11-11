# BACTERIAL ASV PHYLOGENY ####
# Minimum-evolution tree of every ASV in the spore-pool object, used for weighted and unweighted
# UniFrac (unifrac_dist() in R/functions.R). Rebuilt in R on 2026-11-09 after the R/05 taxonomy-filter
# fix; it replaces the earlier NJ tree built on the MAFFT web server (recoverable from git tag
# pre-r05-fix-2026-11-04).
#
# Recipe:
#   1. ASVs aligned as RNA with DECIPHER::AlignSeqs(). The amplicons are DNA copies of the 16S rRNA
#      gene; passing an RNAStringSet lets DECIPHER use predicted rRNA secondary structure when placing
#      gaps, which improves alignment of structured non-coding RNA (Wright 2020, RNA 26:531-540).
#   2. AdjustAlignment() to shift gaps into a more parsimonious arrangement.
#   3. DECIPHER::Treeline() balanced minimum evolution (method = "ME", the DECIPHER default), which the
#      DECIPHER documentation reports performs best on benchmarks from real genes and is the fastest
#      optimized method. Distances (and therefore branch lengths) are TN93+F-corrected: uncorrected
#      Hamming distances, the default, saturate and shorten long branches, which matters for
#      UniFrac. TN93+F is the most general correction DistanceMatrix() offers (GTR is not available
#      for pairwise distances) and is DECIPHER's own fallback for ML starting trees. The search is
#      capped at maxIterations = 10 (default 400): the uncapped 2026-11-05 run converged at round 172
#      after 59 h (one round is ~20 min on one core with 13,266 ASVs), and the tree length at round 7
#      was already within 0.2% of the final one, so later rounds buy little UniFrac can see. An iteration
#      cap keeps the seed reproducible; maxTime would not (DECIPHER documentation). Other Treeline
#      arguments at defaults. ML (GTR+G4) was tried first on 2026-11-04 and abandoned: 12 of 60
#      capped search rounds took 20 h.
#   4. Midpoint rooting (Treeline root = 0). Normalized weighted UniFrac depends on root-to-tip
#      distances, so the rooting rule is fixed here and stated in the Methods.
#
# Usage (from the repository root):
#   Rscript R/06_Add_Phylogeny.R                # full tree
#   Rscript R/06_Add_Phylogeny.R --subset=2000  # timing test on a random subset; writes to the scratch
#                                               # path given by --outdir, never to data/phylogeny/
#   Rscript R/06_Add_Phylogeny.R --outdir=DIR   # write outputs to DIR (default data/phylogeny)
# In run_pipeline.sh the tree is rebuilt only if data/phylogeny/bacterial_ASV_tree_ME.rds is missing.

# SETUP ####
library(phyloseq); packageVersion("phyloseq")
library(Biostrings); packageVersion("Biostrings")
library(DECIPHER); packageVersion("DECIPHER")
library(ape); packageVersion("ape")

set.seed(666)

## arguments ####
args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^--", name, "="), "", hit) else default
}
n_subset <- as.integer(arg_value("subset", NA))
outdir <- arg_value("outdir", "./data/phylogeny")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# at most 8 cores, so the machine stays usable during the work day (Geoff, 2026-11-09)
nproc <- min(8, parallel::detectCores())

## sequences ####
ps <- readRDS("./data/physeq/spore_pools.RDS")
seqs <- taxa_names(ps) # taxa names are the ASV sequences
ids <- paste0("ASV_", seq_along(seqs)) # short labels for alignment and Newick; mapped back below
names(seqs) <- ids

if (!is.na(n_subset)) {
  keep <- sort(sample(seq_along(seqs), n_subset))
  seqs <- seqs[keep]
  message("Timing test on ", length(seqs), " randomly chosen ASVs")
}

# ALIGNMENT ####
t0 <- Sys.time()
rna <- RNAStringSet(DNAStringSet(seqs))
aln <- AlignSeqs(rna, processors = nproc, verbose = FALSE)
aln <- AdjustAlignment(aln, processors = nproc)
t_aln <- difftime(Sys.time(), t0, units = "mins")
message("Alignment: ", length(aln), " sequences x ", width(aln)[1], " columns in ", round(t_aln, 1), " min")
# saved at once so a later failure cannot cost the alignment
saveRDS(aln, file.path(outdir, "bacterial_ASV_alignment_RNA.rds"))

# TREE ####
t1 <- Sys.time()
dend <- Treeline(myXStringSet = aln, method = "ME", model = "TN93+F", root = 0,
                 minIterations = 10, maxIterations = 10, # Treeline requires min <= max (default min 40)
                 processors = nproc, verbose = TRUE)
t_tree <- difftime(Sys.time(), t1, units = "mins")
message("Tree: ", round(t_tree, 1), " min")
# raw dendrogram (ASV_n labels) saved before any conversion: the 2026-11-05 run lost a finished
# 59-hour tree to an export error because the dendrogram existed only in memory
saveRDS(dend, file.path(outdir, "bacterial_ASV_tree_ME_dendrogram.rds"))

# dendrogram -> Newick -> ape phylo (labels are ASV_n, so no quoting is needed)
nwk_tmp <- tempfile(fileext = ".nwk")
WriteDendrogram(dend, file = nwk_tmp, quote = "")
tree <- read.tree(nwk_tmp)
stopifnot(is.rooted(tree), setequal(tree$tip.label, names(seqs)))

# replace ASV_n labels with the sequences, matching taxa_names() of the physeq objects
tree$tip.label <- unname(as.character(seqs[tree$tip.label]))

# EXPORT ####
saveRDS(tree, file.path(outdir, "bacterial_ASV_tree_ME.rds"))
write.tree(tree, file.path(outdir, "bacterial_ASV_tree_ME.nwk"))
writeLines(c(paste("Built", format(Sys.time()), "with R/06_Add_Phylogeny.R"),
             paste("ASVs:", length(seqs), "| alignment columns:", width(aln)[1]),
             paste("Method: Treeline ME, TN93+F distances, maxIterations = 10", "| processors:", nproc),
             paste("Alignment minutes:", round(as.numeric(t_aln), 1),
                   "| tree minutes:", round(as.numeric(t_tree), 1)),
             "", capture.output(sessionInfo())),
           file.path(outdir, "bacterial_ASV_tree_ME_sessionInfo.txt"))
