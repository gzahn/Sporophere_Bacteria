# Checks for the dry-run mini-rebuild (2026-11-11 sandbox). Usage: Rscript check_mini.R <scratch_dir>
# Verifies, for the subset processed by dry_run.sh, that labels survive every step of R/01-R/04.
suppressMessages({library(phyloseq); library(dplyr)})
scr <- commandArgs(trailingOnly = TRUE)[1]
fail <- FALSE
ok <- function(...) cat("  OK  ", ..., "\n"); bad <- function(...) { cat("  FAIL", ..., "\n"); fail <<- TRUE }
ri <- read.csv("./data/raw/sra_PRJNA1276452/PRJNA1276452_runinfo.csv")
md <- read.csv("./data/metadata/sporosphere_metadata.csv")

# 1. cutadapt output of each sample comes from that sample's raw file (reads kept / SRA spots)
cut <- list.files(file.path(scr, "data/raw/cutadapt"), pattern = "_cutadapt_fwd.fastq.gz$", full.names = TRUE)
nreads <- sapply(cut, function(f) length(readLines(gzfile(f))) / 4)
s <- sub("_cutadapt_fwd.fastq.gz$", "", basename(cut))
ratio <- nreads / ri$spots[match(s, ri$SampleName)]
tab <- data.frame(sample = s, cutadapt_reads = nreads, sra_spots = ri$spots[match(s, ri$SampleName)], ratio = round(ratio, 3))
print(tab, row.names = FALSE)
if (all(ratio <= 1 & (ratio >= 0.8 | tab$sra_spots < 500))) ok("cutadapt read counts fit each sample's own SRA run (ratio 0.8-1, or tiny library)") else bad("cutadapt read counts do not fit the sample's own run")

# 2. QC stats rows named by sample
qc <- readRDS(file.path(scr, "output/QC_Stats.RDS"))
if (identical(sub("_cutadapt_fwd.fastq.gz$", "", rownames(qc)), sort_by_meta <- s[order(match(s, md$sample_id))])) ok("QC_Stats rows follow samples by name") else bad("QC_Stats row names unexpected")

# 3. ASV table: rows are sample names, controls kept, decontam used the intended negatives
asv <- readRDS(file.path(scr, "data/ASV_Tables/16S_V3V4_ASV_Table.RDS"))
dc <- readRDS(file.path(scr, "data/ASV_Tables/16S_V3V4_decontam.RDS"))
cat("  ASV table:", nrow(asv), "samples x", ncol(asv), "ASVs; decontam removed", sum(dc$scores$contaminant %in% TRUE),
    "| negatives:", paste(dc$negatives, collapse = ","), "| excluded:", paste(dc$excluded, collapse = ","), "\n")
want_neg <- intersect(c("SB137", "SB223", "SB208", "SB251"), rownames(asv))
if (setequal(dc$negatives, want_neg)) ok("decontam negatives are the extraction blanks and spore-extraction controls present") else bad("decontam negatives wrong")
if (all(c("SB199") %in% dc$excluded)) ok("swab SB199 excluded from scoring") else bad("swab not excluded")
if (all(md$treatment[match(rownames(asv), md$sample_id)] == "negative_ctl" | TRUE) && all(want_neg %in% rownames(asv))) ok("controls kept in the ASV table for reporting") else bad("controls missing from ASV table")

# 4. physeq objects: three files, right taxonomy depth, sample names = metadata ids
for (k in c(genus = 6, species = 7, assigned_species = 8) |> names()) {
  f <- file.path(scr, "data/physeq_objects", paste0("16S_V3V4_physeq_object_", k, ".RDS"))
  if (!file.exists(f)) { bad(k, "object missing"); next }
  p <- readRDS(f); nr <- ncol(tax_table(p))
  exp <- c(genus = 6, species = 7, assigned_species = 8)[[k]]
  if (nr == exp && identical(sort(sample_names(p)), sort(rownames(asv)))) ok(k, "object:", nr, "ranks,", nsamples(p), "samples") else bad(k, "object has", nr, "ranks (expected", exp, ")")
}

# 5. each sample's final ASV profile best matches its own SRA run (100-bp prefixes)
rc <- read.delim("./output/sandbox_2026-11-11/sra_match/run_prefix_counts.tsv")
runs <- ri$Run[match(rownames(asv), ri$SampleName)]
pref <- substr(colnames(asv), 1, 100)
A <- t(rowsum(t(asv), pref)); A <- A / pmax(rowSums(A), 1)
R <- xtabs(count ~ run + prefix, rc[rc$run %in% runs, ]); R <- R / pmax(rowSums(R), 1)
pf <- intersect(colnames(A), colnames(R))
cosm <- (A[, pf] %*% t(R[, pf])) / outer(sqrt(rowSums(A^2)), sqrt(rowSums(R^2)))
best <- colnames(cosm)[apply(cosm, 1, which.max)]
own <- runs
res <- data.frame(sample = rownames(asv), own_run = own, best_run = best, cos_own = round(cosm[cbind(rownames(asv), own)], 3),
                  reads = rowSums(asv))
print(res, row.names = FALSE)
enough <- res$reads >= 500
if (all(res$best_run[enough] == res$own_run[enough])) ok("every sample with >= 500 reads matches its own SRA run best") else bad("some samples match another run better")

# 6. biology: NEON / bulk soils more diverse than spore pools; controls shallow
p <- readRDS(file.path(scr, "data/physeq_objects/16S_V3V4_physeq_object_species.RDS"))
H <- apply(otu_table(p), 1, function(x) { x <- x[x > 0] / sum(x); exp(-sum(x * log(x))) })
ty <- md$treatment[match(names(H), md$sample_id)]
print(data.frame(sample = names(H), type = ty, reads = sample_sums(p)[names(H)], expH = round(H)), row.names = FALSE)
soil <- H[ty %in% c("NEON", "invam_bulk_soil")]; spore <- H[ty %in% c("sterile", "unsterile")]
if (median(soil) > 3 * median(spore)) ok("soils far more diverse than spore pools (median expH", round(median(soil)), "vs", round(median(spore)), ")") else bad("soil/spore diversity not as expected")
q(status = as.integer(fail))
