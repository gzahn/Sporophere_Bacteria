# Link the SRA downloads to the raw-file paths the pipeline expects (2026-11-11, corrected).
# SRA's own sample labels are CORRECT: the submitted raw files carried the right names. The apparent
# mismatch came from our pipeline: remove_primers() paired list.files()-sorted (alphabetical) N-filtered
# inputs with metadata-ordered (numeric) cutadapt output names, so every local cutadapt file, and all
# results built on them, carried another sample's label (local "SB<num[i]>" = raw "SB<lex[i]>").
# Confirmed independently: under SRA labels NEON soils are the most diverse samples and negative controls
# have 61-6,231 reads; under local labels NEON soils look like spores and a DNA-extraction blank has 234k.
# Mapping: ./data/raw/<fwd_fp_raw basename> -> sra_PRJNA1276452/<Run whose SampleName == sample_id>_1/2.
# Relative symlinks; originals untouched; refuses to overwrite.
m <- read.csv("./data/metadata/sporosphere_metadata.csv", check.names = FALSE)
ri <- read.csv("./data/raw/sra_PRJNA1276452/PRJNA1276452_runinfo.csv")
x <- merge(m[, c("sample_id", "fwd_fp_raw", "rev_fp_raw", "sra_run")], ri[, c("SampleName", "Run", "BioSample")],
           by.x = "sample_id", by.y = "SampleName")
stopifnot(nrow(x) == 255, !anyNA(x$fwd_fp_raw), !anyDuplicated(x$fwd_fp_raw), !anyDuplicated(x$Run),
          all(x$sra_run == x$Run))   # metadata sra_run agrees with SRA
for (i in seq_len(nrow(x))) for (rd in 1:2) {
  dest <- if (rd == 1) x$fwd_fp_raw[i] else x$rev_fp_raw[i]
  src <- file.path("sra_PRJNA1276452", sprintf("%s_%d.fastq.gz", x$Run[i], rd))
  stopifnot(file.exists(file.path("./data/raw", src)), !file.exists(dest))
  file.symlink(src, dest)
}
write.csv(x, "./data/raw/sra_PRJNA1276452/sample_to_run_links.csv", row.names = FALSE)
cat("linked", nrow(x), "samples (", 2 * nrow(x), "files ) by SRA SampleName\n")
