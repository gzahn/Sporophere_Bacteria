# SRA corrections for BioProject PRJNA1276452: none needed

Updated 2026-11-11, replacing an earlier version of this file that listed 254 runs to re-link. **That version was wrong and should not be sent to NCBI.**

The SRA runs are linked to the correct BioSamples. The submitted read files carried the right sample names, and the `sra_run` and `sra_biosample` columns of `data/metadata/sporosphere_metadata.csv` agree with SRA for all 255 runs.

The mismatch came from our own pipeline. In `remove_primers()` (`R/functions.R`, used by `R/01_Trim_Adaptors.R`), the N-filtered input files were re-listed with `list.files()`, which sorts them alphabetically (SB1, SB10, SB100, …), and were paired with cutadapt output names in metadata order (SB1, SB2, SB3, …). Every local cutadapt file except SB1's therefore carried another sample's name, and everything built on those files inherited the wrong labels.

Two checks independent of either label set confirm that SRA is right and the local labels were scrambled:

| Check | Under SRA labels | Under the old local labels |
|---|---|---|
| NEON soils, median effective number of sequence variants | 304 (the most diverse samples) | 13 (spore-like) |
| Negative controls, reads per library | 61 to 6,231 (median of all runs 37,964) | up to 233,952 (a DNA-extraction blank) |

Samples SB184, SB194 and SB201 have no sequence data, on SRA or locally.
