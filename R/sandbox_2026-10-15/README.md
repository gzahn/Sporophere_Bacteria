# Sandbox analyses (2026-10-15)

Exploratory and validation analyses from a review session with Claude Code. They were run outside the main pipeline and left the numbered scripts in `R/` untouched, so they can be folded into the repository rewrite before submission. Details and every result are in `PROMPT_ACTION_LOG.md` (entries 2026-10-15 a to p).

Run everything from the repository root. All R scripts read the saved phyloseq objects in `data/physeq_objects/`, which were built by the current `R/07_Core_Sporosphere_Microbiome.R`. That script still has the soil-filter issue described in the log, so the numbers will shift a little once script 07 is fixed.

**Shared method.** Most trait tests use the same approach: a pool-level PERMANOVA (pseudo-F computed from a Gower-centred distance matrix) with an **isolate-block permutation**. Trait values are shuffled among isolates, so every pool from an isolate moves together, optionally restricted within AMF family or genus. Because traits are species-level TraitAM values, this is the trait-database analogue of the fourth-corner problem (Dray & Legendre 2008; ter Braak et al. 2012).

## Scripts and what they support

| Script | What it does | Results it supports |
|---|---|---|
| `inspect.R`, `inspect2.R`, `inspect3.R` | First audit of the saved objects. Demonstrates the envfit `ord$values` bug, runs isolate-level PERMANOVA (Jaccard, Bray, Aitchison) and summarises trait structure | Envfit bug; ornamentation is zero for 11/17 species; host genus effect |
| `blockperm.R` | Free vs isolate-block permutation at pool level | Ornamentation pseudoreplication; wall investment P = 0.005 |
| `lineage_perm.R` | Isolate-block permutation unrestricted, within family and within genus; continuous and binary ornamentation | Within-family control; binary ornamentation null |
| `sensitivity.R` | Drop-one-ornamented-isolate test and *R. clarus* set to 0 | Drop-one sensitivity table |
| `orn_threshold.R` | Ornamentation coded as 3-class, ≥ 2 µm vs rest, and rank | Threshold effect (≥ 2 µm), rank null, robust without *R. clarus* |
| `bullet_checks.R` | Presence-absence ornamentation, host genus (isolate-block), raw sterile vs unsterile compartment test, dispersion | Raw pools show no sterilization effect; dispersion check |
| `label_swap.R` (+ `label_swap_results.RDS`) | Reproduces the R/07 compartment derivation, then shuffles sterile/unsterile labels within isolate 999 times | Surface trait signal beats shuffled labels; dispersion difference comes from the subtraction |
| `raw_traits.R` | Trait tests on raw unsterile and sterile pools (no subtraction) | Trait signal in unsterile pools only |
| `sterilization_efficacy.R` | Tests whether sterilization was less effective on ornamented spores (4 tests) | Sterilization-failure alternative not supported |
| `fidelity_host.R`, `fidelity_taxon_fisher.R` | Fidelity with groups = host (AMF species/isolate), compared between compartments | Compartments equally host-specific |
| `rf_core_glom.R` | Random forest with leave-one-species-out CV (derived vs raw), core-richness diagnostics, Glomeribacter per-ASV detail | RF and core richness dropped; Glomeribacter genotypes |
| `glom_detail.R` | Glomeribacter reads by sample and tube order, plus negative controls | Glomeribacter detections (contamination ruled out with SeqCoast plate map) |
| `glom_v4_extract.R` → `glom_v4.tsv` | Trims Glomeribacter ASVs to the V4 region | Input for the SRA comparison |
| `download_lastovetsky_sra.sh` | Downloads forward reads for Lastovetsky et al. 2024 (PRJNA986508) into `data/raw/lastovetsky2024_sra/` (gitignored) | Input for the SRA comparison |
| `match_v4.py`, `kmer_v4.py`, `cagg_variants.py`, `compare_variants.py` | Search their reads for our Glomeribacter V4 sequences (exact, k-mer, dereplicated variants) | Their CaGg is 97% identical to ours in V4; our genotype is absent |
| `glom_mycoplasma_cooccurrence.R` | Glomeribacter vs Mycoplasmatales co-occurrence | CaGg co-occurs with candidate CaMg (Fisher P = 0.001) |
| `sporosphere_review_for_chatgpt.md` | Early-session audit write-up shared with ChatGPT | Historical; predates the corrected analyses |

Python scripts run with `python3 -I <script> <args>`. The argument order is given in each docstring.

## Dependencies
R: phyloseq, vegan, permute, dplyr, tidyr, microbiome, ranger, Fidelity (github.com/gzahn/Fidelity), readxl. Python 3 standard library only. Shell: curl.
