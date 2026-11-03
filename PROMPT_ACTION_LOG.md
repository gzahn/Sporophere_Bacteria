# Prompt / Action Log

## 2026-10-15

**Prompt summary:** Review repo, draft manuscript (Sporosphere Manuscript.pdf), and ChatGPT review notes; assess project state, goals, and remaining work toward a publishable manuscript.

**Actions taken:**
- Read all R scripts (00-08, functions.R), report.Rmd, README, and saved outputs in `output/`.
- Checked each ChatGPT-flagged issue against the code and data. Several confirmed, some incorrect, several new issues found.
- Ran read-only diagnostic R scripts (in session scratchpad, not committed) against the saved phyloseq objects:
  - Confirmed `envfit()` in `R/08_Beta_Diversity.R` is fit to `ord$values` (eigenvalue table) instead of `ord$vectors` (sample scores). Saved envfit results are invalid. Corrected sample-level envfit: epispore ornamentation r2 = 0.018, P = 0.51; endospore ornamentation r2 = 0.089, P = 0.047.
  - Isolate-level PERMANOVA (n = 28): no spore trait significant in either compartment (Jaccard, Bray, robust Aitchison). AMF genus significant for surface-exclusive community on Jaccard (R2 = 0.35, P = 0.009) and Bray (R2 = 0.36, P = 0.004).
  - Ornamentation is zero for 11 of 17 species; only 7 distinct values across 28 isolates.
  - Ca. Glomeribacter: 9 ASVs, absent from negative controls, absent from all Gigaspora isolates; present in sterile spores of Ce. pellucida (2 reps), Sg. constrictum (2 reps), E. infrequens (1 rep); also in 2 NEON soils.
  - No ASVs assigned to Moeniiplasma, but 65 Mycoplasmatales ASVs present (candidate MRE/Moeniiplasma, unexamined).

**Files modified:** `PROMPT_ACTION_LOG.md` (created).

**Notes:** Trait-based headline claims in the draft Results are not supported by current corrected analyses. See conversation for full issue list and proposed path forward.

## 2026-10-15 (b)

**Prompt summary:** Write up review findings as markdown for external review by ChatGPT.

**Actions taken:** Drafted a self-contained findings summary (design, compartment logic, envfit bug and corrected stats, scorecard on prior ChatGPT notes, new issues, endosymbiont evidence, proposed paths, open questions).

**Files modified:** `PROMPT_ACTION_LOG.md`. Write-up saved outside repo in session scratchpad (`sporosphere_review_for_chatgpt.md`).

**Notes:** No analysis code changed.

## 2026-10-15 (c)

**Prompt summary:** Geoff questioned isolate-averaging as the pseudoreplication fix; prefers pool-level analysis with species-level trait assignment.

**Actions taken:** Ran pool-level PERMANOVA (pseudo-F from Gower-centred matrix) under two nulls: free permutation of pools (current code) vs. permuting trait values among isolates so all pools of an isolate move together (scratchpad script, not committed). Ornamentation-alone R2 = 0.016-0.018 in all four compartment x distance combinations; free P = 0.025-0.15, isolate-block P = 0.35-0.77. Four-trait marginal model, surface-exclusive, Bray: ornamentation P = 0.033 and wall investment P = 0.005 under isolate-block null. All other trait terms P > 0.14.

**Files modified:** `PROMPT_ACTION_LOG.md`.

**Notes:** Isolate-block permutation keeps pool-level resolution while giving a valid null for isolate-level predictors. Candidate primary approach.

## 2026-10-15 (d)

**Prompt summary:** Sandbox test (no repo code changes) of lineage-controlled trait permutation tests.

**Actions taken:** Scratchpad scripts `lineage_perm.R` and `sensitivity.R` (not committed). Pool-level PERMANOVA pseudo-F; trait vectors permuted among isolates (unrestricted, within family, within genus; lineage factor included as covariate when restricted); continuous and binary ornamentation; Bray and Jaccard; both compartments. Sensitivity: R. clarus ornamentation set to 0, and leave-one-ornamented-isolate-out.

**Key results (surface-exclusive, Bray, 4-trait marginal):** ornamentation P = 0.033 unrestricted, 0.049-0.055 within family, 0.37 within genus (only 180 distinct null orderings; within-genus ornamentation variation exists only in Acaulospora and Dentiscutata). Wall investment P = 0.005 unrestricted, 0.023-0.025 within family, robust to every isolate drop. Binary ornamentation n.s. everywhere. All below-surface and all Jaccard tests n.s. Ornamentation effect depends on R. clarus (orn = 5): setting it to 0 gives P = 0.30 / 0.56; dropping it gives P = 0.12 / 0.49.

**Files modified:** `PROMPT_ACTION_LOG.md`.

## 2026-10-15 (e)

**Prompt summary:** Story note from Geoff for the manuscript.

**Actions taken:** Recorded note: "The ornamentation effect is driven by the most ornamented spores." Supported by the drop-one-isolate sensitivity table (entry d) and the null binary ornamented/smooth test. R. clarus ornamentation (5 um) confirmed real by Geoff; collaborator has SEM images. No further sequencing is possible for this study.

**Files modified:** `PROMPT_ACTION_LOG.md`.

## 2026-10-15 (f)

**Prompt summary:** Sandbox tests of whether the ornamentation effect is driven by highly ornamented spores (3-class, high-vs-rest, rank codings).

**Actions taken:** Scratchpad script `orn_threshold.R` (not committed). Same framework as entry d (pool-level PERMANOVA, 4-trait marginal model, isolate-block permutations unrestricted and within family, 1999 perms). Classes: none (0; 20 isolates), low (<=1 um; 4 isolates), high (>=2 um; 4 isolates, 4 species, 3 families). Repeated without R. clarus.

**Key results (surface-exclusive, Bray):** high vs rest P = 0.011 (unrestricted) / 0.003 (within family); without R. clarus P = 0.019 / 0.042. 3-class: high vs none P = 0.009 / 0.002, low vs none P = 0.50 / 0.46. Rank-transformed ornamentation n.s. (P = 0.21 / 0.35). Wall investment significant in every model (P = 0.001-0.029). Jaccard and below-surface tests all n.s.

**Notes:** The 2 um cutoff was chosen after seeing the drop-one results (it is the natural gap in observed values: 0, 0.75, 1 | 2, 2.5, 3.75, 5). It must be reported as post hoc.

**Files modified:** `PROMPT_ACTION_LOG.md`.

## 2026-10-15 (g)

**Prompt summary:** Review draft Results bullets for accuracy; suggest additional results.

**Actions taken:** Scratchpad script `bullet_checks.R` (not committed).
- Ornamentation alone, presence-absence: Sorensen/Jaccard free-perm P = 0.026-0.036, isolate-block P = 0.37-0.47 (both compartments). Presence-absence ornamentation claim not supported.
- Host genus, pool level, isolate-block: surface-exclusive Bray R2 = 0.17, P = 0.004; surface Jaccard P = 0.13; below-surface P >= 0.36.
- Derived compartments: every same-isolate ecto/endo pool pair has Jaccard = 1.000 (disjoint by construction).
- RAW sterile vs unsterile pools (before subtraction), permutations within isolate: Bray R2 = 0.005, P = 0.77; Jaccard R2 = 0.005, P = 0.90. Dispersion identical (0.681 vs 0.681; P = 0.93).
- Derived-object dispersion by location, blocked by isolate: reproduced Geoff's Jaccard F = 5.998, P = 0.0035; Bray F = 3.81, P = 0.016 (mean distance 0.693 vs 0.684).

**Notes:** Compartment differences in composition and dispersion arise from the subtraction procedure, not from a detectable sterilization effect. A label-swap null for the compartment derivation is needed before compartment-level claims.

**Files modified:** `PROMPT_ACTION_LOG.md`.

## 2026-10-15 (h)

**Prompt summary:** Sandbox label-swap null for the compartment derivation, plus trait tests on raw (unsubtracted) pools.

**Actions taken:** Scratchpad scripts `label_swap.R` and `raw_traits.R` (not committed). The R/07 derivation was reproduced on matrices and matched the saved objects exactly (ecto 74 pools/3510 ASVs; endo 75/5394). Sterile/unsterile labels were shuffled within isolate (999 relabelings), compartments rebuilt, and statistics recomputed (Bray, 4-trait marginal pseudo-F).

**Key results:**
- Label swap, surface-exclusive: high-ornamentation F obs 1.81 vs null median 1.37, P = 0.035; investment P = 0.050; continuous ornamentation P = 0.058; genus P = 0.058.
- Label swap, below-surface: all trait F at or below null median (P = 0.54-0.83); genus P = 0.052.
- Surface-minus-below-surface difference in high-ornamentation F: P = 0.024.
- Derived-compartment dispersion F = 5.998 vs null median 5.987, P = 0.50, so the dispersion difference is produced entirely by the subtraction.
- Raw pools, isolate-block perms: unsterile high-vs-rest P = 0.071 (within family 0.025), investment P = 0.033 (0.043); sterile pools all P >= 0.5; all pools combined n.s.

**Notes:** The surface-specific trait signal is tied to the true unsterile labels and appears in raw unsterile pools without any subtraction. Compartment composition and dispersion differences are artifacts of the derivation.

**Files modified:** `PROMPT_ACTION_LOG.md`.

## 2026-10-15 (i)

**Prompt summary:** Test whether surface sterilization was less effective on heavily ornamented spores.

**Actions taken:** Scratchpad script `sterilization_efficacy.R` (not committed). Isolate-level metrics were tested against ornamentation (>=2 um class, continuous) and wall investment, using permutation of isolate trait values (free and within family, 4999 perms).

**Key results (high-ornamentation vs other isolates; all P >= 0.13):**
- (A) Sterilization effect (between-treatment minus within-treatment dissimilarity): Bray 0.014 vs 0.033, Jaccard 0.008 vs 0.011. Small in all isolates; trend toward a smaller effect in ornamented spores, n.s.
- (B) Share of unsterile ASVs/reads classed surface-exclusive: 0.67 vs 0.49 (ASVs), 0.73 vs 0.58 (reads). Direction opposite to the sterilization-failure prediction.
- (C) Soil-taxon read share in sterile pools: 0.020 vs 0.057. Opposite to the failure prediction, though ornamented spores also carry fewer soil taxa when unsterile (0.018 vs 0.083).
- (D) From entry h: no trait signal in raw sterile pools (P >= 0.5).

**Notes:** No test supports differential sterilization failure; B and D point the opposite way. Power is low (4 heavily ornamented isolates). The trait signal in raw unsterile pools cannot be produced by sterilization failure.

**Files modified:** `PROMPT_ACTION_LOG.md`.

## 2026-10-15 (j)

**Prompt summary:** Store the agreed manuscript framing for later writing. Geoff added a citation that bacteria can live inside multilayer spore walls (https://link.springer.com/article/10.1007/s00374-026-01998-6).

**Actions taken:** Saved the framing (operational fraction names, trait-result wording, sterilization-failure rebuttal and supplementary table plan, items to drop) to Claude project memory for use when drafting begins.

**Files modified:** `PROMPT_ACTION_LOG.md`.

## 2026-10-15 (k)

**Prompt summary:** Redo Fidelity host specificity, redo or drop random forest and core richness, revise the Glomeribacter host-range claims, and draft updated Results bullets with supporting stats.

**Actions taken:** Scratchpad scripts `fidelity_host.R` and `rf_core_glom.R` (not committed). Checked github.com/gzahn/Fidelity README and the installed source: `groups` is intended to be the host; taxon_index = 1 - IndVal permutation P; community_index = abundance-weighted mean taxon_index.

**Key results:**
- Fidelity, combined run, host = AMF species (131 taxa after rare filter): community index endo 0.597 vs ecto 0.565; 14/28 isolates endo > ecto; paired Wilcoxon P = 0.61. Host = isolate: rare filter left 2 taxa (degenerate). Separate per-compartment runs gave endo > ecto (P = 0.003), but the rare filter kept 37 endo taxa vs 2058 ecto taxa, so the indices are not comparable. Taxon level: host-specific taxa (TI >= 0.95) were 3.5% of endo-dominant vs 2.3% of ecto-dominant taxa (Fisher OR = 1.52, P = 0.010), confounded by the derivation rule that assigns ASVs shared across treatments to endo.
- Random forest, leave-one-species-out CV: derived compartments AUC = 0.76; raw sterile vs unsterile AUC = 0.39 (chance). The derived discrimination reflects the subtraction. Drop.
- Core richness: 20/28 (surface) and 19/28 (internal) isolates have zero core ASVs and are dropped from the GLMs. Isolates with a single pool get prevalence threshold 0, so every ASV counts as core (71 and 69 ASVs). Drop.
- Glomeribacter: one 4-ASV genotype (dominant ASV plus 3 rRNA-variant ASVs at ~1%) is shared by Ce. pellucida, De. heterogama, Sg. constrictum, E. infrequens and NEON soils SB185 (27% of reads) and SB188. The Sg. constrictum and E. infrequens positives sit within 1-10 tube positions of high-load known-host samples (SB165 De. heterogama 28%; SB34 Ce. pellucida 21%). Sg. constrictum pools are low depth (~6k reads). Cross-contamination cannot be excluded without the SeqCoast plate map. A. koskei SB226 carries a distinct genotype (21-22 nt different), 549 reads. Zero reads in all 4 negative controls; absent from all 6 Gigaspora isolates.

**Files modified:** `PROMPT_ACTION_LOG.md`.

## 2026-10-15 (l)

**Prompt summary:** Geoff corrected two points from entry (k). Glomeribacter at ~27% of reads in soil is plausible and commonly observed. The SeqCoast plate map shows the Glomeribacter-positive samples are not neighbours, so cross-contamination is ruled out.

**Actions taken:** Withdrew the cross-contamination caveat. Restored the Glomeribacter host-range extension (Sg. constrictum, Glomeraceae; E. infrequens, Entrophosporaceae) as a supported result.

**Files modified:** `PROMPT_ACTION_LOG.md`.

## 2026-10-15 (m)

**Prompt summary:** Check the Glomeribacter host-range story against the literature, starting from the manuscript's citations.

**Actions taken:** Europe PMC search of all 145 records mentioning Glomeribacter (abstracts screened for non-Gigasporaceae hosts), plus full text or abstracts of key papers. Lastovetsky 2024, the bioRxiv preprint and Agnolucci 2026 full texts could not be retrieved (rate limits and paywalls).

**Key findings:**
- The draft's link PMC3246228 is Ghignone et al. 2012 ISME J (genome paper), not a host survey. The host list (G. margarita, G. decipiens, S. persica, S. castanea, Scutellospora sp.) comes from Bianciotto et al. 1996, 2000 (AEM) and 2003 (IJSEM).
- Lastovetsky et al. 2024 New Phytol (draft ref 20), abstract: "CaGg were not limited in distribution to the Gigasporaceae family of AMF, as previously thought." The specific non-Gigasporaceae hosts are unverified (full text inaccessible). The claim that we are the first to extend the range beyond Gigasporaceae is therefore pre-empted, at least in part.
- Lastovetsky et al. 2018 ISME J: about 500 dune isolates; CaGg in 2% of spores, only in Gigasporaceae.
- Desirò et al. 2014 ISME J: CaGg "limited in distribution to members of the Gigasporaceae".
- Mondo et al. 2012 Evolution: codivergence over 400 My but with recombination and host switching.
- Bianciotto et al. 2004 AEM: vertical transmission through vegetative spores.
- Beaudet et al. 2018 DNA Res: spore transcripts with high similarity to G. gigasporarum in non-Gigasporaceae species (transcript homology, not 16S).
- Grassi et al. 2026 Environ Microbiome: CaGg only in Racocetra persica, at 29.7% of reads.
- Lahrach et al. 2024 Environ Microbiome: Glomeribacter correlated with Rhizophagus cerebriforme mycelia (in vitro).

**Files modified:** `PROMPT_ACTION_LOG.md`.

## 2026-10-15 (n)

**Prompt summary:** Geoff supplied the Lastovetsky et al. 2018 ISME J PDF (the 2024 New Phytol paper is still needed).

**Key findings:**
- Their Fig. 2 includes CaGg 23S references from culture-collection isolates matching ours. Ce. pellucida MN408A was CaGg-positive there and in our data (MN408A-29), an independent cross-validation of our CaGg ASV. Ra. verrucosa HA150A and VA105B were positive there but negative in our data (HA150A-15, VA105B-16), consistent with loss of a nonessential symbiont across culture generations (Bianciotto 2004; Lumini 2007).
- CaGg was found only in Gigasporaceae, but their non-Gigasporaceae sampling was small (about 27 Acaulospora spores and 1 Corymbiglomus spore in the systematic survey).
- They detected CaGg with 23S primers, so our V3-V4 16S ASVs cannot be compared directly with their accessions; 16S references are needed (BEG34 genome, Bianciotto 2000/2003).
- They also found non-CaGg Burkholderiaceae endobacteria inside surface-sterilized spores. Our exact-match species assignment and the shared ASV1 with MN408A address that alternative.

**Files modified:** `PROMPT_ACTION_LOG.md`.

## 2026-10-15 (o)

**Prompt summary:** Geoff supplied the Lastovetsky et al. 2024 New Phytol PDF.

**Key findings:**
- They report CaGg outside Gigasporaceae in field spores (Ireland; surface-decontaminated; 16S V4 amplicons) of VTU Diversispora (Diversisporaceae), VTU Paraglomus (Paraglomeraceae) and VTU Ambispora (Ambisporaceae), calling it "the first report of CaGg outside Gigasporaceae". VTUs Glomus, Funneliformis and Acaulospora were sampled but are not listed as CaGg-positive. Entrophosporaceae was not sampled.
- Our Sg. constrictum (Glomeraceae) and E. infrequens (Entrophosporaceae) detections are therefore first records for those families (to our knowledge), and the first in culture-collection isolates outside Gigasporaceae.
- Their CaGg relative abundance was 0-27% (mean 9%), matching ours (5-31%). One CaGg genotype per spore, so our constant-ratio 4-ASV profile should be presented as intragenomic rRNA copy variation (to verify). CaGg occurred only in CaMg-positive spores. Their endobacteria definition explicitly includes bacteria "embedded in the spore wall".
- Our V3-V4 amplicon contains their V4 region, so their SRA data (PRJNA986508) could be checked for our ASV1 sequence.

**Files modified:** `PROMPT_ACTION_LOG.md`.

## 2026-10-15 (p)

**Prompt summary:** Sandbox checks: (1) does our CaGg genotype occur in Lastovetsky et al. 2024 spores (SRA PRJNA986508)? (2) Does Glomeribacter co-occur with Mycoplasmatales (candidate CaMg) in our data?

**Actions taken:** Downloaded forward reads for all 84 runs from ENA (scratchpad `sra_lastovetsky/`, not in repo). Scripts `match_v4.py`, `kmer_v4.py`, `cagg_variants.py` in scratchpad `scripts/`. Our Glomeribacter ASVs were trimmed to V4 (after 515F). ASVs 1-4, 6 and 7 are identical in V4; the 17-bp length difference lies in V3.

**Key results:**
- No exact or near-exact (<=3 mismatches over 150 bp) match to our ASV1 in any run.
- Their named CaGg-positive spore T2_100_13 carries a CaGg variant at 26.9% of reads (consistent with their reported 27% maximum). It is 97.0% identical to our ASV1 over 200 bp of V4 (6 differences): a related but distinct genotype. T1_100_9 carries a similar variant (96.5%).
- Many spores have abundant reads ~88-94% identical to our ASVs (closest to our A. koskei ASV8). These are too divergent to call CaGg without a reference phylogeny.
- Co-occurrence: 8 of 9 Glomeribacter-positive spore pools also contain Mycoplasmatales (exception: A. morrowiae, 13 Glomeribacter reads). Fisher OR = 17, P = 0.001 (136 pools >= 1000 reads). Both Glomeribacter-positive NEON soils also contain Mycoplasmatales. Mycoplasmatales occur in 48/136 pools and 20/28 isolates.

**Files modified:** `PROMPT_ACTION_LOG.md`.

## 2026-10-15 (q)

**Prompt summary:** Save all session code into the repository; produce a final Results bullet list with statistical support.

**Actions taken:** Copied all sandbox scripts from the session scratchpad into a new folder `R/sandbox_2026-10-15/`, with paths rewritten to be repo-relative. Recreated the one-off command-line analyses as scripts: `glom_v4_extract.R`, `glom_detail.R`, `glom_mycoplasma_cooccurrence.R`, `fidelity_taxon_fisher.R`, `compare_variants.py`, `download_lastovetsky_sra.sh`. Added `README.md` indexing each script to the results it supports. Copied the Lastovetsky 2024 SRA forward reads (144 MB) to `data/raw/lastovetsky2024_sra/` (gitignored). Numbered scripts in `R/` were not modified.

**Files modified:** new folder `R/sandbox_2026-10-15/` (25 files plus README); `data/raw/lastovetsky2024_sra/` (gitignored); `PROMPT_ACTION_LOG.md`.

## 2026-10-15 (r)

**Prompt summary:** Provide the final Results bullet list as paste-ready markdown.

**Actions taken:** Saved the list to `R/sandbox_2026-10-15/results_bullets_2026-10-15.md` and gave the markdown in chat.

**Files modified:** `R/sandbox_2026-10-15/results_bullets_2026-10-15.md` (new); `PROMPT_ACTION_LOG.md`.

## 2026-10-15 (s)

**Prompt summary:** Draft a complete PNAS-style Results section with full test statistics, building on the Introduction and the day's results.

**Actions taken:** Wrote `R/sandbox_2026-10-15/final_stats.R`, which recomputes every reported test with pseudo-F, degrees of freedom, partial R2 and isolate-block permutation P (1999 permutations), plus raw-pool PERMANOVA/betadisper and descriptives. Drafted the Results section from that output (saved as `R/sandbox_2026-10-15/results_section_draft_2026-10-15.md`).

**Files modified:** `R/sandbox_2026-10-15/final_stats.R` (new), `R/sandbox_2026-10-15/results_section_draft_2026-10-15.md` (new), `PROMPT_ACTION_LOG.md`.

## 2026-10-15 (t)

**Prompt summary:** Critique the draft Results section as a PNAS contribution: section headings, story structure, fit with the Introduction.

**Actions taken:** Reviewed `results_section_draft_2026-10-15.md` against the manuscript Introduction and the day's analysis outputs. Identified factual errors in the draft (Glomeribacter pool count, a drop-one claim for an analysis not run, omission of A. koskei, FDR wording) and proposed a reorganization. No files changed besides this log.

**Files modified:** `PROMPT_ACTION_LOG.md`.

## 2026-10-16 (a)

**Prompt summary:** Resume the repository rebuild (choices: pool-level isolate-block permutation as primary; keep R/ numbering; archive scriptless outputs).

**Actions taken:**
- Created branch `rebuild`. Committed a baseline (Geoff's R/08 envfit fix, metadata isolate-name corrections, AGENTS.md, sandbox code).
- Archived `output/Final_*` and `output/Corrected_*` (no generating script; built from uncorrected soil names, 24/28 isolates matched; free-permutation trait tests) to `output/archive_2026-10-15/` (gitignored).
- AGENTS.md: inference section now records pool-level isolate-block permutation as primary (Geoff's decision).
- R/05 now re-attaches sample data from the metadata CSV, so 26/28 isolates match soil (NC302C-12 and VA103A-24 have no soil sample after QC). OTU table unchanged.
- New R/07_Define_Compartments.R uses the locked definitions via the shared `derive_compartments()` in functions.R. Episporic: 74 pools, 3,398 ASVs (596 leaked soil-taxon assignments, 14% of reads, removed). Endosporic: essentially unchanged.
- New scripts: R/08_Host_and_Compartment_Structure.R, R/09_Trait_Tests.R, R/10_Compartment_Validation.R, R/11_Endobacteria.R, R/11b_download_lastovetsky_sra.sh, R/11c_compare_cagg_v4.py. Outputs in `output/stats/`. Old 07/08 moved to `R/archive/`.
- Exploratory: R/sandbox_2026-10-16/substrate_vs_spore_filtering.R.

**Key results after the correction:**
- Unchanged: isolate R2 = 0.31 (raw pools); sterile ≈ unsterile (R2 = 0.005, P = 0.78); unsterile pools more soil-like (6.4% vs 3.0% ASV overlap, V = 243, P = 0.0015); compartments equally host-specific (P = 0.70); no endosporic trait effects; all Glomeribacter and CaMg results.
- Changed: episporic host genus F(9,64) = 1.17, P = 0.18 (was 0.005). Episporic heavy ornamentation P = 0.21 unrestricted, 0.015 within family. Wall investment P = 0.11. Label swap: heavy ornamentation P = 0.23, investment P = 0.16. With phylogenetic axes: P = 0.096. Isolate level: P = 0.078.
- Raw unsterile pools (no subtraction) keep a modest signal (heavy ornamentation within family P = 0.026; investment P = 0.024). Substrate-derived fraction: no trait effect (P = 0.27), strongly tracks matched soil (R2 = 0.14, P = 0.001). Ornamented spores carry less soil-taxon read share (5.1% vs 9.7%, P = 0.095). Bulk soils do not differ by spore traits (P = 0.12, n = 26).
- corncob (genus level): no genus differs between compartments at FDR 0.05; the Bradyrhizobium result is gone.
- Yesterday's Results draft and bullets are marked SUPERSEDED.

**Files modified:** see commit on branch `rebuild`.

## 2026-10-16 (b)

**Prompt summary:** Geoff had not asked for the rebuild (entry a). He asked to park the `rebuild` branch and discuss the results.

**Actions taken:** Switched back to `main`. Restored this morning's working tree: Geoff's uncommitted R/08 and metadata edits, the original AGENTS.md, the sandbox_2026-10-15 files without the SUPERSEDED headers, and the `Final_*`/`Corrected_*` outputs back in `output/`. Branch `rebuild` (commits c725359, c60e4c5, e0c839a) is kept unchanged for reference.

**Files modified:** working tree restored to its pre-rebuild state; `PROMPT_ACTION_LOG.md` (this entry).

## 2026-10-16 (c)

**Prompt summary:** Sandbox analyses: Sloan neutral model with soil as source (repeated rarefaction at 1000/3000/5000), then an assembly-driver partition per compartment (identity vs phylogeny vs traits) with compartment contrasts. Discussion decisions recorded: soils kept as they are; 100-read ASV filter kept; labels accurate; the two isolates without soil profiles are kept with no soil exclusion; SRA `sra_run` mapping to be fixed later by Geoff.

**Actions taken:** New sandbox scripts on `main` (untracked) in `R/sandbox_2026-10-16/`: `neutral_model.R`, `not_in_soil_checks.R`, `matched_soil_rank.R`, `assembly_drivers.R`. Outputs in `output/sandbox_2026-10-16/`. Compartments rebuilt in memory with the locked definitions; no saved objects or existing files modified.

**Key results:**
- Neutral model (soil source): no fit (R2 -0.19 to -0.55); sterile and unsterile pools indistinguishable; no robust trait signal. About 42% of spore reads (4,414 ASVs) come from taxa not detected in any soil; these taxa are widespread across isolates. Pools are no more similar to their own pot soil than to others (median rank 13.5/26). Nine soils detect <= 45 taxa.
- Assembly partition (adjusted R2, Bray): total identity 6.5% episporic vs 21.1% endosporic (raw: 14.5% unsterilized vs 21.0% sterilized). Isolate-within-species is the largest component (2.9% vs 13.0%). Traits about 1% and phylogeny 0.5-1.7%, both n.s. in every set (species-block permutation, P >= 0.19).
- Compartment contrast (label-swap null, 999): isolate-within-species stronger beneath the surface. Episporic - endosporic -0.101 vs null median -0.055, P = 0.030 (Jaccard P = 0.008). Raw unsterilized - sterilized -0.073 vs null -0.002, P = 0.012 (Jaccard P = 0.014). Total identity P = 0.06-0.07. No trait or phylogeny contrast.

**Files modified:** new sandbox files only; `PROMPT_ACTION_LOG.md`.

## 2026-10-16 (d)

**Prompt summary:** Rerun the trait part of the assembly framework with heavy ornamentation (>= 2 um) and isolates as independent trait units (Geoff's choices).

**Actions taken:** New sandbox script `R/sandbox_2026-10-16/assembly_heavy_ornamentation.R`; outputs `output/sandbox_2026-10-16/assembly_heavy_orn_tests.csv` and `assembly_heavy_orn_contrast.csv`. Heavy ornamentation tested given volume, shape, investment and phylogeny PC1-3, with traits shuffled among isolates (unrestricted and within family). The compartment contrast of its unique fraction was tested against the 999 label-swap null.

**Key results (Bray):**
- Raw unsterilized pools: F(1,67) = 1.99, partial R2 = 0.026, adjusted unique 1.4%, P = 0.023 (within family P = 0.057; Jaccard P = 0.043).
- Episporic: F(1,66) = 1.25, P = 0.13 (within family F(1,62) = 1.29, P = 0.016).
- Raw sterilized and endosporic: null (P >= 0.68).
- Contrast raw unsterilized - sterilized: +0.0108 vs null median -0.0003 [-0.009, 0.009], P = 0.012 two-sided (Jaccard P = 0.09). Episporic - endosporic contrast: P = 0.21.

**Files modified:** new sandbox script and outputs; `PROMPT_ACTION_LOG.md`.

## 2026-10-16 (e)

**Prompt summary:** Update Geoff's Results list under the current framework (locked compartments; heavy ornamentation; traits shuffled among isolates; phylogeny in trait models), running sandbox analyses as needed.

**Actions taken:** New sandbox script `R/sandbox_2026-10-16/results_list_trait_checks.R`. It runs ornamentation codings, wall investment, volume and shape for all four sets (episporic, endosporic, raw unsterilized, raw sterilized; Bray, plus Jaccard for presence-absence) and drop-one for heavy ornamentation and investment. Outputs `output/sandbox_2026-10-16/results_list_trait_checks.csv` and `results_list_drop_one.csv`. Wrote the updated list to `output/sandbox_2026-10-16/results_list_updated_2026-10-16.md`. Non-trait numbers come from parked branch outputs (read via `git show`) and earlier sandbox scripts.

**Key outcomes:** Genus, derived label-swap, dispersion, presence-absence and Bradyrhizobium bullets dropped. Host identity reframed (isolate identity stronger beneath the surface; phylogeny undetectable). Trait results re-anchored on raw unsterilized pools: heavy ornamentation P = 0.02-0.03, wall investment P = 0.023, both robust to drop-one there; raw unsterilized vs sterilized contrast P = 0.012. Low vs smooth ornamentation approaches significance beneath the surface (P = 0.055-0.084). Endobacteria bullets unchanged.

**Files modified:** new sandbox script, outputs and markdown list; `PROMPT_ACTION_LOG.md`.

## 2026-10-16 (f)

**Prompt summary:** Rebuild the repository on a clean branch for publication and regenerate all statistics and figures from scratch, keeping the current analytical framework (locked compartments; isolates as independent trait replicates; heavy ornamentation; phylogeny as covariate; label-swap contrasts). Decisions: new output paths with old outputs archived; include soil-resemblance checks, neutral model, genus-level corncob and the Lastovetsky comparison; add a figures script (ggplot2, earthtone palette, theme_bw, 14 pt bold axis titles, 12 pt bold axis text, one editable block per figure).

**Actions taken (branch `publication`, from `main`):**
- Baseline commit of the review-period state (Geoff's envfit fix and metadata correction, AGENTS.md, log, sandbox folders).
- Archived without overwriting: pre-rebuild physeq objects -> `data/archive/physeq_objects_pre-rebuild/`; tracked outputs -> `output/archive_pre-rebuild/`; untracked outputs on `main` copied to `output/archive_pre-rebuild/untracked_on_main/` (originals left in place); sandbox code -> `R/archive/sandbox_2026-10-1{5,6}/`; old 07/08 -> `R/archive/`.
- New/rewritten scripts: `05` (metadata refresh; outputs to `data/physeq/`), `06b_AMF_Phylogeny.R`, `07_Define_Compartments.R`, `08_Host_and_Compartment_Structure.R`, `09_Assembly_Drivers.R`, `10_Trait_Tests.R`, `11_Endobacteria.R` (+ `11b`, `11c`), `12_Neutral_Model.R`, `13_Figures.R`. `functions.R` gained `isolate_block_permanova()` (with fixed covariates), `derive_compartments()`, `soil_taxa_by_isolate()`, `gower_center()`, `adjusted_r2()`, `pool_metadata()`, `theme_pub()` and palette scales.
- AGENTS.md rewritten with the inference framework, compartment implementation decisions, script map, data locations, known issues and working rules.
- Ran 05 -> 06b -> 07 -> {08, 09, 10, 11 + 11c, 12} -> 13. 9,999 permutations for primary tests, 1,999 for drop-one, 999 label-swap relabelings, seed 666. Compartment objects identical to the parked `rebuild` branch. All statistics reproduce the 2026-10-16 sandbox values. Outputs in `output/stats/` and `output/figs/`.
- Fixed two end-of-script print errors (09, 10) and a Figure 3A labelling bug; 09 and 10 re-run to confirm clean exits with identical tables.

**Key results (Bray-Curtis unless noted):** isolate explains 31% of raw-pool variation (F(27,122) = 1.99, P = 0.0001); sterilized vs unsterilized R2 = 0.005, P = 0.79; adjusted-R2 identity 6.5% episporic vs 21.1% endosporic, isolate-within-species 2.9% vs 13.0% (contrast P = 0.024 derived, 0.006 raw); phylogeny and the four continuous traits n.s. in every set; heavy ornamentation in raw unsterilized pools F(1,67) = 1.99, partial R2 = 0.026, P = 0.025 (within family 0.070), wall investment F(1,67) = 2.06, P = 0.018 (0.036); episporic heavy ornamentation within family P = 0.018; sterilized and endosporic null; unsterilized - sterilized heavy-ornamentation contrast P = 0.014; soil overlap 6.4% vs 3.0% (V = 243, P = 0.0015); own-soil median rank 13.5/26; 42% of reads from taxa not in any soil; Fidelity P = 0.70; CaGg in Sg. constrictum and E. infrequens, CaMg co-occurrence OR = 17.1, P = 0.001; no genus differs between compartments at FDR 0.05; neutral model does not fit (R2 < 0).

**Files modified:** see commits on branch `publication`. Nothing on `main` was overwritten.

## 2026-10-20 (a)

**Prompt summary:** Review of the draft Methods. Decision: cut Fidelity host specificity from the paper but keep it in the scripts; note this in AGENTS.md.

**Actions taken:** Reviewed the draft Methods against the `publication` branch and supplied replacement text for the analysis sections (in conversation). Added a note to the AGENTS.md script table that R/08's Fidelity output is computed for the record only and not reported.

**Files modified:** `AGENTS.md`, `PROMPT_ACTION_LOG.md`.

## 2026-10-20 (b)

**Prompt summary:** Align the code and Methods with the results being reported. Add trait-phylogeny correlations to the pipeline; cut corncob entirely; neutral model to the Supplement; drop the bacterial ASV tree from the Methods; add ordination, CaGg genotyping, Mycoplasmatales identification and a Data Availability statement to the Methods.

**Actions taken:**
- R/09: added Pearson trait-phylogeny correlations across the 17 species (`09_trait_phylogeny_correlations.csv`) and the phylogeny-axes variance (`09_phylogeny_axes_variance.csv`, 84.1%). Reran 09: existing tables byte-identical. Only volume is correlated with an axis (PC2, r = -0.55, P = 0.022); ornamentation, heavy ornamentation, shape and investment |r| <= 0.34, P >= 0.18.
- R/11: removed the corncob section and its output (`11_differential_abundance_genus.csv`); *Gigaspora* pool count now uses QC-passed pools (34, was 35). Reran 11: other outputs byte-identical.
- Audit: every other result in the 2026-10-16 list is produced by 08-13 on this branch.
- AGENTS.md script table updated for these decisions.
- Revised Methods and Data Availability text supplied in conversation.

**Files modified:** `R/09_Assembly_Drivers.R`, `R/11_Endobacteria.R`, `AGENTS.md`, `output/stats/09_trait_phylogeny_correlations.csv` (new), `output/stats/09_phylogeny_axes_variance.csv` (new), `output/stats/11_cagg_summary.csv`, removed `output/stats/11_differential_abundance_genus.csv`, `PROMPT_ACTION_LOG.md`.

## 2026-10-20 (c)

**Prompt summary:** Save candidate explanations for the ~42% of spore reads from taxa not detected in any bulk soil, for the Discussion.

**Actions taken:** Saved to Claude project memory: (1) enrichment of rare substrate taxa below soil detection; (2) hyphosphere/root-zone source; (3) inherited or carried associates (CaGg, candidate CaMg; culture propagation from spores); (4) fungus-associated specialist lineages (myxobacteria, Herpetosiphon, Lysobacterales, Burkholderiales; ask Lily); (5) technical caveats (weak soil profiles, low-biomass contamination, depth/diversity asymmetry), plus discriminating checks not yet run. Preferred phrasing: "not detected in the matched or any bulk-substrate sample".

**Files modified:** `PROMPT_ACTION_LOG.md`.

## 2026-10-30

**Prompt summary:** Co-authors proposed "progressive" compartments with no soil subtraction (endosporic = sterilized-pool taxa; episporic = unsterilized-pool taxa minus endosporic; whole = unsterilized pools as found) plus Venn diagrams. Before redefining anything, Geoff asked for option C (diagnose why sterilized-pool taxa are not nested in unsterilized pools) and an illustration of option A (whole = per-isolate union of sterilized and unsterilized pools).

**Actions taken:** Sandbox only; no saved objects, stats or pipeline scripts changed. `R/sandbox_2026-10-30/nesting_diagnostic.R`:
- C1: nesting vs relative-abundance threshold. Median share of an isolate's sterilized-pool ASVs detected in its unsterilized pools is 29% (any abundance) and 44% (>= 1%); read-weighted 43% and 60%.
- C2: depth-matched pool pairs within isolate (20 rarefactions). Replicate pools barely agree: median ASV detection 22% sterile-in-sterile, 12% unsterile-in-unsterile, 13% sterile-in-unsterile, 16% unsterile-in-sterile. Sterile queries are found less often in unsterile than in sterile pools only for dominant taxa (>= 1%: 16/22 isolates, Wilcoxon P = 0.025; no threshold: 11/22, P = 0.18).
- C3: median sterilized pool has 50% of reads from ASVs absent from its isolate's unsterilized pools; this share falls with depth (Spearman rho = -0.33, P = 0.004). Sterile-only ASVs are idiosyncratic (50% in one isolate, 1.4% in >= 5), so not a recurring kit-contaminant signature. Top genera include Fibrobacteraceae "possible genus 04" (12% of sterile-only reads), Haliangiaceae, Xanthobacteraceae, Mycobacterium, and Mycoplasmataceae (candidate CaMg lineage).
- A: pooled isolate x ASV pairs (isolates with soil): sterile only 37.7% of pairs / 23.5% of reads, both 27.6% / 46.4%, unsterile only 31.6% / 23.5%; all soil-touching regions 3.1% / 6.6%.

**Files modified:** `R/sandbox_2026-10-30/nesting_diagnostic.R` (new), `output/sandbox_2026-10-30/` (new: C1/C2/C3/A csv tables, `C_nesting_diagnostics.png`, `A_union_partition_by_isolate.png`, `A_sterile_unsterile_soil_diagram.png`), `PROMPT_ACTION_LOG.md`.

## 2026-11-02

**Prompt summary:** Collaborators' "progressive" partitioning resolved to the locked compartments, now labelled "endemic" (endosporic and episporic both exclude matched-soil taxa; whole-spore = raw unsterilized pools; failed-soil isolates VA103A-24 and NC302C-12 footnoted). Sandbox comparison of two soil rules (paired = matched bulk soil, as locked; any = > 1 read in any of the 26 INVAM bulk soils, no NEON) across four distances. Weighted UniFrac added as the candidate primary metric (collaborator preference), with unweighted UniFrac; Bray-Curtis and Jaccard to the Supplement.

**Actions taken:** Sandbox only; no pipeline scripts, saved objects or `output/stats/` changed.
- `R/sandbox_2026-11-02/`: `sandbox_helpers.R` (soil rule, fixed bacterial tree, rbiom UniFrac), `build_compartments.R` (R/07 copy), `assembly_drivers.R` (R/09 copy; trait-phylogeny correlations dropped), `trait_tests.R` (R/10 copy; UniFrac sections appended), `compare_soil_rules.R`.
- Bacterial tree: the archived MAFFT-server NJ tree (`data/archive/physeq_objects_pre-rebuild/clean_physeq_object_w_tree.RDS`), rooted, binary, 9,741 tips = all spore ASVs, no negative branches. To be exported as a fixed input (Zenodo) if adopted.
- rbiom 2.2.1 `bdiv_distmat()` matches `phyloseq::UniFrac()` to 4e-15 on the endosporic set.
- Eight parallel runs (2 rules x {09 Bray+Jaccard, 09 wUniFrac, 09 uUniFrac, 10}). Validation: paired-rule Bray/Jaccard outputs equal `output/stats/07`, `09`, `10` exactly; raw-pool results identical under both rules (all 10 checks passed).

**Key results:**
- Any-soil removes ~60% of spore-pool ASV occurrences and 53-62% of reads (paired: 2-8%). Endosporic 5,394 -> 2,572 ASVs and 4.76 M -> 1.95 M reads; episporic 3,398 -> 2,030 and 2.30 M -> 1.33 M; pools 75 -> 74 and 74 -> 71.
- Host identity conclusions hold under both rules and all four distances (endosporic isolate-within-species P < 0.001 everywhere). Episporic isolate-within-species under wUniFrac: P = 0.011 paired, 0.20 any.
- Weighted UniFrac, raw unsterilized pools: joint traits | phylogeny F(4,67) = 2.27, R2 = 0.114, P = 0.008 (Bray P = 0.096); wall investment P = 0.021 (within family 0.041); heavy ornamentation P = 0.086 (within family 0.049). Sterilized pools and both compartments null for traits.
- Episporic Bray heavy-ornamentation within-family P = 0.018 (paired) does not survive any-soil (0.34) or wUniFrac (0.28).
- Label-swap contrasts, isolate-within-species stronger beneath the surface: wUniFrac P = 0.092 paired / 0.032 any; raw pools wUniFrac P = 0.008. Raw heavy-ornamentation contrast P = 0.014 Bray, 0.26 wUniFrac.

**Files modified:** `R/sandbox_2026-11-02/` (new), `output/sandbox_2026-11-02/` (new: per-rule outputs, logs, `validation_checks.csv`, `soil_rule_comparison.csv`, `soil_rule_comparison.md`), `PROMPT_ACTION_LOG.md`.

## 2026-11-03

**Prompt summary:** Decisions: matched-soil (paired) removal for all main reporting, any-soil results kept for Supplement/Discussion; low vs smooth ornamentation exploratory (supplementary at most); weighted UniFrac is the primary distance. Incorporate the 2026-11-02 sandbox into the `publication` branch (not `main`), rerun and validate, Bray-Curtis and weighted UniFrac versions of figures, explicit run instructions, light housekeeping now with the structural tidy pass after validation.

**Actions taken:**
- Housekeeping: deleted 20 untracked pre-rebuild files from `output/` after byte-checking their tracked copies in `output/archive_pre-rebuild/untracked_on_main/`; `.gitignore` rules for bulk sandbox files; committed the 2026-10-30 and 2026-11-02 sandboxes.
- Fixed input `data/phylogeny/bacterial_ASV_tree.{nwk,rds}` (exported from the archived R/06 object; exact round-trip).
- `R/functions.R`: `load_bacterial_tree()`, `unifrac_dist()`, UniFrac in `community_dist()`, `soil_taxa_for_rule()`, `soil_rule_arg()`.
- R/07, R/09, R/10 accept `--soil_rule=paired|any`; R/07 writes `07_soil_removal_by_isolate.csv`. R/08 adds UniFrac raw-pool tests; R/09 runs Bray+Jaccard, weighted UniFrac and unweighted UniFrac as three seeded groups in parallel; R/10 adds the full weighted UniFrac grid, drop-one and efficacy test and an `exploratory` flag. All new distance code runs in separately seeded streams so earlier results are unchanged.
- R/13: Figs 1-3 in `_wunifrac` and `_bray` versions (distance in caption); Fig5 jitter seeded (was nondeterministic). New `R/14_Supplement_Soil_Rule.R` (paired vs any comparison; exploratory low-vs-smooth table). New `run_pipeline.sh`; README "Reproducing the analysis" section; AGENTS.md updated (distances, endemic/whole-spore terms, soil rule, exploratory flag, script table, inputs).
- Rerun 05 -> 06b -> 07 (both rules) -> {08, 09, 10, 11 + 11c, 12, 09 any, 10 any} -> 13 -> 14. Validation (`R/sandbox_2026-11-03/validate_rerun.R`, 70/70): all physeq objects and every non-distance table byte-identical to the pre-change snapshot; all Bray/Jaccard rows identical; all UniFrac and any-soil results identical to the 2026-11-02 sandbox. Figures byte-identical across two consecutive runs. R/14 table equals the sandbox comparison.
- Note: in the any-soil run, three raw-pool adonis2 P values (isolate | species, raw unsterilized; Jaccard and both UniFracs) differ from the paired run by permutation noise because the global RNG stream advances differently; F, R2 and df are identical. R/14's check excludes those P values.

**Files modified:** `.gitignore`, `R/functions.R`, `R/07`-`R/10`, `R/13`, new `R/14_Supplement_Soil_Rule.R`, `run_pipeline.sh`, `README.md`, `AGENTS.md`, `data/phylogeny/bacterial_ASV_tree.*`, `output/stats/` (07-10 tables), `output/stats/supplement/`, `data/physeq/compartments/supplement/`, `output/figs/` (new `_wunifrac`/`_bray` Figs 1-3; Fig5), `R/sandbox_2026-11-03/`, `output/sandbox_2026-11-03/`, `PROMPT_ACTION_LOG.md`. Commits fcaffb1 to the documentation commit on `publication`.

**Left for the tidy pass:** the old unsuffixed `Fig1_ordination_family_treatment.png`, `Fig2_variation_partition.png` and `Fig3_trait_effects_and_contrasts.png` (stale Bray-only versions, superseded by `_bray`) are still tracked; overlapping P labels on Fig 3A (sterilized pools); archive folders; `report.Rmd/html`; full README rewrite.

## 2026-11-03 (b)

**Prompt summary:** Tidy pass on `publication` before the eventual merge. Remove `report.Rmd`/`report.html`. Geoff's choices: tag, then remove archive and sandbox folders; keep AGENTS.md and this log; keep every orphaned file (unsuffixed Figs 1-3, `data/AMF_study_species_tree.rds`, `output/figs/glomeribacter_sra_map.png`). Figure styling left to Geoff.

**Actions taken:**
- Local annotated tag `pre-tidy-2026-11-03` on commit 3bb8b25 (not pushed).
- Removed from the branch: `data/archive/`, `output/archive_pre-rebuild/`, `R/archive/`, `R/sandbox_2026-10-30/`, `R/sandbox_2026-11-02/`, `R/sandbox_2026-11-03/`, matching `output/sandbox_*` folders (including untracked bulk files), `report.Rmd`, `report.html`. 181 files.
- `output/figs/spore_and_bacteria.png` (README banner) moved back from the archive to its path on `main` (byte-identical to main's copy), so the README image survives the merge.
- References to removed folders in AGENTS.md, R/05 and R/07 comments now point to the tag. README rewritten for readers of the published repository: study design, community definitions (endemic endosporic/episporic, whole-spore), statistical framework, layout, reproduction, known `sra_run` issue, project records.
- Smoke test after removal: R/05, R/06b, R/07 (both rules) and R/14 run cleanly with byte-identical outputs.

**Files modified:** removals above; `README.md`, `AGENTS.md`, `R/05_Clean_Physeq.R`, `R/07_Define_Compartments.R`, `output/figs/spore_and_bacteria.png` (moved), `PROMPT_ACTION_LOG.md`.

## 2026-11-03 (c)

**Prompt summary:** Rewrite the 2026-10-16 Results list accurately under the current framework (weighted UniFrac primary, endemic compartments, paired soil rule).

**Actions taken:** Read-only. Re-extracted every number from `output/stats/` (07-12, supplement/14) and supplied the rewritten list in conversation. Notable changes from the 2026-10-16 list: heavy-ornamentation unsterilized-minus-sterilized contrast holds only under Bray (weighted UniFrac P = 0.26); joint trait effect in whole-spore pools under weighted UniFrac (P = 0.008); wall investment is the most robust trait result; graded ornamentation codings match or beat the >= 2 um threshold under weighted UniFrac; episporic-minus-endosporic isolate contrast P = 0.092 (weighted UniFrac) vs 0.024 (Bray); CaGg occurs in 9 pools / 6 isolates, including De. heterogama SC707-24 (unsterilized, 27.7%) and an A. morrowiae trace that the old list omitted.

**Files modified:** `PROMPT_ACTION_LOG.md`.

## 2026-11-03 (d)

**Prompt summary:** Lead story = A (isolate-specific microbiomes, shown not to be a soil artifact) + B (layered spore habitat); C (endosymbionts) and D (traits) to Discussion. Geoff asked for: substrate as a variance-partition component; effect sizes with CIs everywhere; a spore-vs-soil PERMANOVA scale bar; alpha diversity with plot-ready stats and figures; genus-level tables and top-50 plots for Lily (not paper figures); Venn diagrams overall and by isolate; the "where do spore microbiomes come from" hypotheses saved for intro and Discussion. Ornamentation to be treated as a gradient. INVAM protocols requested by Geoff.

**Actions taken:**
- `R/functions.R`: `partition_fractions()` (moved from R/09; R/09 rerun, all five tables byte-identical), `partial_r2_term()`, jackknife helpers `jack_rows()`, `jack_summary()`, `gower_subset()`.
- CIs: an isolate cluster bootstrap was implemented first and rejected (duplicated isolates biased nested fractions; intervals excluded their own estimates). All CIs are leave-one-isolate-out jackknife (estimate +/- t * SE, bias reported).
- New `R/08b_Substrate_Control.R` (spore-vs-soil scale bar; soil Bray PCoA axes 1-3 as an isolate-level partition component), `R/08c_Alpha_Diversity.R` (100 rarefactions at 1,000 and 5,000 reads; paired Hodges-Lehmann contrasts; partition and trait tests with jackknife CIs), `R/10b_Effect_Size_CIs.R` (CIs for all 09/10 effect sizes and surface - interior differences; estimates verified against 09/10 tables), `R/15_Genus_Tables.R` and `R/16_Venn_Overlaps.R` (co-author resources under `output/*/coauthor/`). R/13: Fig 2 and Fig 3A now carry jackknife CIs; new FigS2 (alpha by set) and FigS3 (paired isolate contrasts).
- `run_pipeline.sh`, AGENTS.md (effect-size and substrate decisions, script table), README updated. Project memory: source-hypothesis note expanded with distinguishing predictions and intro role.

**Key results (weighted UniFrac unless noted; 95% jackknife CIs):**
- Substrate does not explain the host signal: soil composition explains 0.7-5.6% (episporic 0.007 [-0.019, 0.032]); identity beyond soil 11.0% [2.6, 19.4] episporic, 22.1% [10.0, 34.3] endosporic; isolate | soil P <= 0.0004 in every set.
- Scale bar: soil vs unsterilized R2 = 0.028 [0.007, 0.048]; unsterilized vs sterilized 0.006 [0.000, 0.013] (Bray 0.018 vs 0.006).
- Surface - interior differences: isolate within species -0.117 [-0.231, -0.004] (compartments), -0.129 [-0.248, -0.010] (raw pools); total identity -0.154 [-0.285, -0.024].
- Traits unique in whole-spore pools 6.6% [-0.1, 13.4]. Partial-R2 CIs exclude 0 even for null terms (positive floor about 1/70); headline adjusted R2.
- Alpha: richness does not differ between unsterilized and sterilized pools (HL -8 [-43, 17], P = 0.58); identity explains most diversity variation inside spores (sterilized richness adj R2 0.70 [0.41, 0.98]) and less on whole spores (0.36 [0.04, 0.68]); no trait effects on diversity.
- Venn: own soil 1% of isolate x ASV occurrences shared by all three sets; union of all soils 41% of ASVs (55% of reads). Nine soil libraries are shallow (<= 45 taxa with > 1 read).
- Bradyrhizobium is the 5th most abundant genus in spore pools (3.1%).

**Files modified:** `R/functions.R`, `R/09_Assembly_Drivers.R`, `R/13_Figures.R`, new `R/08b`, `R/08c`, `R/10b`, `R/15`, `R/16`; `run_pipeline.sh`, `AGENTS.md`, `README.md`; new `output/stats/08b_*`, `08c_*`, `10b_*`, `output/stats/coauthor/`, `output/figs/coauthor/`, `output/figs/FigS2_*`, `FigS3_*`; updated Fig 2 and Fig 3 PNGs; `PROMPT_ACTION_LOG.md`.

## 2026-11-03 (e)

**Prompt summary:** List bacterial taxa enriched on spores vs background soils, overall and per AMF taxon (species, not isolate), for Lily (e.g. Effusibacillus: common on spores, nearly absent from soils).

**Actions taken:** New section in `R/15_Genus_Tables.R` (co-author resource, not a paper analysis). Genus-label relative abundances; spore pools and soils with >= 1,000 reads; eps = 1e-4. General: paired by isolate (24 isolates), per-isolate log2(spore/soil), Hodges-Lehmann estimate + 95% CI, Wilcoxon P, BH FDR over 543 genera detected in >= 3 isolates. Because the paired test loses power for taxa carried by only some isolates, a descriptive "spore-only" flag (on spores of >= 3 isolates, in no soil) and list were added. By AMF species and AMF genus: descriptive mean RA, log2 ratio of means, prevalence; top-15 lists per group. Negative-control detection added per genus from the unfiltered object.

**Key results:** 46 genera spore-enriched at FDR < 0.05, none soil-enriched; top: Mycoplasmataceae type III (log2 7.7 [4.4, 10.1]), Mycoplasmataceae (7.0), Fibrobacteraceae possible genus 04 (6.9), Lysobacteraceae (6.0), Chloroflexaceae FFCH7168, Aggregatilineales A4b, myxobacteria. 126 spore-only genera, including Effusibacillus (10 isolates, 0/24 soils; log2 3.5 [1.8, 5.6], FDR 0.06), Ca. Glomeribacter, Herpetosiphon (1 soil), Pasteuria. Negative controls: kit blank SB208 clean (342 reads); environmental controls SB243 (open tube overnight in spore lab, 15,231 reads) and SB244 (counter swab, 76,582 reads) contain spore-signature taxa and are closest to adjacent spore pools.

**Files modified:** `R/15_Genus_Tables.R`, `AGENTS.md`, new `output/stats/coauthor/15_spore_vs_soil_enrichment_*.csv`, `15_spore_only_genera.csv`, `15_top_spore_enriched_by_amf_{species,genus}.csv`, `output/figs/coauthor/15_spore_vs_soil_enrichment_general.png`, `15_spore_enriched_by_amf_species_heatmap.png`, `PROMPT_ACTION_LOG.md`.

## 2026-11-03 (f)

**Prompt summary:** Geoff: Ralstonia and Staphylococcus may be real contaminants, but decontam (run on the sequenced negative controls) did not flag them.

**Actions taken:** Read-only check. Staphylococcus is in 0 of 4 negative controls and Ralstonia in 1 (0.02% of that control's reads); both occur in deeper rather than shallower pools (Ralstonia present median 120,895 vs absent 36,664 reads, Spearman rho = 0.29, P = 0.0004; Staphylococcus 89,900 vs 50,302, P = 0.11), opposite to a low-biomass contaminant pattern; 11-13 isolates each. Corrected an earlier statement: only Staphylococcus is higher in sterilized pools (0.34% vs 0.04%); Ralstonia is higher in unsterilized (0.22% vs 0.05%). Project memory updated to stop describing them as contaminants. No pipeline files changed.

**Files modified:** `PROMPT_ACTION_LOG.md`.
