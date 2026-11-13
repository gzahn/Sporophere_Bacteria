# Sporophere_Bacteria agent notes

Project-specific instructions. The lab-wide baseline (coding and writing style, logging) is in `/home/geoff/Desktop/AGENTS.md` and applies here too.

## Project

A 16S V3–V4 survey of bacteria associated with AMF spores: 28 INVAM isolates (17 species, 10 genera, 5 families), each sampled as three surface-sterilized and three unsterilized spore pools, plus one bulk-substrate sample per isolate and 44 NEON soils. Trait values come from TraitAM species-level summaries applied to isolates. Manuscript framing (Geoff, 2026-10-16): **how host identity, host phylogeny and spore traits shape bacterial assembly differently in the episporic and endosporic compartments.** Co-dispersal and the "ornamented spores hold episporic bacteria" mechanism are Discussion material, not the central claim.

Branches: `main` holds the review-period state. `publication` (2026-10-16) is the clean rebuild described here; `rebuild` is a parked intermediate and should not be developed further.

## Inference framework (decisions by Geoff, 2026-10-16)

- **Unit and null.** Analyses run at the spore-pool level. Predictors that are isolate-level values (TraitAM traits, AMF phylogeny axes, host labels) are tested with **isolate-block permutation**: values are shuffled among isolates so all pools of an isolate move together (`isolate_block_permanova()` in `R/functions.R`). **Isolates of the same species are treated as independent replicates of a trait value.** Do not raise species-level pseudoreplication as an objection or switch to species-level shuffling.
- **Trait model.** Each trait is tested given the other traits and AMF phylogeny (PCoA axes 1–3 of cophenetic distance among the 17 species, held fixed as covariates). Tests are run unrestricted and within AMF family (family in the model).
- **Ornamentation** is framed as **heavy (≥ 2 µm) vs rest**, the natural gap in observed values (0, 0.75, 1 | 2, 2.5, 3.75, 5 µm). Other codings (continuous height, three-class, rank, any-vs-smooth) are reported for completeness, not as the headline.
- **Compartment contrasts** (does a driver act differently in the two layers?) use a **label-swap null**: sterilized/unsterilized labels shuffled within isolate, compartments rebuilt with the locked rules, the fraction difference recomputed (999 relabelings). The raw unsterilized-vs-sterilized version (no subtraction) is the assumption-light check.
- **Distances (decisions 2026-11-02/03).** **Normalized weighted UniFrac** is primary (rbiom `bdiv_distmat()` via `unifrac_dist()`, on the bacterial ASV tree built by R/06). It was chosen at a collaborator's request before any UniFrac results existed; say so in the Methods. Bray-Curtis (relative abundance; full analysis, and the earlier primary metric), Jaccard and unweighted UniFrac (reduced trait grid) are supplementary. Report the metric with every result.
- **Bacterial tree (decisions 2026-11-04 to 2026-11-09).** Built in R by R/06 over all spore-pool ASVs (3,261 since the 2026-11-12 rebuild; 13,266 when these settings were chosen): DECIPHER `AlignSeqs()` on an RNAStringSet (secondary-structure-aware), `AdjustAlignment()`, `Treeline(method = "ME", model = "TN93+F", minIterations = 10, maxIterations = 10, root = 0)`, `set.seed(666)`. ML (GTR+G4) was abandoned as too slow; the uncapped ME search converged at round 172 after 59 h and round 7 was already within 0.2% of its final length, so 10 rounds is the cap. It replaces the earlier NJ tree (MAFFT web server, 9,741 ASVs), which is more accurate on two counts: corrected distances and full ASV coverage.
- **Surface trait signal (decision 2026-11-11; SUPERSEDED 2026-11-12, new framing pending Geoff).** On the corrected sample labels there is no surface trait signal (episporic traits given phylogeny P = 0.31). Host phylogeny and traits now structure the endosporic and sterilized sets (endosporic phylogeny | traits P = 0.0001, traits | phylogeny P = 0.0066; spore volume, wall investment, shape and heavy ornamentation all significant), and the episporic − endosporic contrasts point to the interior (phylogeny unique P = 0.008, traits unique P = 0.030), which the raw-pool contrasts do not reproduce. See `results_list_2026-11-12.md`. The original decision text follows for the record: With the fixed R/05 and the ME tree, weighted UniFrac shows a trait signal on the spore surface (traits given phylogeny, episporic, P = 0.043; trait fractions larger on the surface than in the interior, label-swap P = 0.012 to 0.046). It is a secondary main-text result (Results and Discussion), not the headline and not the Supplement. Bray-Curtis points the same way, more weakly (episporic traits given phylogeny P = 0.09; raw heavy-ornamentation contrast P = 0.004); Jaccard does not show it. Do not call it tree-sensitive or a tree artifact: every UniFrac result depends on its tree, and the comparison was against a less accurate tree.
- **Exploratory result.** Low (≤ 1 µm) vs smooth ornamentation is exploratory and needs more careful study (2026-11-03): supplementary at most, never a headline. It is flagged `exploratory = TRUE` in `10_trait_tests.csv` and collected in `output/stats/supplement/14_exploratory_low_vs_smooth.csv`.
- **Permutations.** 9,999 for primary tests, 1,999 for leave-one-out sensitivity, 999 label-swap relabelings; `set.seed(666)` in every script.
- **Effect sizes first (decision 2026-11-03).** Every result is reported with an effect size (adjusted or partial R², Hodges-Lehmann or mean difference, standardized coefficient) and a 95% CI; P values accompany them. CIs come from the leave-one-isolate-out jackknife (`jack_rows()`, `jack_summary()`: estimate ± t × jackknife SE, jackknife bias reported). A with-replacement cluster bootstrap was tried and rejected: duplicated isolates bias the nested isolate/species fractions so badly that intervals excluded their own estimates.
- **Substrate is a fraction, not an argument (decision 2026-11-03).** The isolate effect is shown not to be a soil artifact by entering matched-soil composition (Bray-Curtis PCoA axes 1–3 of the 28 soils) as an isolate-level component of the variance partition (R/08b). Since the 2026-11-12 rebuild only one soil is shallow (WV222-21: 629 reads, one taxon with > 1 read); the earlier "eight shallow soils" caveat belonged to the scrambled labels. Spores now share about half their ASVs and reads with their own soil, and the own soil is the closest of 28 for 44% of pools, yet soil composition axes do not predict spore composition.
- Free permutation of pools is never used for trait or host tests.

## Locked compartment definitions

For each isolate:

```r
endosporic <- sterile_taxa minus matched_soil_taxa
episporic  <- (unsterile_taxa minus matched_soil_taxa) minus endosporic
```

- **Endosporic community:** all bacterial ASVs detected in at least one surface-sterilized spore pool for an isolate, excluding ASVs detected in that isolate's matched background soil.
- **Episporic community:** all bacterial ASVs detected in unsterilized spore pools for an isolate, excluding ASVs detected in that isolate's matched background soil or in the isolate's endosporic community.

ASVs detected in both sterile and unsterile pools are retained in the endosporic community and excluded from the episporic community. These are operational sequencing categories, not proof of localization; the endosporic fraction includes bacteria embedded in spore walls as well as cytoplasmic bacteria.

**Terminology (2026-11-02, agreed with collaborators).** Both compartments are **endemic** communities: endemic means not detected in the isolate's matched bulk soil. The endemic episporic community is the conservative "found only on the spore surface" fraction (it also excludes everything detected in sterilized pools). The **whole-spore** community is the raw unsterilized pools with nothing removed (`raw_unsterilized` in the statistics tables). WV222-21 gets a footnote: its soil library is too shallow (629 reads) for a real soil exclusion. (VA103A-24 and NC302C-12 had this footnote before the 2026-11-12 rebuild; their soils are fine under the corrected labels.)

**Soil rule (2026-11-03).** Matched-soil (paired) removal is used for all main reporting. Removing taxa found in *any* INVAM bulk soil (> 1 read in at least one of the 26) strips 53 to 62% of spore-pool reads and is kept for the Supplement and Discussion only: `--soil_rule=any` runs of R/07, R/09 and R/10, compared in R/14. NEON soils are never used for removal; they are reserved for a follow-up comparing NEON communities with particular spore isolates.

Implementation decisions (Geoff, 2026-10-16): soil taxon = **more than one read** in the matched bulk soil; detected in a spore pool = **at least one read**; the **< 100-read ASV filter** is applied within each compartment after assignment; isolates whose soil library failed are kept with no soil exclusion (rule, not a hard-coded list; since 2026-11-12 this applies in effect to WV222-21 only). Soil filtering is applied to both compartments before the episporic subtraction. Implemented once, in `derive_compartments()` (`R/functions.R`), used by `R/07`, by the label-swap null in `R/09` and by the sterilization-efficacy test in `R/10`; the soil-taxa list comes from `soil_taxa_for_rule()`.

The bulk soils are used as they are. They do not resemble their own spores (see `08_own_soil_rank_summary.csv`), and the 100-read filter is kept; neither is to be revisited.

## Scripts (run from the repository root, in order)

`bash run_pipeline.sh` runs everything below, primary analysis then the supplementary any-soil runs, and lists every command with its arguments. The only argument in the pipeline is `--soil_rule=paired|any` (R/07, R/09, R/10; default `paired`). Any new step or argument must be added to `run_pipeline.sh` and the README.

| Script | Role | Re-runnable? |
|---|---|---|
| `00`–`04` | Upstream pipeline: SRA download (`00`, not retested), N filter and cutadapt (`01`), DADA2 pseudo-pooled + decontam (`02`; prevalence, threshold 0.1, negatives SB137, SB208, SB223, SB251; swabs SB199, SB243 and unlabelled SB177, SB244 excluded from scoring), SILVA 138.2 to genus for ASVs with ≥ 100 reads (`03`; `addSpecies()` dropped 2026-11-12, bacterial species calls not trusted), physeq build (`04`). Run by `FROM_RAW=1 bash run_pipeline.sh`; raw reads linked into `data/raw/`, SILVA files in `data/taxonomy/` (both gitignored). Worker cap `SPORO_THREADS` (default 8; more exhausted the 30 GB workstation) | Yes (~7 h) |
| `05_Clean_Physeq.R` | Re-attaches sample data from `data/metadata/sporosphere_metadata.csv` (so metadata corrections propagate), removes non-target taxa (chloroplasts at Order, mitochondria at Family; `NA` ranks kept, fixed 2026-11-04) and low-yield samples, splits spore / bulk-soil / NEON objects. 149 spore pools, 3,261 ASVs; 28 bulk soils | Yes |
| `06_Add_Phylogeny.R` | Bacterial ASV tree for UniFrac (DECIPHER RNA alignment, Treeline ME on TN93+F distances, 10 rounds, midpoint root); writes `data/phylogeny/bacterial_ASV_tree_ME.{rds,nwk}`, the raw dendrogram, the alignment and a sessionInfo file. `run_pipeline.sh` runs it only if the tree file is missing. `--subset=N --outdir=DIR` for test runs | Yes (~6 min for 3,261 ASVs; ~3 h for 13,266; the search runs on one core) |
| `06b_AMF_Phylogeny.R` | Prunes the TraitAM AMF phylogeny to the 17 study species | Yes |
| `07_Define_Compartments.R` | Locked (endemic) compartments; soil-removal accounting. `--soil_rule=any` writes the supplementary compartments | Yes |
| `08_Host_and_Compartment_Structure.R` | Descriptives; raw sterilized vs unsterilized; substrate overlap and resemblance; Fidelity host specificity (computed for the record only; not reported in the paper, decision 2026-10-20) | Yes |
| `08b_Substrate_Control.R` | Spore-vs-soil PERMANOVA scale bar (sample type given isolate); substrate in the variance partition with tests and jackknife CIs. 26 isolates with soil. Bray/Jaccard primary for spore-vs-soil because the tree covers only spore ASVs | Yes (~5 min) |
| `08c_Alpha_Diversity.R` | Richness, Shannon, exp(Shannon) from 100 rarefactions at 1,000 (primary) and 5,000 reads; paired contrasts (Hodges-Lehmann + CI), variance partition and trait tests with jackknife CIs; `08c_alpha_by_sample.csv` is plot-ready | Yes |
| `09_Assembly_Drivers.R` | Trait-phylogeny correlations across species; partition of composition into identity / phylogeny / traits per set; label-swap compartment contrasts. Four distances in three seeded groups run in parallel (Bray+Jaccard, weighted UniFrac, unweighted UniFrac). Accepts `--soil_rule` | Yes (~35 min) |
| `10_Trait_Tests.R` | Trait tests (all codings), drop-one sensitivity, sterilization-efficacy tests; UniFrac sections run last in their own seeded stream. Accepts `--soil_rule` | Yes (~45 min) |
| `10b_Effect_Size_CIs.R` | Jackknife CIs for every R/09 partition fraction, surface − interior differences, partition-test and trait partial R², and the sterilization R²; checks its estimates equal the R/09 and R/10 tables | Yes, after 09 and 10 |
| `11_Endobacteria.R`, `11b`, `11c` | CaGg occurrence and genotypes, CaMg co-occurrence; comparison with Lastovetsky et al. 2024 reads (11b downloads 144 MB to `data/raw/lastovetsky2024_sra/`, gitignored). Differential abundance (corncob) was removed from the analysis and the paper (decision 2026-10-20). | Yes |
| `12_Neutral_Model.R` | Sloan model with bulk soil as source, repeated rarefaction (reported in the Supplement only, decision 2026-10-20) | Yes |
| `13_Figures.R` | Figures, one self-contained block each; Figs 1–3 in weighted UniFrac (`_wunifrac`) and Bray-Curtis (`_bray`) versions | Yes, after 08–12 |
| `14_Supplement_Soil_Rule.R` | Paired vs any-soil comparison across the four distances (`14_soil_rule_comparison.{csv,md}`); exploratory low-vs-smooth table | Yes, after the `--soil_rule=any` runs |
| `15_Genus_Tables.R` | Co-author resource (Lily), not paper figures: genus-level long and summary tables (best available name when no genus is assigned), top-50-genus heatmap / dot plot, and spore-vs-soil enrichment (paired by isolate: Hodges-Lehmann log2 ratio + CI, BH FDR; descriptive by AMF species and genus; spore-only flag; negative-control detection) | Yes |
| `16_Venn_Overlaps.R` | Co-author resource: sterilized / unsterilized / matched-soil ASV overlaps, overall and faceted by isolate (drawn in ggplot2, no Venn package) | Yes |
| `17_Genus_Contrasts.R` | Co-author resource (Lily), not paper analyses: per-genus screening of episporic vs endosporic and unsterilized vs sterilized (paired by isolate, HL + Wilcoxon), heavy ornamentation vs rest and wall investment (rank-sum, Spearman) in whole-spore / episporic / endosporic sets, merged with R/15 spore-vs-substrate; `17_genus_standouts.csv` (one row per genus that stands out or is top 50; standout = FDR < 0.05, candidate = P < 0.01 uncorrected, CI excluding 0, at least two-fold) with a column guide; top-50 stacked bars by isolate grouped by ornamentation, ordered by wall investment. Needs R/15 outputs | Yes, after 15 |

`R/functions.R` holds the shared code (compartment derivation, isolate-block PERMANOVA, `partition_fractions()`, `partial_r2_term()`, jackknife helpers, UniFrac, metadata helper, figure theme). Pre-rebuild scripts, the 2026-10-15 to 2026-11-03 sandboxes and the old `report.Rmd` were removed from the branch in the 2026-11-03 tidy pass; they are preserved at the local git tag `pre-tidy-2026-11-03` (`git checkout pre-tidy-2026-11-03 -- <path>` to recover a file).

## Data and output locations

- Inputs (do not modify): `data/metadata/sporosphere_metadata.csv`, `data/FinalTree_Oct2023.tre`. Raw reads (`data/raw/`, symlinks to the SRA files by sample name) and SILVA 138.2 (`data/taxonomy/`) are local and gitignored. `data/ASV_Tables/`, `data/physeq_objects/16S_V3V4_physeq_object_{genus,species}.RDS`, `output/QC_Stats.RDS` and `output/lost_samples_metadata.RDS` are rebuilt by `FROM_RAW=1` (last 2026-11-12). Trees superseded by a rebuild are moved to `data/phylogeny/superseded_<timestamp>/`.
- Rebuilt objects: `data/physeq/` (`spore_pools.RDS`, `bulk_soil.RDS`, `neon_soil.RDS`, `compartments/{episporic,endosporic,combined}.RDS`), `data/phylogeny/AMF_study_species_tree.{rds,nwk}`, `data/phylogeny/bacterial_ASV_tree_ME.{rds,nwk}` (plus `_dendrogram.rds`, `_sessionInfo.txt` and `bacterial_ASV_alignment_RNA.rds`; the `.nwk` goes to Zenodo). The old NJ tree `data/phylogeny/bacterial_ASV_tree.{nwk,rds}` stays on disk unused. Pre-fix outputs (9,741 ASVs, NJ tree) are at git tag `pre-r05-fix-2026-11-04`; the before/after comparison is in `output/sandbox_2026-11-11/compare_summary.md`.
- Statistics: `output/stats/NN_*.csv` (NN = producing script); tables carry a `distance` column. Co-author resources (not for the paper): `output/stats/coauthor/`, `output/figs/coauthor/`. Supplementary any-soil runs: `data/physeq/compartments/supplement/any_soil/`, `output/stats/supplement/any_soil/`; R/14 outputs in `output/stats/supplement/`. Figures: `output/figs/`.
- Pre-rebuild material (formerly `data/archive/`, `output/archive_pre-rebuild/`, `R/archive/`): git tag `pre-tidy-2026-11-03`. `output/figs/spore_and_bacteria.png` is the README banner (an illustration, not a pipeline output). `data/AMF_study_species_tree.rds`, `output/figs/glomeribacter_sra_map.png` and the unsuffixed Fig1-3 PNGs are kept on purpose although no current script produces or reads them (Geoff, 2026-11-03).
- Files that exist on `main` are never overwritten in place; new outputs go to new paths.

## Known issues

- RESOLVED 2026-11-11/12: the `sra_run` "scramble" was ours. `remove_primers()` paired files by position after an alphabetical `list.files()`, so nearly every library carried another sample's name (R/02 and R/04 had similar positional pairings). All three pair by name now; the metadata and SRA were correct. Everything was rebuilt from raw reads; results on the scrambled labels are at tag `pre-rebuild-2026-11-11` and must not be used.
- R/10 runs drop-one sensitivity for the whole-spore and episporic sets only; the trait signal is now endosporic (open question for Geoff).
- The parked `rebuild` branch regenerated objects in place; the `publication` branch supersedes it.

## Figures

ggplot2, `theme_pub()` (theme_bw; 14 pt bold axis titles; 12 pt bold axis text), the earthtone palette `pal$pal.earthtones` where it fits (`scale_color_earth()`, `scale_fill_earth()`). Each figure is one self-contained block in `R/13_Figures.R` (data prep, plot object, `ggsave`) so any figure can be edited alone. Distance-based figures are drawn for weighted UniFrac (main text) and Bray-Curtis (for colleagues and possibly the Supplement), with the distance named in a caption.

## Working rules for agents

- Confirm before multi-step or file-changing work, even after a plan has been discussed. "Let's discuss" means no changes.
- Exploratory work goes in a dated `R/sandbox_YYYY-MM-DD/` folder with outputs under `output/sandbox_YYYY-MM-DD/`; it never overwrites saved objects or stats. Sandboxes are cleared from the branch before publication (tag first, as on 2026-11-03).
- Log every agentic action in `PROMPT_ACTION_LOG.md`.
