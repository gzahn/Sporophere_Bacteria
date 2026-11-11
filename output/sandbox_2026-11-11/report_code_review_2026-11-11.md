# Code and statistics review of the `publication` branch

Date 2026-11-03; updated 2026-11-11 after the R/05 fix (section 3.1) and the full rerun of 2026-11-09. Section 5 now carries the rerun's numbers, and the findings in section 3 are marked where they are resolved or their numbers changed. The original review: branch `publication` at commit `a04d396`, working tree clean. Review only. No pipeline file, object or statistic was modified; the check scripts ran from a scratch directory outside the repository and this file is the only addition.

## 1. Summary

The statistical machinery holds up. Every piece I could verify numerically agrees with an independent implementation (adjusted R² with `vegan::RsquareAdj`, partial R² and pseudo-F with `adonis2(by = "margin")`, blocked permutations with `permute`, jackknife SE against the closed form, the R/10b point estimates against R/09 and R/10, UniFrac invariance to tree pruning). The locked compartment rules, the isolate-block permutation and the label-swap null are implemented as described in AGENTS.md.

One finding needed a decision before anything was sent to collaborators. **R/05 silently removed about 4,100 ASVs (27% of ASVs, 22.7% of spore-pool reads, 28% of bulk-soil reads) that were never meant to be removed.** The chloroplast and mitochondria filters use `subset_taxa()`, which drops every ASV whose rank is `NA`, so all ASVs unclassified at Family (3,949) or Class (192) went with the 12 mitochondria. The chloroplast filter also tests the wrong rank (SILVA 138.2 puts "Chloroplast" at Order, not Class), so the 51 chloroplast ASVs were removed by the accident rather than by the rule. Section 3.1 gives the numbers, the fix and the downstream cost (the bacterial tree covers only the 9,741 surviving ASVs). **Resolved 2026-11-04 to 2026-11-09:** R/05 fixed, the bacterial tree rebuilt in R for all 13,266 ASVs, the pipeline rerun and section 5 regenerated. The substance of the results holds (`output/sandbox_2026-11-11/compare_summary.md`). Isolate identity still dominates, the interior still carries the stronger isolate-within-species signal, and sterilization still barely moves composition. One thing is new. Under weighted UniFrac, trait structure is now stronger on the surface than in the interior (section 5.6), a secondary main-text result.

The rest of the findings are reporting gaps against the project's own "effect sizes with CIs everywhere" rule, a handful of stale comments, one threshold inconsistency, and several places where the Methods should state what a statistic is rather than what it is called.

## 2. What was reviewed and how

Read in full: `R/functions.R`, `R/05` to `R/16` (all scripts in `run_pipeline.sh`), `R/00` to `R/04` and `R/06` for the record, `run_pipeline.sh`, README, AGENTS.md, every table in `output/stats/` (primary, supplement and coauthor) and the main-text and supplementary figures.

Checked by computation (scratch scripts, read-only): the R/05 filter footprint; `permute::how(blocks = <character>)` respects blocks; `adjusted_r2()` equals `RsquareAdj(dbrda())`; `partial_r2_term()` and `isolate_block_permanova()` equal `adonis2(by = "margin")` R² and F; the Gower matrix of Bray-Curtis on the episporic set has no negative eigenvalues; the R/10b sterilization R² equals the R/08 treatment R²; CaGg counts in R/11 are consistent with the QC-passed pool set; compartment and soil read depths; the AMF PCoA eigenvalues; the 100-read filter footprint; `jack_summary()` SE against the classical SE of a mean; rbiom normalized weighted and unweighted UniFrac are identical on the pruned and the full tree.

Not done: a rerun of any pipeline step, a review of the DADA2 and decontam settings beyond reading R/02 to R/04, and a check of the manuscript text (none exists on this branch).

## 3. Findings, most important first

### 3.1 R/05 removes every ASV unclassified at Family or Class (critical; resolved 2026-11-04)

**Resolution.** R/05 now uses `!(Order %in% "Chloroplast")` and `!(Family %in% "Mitochondria")` with a `stopifnot()` on the removal counts: 51 chloroplast and 12 mitochondrial ASVs removed, 151 spore pools and 13,266 ASVs kept (13,317 minus the 51 chloroplasts). Option 1 below was taken, with a better tree than planned: R/06 now builds the tree in R (DECIPHER structure-aware RNA alignment, Treeline balanced minimum evolution on TN93+F distances, 10 search rounds, midpoint root). The text below is the original finding.

`R/05_Clean_Physeq.R:39-42`

```r
ps <- subset_taxa(ps, Class != "Chloroplast")
ps <- subset_taxa(ps, Family != "Mitochondria")
```

`subset_taxa()` uses `subset()` semantics, so an `NA` comparison is treated as `FALSE` and the taxon is dropped. Measured on the input object (15,245 ASVs):

| Step | ASVs after | Intended removals | Actual removals |
|---|---|---|---|
| `!is.na(Phylum)` | 15,140 | 105 | 105 |
| `Class != "Chloroplast"` | 14,948 | 0 (no ASV has Class = Chloroplast) | 192, all with `NA` Class |
| `Family != "Mitochondria"` | 10,987 | 12 | 3,961 (12 mitochondria + 3,949 with `NA` Family) |

Footprint of the 4,141 unintended removals:

- 22.7% of spore-pool reads (20.7% sterilized, 24.7% unsterilized), 28.2% of bulk-soil reads. Per pool the loss has median 13% and a maximum of 97.6%.
- Pool SB216 (CL148-15, sterilized, 1,720 reads) was excluded as a failed library because only 42 of its reads survived. With the intended filter the data set has 151 pools, not 150.
- Lineages removed (spore-pool reads): Bacillota with no class call (35 ASVs, 518k reads), Acidobacteriota Subgroup 2 (482 ASVs, 330k), Chloroflexota KD4-96 (135 ASVs, 295k), Terriglobales (403 ASVs, 268k), Elsterales (382 ASVs, 232k), Holophagae Subgroup 7 (183k), Chloroflexota AD3, Gaiellales, Vicinamibacterales, Eremiobacterota. 56% of the removed spore reads come from ASVs never detected in any bulk soil, against 42% for the data set as a whole, so the filter preferentially removed the poorly classified, spore-associated lineages the paper is about.
- 51 chloroplast ASVs (170k spore reads; SILVA 138.2 labels them at Order = "Chloroplast") were removed, but only because they lack a Family call. The rule as written catches none of them.
- With the intended filter the spore object holds 13,317 ASVs instead of 9,741.

The pre-rebuild analysis on `main` used the same R/05 code, so every number collaborators have seen carries this filter.

**Fix** (replace lines 39-42):

```r
## remove chloroplasts and mitochondria ####
# SILVA 138.2 labels chloroplasts at Order and mitochondria at Family. Use %in% so that ASVs
# unclassified at those ranks (NA) are kept; subset_taxa() would drop them (bug found 2026-11-03).
tx <- as.data.frame(as(tax_table(ps), "matrix"))
keep <- !(tx$Order %in% "Chloroplast") & !(tx$Family %in% "Mitochondria")
ps <- prune_taxa(taxa_names(ps)[keep], ps)
```

**Cost of fixing.** R/07 to R/16 rerun as they are (about three hours). The bacterial ASV tree covers exactly the current 9,741 ASVs and none of the removed ones, and R/06 is not runnable in the repository. Three ways forward, in my order of preference:

1. Rebuild the tree with the same recipe (DECIPHER alignment, NJ on the MAFFT server) for the 13,317 ASVs, replace `data/phylogeny/bacterial_ASV_tree.{nwk,rds}`, rerun everything, update the counts in README, AGENTS.md and `R/functions.R:719`.
2. As an interim, fix R/05, rerun Bray-Curtis and Jaccard on the full set, and run UniFrac on the 9,741 tree-covered ASVs with that restriction stated (the `dist_of()` helper in R/08b already does this for soils). This shows quickly whether any conclusion moves before the tree is rebuilt.
3. Keep the filter and declare it in the Methods ("ASVs unclassified at family level were removed"). I do not recommend this. It removes a quarter of the reads with a bias toward exactly the lineages (Acidobacteriota subgroups, Chloroflexota KD4-96 and AD3, Elsterales, uncalled Bacillota) that a reviewer will ask about, and the rationale would be an after-the-fact one.

Whichever route is taken, R/05 should print the number of taxa removed at each step so this cannot recur silently.

### 3.2 Shallow pools enter the composition analyses at full weight (decision)

The QC rule keeps pools with more than 100 reads. Fifteen of the 151 raw pools have fewer than 1,000 reads; in the compartments, 7 episporic pools (minimum 169 reads) and 11 endosporic pools (minimum 436) are below 1,000 (2026-11-09 run; before the R/05 fix the counts were 18, 9 and 12, with a 27-read episporic pool). A 169-read pool is a near-random draw and contributes a full row to the distance matrix, the PERMANOVAs and the partitions. The alpha-diversity analysis already imposes 1,000 reads. Options: apply a depth floor to the composition sets as well (500 or 1,000 reads, stated in Methods), or keep the current rule and add a one-table sensitivity check (partition fractions and the two headline contrasts with pools under 1,000 reads removed). Either is defensible; the current state, with no floor and no check, is the one a reviewer would query.

### 3.3 Tests without an effect size or CI (reporting; against the 2026-11-03 rule)

| Where | Test | Missing | Value computed during review (for the record) |
|---|---|---|---|
| `R/08:109-121`, `08_substrate_overlap_tests.csv` | paired Wilcoxon, matched-soil overlap | Hodges-Lehmann difference and CI | ASV share 0.020 [0.004, 0.056]; read share 0.023 [0.006, 0.060] (2026-11-09 run) |
| `R/08:146`, `08_own_soil_rank_summary.csv` | binomial, own soil ranked first | proportion with CI | 8/141 = 0.057 [0.025, 0.109] vs 0.038 expected |
| `R/08:162-174`, `08_not_in_soil_summary.csv` | paired Wilcoxon, sterilized vs unsterilized | HL difference and CI | not computed |
| `R/08:189-199`, `08_host_specificity_fidelity.csv` | paired Wilcoxon (not reported in paper) | HL difference and CI | optional |
| `R/08:74`, `08_raw_sterilized_vs_unsterilized.csv` | isolate R² on all 151 pools (0.389 wUniFrac) | jackknife CI | R/10b covers treatment only |
| `R/12:148-152`, `12_neutral_sterilized_vs_unsterilized.csv` | paired Wilcoxon on above-neutral and not-in-source shares | HL difference and CI | not computed |
| `R/11:76`, `11_cagg_mycoplasmatales_cooccurrence.csv` | Fisher test on 136 pools | has OR and CI, but pools are not independent (3 per isolate and treatment) | present as descriptive; add the isolate-level count (6 CaGg isolates, Mycoplasmatales in how many of them) |

Fix for the Wilcoxon rows: `wilcox.test(x, y, paired = TRUE, conf.int = TRUE, exact = FALSE)` and write `estimate` and `conf.int`, as R/08c already does. For the binomial: `binom.test(k, n)$conf.int`. For the all-pools isolate R², add it to the R/10b `ster()` block (same `Dall`, isolate term instead of treatment).

### 3.4 "Partial R²" is a marginal SS ratio; say so once (naming, Methods)

`isolate_block_permanova()` and `partial_r2_term()` return SS_term / SS_total, the same quantity `adonis2(by = "margin")` labels R². That is a semipartial (marginal) R², not the partial R² of textbook regression (SS_term / (SS_term + SS_residual)). The code comment says so; the column name and README do not. Define it in the Methods and in the README's statistical paragraph, and consider renaming the column to `marginal_R2` in a future pass (that touches R/08b, 08c, 09, 10, 10b, 12, 13, 14 and the AGENTS table, so a rename is a deliberate job, not a quick edit).

Related point for the text. SS-ratio effect sizes cannot be negative, so their jackknife CIs have a positive floor (about 1/70 for a one-df term) and exclude zero even for null terms (every trait row in `10b_trait_partial_R2_CIs.csv` and the treatment row in `10b_sterilization_R2_CIs.csv`). The CI is a precision statement and the permutation P is the test. The summary already headlines adjusted-R² fractions (which can be negative) for this reason; the Methods should say it in one sentence so a reader does not read "CI excludes 0, P = 0.27" as a contradiction.

### 3.5 What the isolate-block null tests (Methods)

`isolate_block_permanova()` shuffles the tested term together with its trait covariates among isolates, with phylogeny axes (and the family factor, when used) held fixed. This preserves the trait covariance under the null, which is the right choice, but it means the null hypothesis is "no association between the trait block and composition", while the statistic is the marginal F of one trait. Pseudo-F is close to pivotal, so the P values are approximately valid (Anderson and Legendre 1999 reach this conclusion for raw-data permutation with covariates), but the Methods should state the scheme in those words. If a reviewer presses, a Freedman-Lane variant (permute residuals of the reduced model among isolates) is a short addition to the same function and can be reported as a check.

Two smaller points on the same tests. In `R/10:111-122`, `perm_slope()` permutes within family but does not put family in the regression, unlike the PERMANOVA strata tests, which add the family factor to the model. Add `fam` as a covariate when `within_family = TRUE` so the two families of tests mean the same thing. And the within-family heavy-ornamentation tests move only three heavily ornamented isolates (FL736A-12, NC105A-24, FL979A-12); CA203-4 is the sole Entrophosporaceae and cannot be shuffled. Worth a sentence wherever those P values are reported.

### 3.6 Standardized coefficient for a binary term (R/08c)

`std_coef()` (`R/08c:107-113`) scales every numeric predictor to unit SD, including `orn_high`, `orn_any` and `orn_low` (0/1). The coefficient reported for "heavy ornamentation" is the change per SD of the indicator (SD = 0.35), not the group difference. Report the raw group difference for binary terms (skip `code_predictor()` for 0/1 columns, or multiply back by the SD) and label the column "per SD of the trait, or difference between groups for binary codings".

### 3.7 Two thresholds for "detected in soil" (consistency)

R/08's not-in-any-soil share uses `colSums(soil_otu) > 0` (at least one read in some soil). R/16's global union and `soil_taxa_for_rule("any")` use more than one read. The gap is 28 ASVs and 0.2 percentage points of reads (42.42% vs 42.61% of spore reads not in any soil), so no result moves (pre-fix figures), but the README should state one definition for "detected" (one read) and one for "soil taxon" (more than one read), and R/08 line 151 should say which it is using and why.

### 3.8 Stale comments and small inconsistencies

| File | Line | Issue | Edit |
|---|---|---|---|
| `R/13_Figures.R` | 57, 78 | "cluster-bootstrap CIs", "bootstrap CIs" | "leave-one-isolate-out jackknife CIs" |
| `R/09_Assembly_Drivers.R` | 78 | "R/10b bootstraps it" | "R/10b gives jackknife CIs" |
| `R/functions.R` | 898, 917 | "bootstrap CIs", "for bootstrapping" | "jackknife CIs", "for the jackknife" |
| `R/08c_Alpha_Diversity.R` | 3-4 | "keeps 132 of 150 spore pools, 25 of 26 soils" | fixed 2026-11-11: now "136 of 151 spore pools, 24 of 26 soils" (NV401-14 316 reads, CA203-4 873) |
| `R/05_Clean_Physeq.R` | 46 | "fewer than 100 ASV observations" | "100 or fewer reads" (the code is `sample_sums(ps) > 100`) |
| `R/10_Trait_Tests.R` | 9 | "trait tests on the four sets ..., Bray" | reads as if Bray-Curtis were primary; the later paragraph is right |
| `R/10_Trait_Tests.R` | 81-87 | drop-one "none" rows use 1,999 permutations, so their P differs from `10_trait_tests.csv` (e.g. 0.1135 vs 0.1195) | say so in the table header or drop the "none" rows and point to 10_trait_tests |
| `output/stats/07_*` | | `07_compartment_ASV_summary_by_isolate.csv` counts are pre-100-read-filter (9,633 and 11,294 unique ASVs after the R/05 fix); `07_compartment_summary_global.csv` is post-filter (4,681 and 7,294) | state in README (Data and output locations) |
| `R/13_Figures.R` | Fig 3A | P labels overlap for adjacent bars ("P = 0.602P = 0.598") | nudge or stagger; Geoff is editing figures by hand anyway |
| `R/13_Figures.R` | Fig 1 | ellipses are drawn only for families with enough pools (Archaeosporaceae and Entrophosporaceae have none) | say so in the caption |
| `R/13_Figures.R` | Fig S2 | the two endemic compartments are post-100-read-filter and post-soil-removal, so their richness is not comparable with the raw sets beside them | caption sentence; the paired contrasts in Fig S3 only compare like with like, which is right |
| `R/08_Host_and_Compartment_Structure.R` | 123-148, Fig 5A | own-soil rank is confounded with soil library depth (eight soils, nine before the R/05 fix, have 45 or fewer taxa with more than one read; a shallow own soil ranks low whatever the spores carry) | keep the shallow-soil caveat attached to Fig 5A (AGENTS already says the metric is not to be revisited) |
| `R/12_Neutral_Model.R` | | Sloan R² is negative at every depth (−0.17 to −0.53 after the R/05 fix) because 49 to 53% of reads are from taxa absent from the source | say in the Supplement that the fit is poor by construction and that this is the result |

### 3.9 Jackknife behaviour worth a sentence

The jackknife bias for `isolate_within_species` is large relative to the estimate (−0.069 on 0.164 for endosporic weighted UniFrac; −0.133 on 0.131 for the beyond-soil version in R/08b; 2026-11-09 run). The bias is reported and not subtracted, which is the right call for a ratio statistic with k = 28, but it says the fraction is sensitive to single isolates, which the wide CIs already show. One sentence in the Methods ("bias reported, not subtracted; large values flag estimates driven by few isolates") covers it.

The jackknife CI and the label-swap P answer different questions and can disagree. Example (2026-11-09 run): raw unsterilized − sterilized `isolate_within_species` (weighted UniFrac) has CI [−0.259, 0.010] and label-swap P = 0.012; before the R/05 fix the episporic − endosporic version showed the opposite split (CI [−0.231, −0.004], P = 0.092). The CI describes how the observed difference varies when isolates are left out; the label-swap asks whether an arbitrary sterilized/unsterilized labelling would produce it. Report both and say which is the test.

### 3.10 Documentation that will go stale if 3.1 is fixed

Resolved 2026-11-11: README, AGENTS.md, `R/functions.R` (`load_bacterial_tree()`), `run_pipeline.sh` and the R/08c header updated; the R/08 descriptives table regenerated. The Zenodo deposit should be `data/phylogeny/bacterial_ASV_tree_ME.nwk`.

## 4. Verified as correct

These checks ran on the pre-fix data (2026-11-03). The code they cover is unchanged since then except R/05 and R/06, so they still apply; the example values are pre-fix.

- `adjusted_r2()` reproduces `vegan::RsquareAdj(dbrda())` to machine precision for the isolate (0.06512824) and four-trait (0.009388768) models on the episporic Bray-Curtis set.
- `partial_r2_term()` and `isolate_block_permanova()` reproduce `adonis2(by = "margin")` R² (0.01680505) and F (1.24554) for heavy ornamentation given the other traits and phylogeny.
- `permute::how(blocks = <character vector>)` keeps permutations within isolate and within species (R/08 and R/09 pass characters, R/08b passes factors; both work).
- R/10b's treatment-given-isolate R² equals R/08's `adonis2` margin R² for all four distances (differences of 1e-16). R/10b's own check against R/09 and R/10 (tolerance 1e-8) passed in the recorded run.
- rbiom normalized weighted and unweighted UniFrac are identical whether the tree is pruned to the set's ASVs or left whole (maximum absolute difference 0), so pruning per set, per label-swap relabeling, and the jackknife by indexing the full matrix are all exact.
- The Gower-centred Bray-Curtis matrix of the episporic set has no negative eigenvalues, so the adjusted-R² formula applies without a correction there. (Weighted UniFrac is not metric in general; `vegan` applies the same Ezekiel formula in `varpart` for distance input, so the practice matches the standard tool.)
- The AMF phylogeny PCoA has one numerically negative eigenvalue (−1e-5); `Rel_corr_eig` and `Relative_eig` agree, so the 84.1% in `09_phylogeny_axes_variance.csv` is right. The pruned BEAST tree fails `is.ultrametric()` only by rounding.
- `jack_summary()` reproduces the classical SE of a mean (1.298874).
- All 9 CaGg-positive spore pools are in the QC-passed set, so the 9/150 and 6-isolate counts in `11_cagg_summary.csv` are consistent; the 34 Gigaspora pools are the QC-passed count.
- Degrees of freedom in every table are what the designs imply (treatment 1/121; isolate 27/122; isolate within species 11; isolate after soil axes 22; isolate after species and soil axes 7 with 16 species among the 26 soil isolates).
- The label-swap null, the compartment derivation inside it, and the two-sided P with the +1 correction are implemented as described.
- `derive_compartments()` matches the locked definitions, applies soil removal before the episporic subtraction, and applies the 100-read filter within compartment after assignment.
- `run_pipeline.sh` lists every step in dependency order; the only argument is `--soil_rule`; R/14's identity check of the raw sets between soil rules is the right guard and its P-value exclusion for adonis rows is justified.

## 5. Results and evidence

Regenerated 2026-11-11 from the 2026-11-09 run: R/05 filter fixed (section 3.1), 151 pools, 13,266 ASVs, weighted UniFrac on the R/06 minimum-evolution tree. The pre-fix version of this section is at git tag `pre-r05-fix-2026-11-04`, and every changed value is listed in `output/sandbox_2026-11-11/compare_summary.md`.

Weighted UniFrac is the primary distance throughout; Bray-Curtis is given where it changes the picture. CIs are 95% leave-one-isolate-out jackknife unless stated. P values are permutation (9,999 isolate-block or restricted permutations; 999 label-swap relabelings) unless stated. "R²" in test rows is SS_term/SS_total (section 3.4); "adj. R²" rows are partition fractions.

### 5.1 Data set

| Item | Value | Source |
|---|---|---|
| Libraries; reads after primer trimming; after quality filtering | 255; 27.07 M; 25.77 M | `08_descriptives.csv` |
| Spore pools after QC (sterilized / unsterilized) | 151 (76 / 75) | same |
| Isolates; species; genera; families | 28; 17; 10; 5 | same |
| ASVs | 13,266 | same |
| Reads per pool, median (range) | 62,126 (169 to 352,100); 15 pools under 1,000 | same; section 3.2 |
| Bulk soils (isolates with soil) | 26 (26); 24 with 1,000 or more reads; 8 with 45 or fewer taxa above one read | same; review check |
| Endemic episporic compartment | 73 pools, 4,681 ASVs, 3.06 M reads (9,633 ASVs before the 100-read filter) | `07_compartment_summary_global.csv` |
| Endemic endosporic compartment | 76 pools, 7,294 ASVs, 5.94 M reads (11,294 before the filter) | same |
| Matched-soil removal | 1.9% of sterile and 3.2% of unsterile ASV occurrences; 4.2% and 6.1% of reads | `14_soil_rule_comparison.md` |

### 5.2 Sterilization barely changes composition (Fig 1; Fig S2, S3)

| Result | Effect size [CI] | Test, P | Source |
|---|---|---|---|
| Treatment given isolate, all 151 pools, wUniFrac | R² = 0.0040 [−0.0008, 0.0087] | F(1,122) = 0.80, P = 0.71 (permutations within isolate) | `08_raw_sterilized_vs_unsterilized.csv`; `10b_sterilization_R2_CIs.csv` |
| Same, Bray / Jaccard / uUniFrac | 0.0049 [0.0025, 0.0073] / 0.0051 / 0.0042 | P = 0.835 / 0.928 / 0.868 | same |
| Dispersion by treatment, wUniFrac | centroid distance 0.322 vs 0.312 | betadisper P = 0.29 | same |
| Scale bar (26 isolates with soil), wUniFrac: unsterilized vs sterilized | R² = 0.0042 [−0.0015, 0.0099] | P = 0.72 | `08b_spore_vs_soil.csv` |
| Richness, unsterilized − sterilized (isolate means, 1,000 reads, n = 26) | HL −7.4 [−48.1, 19.7] ASVs | Wilcoxon P = 0.53 | `08c_alpha_paired_contrasts.csv` |
| Shannon, same | HL −0.12 [−0.50, 0.27] | P = 0.46 | same |
| Sterilization effect vs heavy ornamentation (n = 4 vs 24 isolates), wUniFrac | 0.007 vs 0.022 | permutation t, P = 0.75 (within family 0.55) | `10_sterilization_efficacy_tests.csv` |
| Episporic read share vs heavy ornamentation | 0.68 vs 0.52 | P = 0.33 (0.26) | same |

### 5.3 Isolate identity structures the community (Figs 1, 2)

| Result | Effect size [CI] | Test, P | Source |
|---|---|---|---|
| Isolate, all 151 pools, wUniFrac | R² = 0.389 (no CI; section 3.3) | F(27,123) = 2.90, P = 0.0001 (free permutation) | `08_raw_sterilized_vs_unsterilized.csv` |
| Same, Bray / Jaccard / uUniFrac | 0.317 / 0.285 / 0.346 | all P = 0.0001 | same |
| Isolate total, per set (R²): episporic / endosporic / unsterilized / sterilized | 0.465 [0.392, 0.539] / 0.557 [0.462, 0.653] / 0.515 [0.425, 0.606] / 0.562 [0.464, 0.659] | all P = 0.0001 | `09_partition_tests.csv`; `10b_partition_test_effect_CIs.csv` |
| Isolate within species (pools permuted within species), per set | 0.170 [0.073, 0.266] / 0.231 [0.082, 0.380] / 0.148 [0.060, 0.236] / 0.233 [0.082, 0.385] | P = 0.006 / 0.0001 / 0.040 / 0.0001 | same |
| Identity total (adj. R²), per set | 0.145 [0.036, 0.254] / 0.308 [0.163, 0.454] / 0.237 [0.099, 0.374] / 0.315 [0.166, 0.463] | | `09_partition.csv`; `10b_partition_CIs.csv` |
| Isolate within species (adj. R²), per set | 0.050 [−0.016, 0.117] / 0.164 [0.010, 0.319] / 0.044 [−0.025, 0.112] / 0.168 [0.011, 0.326] | | same |
| Species beyond phylogeny and traits (adj. R²) | 0.054 [−0.031, 0.139] / 0.106 [0.010, 0.203] / 0.107 [0.015, 0.198] / 0.103 [−0.001, 0.208] | | same |
| Bray-Curtis identity total | 0.069 [0.023, 0.115] / 0.215 [0.120, 0.309] / 0.164 [0.086, 0.241] / 0.215 [0.116, 0.315] | | same |
| Richness partition, identity total (adj. R²): sterilized / unsterilized / endosporic / episporic | 0.704 [0.429, 0.979] / 0.371 [0.050, 0.693] / 0.688 [0.423, 0.953] / 0.220 [−0.105, 0.545] | | `08c_alpha_partition.csv` |
| Shannon partition, identity total: sterilized / unsterilized | 0.578 [0.298, 0.858] / 0.316 [−0.067, 0.698] | | same |

### 5.4 The isolate signal is not a substrate artifact (R/08b)

| Result | Effect size [CI] | Test, P | Source |
|---|---|---|---|
| Spores vs soil given isolate, wUniFrac (167 samples; tree covers 81% of soil reads) | R² = 0.020 [0.006, 0.034] | F(1,140) = 4.15, P = 0.0001 (within isolate) | `08b_spore_vs_soil.csv`; `08b_tree_read_share_by_type.csv` |
| Soil vs unsterilized / soil vs sterilized, wUniFrac | 0.033 [0.009, 0.057] / 0.029 [0.010, 0.048] | P = 0.0003 / 0.0001 | same |
| Same three, Bray-Curtis (all reads) | 0.012 [0.006, 0.018] / 0.019 [0.009, 0.028] / 0.018 [0.010, 0.027] | P = 0.0001 / 0.0003 / 0.0001 | same |
| Soil composition (Bray PCoA 1-3, 25.6% of soil variance), adj. R² alone: episporic / endosporic / unsterilized / sterilized | 0.009 [−0.011, 0.028] / 0.052 [0.006, 0.098] / 0.034 [−0.013, 0.081] / 0.057 [0.007, 0.107] | soil axes shuffled among isolates: P = 0.54 / 0.069 / 0.15 / 0.052 | `08b_substrate_partition.csv`; `08b_substrate_tests.csv` |
| Soil given phylogeny and traits | R² 0.070 / 0.094 / 0.085 / 0.097 | P = 0.055 / 0.10 / 0.030 / 0.087 | `08b_substrate_tests.csv` |
| Identity beyond soil (adj. R²) | 0.128 [0.015, 0.241] / 0.245 [0.110, 0.379] / 0.196 [0.069, 0.323] / 0.245 [0.108, 0.382] | isolate after soil axes (22 df, free permutation): all P = 0.0001 | same two files |
| Isolate within species beyond soil (adj. R²) | 0.035 [−0.023, 0.092] / 0.131 [−0.018, 0.280] / 0.034 [−0.043, 0.111] / 0.129 [−0.018, 0.276] | isolate after species and soil (7 df, within species): P = 0.008 / 0.0001 / 0.023 / 0.0001 | same |

### 5.5 Spores are not a sample of their substrate (Fig 5; Supplement Fig S1; coauthor Venns)

| Result | Effect size [CI] | Test, P | Source |
|---|---|---|---|
| Share of pool ASVs detected in matched soil, unsterilized vs sterilized (26 isolates) | 5.6% vs 2.4%; HL difference 0.020 [0.004, 0.056] (review) | paired Wilcoxon V = 225, P = 0.0085 | `08_substrate_overlap_tests.csv` |
| Share of reads, same | 6.9% vs 3.8%; HL 0.023 [0.006, 0.060] (review) | V = 234, P = 0.0037 | same |
| Reads from taxa in own soil vs best other soil (median per pool) | 1.1% vs 23.4% | | `08_own_soil_rank_summary.csv` |
| Own soil ranked first among 26 soils | 8 of 141 pools, 5.7% [2.5, 10.9] (review) vs 3.8% expected; median rank 13.5 | binomial P = 0.18 | same; Fig 5A |
| Reads from ASVs not detected in any bulk soil | 44.9% of spore reads (5,905 ASVs); median pool 58.9%; 77.0% of those reads from ASVs in 3 or more isolates; 24 of 28 isolates above 25% | sterilized 55.2% vs unsterilized 54.1%, V = 222, P = 0.68 | `08_not_in_soil_summary.csv`; Fig 5B |
| Venn, per-isolate occurrences (26 isolates with soil) | in all three sets 0.6% of occurrences, 4.6% of spore reads; unsterilized only 22%, sterilized only 27% | | `16_venn_regions_overall.csv` |
| Venn, global union (soil = more than one read in any soil) | in all three 41.7% of ASVs, 52.7% of reads | | same |
| Sloan neutral model, soil as source, 1,000 reads | m = 0.0015 (sterilized), 0.0014 (unsterilized); R² −0.22, −0.17; 53% and 52% of reads from taxa absent from source; 28% and 25% above neutral | above-neutral share sterilized vs unsterilized P = 0.55 | `12_neutral_fit_summary.csv`; `12_neutral_sterilized_vs_unsterilized.csv`; Fig S1 |
| Above-neutral share vs heavy ornamentation | | P ≥ 0.22 at every depth | `12_neutral_trait_tests.csv` |

### 5.6 The spore is a layered habitat: compartments differ in how identity and traits act (Figs 2, 3B; Figs S2, S3)

| Result | Effect size [CI] | Test, P | Source |
|---|---|---|---|
| Isolate within species, episporic − endosporic, wUniFrac (adj. R² difference) | −0.114 [−0.234, 0.006] | label-swap null 95% [−0.125, 0.027], P = 0.084 | `10b_partition_contrast_CIs.csv`; `09_compartment_contrasts.csv` |
| Same, raw unsterilized − sterilized | −0.125 [−0.259, 0.010] | null [−0.096, 0.096], P = 0.012 | same |
| Identity total, episporic − endosporic / raw | −0.163 [−0.322, −0.005] / −0.078 [−0.274, 0.117] | P = 0.348 / 0.170 | same |
| Isolate within species, Bray: episporic − endosporic / raw | −0.099 [−0.188, −0.010] / −0.069 [−0.150, 0.011] | P = 0.036 / 0.014 | same |
| Same, Jaccard / uUniFrac (episporic − endosporic) | −0.074 / −0.120 | P = 0.006 / 0.006 | `09_compartment_contrasts.csv` |
| Identity total, uUniFrac, episporic − endosporic | −0.169 | P = 0.030 | same |
| Richness, episporic − endosporic (26 isolates, 1,000 reads) | HL −63.3 [−111.5, −14.6] ASVs; 10 of 26 isolates episporic higher | P = 0.009 | `08c_alpha_paired_contrasts.csv`; Fig S3 |
| Shannon, same | HL −0.46 [−0.88, 0.15] | P = 0.15 | same |
| exp(Shannon), same | HL −30.6 [−62.2, −5.3] | P = 0.009 | same |
| Traits, episporic − endosporic, wUniFrac (adj. R² difference): unique / total | +0.029 [−0.037, 0.094] / +0.030 [−0.022, 0.081] | P = 0.046 / 0.032 | `10b_partition_contrast_CIs.csv`; `09_compartment_contrasts.csv` |
| Traits, raw unsterilized − sterilized, wUniFrac: unique / total / heavy ornamentation unique | +0.061 [−0.017, 0.138] / +0.049 [−0.016, 0.113] / +0.024 [−0.007, 0.055] | P = 0.034 / 0.020 / 0.012 | same |
| Same, Bray-Curtis | +0.015 / +0.012 / +0.012 | P = 0.21 / 0.21 / 0.004 | `09_compartment_contrasts.csv` |
| Phylogeny and single-trait fractions, episporic − endosporic, wUniFrac | phylogeny unique −0.026; heavy ornamentation +0.009; wall investment +0.008 | P = 0.56 / 0.22 / 0.20 | same |

Trait structure is stronger on the surface than in the interior under weighted UniFrac. This is a secondary main-text result (decision 2026-11-11). It points the same way in Bray-Curtis, more weakly, and is absent in Jaccard. The jackknife CIs on these differences include zero; the label-swap P is the test (section 3.9).

### 5.7 Phylogeny and traits (Fig 3A)

| Result | Effect size [CI] | Test, P | Source |
|---|---|---|---|
| Trait vs phylogeny axes across 17 species | only volume vs PC2 r = −0.55 (P = 0.022); all other r between −0.34 and 0.28, P ≥ 0.18 | Pearson | `09_trait_phylogeny_correlations.csv` |
| Phylogeny axes 1-3, cophenetic variance | 84.1% | | `09_phylogeny_axes_variance.csv` |
| Traits given phylogeny (4 df), wUniFrac: episporic / endosporic / unsterilized / sterilized | R² 0.094 [0.036, 0.152] / 0.064 [0.030, 0.098] / 0.127 [0.052, 0.202] / 0.070 [0.029, 0.111] | P = 0.043 / 0.88 / 0.0087 / 0.77 | `09_partition_tests.csv`; `10b_partition_test_effect_CIs.csv` |
| Same, Bray-Curtis | R² 0.066 / 0.063 / 0.080 / 0.066 | P = 0.091 / 0.95 / 0.070 / 0.86 | `09_partition_tests.csv` |
| Phylogeny given traits (3 df) | 0.044 / 0.068 / 0.062 / 0.069 | P = 0.72 / 0.39 / 0.23 / 0.37 | same |
| Traits unique (adj. R²), per set | 0.042 [−0.020, 0.105] / 0.014 [−0.022, 0.049] / 0.081 [−0.002, 0.163] / 0.020 [−0.024, 0.063] | | `10b_partition_CIs.csv` |
| Phylogeny unique (adj. R²), per set | 0.004 [−0.027, 0.035] / 0.031 [−0.019, 0.081] / 0.026 [−0.015, 0.068] / 0.032 [−0.022, 0.086] | | same |
| Heavy ornamentation (2 µm or more, 4 isolates) given other traits and phylogeny, wUniFrac, unsterilized pools | R² 0.035 [0.004, 0.066] | P = 0.058 (within family 0.088) | `10_trait_tests.csv`; `10b_trait_partial_R2_CIs.csv` |
| Same, episporic / endosporic / sterilized | 0.022 / 0.013 / 0.013 | P = 0.18 / 0.81 / 0.81 (within family 0.066 / 0.86 / 0.81) | same |
| Wall investment given heavy ornamentation, volume, shape, phylogeny, wUniFrac, unsterilized | 0.040 [0.000, 0.079] | P = 0.032 (0.046) | same |
| Same, episporic / endosporic / sterilized | 0.027 [0.009, 0.045] / 0.019 / 0.021 | P = 0.074 / 0.51 / 0.45 | same |
| Ornamentation as a gradient, unsterilized, wUniFrac: continuous height / rank / any vs smooth | 0.038 / 0.039 / 0.041 | P = 0.042 / 0.037 / 0.032 (within family 0.049 / 0.035 / 0.027) | `10_trait_tests.csv` |
| Same, episporic | 0.024 / 0.026 / 0.027 | P = 0.13 / 0.090 / 0.071 (within family 0.086 / 0.037 / 0.026) | same |
| Spore shape, wUniFrac, unsterilized / episporic | 0.037 / 0.028 | P = 0.043 (within family 0.023) / 0.068 (0.030) | same |
| Bray-Curtis, unsterilized: heavy ornamentation / wall investment | 0.026 [0.008, 0.044] / 0.027 [0.007, 0.046] | P = 0.024 (0.066) / 0.018 (0.037) | same |
| Bray-Curtis, episporic, heavy ornamentation | 0.017 | P = 0.15 (within family 0.018) | same |
| Drop-one-ornamented-isolate (1,999 perms), unsterilized wUniFrac: wall investment / heavy ornamentation | max P 0.073 (1 of 8 drops above 0.05) / 0.13 (8 of 8) | | `10_drop_one_isolate.csv` |
| Same, Bray: wall investment / heavy ornamentation | 0.038 (0 of 8) / 0.19 (1 of 8) | | same |
| Trait effects on richness or Shannon, any set | all R² ≤ 0.09, CIs include 0 | all P ≥ 0.10 | `08c_alpha_trait_tests.csv` |
| Exploratory, low (1 µm or less) vs smooth, wUniFrac: endosporic / sterilized / unsterilized / episporic | R² 0.044 [−0.007, 0.094] / 0.045 / 0.038 / 0.026 | P = 0.026 / 0.027 / 0.038 / 0.096; within family 0.16 / 0.14 / 0.043 / 0.076; Bray all ≥ 0.054 | `14_exploratory_low_vs_smooth.csv` (Supplement at most) |

### 5.8 Endobacteria (Fig 4; Discussion)

Unchanged by the R/05 fix apart from the pool total.

| Result | Value | Source |
|---|---|---|
| Ca. Glomeribacter ASVs; species call | 11; gigasporarum; one V4-identical group of 6 ASVs carries 89,392 of 90,986 reads | `11_cagg_summary.csv`; `11_cagg_v4_groups.csv` |
| Spore pools positive; isolates | 9 of 151; 6 isolates (CA203-4, MN408A-29, NE202-29, SC705-13, WV270-22, SC707-24); 0 of 34 Gigaspora pools (6 isolates); 0 reads in 4 negative controls; 2 NEON soils | same; `11_cagg_occurrence.csv` |
| CaGg x Mycoplasmatales (136 pools with 1,000 or more reads) | 8 of 9 CaGg-positive pools carry Mycoplasmatales; Mycoplasmatales in 48 pools, 20 isolates; OR 17.1 [2.2, 777], Fisher P = 0.001 (pools not independent; section 3.3) | `11_cagg_mycoplasmatales_cooccurrence.csv` |
| Lastovetsky et al. 2024 (84 runs) | no exact 150-bp matches; closest abundant variant 97.0% identical (T2_100_13, 26.9% of its reads within 2 mismatches) | `11_lastovetsky2024_comparison.txt` |

### 5.9 Supplement: soil rule, other distances

| Result | Paired rule | Any-soil rule | Source |
|---|---|---|---|
| Reads removed as soil taxa, sterile / unsterile | 4.2% / 6.1% | 60.6% / 49.5% | `14_soil_rule_comparison.md` |
| Identity total, endosporic, wUniFrac / Bray | 0.308 / 0.215 | 0.263 / 0.154 | same |
| Isolate within species, episporic − endosporic, wUniFrac | −0.114, P = 0.084 | −0.113, P = 0.054 | same |
| Traits unique, episporic − endosporic, wUniFrac | +0.029, P = 0.046 | +0.010, P = 0.34 | same |
| Exploratory low vs smooth, episporic, wUniFrac | P = 0.096 (within family 0.076) | P = 0.031 (0.049) | same |
| Raw-set results identical between rules | verified by R/14 | | `R/14` check |

### 5.10 Co-author resources (not paper figures)

| Result | Value | Source |
|---|---|---|
| Top genera in spore pools (mean relative abundance) | Bacillota with no class call 5.9%, Fibrobacteraceae possible genus 04 4.9%, Comamonadaceae (family) 3.9%, Xanthobacteraceae (family) 2.9%, Mycoplasmataceae type III 2.5%, Chloroflexota KD4-96 (class) 2.3%, Bradyrhizobium 2.2%, Sphingomonas 2.1% | `coauthor/15_top50_genera.csv` |
| Spore vs matched soil, 24 paired isolates, 660 genera | 45 spore-enriched (FDR < 0.05, CI above 0), 0 soil-enriched, 159 spore-only (3 or more isolates, no soil) | `coauthor/15_spore_vs_soil_enrichment_general.csv`; `15_spore_only_genera.csv` |
| Largest enrichments (HL log2 ratio [CI], all FDR 0.039) | Bacillota with no class call 8.1 [4.9, 10.6]; Mycoplasmataceae type III 7.2 [4.0, 9.2]; Fibrobacteraceae possible genus 04 6.7 [5.1, 9.0]; Lysobacteraceae (family) 5.8 [4.1, 7.5]; Chloroflexaceae FFCH7168 5.0 [4.1, 6.1] | same |
| Effusibacillus | 10 isolates, 0 of 24 soils; log2 3.3 [1.7, 5.0], FDR 0.061 (spore-only flag) | same |
| Venn diagrams overall and per isolate | drawn in ggplot2 | `coauthor/16_*.png` |

The Bacillota with no class call were among the ASVs the old R/05 filter removed (section 3.1). They are now the most abundant label on spores, on spores of 14 isolates and in none of the soils. A closer look at what they are (BLAST, or placement on the tree) is worth doing before anyone writes about them.

## 6. Consolidated edit list

Ordered by the amount of downstream work.

1. Done 2026-11-04 to 2026-11-11: R/05 fixed, tree rebuilt (R/06), pipeline rerun, README, AGENTS.md and `R/functions.R` updated.
2. Decide on a depth floor or a sensitivity table for composition analyses (section 3.2); if a floor, apply it in R/09, R/10, R/10b and R/08b where the sets are built, and state it in README and AGENTS.
3. Add HL estimates and CIs to the R/08 and R/12 Wilcoxon tests, a CI to the own-soil binomial, and the all-pools isolate R² to R/10b (section 3.3).
4. Methods and README sentences: define the SS-ratio "partial R²" and its positive-floor CI; describe the isolate-block null as "trait block shuffled among isolates, phylogeny fixed"; note that jackknife bias is reported, not subtracted (sections 3.4, 3.5, 3.9).
5. `R/10:111-122`: add family to the regression in the within-family `perm_slope()`; `R/08c:107-113`: group difference for binary terms (sections 3.5, 3.6).
6. `R/08:151`: state the one-read "detected" threshold; README: one sentence on the two thresholds (section 3.7).
7. Stale comments and captions in section 3.8 (R/13 lines 57 and 78, R/09 line 78, functions.R lines 898 and 917, R/05 line 46, R/10 line 9, the drop-one "none" rows, the 07 pre- vs post-filter note).

## 7. Limits of this review

The original review did not rerun the pipeline. Section 5 now comes from the 2026-11-09 rerun after the R/05 fix; sections 3 and 4 keep their 2026-11-03 checks, with numbers updated where marked. I did not audit the DADA2 parameters, the decontam call (prevalence method, default threshold 0.1, four controls) or the SILVA assignment beyond confirming that the pipeline does what R/02 to R/04 say. The chloroplast rank finding came from the taxonomy table, not from the SILVA documentation, so confirm against the trainset labels before relying on it elsewhere. Pseudoreplication of species-level trait values was not raised, per AGENTS.md.
