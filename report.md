# Bacteria of arbuscular mycorrhizal fungal spores: analysis methods and results

TIDAL Lab, William & Mary. Draft for co-authors, 2026-11-12.

**About this version.** It replaces every earlier draft and results list. A file-pairing bug in our primer-trimming step had given most sequencing libraries another sample's name, so all earlier sample-level results were computed on permuted labels. The pipeline was fixed and rerun from the raw SRA reads on 2026-11-11/12. The SRA submission was correct throughout. Several earlier conclusions reverse here, notably on how closely spores resemble their substrate, where *Ca.* Glomeribacter occurs, and which spore layer carries the trait signal.

## Overview

We sequenced bacterial 16S rRNA (V3–V4) from spores of 28 AMF isolates held at INVAM and asked how host identity, host phylogeny and spore traits shape bacterial assembly in two layers of the spore, the surface (episporic) and the interior (endosporic). Spores carry much of their own culture substrate. About two-thirds of spore reads come from bacteria also found in the isolate's own bulk substrate, and the own substrate is the best match among 28 for 44% of spore pools. Isolate identity still structures the spore community well beyond what the substrate explains (42% of compositional variation in whole-spore pools, adjusted R²). In the interior, host phylogeny and spore traits (spore volume, wall investment, heavy ornamentation) leave a clear mark. On the surface they leave none. Surface sterilization shifts composition slightly and leaves about 40% fewer ASVs per pool. *Candidatus* Glomeribacter gigasporarum occurs only in Gigasporaceae hosts and always with Mycoplasmatales.

## Methods

### Samples and sequence data

The 28 isolates cover 17 species, 10 genera and 5 families. For each isolate, spores were split into six pools. Three were surface-sterilized (10% bleach, then 70% ethanol) and three were left untreated. One bulk-substrate sample per isolate was sequenced alongside. All 255 libraries (spore pools, substrates, 44 NEON soils and controls) were processed together from the raw reads (SRA PRJNA1276452). Primers were removed with cutadapt, ASVs were inferred with DADA2 (pseudo-pooled), and contaminants were scored with decontam (prevalence method, threshold 0.1) against four negative controls (two spore-extraction controls, two DNA-extraction blanks). ASVs with at least 100 reads were classified against SILVA 138.2 to genus. Chloroplasts (Order) and mitochondria (Family) were removed, keeping ASVs unclassified at those ranks, and samples with 100 or fewer reads were dropped. The analysis set holds 149 spore pools (74 sterilized, 75 unsterilized; median 9,726 reads, 25 pools under 1,000), 3,261 ASVs and 28 bulk substrates. The WV222-21 substrate library is shallow (629 reads, one taxon with more than one read), so that isolate in effect has no substrate exclusion. All other substrates hold 19,682 to 468,265 reads.

### Bacterial communities analysed

Within each isolate, ASVs were assigned to two operational communities, and the pools were also analysed as sequenced.

- **Endemic endosporic community.** ASVs detected (at least one read) in any surface-sterilized pool of the isolate, excluding ASVs detected in the isolate's own bulk substrate (more than one read).
- **Endemic episporic community.** ASVs detected in the isolate's unsterilized pools, excluding substrate ASVs and everything in the endosporic community.
- **Whole-spore community.** The unsterilized pools as sequenced, with nothing removed. The sterilized pools are analysed the same way.

ASVs found in both sterilized and unsterilized pools count as endosporic, so the episporic community is the conservative "found only on the surface" fraction. Substrate taxa are removed from both endemic communities before the episporic subtraction, and ASVs with fewer than 100 reads within a compartment are dropped after assignment. "Endemic" means not detected in the matched substrate. The categories are operational and do not prove location. The endosporic fraction includes bacteria embedded in the spore wall as well as cytoplasmic ones.

The whole-spore and sterilized sets have two jobs. First, they depend on none of the compartment rules (the sterile subtraction, the substrate removal and the read filter), so every compartment analysis is repeated on them as a check. Surface-versus-interior contrasts are tested both as episporic minus endosporic and as unsterilized minus sterilized. A result found in both versions is not a product of the subtraction rules. Second, the whole-spore community is the full bacterial load a spore carries and disperses with.

Substrate removal is heavy. It took out 57% of ASV occurrences and 68% of reads from sterilized pools, and 62% and 69% from unsterilized pools. The endemic communities are therefore the minority of spore reads that the substrate does not account for. The episporic compartment holds 72 pools (28 isolates), 1,010 ASVs and 1.19 M reads. The endosporic compartment holds 68 pools (27 isolates), 653 ASVs and 0.87 M reads. SC707-24 has no endosporic community, because none of its sterilized-pool ASVs survive the substrate and read filters. A stricter rule that removes taxa found in any of the 28 substrates is reported as a sensitivity analysis (Results 9).

![**ASV overlap among unsterilized pools, sterilized pools and bulk substrate.** Left, each ASV counted once across the whole study (substrate = more than one read in any substrate). Right, overlaps counted within each isolate against its own substrate and summed over the 28 isolates. Labels give the ASV count, the share of ASVs and the share of spore-pool reads. Unsterilized-only = endemic episporic; sterilized and not in substrate = endemic endosporic (both before the 100-read filter).](output/figs/coauthor/16_venn_overall.png){width=100%}

![**ASV overlap for each isolate.** Counts of ASVs in unsterilized pools, sterilized pools and the isolate's own bulk substrate (more than one read). Isolates are ordered by AMF family. The WV222-21 substrate library holds a single taxon.](output/figs/coauthor/16_venn_by_isolate.png){width=100%}

### Community distances and the bacterial phylogeny

Normalized weighted UniFrac is the primary distance. A collaborator requested it before any UniFrac results existed. Bray-Curtis on relative abundances, Jaccard on presence-absence and unweighted UniFrac are reported alongside it. UniFrac uses a phylogeny of all 3,261 spore-pool ASVs built in R with DECIPHER. Sequences were aligned as RNA with `AlignSeqs()`, so predicted rRNA secondary structure guides gap placement, then refined with `AdjustAlignment()`. The tree is a balanced minimum-evolution tree (`Treeline()`) on TN93+F-corrected distances, optimized for 10 search rounds and midpoint-rooted.

### Host predictors

AMF phylogeny enters as PCoA axes 1–3 of cophenetic distance among the 17 species on the TraitAM phylogeny (84.1% of the variance). Traits are TraitAM species-level values applied to each isolate (mean ornamentation height, mean spore volume, median spore shape, mean wall investment). Ornamentation is coded as heavy (2 µm or more; 4 isolates) versus the rest, which follows the natural gap in observed heights (0, 0.75 and 1 µm against 2, 2.5, 3.75 and 5 µm). Continuous height, rank and any-versus-smooth codings are reported too. Isolates of the same species are treated as independent replicates of a trait value.

### Statistical framework

Analyses run at the spore-pool level. Isolate-level predictors (traits, phylogeny axes, host labels) are tested with isolate-block permutation in a distance-based PERMANOVA. Predictor values are shuffled among isolates, so all pools of an isolate move together, and free permutation of pools is never used for these terms. Each trait is tested given the other traits and the phylogeny axes. The trait block is shuffled as a unit, preserving trait covariance, and the phylogeny axes stay fixed. Tests are run unrestricted and within AMF family, with family added to the model. Isolate total is tested by free permutation of pools, and isolate within species by permuting pools within species.

Composition is partitioned into nested adjusted-R² fractions of distance-based models: phylogeny, traits, their shared part, species beyond phylogeny and traits, and isolate within species. "Identity total" is the adjusted R² of isolate. Each fraction is paired with the PERMANOVA that tests it (for example, traits unique with traits given phylogeny). R² in test rows is the marginal ratio SS_term/SS_total. A ratio of sums of squares cannot be negative, so its CI has a small positive floor and can exclude zero for a null term. Read the permutation P as the test, and treat adjusted R² (which can be negative) as the headline effect size.

Every effect size carries a 95% CI from a leave-one-isolate-out jackknife (estimate ± t(0.975, k − 1) × jackknife SE, k isolates). Jackknife bias is reported in the tables behind this document and is not subtracted. Jackknife intervals for single-trait partial R² are wide, because dropping one of the four heavily ornamented isolates changes the estimate a lot. Some of them include zero although the permutation P is small.

Whether a driver acts differently in the two layers is tested against a label-swap null. Sterilized and unsterilized labels are shuffled within isolate, the compartments are rebuilt with the rules above, and the fraction difference is recomputed (999 relabelings). For the derived compartments this null need not centre on zero, because the subtraction rules make the two compartments unequal. The observed difference is judged against the null interval, not against zero. The raw unsterilized-minus-sterilized difference, with nothing subtracted, is the assumption-light version of the same contrast.

Primary tests use 9,999 permutations, sensitivity tests 1,999 and label-swap nulls 999, all with a fixed seed. Table columns give the effect size with its 95% CI, the test with its statistic and degrees of freedom, and the P value. Where four sets are listed, the order is episporic / endosporic / whole spore (unsterilized) / sterilized.

### Specific analyses

- **Sterilization.** PERMANOVA of treatment given isolate on all pools, with permutations within isolate, and a dispersion test (`betadisper`) blocked the same way. We tested whether sterilization worked less well on heavily ornamented spores by regressing each isolate's sterilization effect (mean between-treatment minus mean within-treatment distance) on heavy ornamentation, with a permutation test on t.
- **Substrate.** Spores versus their own substrate (PERMANOVA of sample type given isolate, permutations within isolate; 28 isolates). The phylogeny covers spore ASVs only, so UniFrac here uses tree-covered ASVs (88% of substrate reads). Substrate composition (Bray-Curtis PCoA axes 1–3 of the 28 substrates, 26.7% of their variance) enters the variance partition as an isolate-level component, tested by shuffling substrate axes among isolates.
- **Substrate resemblance.** Share of each pool's ASVs and reads detected in its own substrate; the rank of the own substrate among all 28 by the share of pool reads it explains (exact binomial test against 1/28); and the share of spore reads from ASVs detected in no substrate.
- **Neutral model.** Sloan neutral community model with the bulk substrates as source, fitted separately to sterilized and unsterilized pools over 25 rarefactions at each of 1,000, 3,000 and 5,000 reads.
- **Alpha diversity.** Richness, Shannon and exp(Shannon) from 100 rarefactions at 1,000 reads (124 of 149 pools, 27 of 28 substrates; 5,000 reads as a check). Paired contrasts on isolate means use Wilcoxon signed-rank tests with Hodges-Lehmann (HL) estimates and CIs. Partitions and trait tests follow the composition framework.
- **Endobacteria.** ASVs assigned to *Candidatus* Glomeribacter (CaGg) were tracked by pool, host and treatment, and in eight control libraries and the NEON soils. CaGg co-occurrence with Mycoplasmatales was tested in pools with 1,000 or more reads (Fisher's exact test). Our CaGg V4 sequences were compared with spore reads from Lastovetsky et al. (2024).
- **Spore-associated genera.** Genus-level relative abundance in spore pools against the isolate's own substrate (samples with 1,000 or more reads, 27 isolates). Per-isolate log2(spore/substrate) gives an HL estimate and CI, with a Wilcoxon test and Benjamini-Hochberg FDR over genera detected in 3 or more isolates. Genera on spores of 3 or more isolates and in no substrate are flagged as spore-only. The same isolate-level screen compares episporic with endosporic and unsterilized with sterilized pools (paired; HL log2 ratio and Wilcoxon signed-rank test), heavily ornamented with other isolates (HL shift in log2 relative abundance and Wilcoxon rank-sum test) and genus abundance with wall investment (Spearman correlation), with BH FDR within each contrast. Genera with unadjusted P < 0.01, a CI excluding zero and at least a two-fold difference are listed as candidates for follow-up.
- **Sensitivity.** (a) Each ornamented isolate dropped in turn (1,999 permutations), run for the whole-spore and episporic sets. (b) A stricter substrate rule that removes ASVs found in any of the 28 substrates (more than one read), applied to every isolate.

## Results

Weighted UniFrac unless stated. Brackets are 95% CIs (jackknife unless stated).

### 1. Surface sterilization shifts composition slightly and removes taxa

Sterilization explains about 1% of compositional variation, a small shift but a consistent one under every distance (Figure 3). Sterilized pools are more variable among themselves and hold about 20 fewer ASVs at 1,000 reads. Sterilization works no worse on heavily ornamented spores.

| Result | Effect size [95% CI] | Test and statistic | P |
|---|---|---|---|
| Treatment given isolate, all 149 pools | R² = 0.0077 [0.0005, 0.0149] | PERMANOVA, permutations within isolate, F(1,120) = 1.82 | 0.019 |
| Same, Bray-Curtis / Jaccard / unweighted UniFrac | R² = 0.0090 [0.0052, 0.0128] / 0.0095 [0.0063, 0.0128] / 0.0195 [0.0034, 0.0356] | F(1,120) = 1.74 / 1.60 / 3.37 | 0.0001 / 0.0001 / 0.0003 |
| Dispersion, sterilized − unsterilized distance to centroid | 0.031 [−0.001, 0.064] (0.389 vs 0.357) | betadisper, F(1,147) = 5.25 | 0.0057 |
| Same, Bray-Curtis | 0.008 [0.001, 0.015] (0.691 vs 0.683) | F(1,147) = 5.49 | 0.0043 |
| Richness, unsterilized − sterilized (25 isolates, 1,000 reads) | HL 19.9 [2.9, 39.7] ASVs (58.9 vs 35.0); unsterilized higher in 17 of 25 | Wilcoxon signed-rank, V = 246 | 0.026 |
| Shannon, same | HL 0.42 [−0.14, 0.99] | V = 215 | 0.16 |
| Sterilization effect, heavily ornamented − other (4 vs 24 isolates) | 0.065 [−0.078, 0.209] (0.112 vs 0.047) | permutation t, t(26) = 0.94 | 0.36 (within family 0.28) |
| Episporic share of unsterilized reads, same comparison | −0.019 [−0.267, 0.229] (0.25 vs 0.27) | t(26) = −0.16 | 0.90 (within family 0.91) |

CIs for the last two rows are t intervals on the group difference. The richness difference holds at 5,000 reads (HL 34.1 [6.3, 52.1], 19 isolates, P = 0.019).

![**Ordination of spore pools by treatment.** Principal coordinates of weighted UniFrac distances among all 149 pools, split by treatment and coloured by AMF family. Ellipses are drawn for families with enough pools.](output/figs/Fig1_ordination_family_treatment_wunifrac.png){width=95%}

### 2. Isolate identity structures the community

Isolate explains 49% of compositional variation across all pools (raw R²). Once model size is accounted for, it explains 42 to 44% of the interior and whole-pool sets but only 18% of the episporic community. A smaller part separates isolates of the same species, and that within-species part is significant in every set (Figure 4).

| Result | Effect size [95% CI] | Test and statistic | P |
|---|---|---|---|
| Isolate, all 149 pools | R² = 0.486 [0.391, 0.580] | PERMANOVA, free permutation, F(27,121) = 4.23 | 0.0001 |
| Same, Bray-Curtis / Jaccard / unweighted UniFrac | R² = 0.367 [0.303, 0.432] / 0.275 [0.245, 0.305] / 0.287 [0.251, 0.323] | F(27,121) = 2.60 / 1.70 / 1.80 | all 0.0001 |
| Isolate total, per set | R² = 0.488 [0.410, 0.566] / 0.647 [0.539, 0.754] / 0.641 [0.536, 0.746] / 0.640 [0.539, 0.741] | free permutation, F(27,44) = 1.56 / F(26,41) = 2.89 / F(27,47) = 3.11 / F(27,46) = 3.03 | all 0.0001 |
| Isolate within species, per set | R² = 0.183 [0.080, 0.287] / 0.160 [0.076, 0.245] / 0.149 [0.053, 0.245] / 0.136 [0.059, 0.212] | pools permuted within species, F(11,44) = 1.43 / F(11,41) = 1.69 / F(11,47) = 1.77 / F(11,46) = 1.57 | 0.003 / 0.0007 / 0.0002 / 0.008 |
| Identity total, per set | adj. R² = 0.175 [0.062, 0.287] / 0.422 [0.248, 0.597] / 0.435 [0.269, 0.601] / 0.428 [0.266, 0.591] | fraction; tested by isolate total | |
| Isolate within species, per set | adj. R² = 0.072 [−0.015, 0.158] / 0.085 [0.016, 0.153] / 0.083 [−0.012, 0.178] / 0.063 [−0.001, 0.127] | fraction; tested by isolate within species | |
| Species beyond phylogeny and traits | adj. R² = 0.065 [−0.020, 0.150] / 0.082 [−0.008, 0.173] / 0.187 [0.039, 0.335] / 0.171 [0.046, 0.295] | fraction | |
| Identity total, Bray-Curtis | adj. R² = 0.144 [0.048, 0.240] / 0.207 [0.085, 0.329] / 0.313 [0.184, 0.441] / 0.223 [0.106, 0.340] | fraction | |
| Identity total, richness: sterilized / unsterilized / endosporic / episporic | adj. R² = 0.342 [0.178, 0.507] / 0.422 [−0.205, 1.05] / 0.079 [−0.188, 0.345] / 0.077 [−0.194, 0.348] | fraction | |
| Identity total, Shannon: sterilized / unsterilized | adj. R² = 0.426 [0.130, 0.721] / 0.308 [−0.106, 0.723] | fraction | |

![**Variance partition of composition.** Adjusted R² (%) of isolate within species, species beyond phylogeny and traits, phylogeny (unique) and traits (unique) for each community set, with 95% jackknife CIs. Weighted UniFrac.](output/figs/Fig2_variation_partition_wunifrac.png){width=85%}

### 3. The isolate signal is not a substrate signal

Spore communities differ clearly from their own substrate, which is far richer (Results 4). Variation among the 28 substrates (their first three PCoA axes) does not predict how spore communities differ among isolates, and isolate identity stays as large after substrate composition is removed. The WV222-21 substrate library is shallow (629 reads), so its position on the substrate axes is unreliable.

| Result | Effect size [95% CI] | Test and statistic | P |
|---|---|---|---|
| Spores vs own substrate, given isolate (177 samples) | R² = 0.056 [0.039, 0.073] | PERMANOVA, permutations within isolate, F(1,148) = 14.8 | 0.0001 |
| Substrate vs unsterilized / substrate vs sterilized | R² = 0.082 [0.056, 0.108] / 0.096 [0.067, 0.124] | F(1,74) = 12.6 / F(1,73) = 14.5 | 0.0001 / 0.0001 |
| Same three comparisons, Bray-Curtis | R² = 0.052 [0.043, 0.062] / 0.078 [0.064, 0.093] / 0.084 [0.069, 0.100] | F(1,148) = 11.8 / F(1,74) = 10.8 / F(1,73) = 10.7 | all 0.0001 |
| Substrate composition, per set | R² = 0.062 [0.035, 0.089] / 0.058 [0.010, 0.106] / 0.083 [0.026, 0.139] / 0.048 [0.017, 0.079]; adj. R² = 0.020 / 0.014 / 0.044 / 0.007 | substrate axes shuffled among isolates, F(3,68) = 1.49 / F(3,64) = 1.31 / F(3,71) = 2.13 / F(3,70) = 1.17 | 0.21 / 0.73 / 0.31 / 0.87 |
| Substrate given phylogeny and traits | R² = 0.056 [0.028, 0.084] / 0.050 [0.029, 0.071] / 0.083 [0.035, 0.132] / 0.044 [0.005, 0.083] | F(3,61) = 1.41 / F(3,57) = 1.54 / F(3,64) = 2.65 / F(3,63) = 1.35 | 0.36 / 0.47 / 0.084 / 0.79 |
| Isolate after substrate | R² = 0.427 [0.359, 0.495] / 0.589 [0.477, 0.700] / 0.558 [0.455, 0.662] / 0.592 [0.487, 0.697]; adj. R² beyond substrate = 0.154 [0.051, 0.258] / 0.409 [0.233, 0.584] / 0.391 [0.233, 0.549] / 0.421 [0.255, 0.588] | free permutation, F(24,44) = 1.53 / F(23,41) = 2.97 / F(24,47) = 3.05 / F(24,46) = 3.15 | all 0.0001 |
| Isolate within species after substrate | R² = 0.137 [0.027, 0.247] / 0.103 [0.030, 0.177] / 0.101 [0.019, 0.183] / 0.096 [0.024, 0.169]; adj. R² = 0.060 [−0.027, 0.147] / 0.047 [−0.012, 0.106] / 0.054 [−0.021, 0.129] / 0.045 [−0.016, 0.106] | pools permuted within species, F(8,44) = 1.47 / F(8,41) = 1.50 / F(8,47) = 1.66 / F(8,46) = 1.53 | 0.002 / 0.020 / 0.0007 / 0.018 |

### 4. Spores carry their own substrate's bacteria

Each spore pool shares much of its community with its own substrate, and the own substrate is usually the closest of the 28 (Figure 5A). This sits beside the result above without contradiction. Spores draw taxa from the substrate they grew in, yet the differences among substrates are not what makes isolates differ. Fewer than a fifth of spore reads come from bacteria found in no substrate (Figure 5B). The surface carries slightly more substrate taxa than the interior, but the difference is not significant.

| Result | Effect size [95% CI] | Test and statistic | P |
|---|---|---|---|
| Share of pool ASVs found in own substrate, unsterilized − sterilized (28 isolates) | 48.8% vs 41.6%; HL 0.073 [−0.013, 0.166] | Wilcoxon signed-rank, V = 260 | 0.090 |
| Share of pool reads, same | 56.4% vs 51.7%; HL 0.044 [−0.062, 0.140] | V = 226 | 0.38 |
| Pool reads explained by own substrate vs best other substrate | medians 62.5% vs 61.8% | descriptive | |
| Own substrate ranked first among 28 | 66 of 149 pools, 44.3% [36.2, 52.7] (exact binomial CI) vs 3.6% expected; median rank 2; in the top three for 94 pools | exact binomial, one-sided | < 10^−15^ |
| Spore reads from ASVs found in no substrate | 18.7% (952 ASVs); median pool 16.7%; 31% of those reads from ASVs on 3 or more isolates; 15 of 28 isolates above 25% | descriptive | |
| Same, sterilized − unsterilized (28 isolates) | 34.5% vs 28.5% (isolate means); HL 0.037 [−0.042, 0.132] | V = 245 | 0.35 |
| Neutral model, substrate as source, 1,000 reads: sterilized / unsterilized | m = 0.0012 / 0.0027; R² = 0.05 / 0.06 (SD over 25 rarefactions < 0.007); 35% / 25% of reads from taxa absent from the rarefied source; 28% / 39% above neutral | nonlinear least-squares fit | |
| Above-neutral read share, sterilized − unsterilized (25 isolates) | HL −0.094 [−0.188, 0.003] | V = 92 | 0.060 |
| Not-in-source read share, same | HL 0.061 [−0.043, 0.170] | V = 201 | 0.31 |
| Above-neutral share vs heavy ornamentation | R² = 0.04 to 0.13 across depths and treatments | isolate-block PERMANOVA on the share | unrestricted all ≥ 0.051; within family 0.014 to 0.087 (4 of 6 below 0.05) |

The neutral model explains almost none of the variation in taxon frequencies (R² ≤ 0.06) although spores and substrate share most of their taxa (Figure 6). Many shared taxa are far more frequent on spores than dispersal from the substrate predicts, more so on unsterilized spores. Spores do not take a random draw of their substrate.

![**Spores and their substrate.** (A) Rank of each pool's own substrate among all 28 substrates by the share of pool reads it explains (1 = most similar); dashed line, median. (B) Share of pool reads from ASVs detected in no bulk substrate.](output/figs/Fig5_substrate_resemblance.png){width=95%}

![**Neutral model with the bulk substrate as source.** Share of spore-pool reads from taxa above, within and below neutral expectation, and from taxa absent from the source, at three rarefaction depths.](output/figs/FigS1_neutral_model_read_shares.png){width=80%}

### 5. Surface versus interior: the clearest differences come from the compartment rules

Isolate identity is more than twice as large in the endosporic as in the episporic community (adjusted R² 0.42 vs 0.18). The label-swap null produces gaps nearly that large, so the gap reflects how the compartments are built rather than biology (P = 0.97), and the raw pools show no difference at all. Phylogeny and trait fractions are larger in the interior than the null allows (P = 0.008 and 0.030). The raw unsterilized-versus-sterilized contrast does not reproduce either difference. Under Bray-Curtis the raw pools point the other way, with more isolate structure on whole spores than on sterilized ones. Alpha diversity does not differ between the layers.

| Result | Difference in adj. R² [95% CI] | Label-swap null 95% interval (999 relabelings) | P |
|---|---|---|---|
| Identity total, episporic − endosporic | −0.248 [−0.471, −0.025] | [−0.381, −0.092] | 0.97 |
| Same, unsterilized − sterilized | +0.007 [−0.206, 0.219] | [−0.184, 0.155] | 0.86 |
| Isolate within species, episporic − endosporic | −0.013 [−0.087, 0.061] | [−0.096, 0.049] | 0.70 |
| Same, unsterilized − sterilized | +0.020 [−0.077, 0.117] | [−0.058, 0.056] | 0.51 |
| Phylogeny unique, episporic − endosporic | −0.213 [−0.392, −0.035] | [−0.188, −0.067] | 0.008 |
| Same, unsterilized − sterilized | −0.028 [−0.145, 0.089] | [−0.088, 0.042] | 0.87 |
| Traits unique, episporic − endosporic | −0.069 [−0.181, 0.043] | [−0.066, 0.014] | 0.030 |
| Same, unsterilized − sterilized | −0.028 [−0.096, 0.039] | [−0.053, 0.028] | 0.48 |
| Heavy ornamentation unique, episporic − endosporic / unsterilized − sterilized | −0.036 [−0.078, 0.006] / −0.017 [−0.057, 0.023] | [−0.049, 0.017] / [−0.031, 0.015] | 0.25 / 0.46 |
| Wall investment unique, episporic − endosporic | −0.052 [−0.120, 0.016] | [−0.054, 0.002] | 0.064 |
| Phylogeny unique, unweighted UniFrac, episporic − endosporic | −0.074 [−0.151, 0.004] | [−0.067, −0.023] | 0.012 |
| Identity total, Bray-Curtis, episporic − endosporic / unsterilized − sterilized | −0.063 [−0.226, 0.100] / +0.090 [−0.066, 0.246] | [−0.233, −0.071] / [−0.121, 0.080] | 0.028 / 0.036 |
| Isolate within species, Bray-Curtis, episporic − endosporic / unsterilized − sterilized | −0.035 [−0.153, 0.083] / +0.049 [−0.038, 0.136] | [−0.114, −0.034] / [−0.060, 0.035] | 0.056 / 0.008 |

| Alpha diversity, episporic − endosporic (21 isolates, 1,000 reads) | Effect size [95% CI] | Test and statistic | P |
|---|---|---|---|
| Richness | HL 5.6 [−0.9, 11.8] ASVs (22.1 vs 16.4); episporic higher in 14 of 21 isolates | Wilcoxon signed-rank, V = 163 | 0.10 |
| exp(Shannon) | HL 2.0 [−1.5, 6.3] | V = 150 | 0.24 |
| Shannon | HL 0.13 [−0.39, 0.66] | V = 132 | 0.58 |

![**Surface versus interior contrasts.** Observed difference in adjusted R² (points) for each fraction, episporic minus endosporic and unsterilized minus sterilized, against the 95% interval of the label-swap null (bars). Weighted UniFrac.](output/sandbox_2026-11-11/report_fig_compartment_contrasts.png){width=80%}

![**Paired alpha-diversity contrasts.** Isolate means (1,000-read rarefaction) for richness and Shannon, episporic vs endosporic and unsterilized vs sterilized, with HL differences and Wilcoxon P in the panel titles. Lines join the two values for each isolate.](output/figs/FigS3_alpha_paired_contrasts.png){width=100%}

### 6. Host phylogeny and spore traits shape the interior

Host phylogeny is the strongest structured component inside the spore. It explains 22% of endosporic composition beyond traits (adjusted R²) and is significant in both raw pool sets, but it explains nothing on the surface. Traits as a block matter in the endosporic community only. There, every single trait carries signal given the others and phylogeny, led by spore volume (8.5% of variation) and wall investment (6.0%), and heavy ornamentation holds within family. Sterilized pools show the same traits more weakly, and whole-spore and episporic pools show none. Bray-Curtis, which ignores the bacterial phylogeny, finds the phylogeny effect in the raw pools but finds the trait effects only weakly. Jaccard and unweighted UniFrac also find traits given phylogeny in the endosporic set (P = 0.020 and 0.012). Traits did not affect alpha diversity consistently.

Trait values are only weakly tied to phylogeny across the 17 species, so the two can be separated. Only volume correlates with phylogeny axis 2 (r = −0.55 [−0.82, −0.09], Fisher-z CI; t(15) = −2.55, P = 0.022); all other trait-axis correlations have |r| ≤ 0.34 and P ≥ 0.18.

| Result | Effect size [95% CI] | Test and statistic | P |
|---|---|---|---|
| Traits given phylogeny (4 traits), per set | R² = 0.076 [0.055, 0.098] / 0.133 [0.037, 0.229] / 0.074 [−0.009, 0.156] / 0.100 [0.017, 0.184] | isolate-block PERMANOVA, F(4,64) = 1.41 / F(4,60) = 2.99 / F(4,67) = 1.64 / F(4,66) = 2.27 | 0.31 / 0.0066 / 0.65 / 0.15 |
| Same, Bray-Curtis | R² = 0.075 [0.056, 0.095] / 0.084 [0.059, 0.109] / 0.091 [0.053, 0.129] / 0.085 [0.050, 0.119] | F(4,64) = 1.38 / F(4,60) = 1.47 / F(4,67) = 1.84 / F(4,66) = 1.67 | 0.21 / 0.28 / 0.14 / 0.069 |
| Phylogeny given traits (3 axes) | R² = 0.047 [0.009, 0.085] / 0.240 [0.086, 0.395] / 0.155 [0.047, 0.263] / 0.181 [0.048, 0.313] | F(3,64) = 1.16 / F(3,60) = 7.21 / F(3,67) = 4.58 / F(3,66) = 5.45 | 0.74 / 0.0001 / 0.0039 / 0.0022 |
| Same, Bray-Curtis | R² = 0.051 [0.038, 0.064] / 0.060 [0.040, 0.080] / 0.080 [0.038, 0.123] / 0.072 [0.033, 0.112] | F(3,64) = 1.25 / F(3,60) = 1.41 / F(3,67) = 2.17 / F(3,66) = 1.89 | 0.50 / 0.41 / 0.033 / 0.022 |
| Traits unique | adj. R² = 0.023 [−0.000, 0.047] / 0.092 [−0.012, 0.196] / 0.030 [−0.063, 0.123] / 0.058 [−0.036, 0.153] | fraction; tested by traits given phylogeny | |
| Phylogeny unique | adj. R² = 0.007 [−0.035, 0.049] / 0.220 [0.049, 0.392] / 0.128 [0.008, 0.248] / 0.156 [0.008, 0.304] | fraction; tested by phylogeny given traits | |
| Spore volume (given heavy ornamentation, shape, wall investment, phylogeny), endosporic | R² = 0.085 [−0.028, 0.198] | F(1,60) = 7.78; within family F(1,56) = 8.52 | 0.0001 (within family 0.0012) |
| Wall investment, endosporic | R² = 0.060 [0.003, 0.117] | F(1,60) = 5.49; within family F(1,56) = 4.91 | 0.005 (within family 0.020) |
| Spore shape, endosporic | R² = 0.054 [−0.030, 0.138] | F(1,60) = 4.95; within family F(1,56) = 5.80 | 0.006 (within family 0.008) |
| Heavy ornamentation (given other traits and phylogeny), endosporic | R² = 0.048 [0.016, 0.081] | F(1,60) = 4.42; within family F(1,56) = 3.26 | 0.013 (within family 0.006) |
| Ornamentation as continuous height / rank / any vs smooth, endosporic | R² = 0.038 [−0.004, 0.079] / 0.025 [−0.015, 0.064] / 0.021 [−0.013, 0.056] | F(1,60) = 3.37 / 2.18 / 1.87 | 0.047 / 0.19 / 0.29 (within family 0.007 / 0.050 / 0.077) |
| Spore volume / wall investment / heavy ornamentation, sterilized | R² = 0.056 [−0.031, 0.144] / 0.051 [−0.005, 0.107] / 0.038 [0.006, 0.069] | F(1,66) = 5.20 / 4.73 / 3.48 | 0.008 / 0.015 / 0.056 (within family 0.023 / 0.050 / 0.048) |
| Any single trait, whole spore / episporic | all R² ≤ 0.032 | | all ≥ 0.096 / all ≥ 0.14 |
| Spore volume, Bray-Curtis, endosporic / sterilized | R² = 0.027 [0.011, 0.042] / 0.026 [0.000, 0.053] | F(1,60) = 1.87 / F(1,66) = 2.09 | 0.019 / 0.023 |
| Wall investment / heavy ornamentation, Bray-Curtis, endosporic | R² = 0.026 [0.010, 0.042] / 0.021 [0.013, 0.028] | F(1,60) = 1.81 / 1.45 | 0.058 / 0.36 |
| Drop one ornamented isolate, episporic (8 drops) | no drop brings heavy ornamentation or wall investment below P = 0.05 | 1,999 permutations per drop | |
| Same, whole spore | dropping SC707-24 (0.75 µm) makes heavy ornamentation within family (R² = 0.034) and wall investment (R² = 0.048; within family 0.043) significant; no other drop does | | 0.0075 / 0.011 (within family 0.0075) |
| Same, whole spore, Bray-Curtis | dropping NC105A-24 makes wall investment significant (R² = 0.030); no other drop does | | 0.043 |
| Trait effects on richness or Shannon, any set | all R² ≤ 0.14, all CIs include 0 | largest F(1,44) = 9.27 | lowest 0.042; no consistent pattern |

Within-family tests of heavy ornamentation move only three heavily ornamented isolates (FL736A-12, NC105A-24, FL979A-12). CA203-4 is the only Entrophosporaceae isolate and cannot be shuffled within its family. The drop-one sensitivity has not yet been run for the endosporic set, where the trait effects now sit.

![**Trait effects and compartment contrasts.** (A) Partial R² (%) of heavy ornamentation and wall investment in each set with 95% jackknife CIs and isolate-block permutation P. (B) Observed differences in adjusted R² for heavy ornamentation and isolate within species against the label-swap null 95% interval. Weighted UniFrac.](output/figs/Fig3_trait_effects_and_contrasts_wunifrac.png){width=100%}

### 7. Endobacteria

*Candidatus* Glomeribacter gigasporarum occurs only in Gigasporaceae, in *Cetraspora pellucida* and *Racocetra verrucosa*, and in none of the six *Gigaspora* isolates (Figure 10). It can make up more than a quarter of a pool's reads, survives surface sterilization, and every positive pool also carries Mycoplasmatales.

| Result | Value | Test and statistic | P |
|---|---|---|---|
| CaGg ASVs; species call | 15; *gigasporarum*; two V4-identical groups (2 and 8 ASVs) carry 96,338 and 89,900 of 187,842 reads | | |
| Positive spore pools; isolates | 14 of 149 pools (11 unsterilized, 3 sterilized); 5 isolates: *Ce. pellucida* MN408A-28 and MN408A-29, *Ra. verrucosa* HA150A-15, VA103A-24 and VA105B-16; up to 28.3% of pool reads | | |
| *Gigaspora*; substrates; controls; NEON soils | 0 of 33 *Gigaspora* pools (6 isolates); 13 reads in one substrate (MN408A-29); 0 reads in 8 control libraries; 0 NEON soils | | |
| CaGg with Mycoplasmatales (125 pools with 1,000 or more reads) | 14 of 14 CaGg-positive pools carry Mycoplasmatales (56 pools, 16 isolates in all); OR = ∞ [5.0, ∞] (exact CI) | Fisher's exact test; pools of one isolate are not independent, so read as descriptive | < 0.0001 |
| Comparison with Lastovetsky et al. 2024 (84 runs) | no exact 150-bp matches; closest abundant variant 97.0% identical (T2_100_13) | sequence comparison | |

![**Endobacteria by isolate.** Mean relative abundance of *Ca.* Glomeribacter and Mycoplasmatales in unsterilized and surface-sterilized pools of each isolate; crosses mark absence. Isolates are ordered by AMF phylogeny and coloured by family.](output/figs/Fig4_endobacteria_by_isolate.png){width=75%}

### 8. Bacteria characteristic of spores

Most genera are more abundant in the substrate than on spores, and only a handful are spore-enriched (Figure 11). Paired by isolate (27 isolates, 537 genera tested), 14 genera are spore-enriched (FDR < 0.05, CI above zero) and 319 substrate-enriched, mostly genera rare or absent on spores. Another 18 are spore-only (on spores of 3 or more isolates, in no substrate). Two groups dominate the spore-enriched list. Mycoplasmataceae and unassigned Bacillota are abundant on spores and fit the Mycoplasma-related endobacteria known from AMF. Several others (*Staphylococcus*, *Corynebacterium*, *Cutibacterium*, *Streptococcus*, *Lawsonella*, *Acinetobacter*, Muribaculaceae) are typical of human skin or gut. They are absent from or rare in the negative controls, but they need a handling-contamination check before anyone interprets them.

| Genus label | log2 spore/substrate, HL [95% CI] | FDR (Wilcoxon, BH) | Notes |
|---|---|---|---|
| Bacillota with no class assignment | 8.8 [6.3, 10.1] | 0.008 | 6.5% of spore reads; spores of 11 isolates, 5 substrates |
| Mycoplasmataceae type III | 7.8 [6.0, 9.8] | 0.002 | most abundant label on spores (6.9% of reads); spores of 15 isolates |
| Mycoplasmataceae (family) | 7.3 [5.7, 9.4] | 0.008 | 3.4% of spore reads |
| Bacilli with no order assignment | 7.4 [5.4, 9.2] | 0.012 | 1.5% of spore reads |
| *Staphylococcus* | 5.0 [3.5, 6.6] | 0.0006 | 1.2% of spore reads; spores of 20 isolates, no substrate, no control |
| *Corynebacterium* | 4.9 [2.0, 7.4] | 0.004 | spores of 13 isolates, no substrate |
| *Aquabacterium* | 4.3 [2.9, 5.7] | 0.001 | spores of 17 isolates |
| *Methylobacterium* | 3.6 [1.0, 5.9] | 0.008 | spores of 16 isolates, 11 substrates |

Other abundant genera on spores do not differ from the substrate: Fibrobacteraceae possible genus 04 (5.6%), Comamonadaceae (3.6%), *Streptomyces* (3.5%), *Sphingomonas* (2.9%), Chloroflexota KD4-96 (2.2%), *Bradyrhizobium* (1.9%) and *Ca.* Glomeribacter (1.5%; log2 8.8, FDR 0.08). The unassigned Bacillota and Bacilli need identification (BLAST or placement on the tree) before anyone interprets them.

![**Genera distinguishing spores from their bulk substrate.** HL estimate and 95% CI of log2(spore/substrate relative abundance), paired by isolate, for genera with FDR < 0.05 or never detected in substrate (mean relative abundance at least 0.1%). Point size gives detection in spore pools; colour gives phylum.](output/figs/coauthor/15_spore_vs_soil_enrichment_general.png){width=90%}

Within the spore, genus-level differences between surface and interior are modest. Sterilization removes mainly soil-type genera. No genus passes FDR < 0.05 in the compartment or treatment contrasts (lowest FDR 0.08). Four genera pass it in the heavy-ornamentation screen, but that screen rests on four heavily ornamented isolates. The screening tiers below are for choosing genera to follow up, not findings. The complete per-genus results are in the companion table `17_genus_standouts.csv` (355 genera, with a column guide).

| Contrast (isolates as units) | Genera tested | FDR < 0.05, or candidates (P < 0.01 uncorrected, CI excluding 0, at least two-fold) | Present in one level only (3 or more isolates vs none) |
|---|---|---|---|
| Episporic vs endosporic (paired; HL log2 ratio, Wilcoxon signed-rank) | 178 | 6 candidates; 5 higher on the surface (*Chryseotalea*, *Novosphingobium*, *Reyranella*, Obscuribacteraceae, *Streptomyces*), *Cutibacterium* higher inside | 23 episporic only; 2 endosporic only |
| Unsterilized vs sterilized (paired) | 345 | 23 candidates, all higher in unsterilized pools (e.g. *Streptomyces*, *Reyranella*, *Hyphomicrobium*, *Bryobacter*, *Steroidobacter*, *Methylobacterium*) | 34 unsterilized only; 4 sterilized only |
| Heavy ornamentation vs rest (4 vs 24 isolates; HL shift, Wilcoxon rank-sum), whole spore / episporic / endosporic | 303 / 127 / 60 | FDR < 0.05: *Ca.* Kaiserbacteria (whole spore, FDR 0.004), *Neochlamydia* (episporic, FDR 0.002; also a whole-spore candidate), Caldilineaceae and *Streptococcus* (endosporic, FDR 0.01), all higher on heavily ornamented spores; further candidates 6 / 4 / 0 | |
| Wall investment (Spearman rho), whole spore / episporic / endosporic | 303 / 127 / 60 | no genus at FDR < 0.05; candidates 6 / 5 / 0 (e.g. *Arenimonas* rho = 0.53 [0.20, 0.76], P = 0.004, episporic) | |

The surface holds more genera of its own than the interior, consistent with the slightly higher episporic richness (Results 5). *Neochlamydia* is a genus of amoeba endosymbionts. The ornamentation and wall-investment screens have little power with 28 isolates and only 4 heavily ornamented ones, so their hits are leads at best.

![**Top 50 bacterial genera by isolate.** Mean relative abundance over each isolate's pools for the 50 most abundant genera on spores; all other genera in grey. Each bar sums to 1. Rows: whole-spore (unsterilized) pools and the two endemic compartments. Columns: heavy (2 µm or more) versus low or smooth ornamentation; within each, isolates are ordered by wall investment (value in brackets). Colours are grouped by phylum. SC707-24 has no endosporic bar (empty endosporic community).](output/figs/coauthor/17_top50_genera_stacked_by_isolate.png){width=100%}

### 9. Sensitivity: stricter substrate rule

Removing every ASV found in any of the 28 substrates strips about four-fifths of spore reads. The interior results hold under that rule. Phylogeny and traits still structure the endosporic community, and the surface-interior contrasts keep their P values. Low versus smooth ornamentation is exploratory and shows up in the raw pools.

| Result | Matched-substrate rule | Any-substrate rule |
|---|---|---|
| Reads removed, sterilized / unsterilized | 68.1% / 68.7% | 82.7% / 79.9% |
| Identity total, endosporic (adj. R²) | 0.422 | 0.349 |
| Phylogeny given traits, endosporic | R² = 0.240, P = 0.0001 | R² = 0.185, P = 0.0001 |
| Traits given phylogeny, endosporic | R² = 0.133, P = 0.0066 | R² = 0.111, P = 0.040 |
| Spore volume / wall investment / heavy ornamentation, endosporic | P = 0.0001 / 0.005 / 0.013 | P = 0.0001 / 0.010 / 0.019 |
| Phylogeny unique, episporic − endosporic (label-swap) | −0.213, P = 0.008 | −0.141, P = 0.008 |
| Traits unique, episporic − endosporic (label-swap) | −0.069, P = 0.030 | −0.044, P = 0.030 |

Low (1 µm or less) versus smooth ornamentation is exploratory. It does not depend on the substrate rule in the raw pools, where it gives R² = 0.055 [−0.006, 0.116] in whole-spore pools (F(1,66) = 5.24, P = 0.004; within family P = 0.059) and R² = 0.059 [−0.012, 0.129] in sterilized pools (F(1,65) = 5.85, P = 0.005; within family P = 0.18). It is not significant in either endemic compartment or under Bray-Curtis. It needs a dedicated test before it is interpreted.
