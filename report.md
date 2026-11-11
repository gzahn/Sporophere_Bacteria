# Bacteria of arbuscular mycorrhizal fungal spores: analysis methods and results

TIDAL Lab, William & Mary. Draft for co-authors, 2026-11-11.

## Overview

We sequenced bacterial 16S rRNA (V3–V4) from spores of 28 AMF isolates held at INVAM and asked how host identity, host phylogeny and spore traits shape bacterial assembly in two layers of the spore, the surface (episporic) and the interior (endosporic). Isolate identity is the dominant driver in both layers, and it is roughly twice as strong inside the spore (31% of compositional variation) as on its surface (15%). Spore traits leave a smaller mark, and the mark sits on the surface. Surface sterilization barely changes overall composition. The isolate signal is not inherited from the culture substrate, and almost half of spore reads come from bacteria never detected in any substrate sample.

## Methods

### Samples and sequence data

The 28 isolates cover 17 species, 10 genera and 5 families. For each isolate, spores were split into six pools. Three were surface-sterilized (10% bleach, then 70% ethanol) and three were left untreated. One bulk-substrate sample per isolate was sequenced alongside; the libraries of VA103A-24 and NC302C-12 failed (7 and 23 reads), leaving 26. ASVs were inferred with DADA2 and classified against SILVA 138.2. Chloroplasts (Order) and mitochondria (Family) were removed, keeping ASVs unclassified at those ranks, and samples with 100 or fewer reads were dropped. The analysis set holds 151 spore pools (76 sterilized, 75 unsterilized), 13,266 ASVs and 26 bulk substrates.

### Bacterial communities analysed

Within each isolate, ASVs were assigned to two operational communities, and the pools were also analysed as sequenced.

- **Endemic endosporic community.** ASVs detected (at least one read) in any surface-sterilized pool of the isolate, excluding ASVs detected in the isolate's own bulk substrate (more than one read).
- **Endemic episporic community.** ASVs detected in the isolate's unsterilized pools, excluding substrate ASVs and everything in the endosporic community.
- **Whole-spore community.** The unsterilized pools as sequenced, with nothing removed. The sterilized pools are analysed the same way.

ASVs found in both sterilized and unsterilized pools count as endosporic, so the episporic community is the conservative "found only on the surface" fraction. Substrate taxa are removed from both endemic communities before the episporic subtraction, and ASVs with fewer than 100 reads within a compartment are dropped after assignment. The two isolates without a usable substrate sample get no substrate exclusion. "Endemic" means not detected in the matched substrate. The categories are operational and do not prove location. The endosporic fraction includes bacteria embedded in the spore wall as well as cytoplasmic ones.

The whole-spore and sterilized sets have two jobs. First, they depend on none of the compartment rules (the sterile subtraction, the substrate removal and the read filter), so every compartment analysis is repeated on them as a check. Surface-versus-interior contrasts are tested both as episporic minus endosporic and as unsterilized minus sterilized. A result found in both versions is not a product of the subtraction rules. Second, the whole-spore community is the full bacterial load a spore carries and disperses with.

The episporic compartment holds 73 pools, 4,681 ASVs and 3.06 M reads. The endosporic compartment holds 76 pools, 7,294 ASVs and 5.94 M reads. The matched substrate overlaps little with the spores (Figures 1 and 2). Removing substrate taxa took out 1.9% of ASV occurrences and 4.2% of reads from sterilized pools, and 3.2% and 6.1% from unsterilized pools, so the exclusion changes the endemic communities only slightly. A stricter rule that removes taxa found in any of the 26 substrates is reported as a sensitivity analysis (Results 9).

![**ASV overlap among unsterilized pools, sterilized pools and bulk substrate.** Left, each ASV counted once across the whole study (substrate = more than one read in any substrate). Right, overlaps counted within each isolate against its own substrate and summed over the 26 isolates with substrate data. Labels give the ASV count, the share of ASVs and the share of spore-pool reads. Unsterilized-only = endemic episporic; sterilized and not in substrate = endemic endosporic (both before the 100-read filter).](output/figs/coauthor/16_venn_overall.png){width=100%}

![**ASV overlap for each isolate.** Counts of ASVs in unsterilized pools, sterilized pools and the isolate's own bulk substrate (more than one read). Isolates are ordered by AMF family. VA103A-24 and NC302C-12 have no substrate profile.](output/figs/coauthor/16_venn_by_isolate.png){width=100%}

### Community distances and the bacterial phylogeny

Normalized weighted UniFrac is the primary distance. A collaborator requested it before any UniFrac results existed. Bray-Curtis on relative abundances, Jaccard on presence-absence and unweighted UniFrac are reported alongside it. UniFrac uses a phylogeny of all 13,266 ASVs built in R with DECIPHER. Sequences were aligned as RNA with `AlignSeqs()`, so predicted rRNA secondary structure guides gap placement, then refined with `AdjustAlignment()`. The tree is a balanced minimum-evolution tree (`Treeline()`) on TN93+F-corrected distances, optimized for 10 search rounds and midpoint-rooted.

### Host predictors

AMF phylogeny enters as PCoA axes 1–3 of cophenetic distance among the 17 species on the TraitAM phylogeny (84.1% of the variance). Traits are TraitAM species-level values applied to each isolate (mean ornamentation height, mean spore volume, median spore shape, mean wall investment). Ornamentation is coded as heavy (2 µm or more; 4 isolates) versus the rest, which follows the natural gap in observed heights (0, 0.75 and 1 µm against 2, 2.5, 3.75 and 5 µm). Continuous height, rank and any-versus-smooth codings are reported too. Isolates of the same species are treated as independent replicates of a trait value.

### Statistical framework

Analyses run at the spore-pool level. Isolate-level predictors (traits, phylogeny axes, host labels) are tested with isolate-block permutation in a distance-based PERMANOVA. Predictor values are shuffled among isolates, so all pools of an isolate move together, and free permutation of pools is never used for these terms. Each trait is tested given the other traits and the phylogeny axes. The trait block is shuffled as a unit, preserving trait covariance, and the phylogeny axes stay fixed. Tests are run unrestricted and within AMF family, with family added to the model. Isolate total is tested by free permutation of pools, and isolate within species by permuting pools within species.

Composition is partitioned into nested adjusted-R² fractions of distance-based models: phylogeny, traits, their shared part, species beyond phylogeny and traits, and isolate within species. "Identity total" is the adjusted R² of isolate. Each fraction is paired with the PERMANOVA that tests it (for example, traits unique with traits given phylogeny). R² in test rows is the marginal ratio SS_term/SS_total. A ratio of sums of squares cannot be negative, so its CI has a small positive floor and can exclude zero for a null term. Read the permutation P as the test, and treat adjusted R² (which can be negative) as the headline effect size.

Every effect size carries a 95% CI from a leave-one-isolate-out jackknife (estimate ± t(0.975, k − 1) × jackknife SE, k isolates). Jackknife bias is reported in the tables behind this document and is not subtracted.

Whether a driver acts differently in the two layers is tested against a label-swap null. Sterilized and unsterilized labels are shuffled within isolate, the compartments are rebuilt with the rules above, and the fraction difference is recomputed (999 relabelings). For the derived compartments this null need not centre on zero, because the subtraction rules make the two compartments unequal; the observed difference is judged against the null interval, not against zero. The raw unsterilized-minus-sterilized difference, with nothing subtracted, is the assumption-light version of the same contrast.

Primary tests use 9,999 permutations, sensitivity tests 1,999 and label-swap nulls 999, all with a fixed seed. Table columns give the effect size with its 95% CI, the test with its statistic and degrees of freedom, and the P value. Where four sets are listed, the order is episporic / endosporic / whole spore (unsterilized) / sterilized.

### Specific analyses

- **Sterilization.** PERMANOVA of treatment given isolate on all pools, with permutations within isolate, and a dispersion test (`betadisper`) blocked the same way. We tested whether sterilization worked less well on heavily ornamented spores by regressing each isolate's sterilization effect (mean between-treatment minus mean within-treatment distance) on heavy ornamentation, with a permutation test on t.
- **Substrate.** Spores versus their own substrate (PERMANOVA of sample type given isolate, permutations within isolate; 26 isolates). The phylogeny covers spore ASVs only, so UniFrac here uses tree-covered ASVs (81% of substrate reads). Substrate composition (Bray-Curtis PCoA axes 1–3 of the 26 substrates, 25.6% of their variance) enters the variance partition as an isolate-level component, tested by shuffling substrate axes among isolates.
- **Substrate resemblance.** Share of each pool's ASVs and reads detected in its own substrate; the rank of the own substrate among all 26 by the share of pool reads it explains (exact binomial test against 1/26); and the share of spore reads from ASVs detected in no substrate.
- **Neutral model.** Sloan neutral community model with the bulk substrates as source, fitted separately to sterilized and unsterilized pools over 25 rarefactions at each of 1,000, 3,000 and 5,000 reads.
- **Alpha diversity.** Richness, Shannon and exp(Shannon) from 100 rarefactions at 1,000 reads (136 of 151 pools, 24 of 26 substrates; 5,000 reads as a check). Paired contrasts on isolate means use Wilcoxon signed-rank tests with Hodges-Lehmann (HL) estimates and CIs. Partitions and trait tests follow the composition framework.
- **Endobacteria.** ASVs assigned to *Candidatus* Glomeribacter (CaGg) were tracked by pool, host and treatment, and in four negative controls and the NEON soils. CaGg co-occurrence with Mycoplasmatales was tested in pools with 1,000 or more reads (Fisher's exact test). Our CaGg V4 sequences were compared with spore reads from Lastovetsky et al. (2024).
- **Spore-associated genera.** Genus-level relative abundance in spore pools against the isolate's own substrate (samples with 1,000 or more reads, 24 isolates). Per-isolate log2(spore/substrate) gives an HL estimate and CI, with a Wilcoxon test and Benjamini-Hochberg FDR over genera detected in 3 or more isolates. Genera on spores of 3 or more isolates and in no substrate are flagged as spore-only. The same isolate-level screen compares episporic with endosporic and unsterilized with sterilized pools (paired; HL log2 ratio and Wilcoxon signed-rank test), heavily ornamented with other isolates (HL shift in log2 relative abundance and Wilcoxon rank-sum test) and genus abundance with wall investment (Spearman correlation), with BH FDR within each contrast. Genera with unadjusted P < 0.01, a CI excluding zero and at least a two-fold difference are listed as candidates for follow-up.
- **Sensitivity.** (a) Each ornamented isolate dropped in turn (1,999 permutations). (b) A stricter substrate rule that removes ASVs found in any of the 26 substrates (more than one read), applied to every isolate.

## Results

Weighted UniFrac unless stated. Brackets are 95% CIs (jackknife unless stated).

### 1. Surface sterilization barely changes composition

Sterilization explains well under 1% of compositional variation under every distance (Figure 3). It does not change dispersion or alpha diversity (Figure 8), and it works no worse on heavily ornamented spores.

| Result | Effect size [95% CI] | Test and statistic | P |
|---|---|---|---|
| Treatment given isolate, all 151 pools | R² = 0.0040 [−0.0008, 0.0087] | PERMANOVA, permutations within isolate, F(1,122) = 0.80 | 0.71 |
| Same, Bray-Curtis / Jaccard / unweighted UniFrac | R² = 0.0049 [0.0025, 0.0073] / 0.0051 [0.0039, 0.0063] / 0.0042 [0.0024, 0.0060] | F(1,122) = 0.88 / 0.88 / 0.79 | 0.84 / 0.93 / 0.87 |
| Dispersion, sterilized − unsterilized distance to centroid | 0.010 [−0.010, 0.030] (0.322 vs 0.312) | betadisper, F(1,149) = 0.74 | 0.29 |
| Richness, unsterilized − sterilized (26 isolates, 1,000 reads) | HL −7.4 [−48.1, 19.7] ASVs | Wilcoxon signed-rank, V = 150 | 0.53 |
| Shannon, same | HL −0.12 [−0.50, 0.27] | V = 146 | 0.46 |
| Sterilization effect, heavily ornamented − other (4 vs 24 isolates) | −0.015 [−0.118, 0.088] (0.007 vs 0.022) | permutation t, t(26) = −0.30 | 0.75 (within family 0.55) |
| Episporic share of unsterilized reads, same comparison | +0.16 [−0.17, 0.48] (0.68 vs 0.52) | t(26) = 1.00 | 0.33 (within family 0.26) |

CIs for the last two rows are t intervals on the group difference.

![**Ordination of spore pools by treatment.** Principal coordinates of weighted UniFrac distances among all 151 pools, split by treatment and coloured by AMF family. Ellipses are drawn for families with enough pools.](output/figs/Fig1_ordination_family_treatment_wunifrac.png){width=95%}

### 2. Isolate identity structures the community

Isolate explains 39% of compositional variation across all pools (raw R²) and 15 to 32% of each set once model size is accounted for (adjusted R²). A substantial part of it separates isolates of the same species, and that within-species part is significant in every set (Figure 4).

| Result | Effect size [95% CI] | Test and statistic | P |
|---|---|---|---|
| Isolate, all 151 pools | R² = 0.389 [0.312, 0.467] | PERMANOVA, free permutation, F(27,123) = 2.90 | 0.0001 |
| Same, Bray-Curtis / Jaccard / unweighted UniFrac | R² = 0.317 [0.266, 0.368] / 0.285 [0.250, 0.321] / 0.346 [0.294, 0.398] | F(27,123) = 2.11 / 1.82 / 2.41 | all 0.0001 |
| Isolate total, per set | R² = 0.465 [0.392, 0.539] / 0.557 [0.462, 0.653] / 0.515 [0.425, 0.606] / 0.562 [0.464, 0.659] | free permutation, F(27,45) = 1.45 / F(27,48) = 2.24 / F(27,47) = 1.85 / F(27,48) = 2.28 | all 0.0001 |
| Isolate within species, per set | R² = 0.170 [0.073, 0.266] / 0.231 [0.082, 0.380] / 0.148 [0.060, 0.236] / 0.233 [0.082, 0.385] | pools permuted within species, F(11,45) = 1.30 / F(11,48) = 2.27 / F(11,47) = 1.30 / F(11,48) = 2.32 | 0.006 / 0.0001 / 0.040 / 0.0001 |
| Identity total, per set | adj. R² = 0.145 [0.036, 0.254] / 0.308 [0.163, 0.454] / 0.237 [0.099, 0.374] / 0.315 [0.166, 0.463] | fraction; tested by isolate total | |
| Isolate within species, per set | adj. R² = 0.050 [−0.016, 0.117] / 0.164 [0.010, 0.319] / 0.044 [−0.025, 0.112] / 0.168 [0.011, 0.326] | fraction; tested by isolate within species | |
| Species beyond phylogeny and traits | adj. R² = 0.054 [−0.031, 0.139] / 0.106 [0.010, 0.203] / 0.107 [0.015, 0.198] / 0.103 [−0.001, 0.208] | fraction | |
| Identity total, Bray-Curtis | adj. R² = 0.069 [0.023, 0.115] / 0.215 [0.120, 0.309] / 0.164 [0.086, 0.241] / 0.215 [0.116, 0.315] | fraction | |
| Identity total, richness: sterilized / unsterilized / endosporic / episporic | adj. R² = 0.704 [0.429, 0.979] / 0.371 [0.050, 0.693] / 0.688 [0.423, 0.953] / 0.220 [−0.105, 0.545] | fraction | |
| Identity total, Shannon: sterilized / unsterilized | adj. R² = 0.578 [0.298, 0.858] / 0.316 [−0.067, 0.698] | fraction | |

![**Variance partition of composition.** Adjusted R² (%) of isolate within species, species beyond phylogeny and traits, phylogeny (unique) and traits (unique) for each community set, with 95% jackknife CIs. Weighted UniFrac.](output/figs/Fig2_variation_partition_wunifrac.png){width=85%}

### 3. The isolate signal is not inherited from the substrate

Spore communities differ from their own substrate. Substrate composition accounts for at most 6% of spore composition (adjusted R²), and isolate identity stays large after it is removed. Eight of the 26 substrate libraries are shallow (45 or fewer taxa with more than one read), which weakens any substrate-based comparison for those isolates.

| Result | Effect size [95% CI] | Test and statistic | P |
|---|---|---|---|
| Spores vs own substrate, given isolate (167 samples) | R² = 0.020 [0.006, 0.034] | PERMANOVA, permutations within isolate, F(1,140) = 4.15 | 0.0001 |
| Substrate vs unsterilized / substrate vs sterilized | R² = 0.033 [0.009, 0.057] / 0.029 [0.010, 0.048] | F(1,69) = 3.65 / F(1,70) = 3.34 | 0.0003 / 0.0001 |
| Same three comparisons, Bray-Curtis | R² = 0.012 [0.006, 0.018] / 0.019 [0.009, 0.028] / 0.018 [0.010, 0.027] | F(1,140) = 2.24 / F(1,69) = 1.95 / F(1,70) = 1.95 | 0.0001 / 0.0003 / 0.0001 |
| Substrate composition, per set | R² = 0.053 [0.035, 0.071] / 0.092 [0.049, 0.136] / 0.076 [0.031, 0.121] / 0.098 [0.050, 0.145]; adj. R² = 0.009 / 0.052 / 0.034 / 0.057 | substrate axes shuffled among isolates, F(3,64) = 1.19 / F(3,67) = 2.27 / F(3,66) = 1.81 / F(3,67) = 2.42 | 0.54 / 0.069 / 0.15 / 0.052 |
| Substrate given phylogeny and traits | R² = 0.070 [0.027, 0.113] / 0.094 [0.035, 0.153] / 0.085 [0.038, 0.132] / 0.097 [0.034, 0.160] | F(3,57) = 1.68 / F(3,60) = 2.43 / F(3,59) = 2.28 / F(3,60) = 2.54 | 0.055 / 0.10 / 0.030 / 0.087 |
| Isolate after substrate | R² = 0.406 [0.328, 0.483] / 0.455 [0.369, 0.541] / 0.433 [0.349, 0.517] / 0.454 [0.366, 0.542]; adj. R² beyond substrate = 0.128 [0.015, 0.241] / 0.245 [0.110, 0.379] / 0.196 [0.069, 0.323] / 0.245 [0.108, 0.382] | free permutation, F(22,42) = 1.43 / F(22,45) = 2.06 / F(22,44) = 1.76 / F(22,45) = 2.07 | all 0.0001 |
| Isolate within species after substrate | R² = 0.116 [0.021, 0.210] / 0.168 [0.020, 0.316] / 0.103 [0.008, 0.198] / 0.166 [0.019, 0.312]; adj. R² = 0.035 [−0.023, 0.092] / 0.131 [−0.018, 0.280] / 0.034 [−0.043, 0.111] / 0.129 [−0.018, 0.276] | pools permuted within species, F(7,42) = 1.28 / F(7,45) = 2.38 / F(7,44) = 1.32 / F(7,45) = 2.37 | 0.008 / 0.0001 / 0.023 / 0.0001 |

### 4. Spores are not a sample of their substrate

Spores share little with their own substrate, and their own substrate resembles them no more than a random one does (Figure 5A). Nearly half of spore reads come from ASVs found in no substrate at all (Figure 5B). Most of those reads come from ASVs that recur across isolates, which argues against stray contaminants. The surface carries more substrate taxa than the interior, as expected if the surface is where substrate bacteria attach.

| Result | Effect size [95% CI] | Test and statistic | P |
|---|---|---|---|
| Share of pool ASVs found in own substrate, unsterilized − sterilized (26 isolates) | 5.6% vs 2.4%; HL 0.020 [0.004, 0.056] | Wilcoxon signed-rank, V = 225 | 0.0085 |
| Share of pool reads, same | 6.9% vs 3.8%; HL 0.023 [0.006, 0.060] | V = 234 | 0.0037 |
| Pool reads explained by own substrate vs best other substrate | medians 1.1% vs 23.4% | descriptive | |
| Own substrate ranked first among 26 | 8 of 141 pools, 5.7% [2.5, 10.9] (exact binomial CI) vs 3.8% expected; median rank 13.5 | exact binomial, one-sided | 0.18 |
| Spore reads from ASVs found in no substrate | 44.9% (5,905 ASVs); median pool 58.9%; 77% of those reads from ASVs on 3 or more isolates; 24 of 28 isolates above 25% | descriptive | |
| Same, sterilized − unsterilized (28 isolates) | 55.2% vs 54.1%; HL 0.016 [−0.085, 0.116] | V = 222 | 0.68 |
| Neutral model, substrate as source, 1,000 reads: sterilized / unsterilized | m = 0.0015 / 0.0014; R² = −0.21 / −0.17 (SD over 25 rarefactions < 0.005); 53% / 52% of reads from taxa absent from source; 28% / 25% above neutral | nonlinear least-squares fit | |
| Above-neutral read share, sterilized − unsterilized (26 isolates) | HL 0.019 [−0.043, 0.080] | V = 200 | 0.55 |
| Not-in-source read share, same | HL 0.015 [−0.060, 0.111] | V = 191 | 0.71 |
| Above-neutral share vs heavy ornamentation | R² ≤ 0.033 at every depth and treatment | isolate-block PERMANOVA on the share, largest F(1,63) = 2.57 | ≥ 0.22 |

The neutral model fits worse than a flat line (negative R²) because half the reads come from taxa the source lacks (Figure 6). That poor fit is itself the result, because dispersal from the substrate does not explain spore communities.

![**Spores and their substrate.** (A) Rank of each pool's own substrate among all 26 substrates by the share of pool reads it explains (1 = most similar); dashed line, median. (B) Share of pool reads from ASVs detected in no bulk substrate.](output/figs/Fig5_substrate_resemblance.png){width=95%}

![**Neutral model with the bulk substrate as source.** Share of spore-pool reads from taxa above, within and below neutral expectation, and from taxa absent from the source, at three rarefaction depths.](output/figs/FigS1_neutral_model_read_shares.png){width=80%}

### 5. The two layers differ: identity acts more strongly inside, traits on the surface

Isolate identity, and isolate-within-species in particular, is stronger in the interior than on the surface. The label-swap test supports this in the raw pools and under Bray-Curtis, Jaccard and unweighted UniFrac. In the derived compartments under weighted UniFrac it is P = 0.084. The interior is also richer (Figure 8).

Trait structure runs the other way. Under weighted UniFrac, the trait fractions are larger on the surface than in the interior in both the compartment and the raw-pool contrasts (Figure 7). Bray-Curtis points the same way, more weakly, with the clearest signal in the heavy-ornamentation contrast. Jaccard does not show it. The jackknife CIs on these differences include zero; the label-swap P is the test.

| Result | Difference in adj. R² [95% CI] | Label-swap null 95% interval (999 relabelings) | P |
|---|---|---|---|
| Isolate within species, episporic − endosporic | −0.114 [−0.234, 0.006] | [−0.125, 0.027] | 0.084 |
| Same, unsterilized − sterilized | −0.125 [−0.259, 0.010] | [−0.096, 0.096] | 0.012 |
| Identity total, episporic − endosporic | −0.163 [−0.322, −0.005] | [−0.236, 0.048] | 0.35 |
| Identity total, unsterilized − sterilized | −0.078 [−0.274, 0.117] | [−0.129, 0.186] | 0.17 |
| Isolate within species, Bray-Curtis, episporic − endosporic | −0.099 [−0.188, −0.010] | [−0.094, −0.009] | 0.036 |
| Same, Bray-Curtis, unsterilized − sterilized | −0.069 [−0.150, 0.011] | [−0.052, 0.057] | 0.014 |
| Isolate within species, Jaccard, episporic − endosporic | −0.074 [−0.159, 0.012] | [−0.061, 0.022] | 0.006 |
| Isolate within species, unweighted UniFrac, episporic − endosporic | −0.120 [−0.234, −0.006] | [−0.088, 0.041] | 0.006 |
| Traits unique, episporic − endosporic | +0.029 [−0.037, 0.094] | [−0.043, 0.028] | 0.046 |
| Traits total, episporic − endosporic | +0.030 [−0.022, 0.081] | [−0.033, 0.025] | 0.032 |
| Traits unique, unsterilized − sterilized | +0.061 [−0.017, 0.138] | [−0.038, 0.054] | 0.034 |
| Traits total, unsterilized − sterilized | +0.049 [−0.016, 0.113] | [−0.034, 0.042] | 0.020 |
| Heavy ornamentation unique, unsterilized − sterilized | +0.024 [−0.007, 0.055] | [−0.021, 0.017] | 0.012 |
| Traits unique / total / heavy ornamentation, Bray-Curtis, unsterilized − sterilized | +0.015 [−0.015, 0.046] / +0.012 [−0.010, 0.034] / +0.012 [−0.005, 0.029] | [−0.016, 0.022] / [−0.013, 0.018] / [−0.009, 0.009] | 0.21 / 0.21 / 0.004 |
| Phylogeny unique, episporic − endosporic | −0.026 [−0.070, 0.017] | [−0.042, 0.004] | 0.56 |

| Alpha diversity, episporic − endosporic (26 isolates, 1,000 reads) | Effect size [95% CI] | Test and statistic | P |
|---|---|---|---|
| Richness | HL −63.3 [−111.5, −14.6] ASVs; episporic higher in 10 of 26 isolates | Wilcoxon signed-rank, V = 72 | 0.009 |
| exp(Shannon) | HL −30.6 [−62.2, −5.3] | V = 72 | 0.009 |
| Shannon | HL −0.46 [−0.88, 0.15] | V = 118 | 0.15 |

![**Surface versus interior contrasts.** Observed difference in adjusted R² (points) for each fraction, episporic minus endosporic and unsterilized minus sterilized, against the 95% interval of the label-swap null (bars). Weighted UniFrac.](output/sandbox_2026-11-11/report_fig_compartment_contrasts.png){width=80%}

![**Paired alpha-diversity contrasts.** Isolate means (1,000-read rarefaction) for richness and Shannon, episporic vs endosporic and unsterilized vs sterilized, with HL differences and Wilcoxon P in the panel titles. Lines join the two values for each isolate.](output/figs/FigS3_alpha_paired_contrasts.png){width=100%}

### 6. Traits and phylogeny

Host phylogeny explains little beyond traits in any set. Traits as a block matter in the whole-spore pools and on the surface, but not inside. Of single traits, wall investment and the ornamentation codings carry the signal in whole-spore pools (Figure 9A). Heavy ornamentation alone is marginal, and the within-family tests point the same way. All single-trait effects are small, about 3 to 4% of variation. Traits did not affect alpha diversity in any set.

Trait values are only weakly tied to phylogeny across the 17 species, so the two can be separated. Only volume correlates with phylogeny axis 2 (r = −0.55 [−0.82, −0.09], Fisher-z CI; t(15) = −2.55, P = 0.022); all other trait-axis correlations have |r| ≤ 0.34 and P ≥ 0.18.

| Result | Effect size [95% CI] | Test and statistic | P |
|---|---|---|---|
| Traits given phylogeny (4 traits), per set | R² = 0.094 [0.036, 0.152] / 0.064 [0.030, 0.098] / 0.127 [0.052, 0.202] / 0.070 [0.029, 0.111] | isolate-block PERMANOVA, F(4,65) = 1.76 / F(4,68) = 1.25 / F(4,67) = 2.57 / F(4,68) = 1.37 | 0.043 / 0.88 / 0.0087 / 0.77 |
| Same, Bray-Curtis | R² = 0.066 [0.052, 0.080] / 0.063 [0.050, 0.076] / 0.080 [0.051, 0.109] / 0.066 [0.049, 0.083] | F(4,65) = 1.21 / F(4,68) = 1.21 / F(4,67) = 1.56 / F(4,68) = 1.27 | 0.090 / 0.95 / 0.070 / 0.86 |
| Phylogeny given traits (3 axes) | R² = 0.044 [0.017, 0.071] / 0.068 [0.022, 0.113] / 0.062 [0.026, 0.099] / 0.069 [0.020, 0.117] | F(3,65) = 1.10 / F(3,68) = 1.75 / F(3,67) = 1.68 / F(3,68) = 1.79 | 0.72 / 0.39 / 0.23 / 0.37 |
| Traits unique | adj. R² = 0.042 [−0.020, 0.105] / 0.014 [−0.022, 0.049] / 0.081 [−0.002, 0.163] / 0.020 [−0.024, 0.063] | fraction; tested by traits given phylogeny | |
| Phylogeny unique | adj. R² = 0.004 [−0.027, 0.035] / 0.031 [−0.019, 0.081] / 0.026 [−0.015, 0.068] / 0.032 [−0.022, 0.086] | fraction; tested by phylogeny given traits | |
| Wall investment (given heavy ornamentation, volume, shape, phylogeny), whole spore | R² = 0.040 [0.000, 0.079] | F(1,67) = 3.20; within family F(1,63) = 3.05 | 0.032 (within family 0.046) |
| Wall investment, episporic / endosporic / sterilized | R² = 0.027 [0.009, 0.045] / 0.019 [−0.004, 0.043] / 0.021 [−0.006, 0.047] | F(1,65) = 2.04 / F(1,68) = 1.49 / F(1,68) = 1.61 | 0.074 / 0.51 / 0.45 |
| Heavy ornamentation (given other traits and phylogeny), whole spore | R² = 0.035 [0.004, 0.066] | F(1,67) = 2.80; within family F(1,63) = 2.44 | 0.058 (within family 0.088) |
| Heavy ornamentation, episporic / endosporic / sterilized | R² = 0.022 [0.002, 0.042] / 0.013 [−0.005, 0.032] / 0.013 [−0.007, 0.033] | F(1,65) = 1.65 / F(1,68) = 1.05 / F(1,68) = 1.03 | 0.18 / 0.81 / 0.81 (within family 0.066 / 0.86 / 0.81) |
| Ornamentation as continuous height / rank / any vs smooth, whole spore | R² = 0.038 [−0.008, 0.083] / 0.039 [−0.012, 0.090] / 0.041 [−0.014, 0.096] | F(1,67) = 3.05 / 3.16 / 3.30 | 0.042 / 0.037 / 0.032 (within family 0.049 / 0.035 / 0.027) |
| Same codings, episporic | R² = 0.024 [−0.010, 0.058] / 0.026 [−0.010, 0.062] / 0.027 [−0.011, 0.066] | F(1,65) = 1.80 / 1.95 / 2.06 | 0.13 / 0.090 / 0.071 (within family 0.086 / 0.037 / 0.026) |
| Spore shape, whole spore / episporic | R² = 0.037 [−0.018, 0.092] / 0.028 [−0.017, 0.072] | F(1,67) = 2.98 / F(1,65) = 2.07 | 0.043 / 0.068 (within family 0.023 / 0.030) |
| Heavy ornamentation / wall investment, Bray-Curtis, whole spore | R² = 0.026 [0.008, 0.044] / 0.027 [0.007, 0.046] | F(1,67) = 2.02 / 2.08 | 0.024 / 0.018 (within family 0.066 / 0.037) |
| Heavy ornamentation, Bray-Curtis, episporic | R² = 0.017 [0.013, 0.021] | F(1,65) = 1.24; within family F(1,61) = 1.29 | 0.15 (within family 0.018) |
| Drop one ornamented isolate, whole spore: wall investment / heavy ornamentation | largest P 0.073 (1 of 8 drops above 0.05) / 0.13 (8 of 8) | 1,999 permutations per drop | |
| Same, Bray-Curtis | largest P 0.038 (0 of 8) / 0.19 (1 of 8) | | |
| Trait effects on richness or Shannon, any set | all R² ≤ 0.09, all CIs include 0 | largest F(1,57) = 6.76 | all ≥ 0.10 |

Within-family tests of heavy ornamentation move only three heavily ornamented isolates (FL736A-12, NC105A-24, FL979A-12). CA203-4 is the only Entrophosporaceae isolate and cannot be shuffled within its family.

![**Trait effects and compartment contrasts.** (A) Partial R² (%) of heavy ornamentation and wall investment in each set with 95% jackknife CIs and isolate-block permutation P. (B) Observed differences in adjusted R² for heavy ornamentation and isolate within species against the label-swap null 95% interval. Weighted UniFrac.](output/figs/Fig3_trait_effects_and_contrasts_wunifrac.png){width=100%}

### 7. Endobacteria

*Candidatus* Glomeribacter gigasporarum turns up in hosts outside the Gigasporaceae and is absent from every *Gigaspora* pool (Figure 10). Where it occurs, it nearly always comes with Mycoplasmatales.

| Result | Value | Test and statistic | P |
|---|---|---|---|
| CaGg ASVs; species call | 11; *gigasporarum*; one V4-identical group of 6 ASVs carries 89,392 of 90,986 reads | | |
| Positive spore pools; isolates | 9 of 151 pools; 6 isolates (CA203-4, MN408A-29, NE202-29, SC705-13, WV270-22, SC707-24) | | |
| *Gigaspora*; controls; NEON soils | 0 of 34 *Gigaspora* pools (6 isolates); 0 reads in 4 negative controls; 2 NEON soils positive | | |
| CaGg with Mycoplasmatales (136 pools with 1,000 or more reads) | 8 of 9 CaGg-positive pools carry Mycoplasmatales (48 pools, 20 isolates in all); OR = 17.1 [2.2, 777] (exact CI) | Fisher's exact test; pools of one isolate are not independent, so read as descriptive | 0.001 |
| Comparison with Lastovetsky et al. 2024 (84 runs) | no exact 150-bp matches; closest abundant variant 97.0% identical (T2_100_13) | sequence comparison | |

![**Endobacteria by isolate.** Mean relative abundance of *Ca.* Glomeribacter and Mycoplasmatales in unsterilized and surface-sterilized pools of each isolate; crosses mark absence. Isolates are ordered by AMF phylogeny and coloured by family.](output/figs/Fig4_endobacteria_by_isolate.png){width=75%}

### 8. Bacteria characteristic of spores

Spores are enriched for a distinct set of lineages relative to their own substrate, and no genus is enriched in the substrate (Figure 11). Paired by isolate (24 isolates, 660 genera), 45 genera are spore-enriched (FDR < 0.05, CI above zero), none are substrate-enriched, and 159 are spore-only (on spores of 3 or more isolates, in no substrate).

| Genus label | log2 spore/substrate, HL [95% CI] | FDR (Wilcoxon, BH) | Notes |
|---|---|---|---|
| Bacillota with no class assignment | 8.1 [4.9, 10.6] | 0.039 | most abundant label on spores (5.9% of reads); spores of 14 isolates, no substrate |
| Mycoplasmataceae type III | 7.2 [4.0, 9.2] | 0.039 | 2.5% of spore reads |
| Fibrobacteraceae possible genus 04 | 6.7 [5.1, 9.0] | 0.039 | 4.9% of spore reads |
| Lysobacteraceae (family) | 5.8 [4.1, 7.5] | 0.039 | |
| Chloroflexaceae FFCH7168 | 5.0 [4.1, 6.1] | 0.039 | |
| *Effusibacillus* | 3.3 [1.7, 5.0] | 0.061 | spores of 10 isolates, no substrate |

Other abundant genera on spores are Comamonadaceae (3.9%), Xanthobacteraceae (2.9%), Chloroflexota KD4-96 (2.3%), *Bradyrhizobium* (2.2%) and *Sphingomonas* (2.1%). The unassigned Bacillota need identification (BLAST or placement on the tree) before anyone interprets them.

![**Genera distinguishing spores from their bulk substrate.** HL estimate and 95% CI of log2(spore/substrate relative abundance), paired by isolate, for genera with FDR < 0.05 or never detected in substrate (mean relative abundance at least 0.1%). Point size gives detection in spore pools; colour gives phylum.](output/figs/coauthor/15_spore_vs_soil_enrichment_general.png){width=90%}

Within the spore, genus-level differences between the factor levels are modest, consistent with the small community-level effects above. No genus passes FDR < 0.05 in any of the compartment, treatment, ornamentation or wall-investment contrasts (lowest FDR 0.31, episporic vs endosporic). The screening tiers below are for choosing genera to follow up, not findings. The complete per-genus results are in the companion table `17_genus_standouts.csv` (314 genera, with a column guide).

| Contrast (isolates as units) | Genera tested | Candidates (P < 0.01 uncorrected, CI excluding 0, at least two-fold) | Present in one level only (3 or more isolates vs none) |
|---|---|---|---|
| Episporic vs endosporic (paired; HL log2 ratio, Wilcoxon signed-rank) | 568 | 16, all higher in the interior: Actinomycetota (*Marmoricola*, *Galbitalea*, *Blastococcus*, Geodermatophilaceae, Ilumatobacteraceae), Pseudomonadota (*Steroidobacter*, *Microvirga*, *Rhodomicrobium*, *Sphingopyxis*, Beijerinckiaceae), Anaerolineaceae, *Ammoniphilus* | 87 endosporic only (mostly Pseudomonadota, Actinomycetota, Bacillota); 14 episporic only (e.g. *Azospirillum*, *Rhodococcus*, *Oligoflexus*) |
| Unsterilized vs sterilized (paired) | 653 | 1 (Geodermatophilaceae, higher in sterilized pools) | 6 unsterilized only; 5 sterilized only |
| Heavy ornamentation vs rest (4 vs 24 isolates; HL shift, Wilcoxon rank-sum), whole spore / episporic / endosporic | 557 / 359 / 523 | Whole spore: Chloroflexota KD4-96 lower on heavily ornamented spores (HL shift −5.2 [−7.6, −3.1] in log2, rank-sum P = 0.003) and Thermomicrobiales JG30-KF-CM45 (absent from all 4); endosporic: Lachnospiraceae higher (2 of 4 isolates) | |
| Wall investment (Spearman rho), whole spore / episporic / endosporic | 557 / 359 / 523 | Whole spore: *Nitrospira* decreases with wall investment (rho = −0.51 [−0.74, −0.17], P = 0.005) | |

The interior holds more genera of its own than the surface, matching its higher richness (Results 5). The ornamentation and wall-investment screens have little power with 28 isolates and only 4 heavily ornamented ones, so their candidates are leads at best.

![**Top 50 bacterial genera by isolate.** Mean relative abundance over each isolate's pools for the 50 most abundant genera on spores; all other genera in grey. Each bar sums to 1. Rows: whole-spore (unsterilized) pools and the two endemic compartments. Columns: heavy (2 µm or more) versus low or smooth ornamentation; within each, isolates are ordered by wall investment (value in brackets). Colours are grouped by phylum. The endosporic bar for *A. koskei* SC705-13 is a single pool holding one *Caulobacter* ASV (623 reads).](output/figs/coauthor/17_top50_genera_stacked_by_isolate.png){width=100%}

### 9. Sensitivity: stricter substrate rule

Removing every ASV found in any of the 26 substrates strips half or more of spore reads. The identity results hold under that rule. The surface trait contrast weakens, while the exploratory low-versus-smooth ornamentation contrast strengthens.

| Result | Matched-substrate rule | Any-substrate rule |
|---|---|---|
| Reads removed, sterilized / unsterilized | 4.2% / 6.1% | 60.6% / 49.5% |
| Identity total, endosporic: weighted UniFrac / Bray-Curtis (adj. R²) | 0.308 / 0.215 | 0.263 / 0.154 |
| Isolate within species, episporic − endosporic (label-swap) | −0.114, P = 0.084 | −0.113, P = 0.054 |
| Traits unique, episporic − endosporic (label-swap) | +0.029, P = 0.046 | +0.010, P = 0.34 |
| Low (1 µm or less) vs smooth ornamentation, episporic (exploratory; isolate-block PERMANOVA) | R² = 0.026, F(1,64) = 1.95, P = 0.096 (within family 0.076) | R² = 0.029, P = 0.031 (within family 0.049) |

Low versus smooth ornamentation is exploratory. Under the main rule it gives R² = 0.044 [−0.007, 0.094] in endosporic pools (F(1,67) = 3.54, P = 0.026; within family F(1,63) = 1.94, P = 0.16) and P ≥ 0.054 under Bray-Curtis. It needs a dedicated test before it is interpreted.
