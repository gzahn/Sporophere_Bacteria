# Results (updated 2026-11-12)

## Framework

The compartments are the locked endemic communities.

- **Endemic endosporic:** sterilized-pool ASVs minus matched-soil ASVs.
- **Endemic episporic:** unsterilized-pool ASVs minus matched-soil ASVs, minus the endosporic set.
- **Implementation:** a soil taxon has more than one read in the matched bulk soil; a pool detection is at least one read. ASVs with fewer than 100 reads are removed after assignment.
- **Whole-spore** means unsterilized pools with nothing removed. **Sterilized pools** means sterilized pools with nothing removed. These raw sets depend on none of the compartment rules, so every compartment result is checked against them.

What changed since 2026-11-11:

- **Sample labels corrected.** `remove_primers()` paired N-filtered inputs with cutadapt output names by position after an alphabetical `list.files()`, so every library except SB1 carried another sample's name. Two more positional pairings were fixed in R/02 (QC rows, surviving samples) and R/04 (taxonomy tables, sample rows). The SRA submission and metadata were always correct. **Every result in the 2026-11-11 list was computed on permuted labels.** Verdicts below are against that list, and most of its claims are void, not merely revised.
- **Rebuilt from raw reads** (R/01–R/04, 2026-11-11/12): cutadapt, DADA2 pseudo-pooling, decontam (prevalence, threshold 0.1, negatives SB137, SB208, SB223, SB251), SILVA 138.2. The `addSpecies()` step was dropped (Geoff, 2026-11-12).
- **New ME tree** for the 3,261 spore-pool ASVs (same recipe).
- **Substrates.** All 28 bulk substrates now have a usable library except WV222-21 (629 reads, one taxon). The VA103A-24 and NC302C-12 exceptions belonged to the scrambled labels.

Methods carried over:

- Normalized weighted UniFrac is the primary distance, with Bray-Curtis in brackets. Jaccard and unweighted UniFrac are given where they change the reading.
- **Trait tests:** pool-level PERMANOVAs. Each trait is tested given the other traits and AMF phylogeny (PCoA axes 1–3), with trait values shuffled among isolates, unrestricted and (in parentheses) within family.
- **Heavy ornamentation:** ≥ 2 µm vs the rest.
- **Permutations:** 9,999 for primary tests, 1,999 for drop-one, 999 for label-swaps.
- **Sources:** `output/stats/` from the 2026-11-12 run on `publication` (not yet committed), cited by table number. CIs are jackknife unless stated (10b, report sandbox).
- **Verdicts:** HOLDS, REVISED, REVERSED, DROP, NEW, relative to the 2026-11-11 list.

## Overview

**REVISED (counts).** 149 spore pools (74 sterilized, 75 unsterilized) from 28 AMF isolates (17 species, 10 genera, 5 families). 3,261 ASVs; median depth 9,726 reads (range 129–348,331; 25 pools under 1,000). Endemic episporic: 1,010 ASVs in 72 pools (28 isolates). Endemic endosporic: 653 ASVs in 68 pools (27 isolates; SC707-24 has none). [07, 08_descriptives]

**REVERSED.** Spores carry much of the soil they grew in. [08, 12]

- Own soil is the closest soil. Ranked first among 28 in 66 of 149 pools (44.3% [36.2, 52.7], exact CI) against 5.3 pools expected; median rank 2; binomial P ≈ 10⁻⁵⁴.
- About half of each pool is soil taxa. 48.8% (unsterilized) and 41.6% (sterilized) of pool ASVs, and 56.4% and 51.7% of pool reads, are found in the matched soil.
- Only 18.7% of spore reads (952 ASVs) come from taxa in no soil (was 45%). Median pool 16.7%. Of those reads, 31% come from ASVs on 3 or more isolates.
- The neutral model still fits poorly but no longer negatively. R² 0.05 / 0.06 (sterilized / unsterilized) at 1,000 reads, 0.02–0.04 deeper; 28% / 39% of reads above neutral. Supplement only.

**REVISED.** Matched-soil removal now strips 68% of reads from both sterilized and unsterilized pools (57% / 62% of ASV occurrences), not 4–6%. The endemic compartments are the minority of the spore community. The any-soil rule strips 80–83%. [07_soil_removal_by_isolate, supplement/14]

**DROP.** "Unsterilized pools are more soil-like than sterilized pools." 48.8% vs 41.6% of ASVs (HL 0.073 [−0.013, 0.166], V = 260, P = 0.090), and 56.4% vs 51.7% of reads (P = 0.38). [08_substrate_overlap_tests]

**HOLDS (reworded).** The isolate signal is not a soil signal. Soil composition (Bray-Curtis PCoA axes 1–3 of the 28 soils, 26.7% of their variance) does not predict spore composition in any set (P = 0.21 / 0.73 / 0.31 / 0.87 for episporic / endosporic / whole-spore / sterilized). Isolate identity beyond soil: adjusted R² 0.154 / 0.409 / 0.391 / 0.421, all P = 0.0001. Spores take up soil taxa, but differences among soils are not what makes isolates differ. The WV222-21 soil is too shallow to place on the axes reliably. [08b]

## Sterilization and compartments

**REVERSED.** Surface sterilization changes composition, slightly. [08_raw_sterilized_vs_unsterilized, 10b]

- Composition: permutations within isolate, F(1,120) = 1.82, R² = 0.0077 [0.0005, 0.0149], P = 0.019 [F = 1.74, R² = 0.009, P = 0.0001]. Jaccard P = 0.0001; unweighted UniFrac P = 0.0003.
- Dispersion: sterilized pools are more variable, 0.389 vs 0.357, F(1,147) = 5.25, P = 0.0057 [0.691 vs 0.683, P = 0.0043].
- **NEW.** Richness drops. Unsterilized − sterilized at 1,000 reads, HL 19.9 [2.9, 39.7] ASVs (58.9 vs 35.0), V = 246, P = 0.026, 17 of 25 isolates; holds at 5,000 reads (P = 0.019). Shannon n.s. (P = 0.16). [08c_alpha_paired_contrasts]

**DROP.** "What sterilization removes carries trait information." Raw unsterilized − sterilized trait contrasts are all n.s. under weighted UniFrac: traits unique −0.028 (P = 0.48), heavy ornamentation −0.017 (P = 0.46). Bray-Curtis heavy ornamentation P = 0.92. [09_compartment_contrasts]

**HOLDS.** Reduced sterilization efficacy on heavily ornamented spores is not supported. Sterilization effect, heavily ornamented vs other (4 vs 24): weighted UniFrac 0.112 vs 0.047, difference 0.065 [−0.078, 0.209], t(26) = 0.94, P = 0.36 (within family 0.28) [0.082 vs 0.043, P = 0.66]. The means now lean the opposite way to the failure prediction (a larger sterilization effect on ornamented spores). Share of unsterilized reads classed episporic: 0.25 vs 0.27, P = 0.90. [10_sterilization_efficacy_tests]

## Host identity

**HOLDS (larger).** Host isolate identity structures spore communities. [08, 09, 10b]

- All pools: F(27,121) = 4.23, R² = 0.486 [0.391, 0.580], P = 0.0001 [F = 2.60, R² = 0.367].
- Adjusted R², total identity: episporic 17.5% [6.2, 28.7] vs endosporic 42.2% [24.8, 59.7] [14.4% vs 20.7%]; whole-spore 43.5% vs sterilized 42.8% [31.3% vs 22.3%].

**REVISED.** Isolate within species is significant in every set but a smaller share than before. Adjusted R² 7.2% / 8.5% / 8.3% / 6.3%; tests F(11,44) = 1.43, P = 0.003 / F(11,41) = 1.69, P = 0.0007 / F(11,47) = 1.77, P = 0.0002 / F(11,46) = 1.57, P = 0.008 [Bray-Curtis all P ≤ 0.018]. Species beyond phylogeny and traits: 6.5% / 8.2% / 18.7% / 17.1%. [09]

**DROP.** "The isolate signal is stronger beneath the surface." The endosporic identity fraction is larger, but the label-swap null produces the gap. Episporic − endosporic, identity total −0.248 vs null [−0.381, −0.092], P = 0.97; isolate within species −0.013, P = 0.70. Raw whole-spore − sterilized: +0.007 (P = 0.86) and +0.020 (P = 0.51). Bray-Curtis raw contrasts point the other way, with more isolate structure on whole spores (identity total +0.090, P = 0.036; within species +0.049, P = 0.008). [09_compartment_contrasts]

## Host phylogeny and spore traits

**REVERSED (new headline candidate).** Host phylogeny structures the interior. Phylogeny given traits: endosporic F(3,60) = 7.21, R² = 0.240 [0.086, 0.395], P = 0.0001; whole-spore F(3,67) = 4.58, P = 0.0039; sterilized F(3,66) = 5.45, P = 0.0022; episporic P = 0.74. Phylogeny unique adjusted R²: 0.7% / 22.0% / 12.8% / 15.6%. [Bray-Curtis: whole-spore P = 0.033, sterilized 0.022, endosporic 0.41.] Unweighted UniFrac endosporic P = 0.0001. Episporic − endosporic, phylogeny unique −0.213 vs null [−0.188, −0.067], P = 0.008; the raw contrast does not reproduce it (−0.028, P = 0.87). [09]

**REVERSED.** Traits jointly, given phylogeny, explain endosporic composition, not whole-spore or episporic. Endosporic F(4,60) = 2.99, R² = 0.133 [0.037, 0.229], P = 0.0066; sterilized P = 0.15; whole-spore P = 0.65; episporic P = 0.31. Traits unique adjusted R² 2.3% / 9.2% / 3.0% / 5.8%. [Bray-Curtis endosporic P = 0.28; Jaccard 0.020; unweighted UniFrac 0.012.] Episporic − endosporic, traits unique −0.069 vs null [−0.066, 0.014], P = 0.030; raw contrast −0.028, P = 0.48. [09]

**DROP.** The surface trait signal (episporic traits given phylogeny P = 0.31, was 0.043; surface > interior contrasts reversed in sign).

**NEW.** Every single trait carries signal in the endosporic set (weighted UniFrac; given the other traits and phylogeny). [10_trait_tests, 10b]

| Trait | Partial R² [CI] | P (within family) | Sterilized P (within family) |
|---|---|---|---|
| Spore volume | 0.085 [−0.028, 0.198] | 0.0001 (0.0012) | 0.008 (0.023) |
| Wall investment | 0.060 [0.003, 0.117] | 0.005 (0.020) | 0.015 (0.050) |
| Spore shape | 0.054 [−0.030, 0.138] | 0.006 (0.008) | 0.12 (0.16) |
| Heavy ornamentation | 0.048 [0.016, 0.081] | 0.013 (0.006) | 0.056 (0.048) |
| Ornamentation, continuous | 0.038 [−0.004, 0.079] | 0.047 (0.007) | 0.33 (0.16) |

Bray-Curtis is weaker: volume endosporic P = 0.019, sterilized 0.023; wall investment sterilized 0.024, endosporic 0.058; heavy ornamentation endosporic 0.36. All of these hold under the any-soil rule (endosporic volume P = 0.0001, wall investment 0.010, heavy ornamentation 0.019). Volume is the one trait correlated with phylogeny (PC2 r = −0.55 [−0.82, −0.09], P = 0.022), but it is tested given the phylogeny axes.

**DROP.** Wall investment and heavy ornamentation in whole-spore pools (P = 0.096 and 0.33, within family 0.13 and 0.12). Ornamentation coding comparisons in whole-spore pools are moot (all P ≥ 0.33).

**NEW (sensitivity).** Drop-one in whole-spore pools: removing *De. heterogama* SC707-24 alone makes heavy ornamentation within family (P = 0.0075) and wall investment (P = 0.011; within family 0.0075) significant. Bray-Curtis: removing *A. spinosa* NC105A-24 gives wall investment P = 0.043. Drop-one has not been run for the endosporic set, where the trait signal now sits. [10_drop_one_isolate]

**EXPLORATORY (Supplement at most).** Low ornamentation (≤ 1 µm) vs smooth: whole-spore R² = 0.055, P = 0.004 (within family 0.059); sterilized P = 0.005 (0.18); episporic 0.29; endosporic 0.16. Not significant under Bray-Curtis. [supplement/14_exploratory_low_vs_smooth]

**HOLDS.** Traits are only weakly correlated with AMF phylogeny (species-level; unchanged). [09_trait_phylogeny_correlations]

**HOLDS.** No consistent trait effect on alpha diversity (all partial R² ≤ 0.14, CIs include 0). [08c_alpha_trait_tests]

**REVISED.** Alpha diversity, episporic − endosporic: no longer different. Richness HL 5.6 [−0.9, 11.8], P = 0.10 (was interior richer, P = 0.009). [08c]

## Endobacteria and taxa (Discussion)

**REVERSED.** *Ca.* Glomeribacter gigasporarum occurs only in Gigasporaceae. 14 of 149 pools (11 unsterilized, 3 sterilized) from 5 isolates: *Ce. pellucida* MN408A-28 and MN408A-29, *Ra. verrucosa* HA150A-15, VA103A-24 and VA105B-16. Up to 28.3% of a pool's reads. Zero reads in 8 control libraries and all NEON soils; 13 reads in the MN408A-29 substrate. [11_cagg_summary, 11_cagg_occurrence]

- **DROP.** The Glomeraceae and Entrophosporaceae records (NE202-29, CA203-4) and the *A. koskei* genotype. They were label-scramble artifacts. The "first records outside Gigasporaceae" claim is gone.
- **HOLDS.** *Ce. pellucida* MN408A matches earlier reports of this isolate as a host (Mondo et al. 2012; Lastovetsky et al. 2018).
- **REVERSED.** *Ra. verrucosa* HA150A and VA105B are hosts here, consistent with earlier reports. Only *Gigaspora* lacks CaGg (0 of 33 pools, 6 isolates).
- **NEW.** Genotypes split by host. One V4 genotype (8 ASVs, 89,900 reads) is in both *Ce. pellucida* isolates and HA150A-15; another (2 ASVs, 96,338 reads) is in VA105B-16 and VA103A-24. [11_cagg_v4_groups]
- **HOLDS.** None of the 84 Lastovetsky et al. 2024 runs has an exact 150-bp match; the closest variant is 97.0% identical.

**HOLDS (stronger).** CaGg always co-occurs with Mycoplasmatales. 14 of 14 positive pools (125 pools with at least 1,000 reads); OR = ∞ [5.0, ∞], Fisher P < 0.0001. Mycoplasmatales occur in 56 pools and 16 isolates (92 ASVs in spore pools). [11_cagg_mycoplasmatales_cooccurrence]

**REVISED.** Lineages absent from the soil source are led by Mycoplasmatales (66 ASVs, 553k reads), Burkholderiales, unassigned Bacillota, Sphingomonadales and Hyphomicrobiales, then Mycobacteriales, Fibrobacterales and Staphylococcales. [12_not_in_source_lineages]

**REVISED.** Spore-enriched genera (paired against own soil, 27 isolates, 537 genera): 14 spore-enriched, 319 soil-enriched, 18 spore-only. Leading: unassigned Bacillota (log2 8.8 [6.3, 10.1], FDR 0.008, 6.5% of spore reads), Mycoplasmataceae type III (7.8, FDR 0.002; the most abundant label, 6.9%), Mycoplasmataceae (7.3), unassigned Bacilli (7.4). [coauthor/15]

**NEW (flag).** Human skin and gut genera are spore-enriched or spore-only: *Staphylococcus* (20 isolates, no soil, no control), *Corynebacterium*, *Cutibacterium*, *Streptococcus*, *Lawsonella*, *Acinetobacter*, Muribaculaceae, Lachnospiraceae NK4A136. Mostly absent from the negative controls. They need a handling-contamination check before anyone discusses them.

**REVISED (co-author resource).** R/17 genus screen: no FDR < 0.05 hit for episporic vs endosporic (6 candidates, 5 higher on the surface) or unsterilized vs sterilized (23 candidates, all higher in unsterilized pools, mostly soil genera). Heavy ornamentation gives four FDR < 0.05 hits on 4 heavily ornamented isolates: *Neochlamydia* (episporic), *Ca.* Kaiserbacteria (whole spore), Caldilineaceae and *Streptococcus* (endosporic). The tables went to Lily (`lily_genus_files_2026-11-12.zip`). [coauthor/17_genus_standouts]

## Decisions for you

1. **Headline.** The data now support "host phylogeny and spore traits shape the endosporic community, not the episporic one", with isolate identity dominant everywhere. That inverts the 2026-11-11 framing (surface trait signal) and the AGENTS.md decision of 2026-11-11. The phylogeny and trait effects are clear within the endosporic and sterilized sets, but the surface-vs-interior contrast is significant only in the derived compartments, not the raw pools. Do you want "interior" as a within-set claim (traits matter inside, not outside) rather than a formal layer contrast?
2. **Ornamentation framing.** Heavy ornamentation is significant inside (P = 0.013, within family 0.006) but is not the strongest trait. Spore volume and wall investment lead. Keep heavy-vs-rest as the ornamentation coding, but lead the trait story with volume and wall investment?
3. **Substrate framing.** "Spores are not a sample of their soil" is gone. Spores carry over half their reads from their own soil, yet soil differences do not explain isolate differences. The source question in the Discussion needs rewriting around that.
4. **Matched-soil removal now strips 68% of reads.** The endemic compartments are a minority fraction. Is that still the right primary definition, or should the raw sterilized and unsterilized pools carry more of the paper?
5. **Drop-one for the endosporic set.** R/10 runs drop-one only for the whole-spore and episporic sets. Add the endosporic and sterilized sets?
6. **Human-associated genera.** Check handling (gloves, lab surfaces, the swab controls SB199/SB243) before they appear in any text.
7. **Unassigned Bacillota and Mycoplasmataceae.** Place them on a reference tree. Mycoplasma-related endobacteria of AMF are the obvious candidate.
