# Results (updated 2026-11-11)

## Framework

The compartments are the locked endemic communities.

- **Endemic endosporic:** sterilized-pool ASVs minus matched-soil ASVs.
- **Endemic episporic:** unsterilized-pool ASVs minus matched-soil ASVs, minus the endosporic set.
- **Implementation:** a soil taxon has more than one read in the matched bulk soil; a pool detection is at least one read. ASVs with fewer than 100 reads are removed after assignment. VA103A-24 and NC302C-12 have no soil exclusion (footnote).
- **Whole-spore** means unsterilized pools with nothing removed. **Sterilized pools** means sterilized pools with nothing removed. These raw sets depend on none of the compartment rules, so every compartment result is checked against them.

What changed since 2026-11-03:

- **Taxonomy filter fixed (R/05).** The chloroplast and mitochondria filter had also removed every ASV unclassified at Family or Class. Fixed, the data set gains 3,525 ASVs and one pool (SB216).
- **New bacterial tree (R/06).** Built in R for all 13,266 ASVs: DECIPHER RNA-aware alignment, balanced minimum-evolution tree on TN93+F-corrected distances, 10 search rounds, midpoint root. It replaces the NJ tree from the MAFFT server, which covered only 9,741 ASVs and used uncorrected distances.

Methods carried over:

- Normalized weighted UniFrac is the primary distance, with Bray-Curtis in brackets. Jaccard and unweighted UniFrac are given where they change the reading.
- **Trait tests:** pool-level PERMANOVAs. Each trait is tested given the other traits and AMF phylogeny (PCoA axes 1–3), with trait values shuffled among isolates, unrestricted and (in parentheses) within family.
- **Heavy ornamentation:** ≥ 2 µm vs the rest.
- **Permutations:** 9,999 for primary tests (Monte Carlo SE about ±0.002 near P = 0.03), 1,999 for drop-one, 999 for label-swaps.
- **Sources:** `output/stats/` from the 2026-11-09 rerun on `publication` (not yet committed), cited by table number.
- **Verdicts** are relative to the 2026-11-03 list: HOLDS, REVISED, DROP, NEW.

## Overview

**REVISED (counts).** 151 spore pools (76 sterilized, 75 unsterilized) from 28 AMF isolates (17 species, 10 genera, 5 families). 13,266 ASVs; median depth 62,126 reads (range 169–352,100). Endemic episporic: 4,681 ASVs in 73 pools. Endemic endosporic: 7,294 ASVs in 76 pools. [07, 08_descriptives]

**HOLDS.** Unsterilized pools are more soil-like than sterilized pools. 5.6% vs 2.4% of ASVs are shared with the matched soil (paired Wilcoxon V = 225, P = 0.0085; HL difference 0.020 [0.004, 0.056]), and 6.9% vs 3.8% of reads (V = 234, P = 0.0037); 18 of 26 isolates higher. [08_substrate_overlap_tests]

**HOLDS.** Spore communities do not resemble the soil they grew in. [08, 12]

- Own soil is no closer than other soils. Median rank 13.5 of 26; own soil ranked first in 8 of 141 pools, against 5.4 expected (binomial P = 0.18).
- Most spore reads aren't in any soil. 45% of spore reads (5,905 ASVs) come from taxa not detected in any bulk soil. These taxa are widespread, with 77% of those reads from ASVs found in at least 3 isolates.
- The neutral model fails. A Sloan neutral model with soil as the source does not fit (R² −0.17 to −0.53 at 1,000–5,000 reads). Supplement only.

**HOLDS (numbers updated).** Removing taxa found in any bulk soil, not just the matched one, strips 50–61% of spore-pool reads (matched-soil removal strips 4–6%). Host-identity results survive it, and the rule is reported in the Supplement only. [07_soil_removal_by_isolate, supplement/14]

## Sterilization and compartments

**HOLDS.** Surface sterilization barely changed overall composition. [08_raw_sterilized_vs_unsterilized]

- Composition: sterilized vs unsterilized, permutations within isolate, F(1,122) = 0.80, R² = 0.004 [95% CI −0.001, 0.009], P = 0.71 [F = 0.88, R² = 0.005, P = 0.84]. Jaccard P = 0.93; unweighted UniFrac P = 0.87.
- Dispersion: 0.322 vs 0.312, F(1,149) = 0.74, P = 0.29 [0.682 vs 0.682, P = 0.99].

**REVISED (restored; was DROP).** What sterilization removes carries trait information, now under the primary metric too. Trait fractions are larger in unsterilized than in sterilized pools (raw label-swap contrast, unsterilized − sterilized). [09_compartment_contrasts]

| Fraction | Weighted UniFrac: observed vs null median [95%], P | Bray-Curtis P |
|---|---|---|
| Heavy ornamentation unique | +0.024 vs −0.000 [−0.021, 0.017], P = 0.012 | 0.004 |
| Traits unique | +0.061 vs +0.009 [−0.038, 0.054], P = 0.034 | 0.21 |
| Traits total | +0.049 vs +0.005 [−0.034, 0.042], P = 0.020 | 0.21 |
| Wall investment unique | +0.021 vs +0.004 [−0.016, 0.024], P = 0.11 | 0.13 |

Presence-absence distances do not carry it (heavy ornamentation, Jaccard P = 0.086; unweighted UniFrac P = 0.31).

## Host identity and phylogeny

**HOLDS.** Host isolate identity structures spore communities, more strongly beneath the surface.

- All pools: F(27,123) = 2.90, R² = 0.39 [0.31, 0.47], P = 0.0001 [F = 2.11, R² = 0.32]. [08; CI from the report sandbox]
- Adjusted R², total identity:
  - episporic 14.5% vs endosporic 30.8% [6.9% vs 21.5%]
  - whole-spore 23.7% vs sterilized 31.5% [16.4% vs 21.5%]
- Isolate effect: episporic F(27,45) = 1.45, P = 0.0001; endosporic F(27,48) = 2.24, P = 0.0001. [09_partition, 09_partition_tests]

**HOLDS.** Identity is mostly isolate-specific, not ancestral.

- Isolate within species (adjusted R²):
  - episporic 5.0% vs endosporic 16.4% (F(11,45) = 1.30, P = 0.006; F(11,48) = 2.27, P = 0.0001) [2.8% vs 12.7%; P = 0.003 and 0.0001]
  - whole-spore 4.4% vs sterilized 16.8% (P = 0.040; P = 0.0001)
- Species beyond phylogeny and traits: 5.4% vs 10.6%.
- Phylogeny unique: 0.4% vs 3.1%, n.s. (phylogeny | traits, F(3,65) = 1.10, P = 0.72; F(3,68) = 1.75, P = 0.39) [P = 0.51 and 0.52]. [09]

**HOLDS.** The isolate signal is stronger beneath the surface, robustly in the raw pools and marginally in the compartments under weighted UniFrac.

Isolate within species, whole-spore − sterilized: −0.125 vs null −0.004 [−0.096, 0.096], P = 0.012. The other distances agree:

| Distance | P |
|---|---|
| Bray-Curtis | 0.014 |
| Jaccard | 0.014 |
| Unweighted UniFrac | 0.014 |

Isolate within species, episporic − endosporic: −0.114 vs null −0.043 [−0.125, 0.027], P = 0.084. The other distances are significant:

| Distance | P |
|---|---|
| Bray-Curtis | 0.036 |
| Jaccard | 0.006 |
| Unweighted UniFrac | 0.006 |

- Total identity: P = 0.17 (raw) and 0.35 (compartments) [0.10 and 0.098].
- The null median for the compartment contrast sits below zero (−0.043). Building the compartments shifts the fraction even without a real effect, which is why the raw comparison should carry this claim. [09_compartment_contrasts]

## Spore traits

**REVISED (stronger).** Traits jointly, given phylogeny, explain whole-spore composition. F(4,67) = 2.57, R² = 0.127, P = 0.0087, with a unique trait fraction of 8.1% adjusted R² [F = 1.56, P = 0.070]. Sterilized P = 0.77, endosporic 0.88. [09_partition_tests]

**NEW (secondary main-text result).** Traits also explain episporic composition, and trait structure is larger on the surface than in the interior.

- Traits given phylogeny, episporic: F(4,65) = 1.76, R² = 0.094, P = 0.043 [F = 1.21, P = 0.090].
- Episporic − endosporic, traits unique: +0.029 vs null −0.011 [−0.043, 0.028], P = 0.046; traits total P = 0.032 [Bray-Curtis P ≥ 0.20; Jaccard n.s.].
- Bray-Curtis points the same way, more weakly. This is not the headline (identity is), and it is not Supplement material. It should not be described as tree-sensitive: every UniFrac result depends on its tree, and the earlier comparison was against a less accurate tree. [09_partition_tests, 09_compartment_contrasts]

**HOLDS (lead trait result).** Wall investment is associated with whole-spore composition and is robust there.

- Whole-spore: F(1,67) = 3.20, partial R² = 0.040 [0.000, 0.079], P = 0.032; within family F(1,63) = 3.05, P = 0.046 [F = 2.08, R² = 0.027, P = 0.018; within family P = 0.037].
- Drop-one (dropping each ornamented isolate in turn): P ≤ 0.073, with only De. heterogama above 0.05. Within family P ≤ 0.082, with De. heterogama and Ra. verrucosa VA105B-16 and HA150A-15 above 0.05 [Bray-Curtis P ≤ 0.038; within family ≤ 0.060, with R. clarus and Ra. verrucosa VA103A-24 above 0.05].
- Other sets: episporic P = 0.074 (0.13); sterilized 0.45 (0.48); endosporic 0.51 (0.59).

[10_trait_tests, 10_drop_one_isolate]

**REVISED (weaker within family).** Heavy ornamentation is suggestive in whole-spore pools only.

- Whole-spore: F(1,67) = 2.80, partial R² = 0.035 [0.004, 0.066], P = 0.058; within family F(1,63) = 2.44, P = 0.088 [P = 0.024; within family 0.066].
- Drop-one: P > 0.05 for all 8 dropped isolates (largest 0.13); within family, 7 of 8 (largest 0.26; A. elegans removed gives 0.050).
- Other sets: episporic P = 0.18 (within family 0.066); sterilized and endosporic P = 0.81.

**HOLDS.** Under weighted UniFrac the ≥ 2 µm threshold is not the strongest ornamentation coding. In whole-spore pools, the graded and presence codings beat it:

| Coding | P (within family) |
|---|---|
| Any vs smooth | 0.032 (0.027) |
| Rank | 0.037 (0.035) |
| Continuous | 0.042 (0.049) |
| Heavy vs rest | 0.058 (0.088) |
| Heavy vs smooth | 0.067 (0.17) |

Under Bray-Curtis, heavy vs smooth remains strongest (P = 0.014). "Threshold, not gradient" is not supported under the primary metric. See decision 1 below.

**REVISED.** Spore shape matters under weighted UniFrac in whole-spore pools, now unrestricted as well as within family: whole-spore P = 0.043 (within family 0.023); episporic P = 0.068 (within family 0.030). Under Bray-Curtis it is weaker: whole-spore P = 0.19 (0.070), episporic P = 0.047 (0.065). Volume is n.s. everywhere (P ≥ 0.13).

**EXPLORATORY (Supplement at most).** Low ornamentation (≤ 1 µm) vs smooth reaches significance in several sets, but mostly only without the family restriction:

| Set | P (within family) |
|---|---|
| Whole-spore | 0.038 (0.043) |
| Sterilized | 0.027 (0.14) |
| Endosporic | 0.026 (0.16) |
| Episporic | 0.096 (0.076) |

[Bray-Curtis: endosporic 0.054; sterilized 0.077.] It rests on the four low-ornamented Gigasporaceae isolates (De. heterogama SC707-24 and three Ra. verrucosa). [supplement/14_exploratory_low_vs_smooth]

**DROP (stays dropped).** Episporic heavy ornamentation within family (Bray-Curtis P = 0.018). It is P = 0.066 under weighted UniFrac, 0.25 under the any-soil rule, and 0.25 with R. clarus removed (0.12 with A. spinosa NC105A-24 removed).

**HOLDS.** Abundance vs membership. The trait signal is carried by abundance-weighted distances. Presence-absence is weaker: Jaccard gives wall investment P = 0.073 and heavy ornamentation P = 0.039; unweighted UniFrac gives 0.16 and 0.13. Neither "only relative abundance" nor "membership shifts too" is clean, so avoid either claim.

**REVISED.** The trait signal does not come from the compartment subtraction. It appears in whole-spore pools and is absent from sterilized pools, and the formal difference between the two is now significant under weighted UniFrac (see Sterilization above).

**REVISED (wording corrected).** Reduced sterilization efficacy on heavily ornamented spores is not supported, though the means lean the way failure would predict. [10_sterilization_efficacy_tests]

- Sterilization effect (heavily ornamented vs other, 4 vs 24 isolates): Bray-Curtis 0.005 vs 0.036 (t(26) = −0.52, P = 0.58); weighted UniFrac 0.007 vs 0.022 (t(26) = −0.30, P = 0.75; difference −0.015 [−0.118, 0.088]). Both means are smaller for heavily ornamented isolates, the direction failure predicts, but neither difference is distinguishable from zero. (The 2026-11-03 list said neither showed the smaller effect; the Bray-Curtis means then, 0.014 vs 0.033, already did.)
- Share of unsterilized reads classed episporic: 0.68 vs 0.52 (t(26) = 1.00, P = 0.33), opposite to the failure prediction.
- Other evidence: there is no trait signal in sterilized pools, and the trait signal sits in pools that were never sterilized.

**HOLDS.** Spore traits are only weakly correlated with AMF phylogeny axes (17 species; the axes capture 84.1% of phylogenetic variance). Ornamentation |r| ≤ 0.34 (P ≥ 0.18); heavy ornamentation |r| ≤ 0.28. Volume r = −0.55 with PC2 [−0.82, −0.09], P = 0.022. Shape and investment |r| ≤ 0.28. [09_trait_phylogeny_correlations]

## Endobacteria and taxa (Discussion; independent of compartments and distance)

**HOLDS.** Ca. Glomeribacter gigasporarum occurs in 9 of 151 pools from 6 isolates. It has zero reads in the 4 negative controls and is detected in 2 NEON soils. Percentages are of each pool's full library and are unchanged by the R/05 fix. [11_cagg_summary, 11_cagg_occurrence]

New families:

- Sg. constrictum NE202-29 (Glomeraceae): 2 sterilized pools, 18–31% of reads.
- E. infrequens CA203-4 (Entrophosporaceae): 1 sterilized pool at 4.9%, plus 1 unsterilized pool at 2.8% from a 1,085-read library.

Gigasporaceae:

- Ce. pellucida MN408A-29: 2 sterilized pools, 21% and 0.7%.
- De. heterogama SC707-24: 1 unsterilized pool, 27.7%.

Acaulosporaceae:

- A. koskei SC705-13: 1 unsterilized pool, 0.23%.
- A. morrowiae WV270-22: 13 reads (0.009%), a trace to treat cautiously.

The Glomeraceae and Entrophosporaceae detections are, to our knowledge, the first records from these families and the first from cultured isolates outside Gigasporaceae. Earlier non-Gigasporaceae records were field spores of Diversisporaceae, Paraglomeraceae and Ambisporaceae (Lastovetsky et al. 2024).

**HOLDS.** The Ce. pellucida MN408A detection matches earlier reports of this isolate as a host (Mondo et al. 2012; Lastovetsky et al. 2018).

**HOLDS.** CaGg is absent from all 6 Gigaspora isolates (34 pools) and from Ra. verrucosa HA150A and VA105B, both earlier reported as hosts. This is consistent with loss of a nonessential symbiont in culture.

**HOLDS.** One CaGg genotype (ASVs 1–4 together) occurs in hosts from three families (Glomeraceae, Entrophosporaceae, Gigasporaceae) and in two NEON soils. The V4-identical group spans six ASVs that differ only in V3. Against Lastovetsky et al. 2024, none of their 84 runs has an exact 150-bp match to our genotype. Their closest abundant variant (spore T2_100_13, 26.9% of reads) is 97.0% identical over 200 bp of V4. [11_cagg_v4_groups, 11_lastovetsky2024_comparison]

**HOLDS.** A. koskei carries a distinct genotype (ASVs 8 and 11, 21–22 nt from the main genotype).

**HOLDS.** Glomeribacter co-occurred with Mycoplasmatales (candidate CaMg) in 8 of 9 positive pools (Fisher OR = 17.1, 95% CI 2.2–777, P = 0.001; n = 136 pools with at least 1,000 reads). [11_cagg_mycoplasmatales_cooccurrence]

**HOLDS.** 65 Mycoplasmatales ASVs (79 counting NEON and controls), unassigned at genus level, occur in 48 of 136 pools and 20 of 28 isolates. They are candidate Moeniiplasma; reference-tree placement is still to do.

**REVISED (list extended).** Lineages absent from the soil source include: [12_not_in_source_lineages]

- Bacillota with no class assignment (29 ASVs, 518k reads; the largest by reads, restored by the R/05 fix; see NEW below)
- predatory myxobacteria: Haliangiales (74 ASVs), Polyangiales, Herpetosiphon
- Lysobacterales
- Burkholderiales, including Ramlibacter
- Fibrobacteraceae
- Acidobacteriota Holophagae Subgroup 7 and Chloroflexota KD4-96 (both restored by the fix), Opitutus
- CaGg and the Mycoplasmatales

Ask Lily about their ecology.

**NEW.** Bacillota with no class assignment are the most abundant label on spores (5.9% of spore reads) and the most spore-enriched genus label against matched soil (log2 8.1 [4.9, 10.6], FDR 0.039). They occur on spores of 14 isolates and in none of the soils. The old filter removed them. They need identification (BLAST or placement on the tree) before anyone interprets them. [coauthor/15_spore_vs_soil_enrichment_general]

**NEW (co-author resource).** A genus-level screen across key factor levels (R/17) finds no genus with FDR < 0.05 for episporic vs endosporic, unsterilized vs sterilized, heavy ornamentation or wall investment. Uncorrected candidates (P < 0.01, at least two-fold) are 16 genera higher in the interior (mostly Actinomycetota and Pseudomonadota), Chloroflexota KD4-96 lower on heavily ornamented whole spores, and Nitrospira declining with wall investment. These are leads, not results; the tables went to Lily. [coauthor/17_genus_standouts]

**DROP (stays dropped).** Bradyrhizobium and genus-level differential abundance; corncob was removed from the analysis on 2026-10-20.

## Decisions for you

1. **Ornamentation framing.** AGENTS.md makes heavy (≥ 2 µm) vs rest the headline coding. Under weighted UniFrac that coding is weaker than any-vs-smooth, rank or continuous, and after the R/05 fix it no longer holds within family (P = 0.088). Options:
   - keep heavy-vs-rest and report the others as completeness
   - lead with wall investment and the joint trait effect, with ornamentation as supporting evidence
2. **The "stronger beneath the surface" claim.** Under weighted UniFrac, rest it on the raw-pool contrast (P = 0.012). The compartment contrast is P = 0.084.
3. **CaGg in De. heterogama SC707-24** (27.7%, unsterilized). Should it go in the Results? It's a known host family, so it doesn't change the "new families" claim.
4. **Unassigned Bacillota.** Identify them before the Results mention them by name.
5. **Sterilization efficacy.** Say plainly that the means lean the way failure predicts but are indistinguishable (4 heavily ornamented isolates), rather than "neither shows the smaller effect".
