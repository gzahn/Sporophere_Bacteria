# Sporosphere manuscript: code audit and reanalysis findings

Context for the reviewer: this is a second-pass review of the Sporosphere_Bacteria repo (AMF spore-associated bacteria, 16S V3-V4). You previously produced review notes on this project. A code-level audit followed, with key tests rerun directly on the saved phyloseq objects. Some of your earlier points were confirmed, some were incorrect, and several new problems turned up. Please critique the proposed path forward at the end.

## Study design (as implemented in code)

- 28 INVAM AMF isolates, 17 species, 10 genera, 5 families (Acaulosporaceae, Archaeosporaceae, Gigasporaceae, Glomeraceae, Entrophosporaceae).
- Per isolate: 3 unsterilized and 3 surface-sterilized spore pools (different spores in each pool). After QC, 75 sterile + 75 unsterile samples remain. Replication per isolate x compartment: 41 groups with 3 reps, 11 with 2, 4 with 1.
- Bulk culture substrate sequenced for 24 of 28 isolates (26 samples). 44 NEON soil samples in the cleaned object (README says 54).
- Primers 341F/806R. DADA2 maxEE = c(3,3), truncQ = 2, pseudo-pooling, consensus chimera removal. decontam prevalence method with negative controls. SILVA nr99 v138.2, minBoot 70, exact-match species. ASVs < 100 total reads dropped.
- Traits come from TraitAM and are constant within isolate, effectively species level: mean volume, median shape, mean wall investment, mean ornamentation height, color.

## Compartment construction (R/07_Core_Sporosphere_Microbiome.R)

Per isolate:
1. "Endo" (below-surface) = ASVs in sterile pools, minus ASVs with >1 read in that isolate's bulk soil.
2. "Ecto" (surface-exclusive) = ASVs in unsterile pools, minus the ASVs remaining in step 1.

Consequences:
- Within an isolate the two compartments are disjoint by construction. Across isolates, 1,532 ASVs appear in both objects.
- Any ASV present in both sterile and unsterile pools is assigned to below-surface, so the asymmetry favors that compartment.
- Soil-filter bug: soil taxa are removed from the sterile set **before** the subtraction. A soil taxon found inside spores therefore escapes subtraction and lands in the surface-exclusive community. The surface-exclusive community is never filtered against soil, even though the README and draft Methods say it is.

## The headline trait result is a bug

In R/08_Beta_Diversity.R (lines 219, 231), `envfit()` receives `ord$values` (the PCoA eigenvalue table: Eigenvalues, Relative_eig, Broken_stick, ...) instead of `ord$vectors` (the sample scores). The saved output headers read "Eigenvalues Relative_eig", which confirms it. Every saved envfit result is invalid, including the epispore ornamentation result (r2 = 0.27, P = 0.001) and the endospore one (r2 = 0.14, P = 0.008).

Corrected reruns:

| Test | Ornamentation | AMF genus |
|---|---|---|
| envfit, first 2 PCoA axes, sample level, surface-exclusive (Jaccard) | r2 = 0.018, P = 0.51 | |
| envfit, same, below-surface | r2 = 0.089, P = 0.047 (pseudoreplicated) | |
| Isolate-level PERMANOVA (n = 28), Jaccard on pooled presence, surface-exclusive | R2 = 0.04, P = 0.15 | R2 = 0.35, P = 0.009 |
| Same, below-surface | R2 = 0.04, P = 0.16 | R2 = 0.36, P = 0.06 |
| Isolate-level, mean rel. abund., Bray, surface-exclusive | alone P = 0.045; after genus R2 = 0.04, P = 0.18 | R2 = 0.36, P = 0.004 |
| Same, Bray, below-surface | P = 0.55; after genus P = 0.44 | R2 = 0.35, P = 0.15 |
| Robust Aitchison, both compartments | all P > 0.37 | P = 0.18 to 0.93 |
| All four traits jointly (marginal), Jaccard, isolate level, both compartments | every trait P > 0.48 | |

At the correct unit of inference, no spore trait predicts composition in either compartment. AMF genus predicts surface-exclusive composition on presence-absence and Bray distances.

### Ornamentation lacks the variation to be tested as continuous

Ornamentation is 0 for 11 of 17 species. There are only 7 distinct values across 28 isolates. Nonzero species: A. elegans (2), A. spinosa (2.5), De. heterogama (0.75), Ra. verrucosa (1), E. infrequens (3.75), R. clarus (5). All except Ra. verrucosa are single-isolate species. The R. clarus value of 5 µm looks suspicious and needs checking against TraitAM.

## Scorecard for your earlier notes

| Your point | Verdict |
|---|---|
| 1. Surface ordination uses wrong distance object | Misdiagnosed. The stale `x` lines are overwritten before use, so the ordination is correct. The real bug is envfit on `ord$values` (above). |
| 2. Trait permutations pseudoreplicate isolates | Confirmed, and decisive. Correcting it removes the trait effects. |
| 3. Ornamentation phylogenetically conserved | Within this set, ornamentation correlates weakly with the first 3 phylogenetic PCoA axes (abs(r) <= 0.34), but it is confounded with genus, and genus absorbs it. Volume correlates r = -0.55 with phylo PC2. |
| 4. adonis2 runs Euclidean on relative abundances | Incorrect. The adonis2 default is Bray. On a presence-absence matrix that equals Sørensen, so it only mismatches the Jaccard ordination slightly. Still worth setting `method` explicitly. |
| 5. No dispersion test | Incorrect. betadisper by AMF genus exists. What's missing is a dispersion test by **compartment**, which the draft's claim ("dispersion drives compartment differences") depends on. |
| 6. Core-richness GLMs fragile | Confirmed. Gaussian GLM on small counts, 5 correlated traits, isolates with zero core ASVs dropped. New problem: the core rule `prevalence = (n-1)/n` becomes 1 of 2 for 2-rep groups and 1 of 1 for 1-rep groups. The draft Methods describe "2 of 3". |
| 7. Random forest leaks host identity | Confirmed. Also the compartments are disjoint by construction within each isolate, which makes classification partly circular. |
| 8. Soil filtering mismatch | Confirmed, and worse than described (see soil-filter bug above). |
| 9. Primer/maxEE disagreement | Mostly incorrect. Code and draft Methods agree on 341F/806R and maxEE = 3. Only the old report.Rmd says maxEE = 2. `filterAndTrim()` is commented out and a cached QC object is read instead. That is a reproducibility problem. |
| 10. NEON hypothesis untested | Confirmed. No test exists. |

## Additional problems not in your notes

- R/08 line 473 fits the ecto global phylogeny PERMANOVA with `data = endo_isolate_meta`. The row metadata is wrong.
- The phylogeny PERMANOVA averages per **isolate**, with phylo axes repeated across isolates of a species. The draft Methods say species-level averaging (n = 17).
- `Fidelity_physeq(groups = "location")` computes indicator fidelity to **compartment**, not to host. The draft's "endospore bacteria are more host-specific" is a misreading. Measuring host specificity would need grouping by isolate or species, run within each compartment.
- corncob is run on ASVs (`data = full`); the genus-glommed object is built but never used. The reported "Bradyrhizobium" hit is a single *B. elkanii* ASV (locationEndosporic = -0.654, P = 0.028). It is the only significant taxon, and it is tested on structurally disjoint data.
- The overlap-test code references a column (`overlap`) that the previous line overwrote, so it errors as written. The saved figure comes from older code.
- The bacterial phylogeny built in script 06 is never used downstream.

## Endosymbiont evidence (checked on the raw object, including negatives and soil)

**Ca. Glomeribacter gigasporarum:** 9 ASVs, absent from all negative controls, **absent from all six Gigaspora isolates** (G. gigantica, G. albida, G. decipiens).

| Host (family) | Compartment | Reps positive | Glomeribacter reads / total |
|---|---|---|---|
| Ce. pellucida (Gigasporaceae) | sterile | 2 of 3 | 9073/43737; 143/21027 |
| De. heterogama (Gigasporaceae) | unsterile | 1 | 56032/201918 |
| Sg. constrictum (Glomeraceae) | sterile | 2 | 1938/6224; 1229/6673 |
| E. infrequens (Entrophosporaceae) | sterile | 1 | 3125/63608 (plus 30 reads unsterile) |
| A. koskei, A. morrowiae (Acaulosporaceae) | unsterile | 1 each | 549/238924; 13/149457 |
| NEON soils | n/a | 2 samples | 16190/59269; 2664/51774 |

Interpretation so far:
- Ce. pellucida and De. heterogama are known host family, so they are not new records.
- The candidate new-host records rest on one Glomeraceae isolate (2 sterile reps, about 25% of reads) and one Entrophosporaceae isolate (1 sterile rep).
- The Acaulospora detections are low and look like cross-sample bleed from the 56k-read De. heterogama sample.

**Ca. Moeniiplasma:** no genus-level assignments, but there are **65 ASVs in Mycoplasmatales** (SILVA 138 places Mollicutes in Bacilli), mostly unassigned at genus. These are candidate Mycoplasma-related endobacteria. Nobody has examined them yet.

symclatron returned inconclusive calls for all taxa.

## What currently survives

- AMF host identity (genus) structures the surface-exclusive community at the isolate level.
- Spores contain diverse bacteria resistant to surface sterilization, and below-surface communities are compositionally distinct.
- Glomeribacter occurs in sterile spores outside Gigasporaceae (thin replication; needs validation).
- A large Mycoplasmatales signal is present and unexplored.

## What does not currently survive

- Spore traits (ornamentation or any other) predict bacterial composition after accounting for isolate-level replication.
- "Traits matter more for epispore than endospore."
- "Endospore communities are more host-specific" (based on a misread Fidelity grouping).
- Core-richness trait effects (fragile model, inconsistent core definition).

## Proposed path forward (please critique)

**Option A, endobacteria-led paper.** Below-surface communities across 28 isolates and 5 families. Host identity outweighs traits, and the trait null is reported honestly as low power. The headline result is endosymbiont lineages (Glomeribacter outside Gigasporaceae, Moeniiplasma-like Mycoplasmatales). Target: ISME Communications, Environmental Microbiome, or New Phytologist.

**Option B, rebuild first and then decide.** Fix the compartment construction (symmetric handling of shared ASVs, soil treated as a source pool rather than an automatic exclusion), rerun everything at the isolate level, and test a trait PCA axis or ornamented-vs-smooth contrast with phylogenetic control. Prior expectation: the traits stay null.

Planned regardless of option:
1. Fix R/07 compartment logic and R/08 bugs listed above.
2. Validate endosymbiont ASVs. Export sequences and per-replicate counts, then build a reference phylogeny with authenticated CaGg and Moeniiplasma 16S sequences (V3-V4 region), and report identity and support.
3. Decide whether a NEON test is worth running (Glomeribacter is detectable in 2 NEON soils).

## Questions for you

1. With 28 isolates, 17 species, and ornamentation mostly zero, is there any defensible trait test left? Candidates: binary ornamented/smooth, a trait PCA, or a phylogenetic mixed model on richness.
2. What is the best way to define compartments when the sterile and unsterile pools contain different spores? Should we use a paired occupancy model, or a probabilistic classification of each ASV per isolate?
3. How strong does the Sg. constrictum Glomeribacter evidence need to be (2 sterile reps, one isolate) before it can be reported as a host-range extension rather than a preliminary detection?
4. What reference set and approach would you use to place the 65 Mycoplasmatales ASVs relative to Moeniiplasma?
5. Does Option A have enough novelty given Lastovetsky et al. 2024 and Grassi et al. 2026?
