## Results

Unless stated otherwise, trait and host tests are pool-level PERMANOVAs on Bray-Curtis distances. Significance comes from isolate-block permutation: trait values are shuffled among isolates, so all pools from an isolate move together. "Within family" means trait values were shuffled only within each AMF family, with family included in the model. "Four-trait model" means ornamentation, volume, shape and wall investment fitted together. Script names in brackets refer to `R/sandbox_2026-10-15/`.

### Overview
- 150 spore pools (75 sterile, 75 unsterile) from 28 AMF isolates (17 species, 10 genera, 5 families). 9,741 ASVs; median depth 55,960 reads (range 169–327,019). After compartment derivation: 5,394 endosporic ASVs (75 pools) and 3,510 episporic ASVs (74 pools). [inspect.R]
- Matched bulk soil overlapped little with spore communities. Unsterile pools were slightly more soil-like than sterile pools (2.6% vs 4.1% overlap, paired Wilcoxon P = 0.0015). *[Geoff's analysis; not rerun.]*
- No strong broad-scale association between soil composition and derived spore-community composition. *[Geoff's analysis; not rerun.]*

### Sterilization and compartments
- Surface sterilization barely changed overall community composition. [bullet_checks.R]
  - Raw sterile vs unsterile pools, permutations within isolate: R² = 0.005; P = 0.77 (Bray), P = 0.90 (Jaccard).
  - Dispersion identical: 0.681 vs 0.681, P = 0.93.
- The treatment still carried information: true labels outperformed 999 within-isolate label shuffles for the trait signal (P = 0.024–0.035; see Spore traits). [label_swap.R]

### Host identity
- AMF genus was the largest single factor structuring spore-associated bacteria. [bullet_checks.R]
  - Episporic: R² = 0.17, P = 0.004.
  - Weaker for presence-absence (Jaccard P = 0.13) and endosporic communities (P ≥ 0.36).
- The host signal did not depend on compartment labels (label swap: episporic P = 0.058, endosporic P = 0.052). [label_swap.R]
- Episporic and endosporic communities were equally host-specific. Fidelity with host = AMF species, community index 0.565 vs 0.597; endosporic higher in 14/28 isolates; paired Wilcoxon P = 0.61. [fidelity_host.R]

### Spore traits
- Spore traits were associated with episporic, not endosporic, community structure (four-trait model). [lineage_perm.R]
  - Episporic: ornamentation P = 0.034 (within family 0.049); wall investment P = 0.006 (0.023).
  - Endosporic: every trait P ≥ 0.37.
- The ornamentation effect is a threshold, not a gradient. [orn_threshold.R]
  - ≥ 2 µm vs all others: P = 0.011 (within family 0.003), partial R² = 0.024.
  - Three classes: heavy vs smooth P = 0.009 (0.002); low (≤ 1 µm) vs smooth P = 0.50 (0.46).
  - Rank-transformed ornamentation: P = 0.21 (0.35). Any ornamentation vs smooth: P = 0.33 (0.43).
  - *The 2 µm cutoff is post hoc; it falls at the natural gap in values (0, 0.75, 1 | 2, 2.5, 3.75, 5).*
- The ornamentation influence is driven by the most highly ornamented spores, and it holds across three families and without *R. clarus*.
  - Without *R. clarus*: ≥ 2 µm vs rest P = 0.019 (within family 0.042), while continuous ornamentation drops to P = 0.12 (0.51). [orn_threshold.R, sensitivity.R]
  - Drop-one table for the supplement. [sensitivity.R]
- Wall investment was the most robust trait. P ≤ 0.03 in every model and every drop-one test, except P = 0.073 within family when *De. heterogama* is dropped. [sensitivity.R, orn_threshold.R]
- Heavy ornamentation changed the relative abundance of episporic bacteria rather than which taxa were present. Presence-absence ornamentation was not significant: Sørensen and Jaccard, isolate-block P = 0.37–0.47 (free-permutation P = 0.026–0.036 reflects pseudoreplication). [bullet_checks.R]
- The trait signal is not an artifact of the compartment derivation.
  - Label swap (999 shuffles): heavy ornamentation F = 1.81 vs null median 1.37, P = 0.035; wall investment P = 0.050; episporic minus endosporic difference P = 0.024. [label_swap.R]
  - Raw unsterile pools, with no subtraction: heavy ornamentation P = 0.071 (within family 0.025); wall investment P = 0.033 (0.043). [raw_traits.R]
  - Raw sterile pools: every P ≥ 0.5. [raw_traits.R]
- Reduced sterilization efficacy on ornamented spores was not supported (heavily ornamented vs other isolates). [sterilization_efficacy.R]
  - Sterilization effect 0.014 vs 0.033, P ≥ 0.34.
  - Share of reads classed episporic 0.73 vs 0.58, which is opposite to the failure prediction (P ≥ 0.13).
  - Soil-taxon reads in sterile pools 0.020 vs 0.057, also opposite (P ≥ 0.29).
  - No trait signal in sterile pools.
  - The trait signal is present in unsterilized pools, which sterilization efficacy cannot affect.
- Spore traits were only weakly correlated with AMF phylogenetic axes: ornamentation |r| ≤ 0.34; volume r = −0.55 with phylogenetic PC2. [R/08 output]

### Endobacteria and taxa (Discussion)
- **Ca. *Glomeribacter gigasporarum* in two new AMF families.** [glom_detail.R]
  - Detected in surface-sterilized spores of *Sg. constrictum* (Glomeraceae; 2 sterile pools, 18–31% of reads) and *E. infrequens* (Entrophosporaceae; 1 sterile pool, 4.9%).
  - To our knowledge, these are the first records from these families, and the first from cultured isolates outside Gigasporaceae. Previous non-Gigasporaceae records were Diversisporaceae, Paraglomeraceae and Ambisporaceae field spores (Lastovetsky et al. 2024).
  - Exact-match species assignment; zero reads in all negative controls; plate positions confirm no neighbour carryover.
- Glomeribacter was also detected in *Ce. pellucida* MN408A (sterile, 21%), an isolate previously reported to host it (Mondo et al. 2012; Lastovetsky et al. 2018). That gives independent validation. [glom_detail.R]
- Glomeribacter was absent from all 6 *Gigaspora* isolates (34 pools) and from *Ra. verrucosa* HA150A and VA105B, both earlier reported as hosts. That fits loss of a nonessential symbiont during culture. [glom_detail.R]
- **One CaGg genotype was shared across hosts from three families and in NEON soils.**
  - The four ASVs are identical in V4, with a V3-only length variant, consistent with variation among rRNA copies in one genome. [glom_v4_extract.R]
  - Lastovetsky et al. 2024's CaGg-positive spore T2_100_13 (26.9% CaGg) carries a related genotype, 97.0% identical over 200 bp of V4. Our genotype is absent from all 84 of their spores. [download_lastovetsky_sra.sh, match_v4.py, kmer_v4.py, cagg_variants.py, compare_variants.py]
- *A. koskei* carries a distinct, low-abundance genotype (1 unsterile pool, 0.23%; 21–22 nt different). [rf_core_glom.R]
- Glomeribacter co-occurred with Mycoplasmatales (candidate CaMg) in 8 of 9 positive spore pools (Fisher OR = 17, P = 0.001, n = 136 pools), replicating Lastovetsky et al. 2018 and 2024. [glom_mycoplasma_cooccurrence.R]
- 65 Mycoplasmatales ASVs, unassigned at genus level, occur in 48/136 pools and 20/28 isolates. These are candidate Moeniiplasma; placing them on a reference tree is still to do. [inspect2.R, glom_mycoplasma_cooccurrence.R]
- One ASV, *Bradyrhizobium elkanii*, was less abundant in endosporic than episporic communities after accounting for AMF genus (corncob, β = −0.654, P = 0.028, passed FDR). [R/08]
- Ask Lily about the ecology of these taxa.

### Dropped
- Compartment composition and dispersion differences (produced by the subtraction; label-swap dispersion P = 0.50)
- "Endospore bacteria more host-specific"
- Random forest (leave-one-species-out AUC 0.76 on derived compartments vs 0.39 on raw pools)
- Core richness vs traits (20/28 isolates have zero core ASVs; single-pool isolates counted every ASV as core)
- Presence-absence ornamentation effect
- *Ce. pellucida* host-range extension
