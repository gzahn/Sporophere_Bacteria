## Results (updated 2026-10-16)

**Framework.** Compartments follow the locked AGENTS.md definitions with the 2026-10-16 implementation decisions: soil taxon = more than one read in the matched bulk soil; detected in a pool = at least one read; ASVs with fewer than 100 reads are removed after assignment; VA103A-24 and NC302C-12 have no soil exclusion. "Raw pools" means unsterilized and sterilized pools with no subtraction. Trait tests are pool-level PERMANOVAs (Bray-Curtis). Each trait is tested given the other traits and AMF phylogeny (PCoA axes 1-3), with trait values shuffled among isolates (1,999 permutations), unrestricted and within family. "Heavy ornamentation" = ≥ 2 µm vs rest, defined by the natural gap in trait values (0, 0.75, 1 | 2, 2.5, 3.75, 5). Monte Carlo variation between runs is about ±0.01 for P values near 0.03.

Sources: [B] = parked `rebuild` branch, `output/stats/`; [S] = `R/sandbox_2026-10-16/` on `main`. Verdicts in **bold**: HOLDS, REVISED, DROP, NEW.

### Overview
- **REVISED.** 150 spore pools (75 sterile, 75 unsterile) from 28 AMF isolates (17 species, 10 genera, 5 families); 9,741 ASVs; median depth 55,960 reads (range 169–327,019). Episporic: 3,398 ASVs (74 pools; previously 3,510, before soil-taxon removal). Endosporic: 5,394 ASVs (75 pools). [B 07, 08]
- **REVISED.** Unsterilized pools were more soil-like than sterilized pools: 6.4% vs 3.0% of ASVs shared with the matched soil (reads 9.0% vs 4.9%; paired Wilcoxon V = 243, P = 0.0015, n = 26 isolates). *Your draft had 2.6% vs 4.1%; the same P suggests the same test with the labels or definition swapped. Confirm.* [B 08]
- **HOLDS, strengthened.** Spore communities do not resemble the soil they grew in.
  - Pools are no more similar to their own pot soil than to other pots' soils (median rank 13.5 of 26; own soil ranked first in 8 of 140 pools vs 5.4 expected). [S matched_soil_rank.R]
  - About 42% of spore reads (4,414 ASVs) come from taxa not detected in any bulk soil. These taxa are widespread: 78% of those reads come from ASVs found in at least 3 isolates. [S not_in_soil_checks.R]
  - A Sloan neutral model with soil as the source does not fit (R² −0.19 to −0.55 at 1,000–5,000 reads, 25 rarefactions each). [S neutral_model.R]

### Sterilization and compartments
- **HOLDS.** Surface sterilization barely changed overall composition. Raw sterile vs unsterile, permutations within isolate: F(1,121) = 0.90, R² = 0.005, P = 0.78 (Jaccard F(1,121) = 0.88, P = 0.93). Dispersion identical (0.681 vs 0.681; F(1,148) = 0.004, P = 0.93). [B 08]
- **REVISED.** What sterilization removes carries trait information. The heavy-ornamentation fraction is larger in unsterilized than sterilized pools: difference +0.011 vs label-swap null −0.0003 [95%: −0.009, 0.009], P = 0.012 (Jaccard P = 0.09). [S assembly_heavy_ornamentation.R]
- **DROP.** The derived-compartment label-swap trait results: heavy ornamentation P = 0.23 [B 10]; episporic − endosporic contrast P = 0.21 [S].
- **DROP.** Compartment dispersion difference: produced by the subtraction (label swap F = 10.3 vs null median 9.3, P = 0.38). [B 10]

### Host identity and phylogeny
- **DROP.** "AMF genus was the largest single factor." After correction: episporic F(9,64) = 1.17, R² = 0.14, P = 0.18; endosporic F(9,65) = 1.46, R² = 0.17, P = 0.45. [B 08]
- **NEW.** Host isolate identity structures spore communities, more strongly beneath the surface.
  - All raw pools: F(27,122) = 1.99, R² = 0.31, P = 0.0005. [B 08]
  - Adjusted R², total identity: episporic 6.5% vs endosporic 21.1%; raw unsterilized 14.5% vs raw sterilized 21.0%. Isolate effect: episporic F(27,46) = 1.19, P < 0.001; endosporic F(27,47) = 1.73, P < 0.001. [S assembly_drivers.R]
- **NEW.** Identity is mostly isolate-specific, not ancestral.
  - Isolate within species: 2.9% episporic vs 13.0% endosporic (F(11,46) = 1.16, P = 0.002; F(11,47) = 1.87, P < 0.001).
  - Phylogeny unique to it: 0.5% vs 1.4%, not significant (F(3,66) = 1.13, P = 0.70; F(3,67) = 1.34, P = 0.81). [S assembly_drivers.R]
- **NEW.** The isolate signal is significantly stronger beneath the surface. Isolate-within-species fraction, episporic − endosporic: −0.101 vs null −0.055 [−0.095, −0.014], P = 0.030 (Jaccard P = 0.008). Raw unsterilized − sterilized: −0.073 vs null −0.002, P = 0.012 (Jaccard P = 0.014). Total identity: P = 0.06–0.07. [S assembly_drivers.R]
- **DROP.** "Host signal did not depend on compartment labels." Superseded by the contrast above.
- **HOLDS.** Episporic and endosporic communities were equally host-specific. Fidelity, host = AMF species, 147 taxa: community index 0.612 vs 0.643; endosporic higher in 14 of 27 isolates; paired Wilcoxon V = 206, P = 0.70. [B 08]

### Spore traits
- **REVISED.** Heavy ornamentation is associated with the composition of unsterilized pools, not sterilized pools or the endosporic community. [S results_list_trait_checks.R, assembly_heavy_ornamentation.R]
  - Raw unsterilized: F(1,67) = 1.99, partial R² = 0.026, P = 0.020–0.034 (within family F(1,63) = 1.70, P = 0.064).
  - Episporic: F(1,66) = 1.25, partial R² = 0.017, P = 0.11 (within family F(1,62) = 1.29, P = 0.015).
  - Raw sterilized: P = 0.72 (0.71). Endosporic: P = 0.70 (0.83).
- **REVISED.** Wall investment is associated with unsterilized-pool composition and is robust there. [S results_list_trait_checks.R]
  - Raw unsterilized: F(1,67) = 2.06, partial R² = 0.027, P = 0.023 (within family F(1,63) = 1.93, P = 0.035). P ≤ 0.028 whichever ornamented isolate is dropped (within family ≤ 0.060).
  - Episporic: P = 0.095 (0.19). Sterilized and endosporic: P ≥ 0.48.
  - Volume and shape: not significant in any set (P ≥ 0.16).
- **REVISED (weaker).** The ornamentation effect is concentrated in heavily ornamented spores. [S results_list_trait_checks.R]
  - Raw unsterilized, three classes: heavy vs smooth F(1,66) = 2.11, P = 0.012 (within family 0.059); low (≤ 1 µm) vs smooth P = 0.11 (0.13). Rank P = 0.15 (0.09); any vs smooth P = 0.16 (0.10); continuous P = 0.10 (0.073).
  - Episporic: heavy vs smooth P = 0.092 (0.028); low vs smooth P = 0.22 (0.47).
  - Heavy ornamentation gives the strongest signal of any coding, but the continuous and rank codings come close within family, so "threshold, not gradient" is now only suggestive.
- **NEW (unexpected).** Low ornamentation vs smooth approaches significance *beneath* the surface (endosporic P = 0.055; raw sterilized P = 0.084, unrestricted only). This rests on the four *Racocetra*/*Dentiscutata* isolates. Probably worth a cautious note rather than a claim.
- **REVISED.** Drop-one sensitivity for heavy ornamentation. [S results_list_drop_one.csv]
  - Raw unsterilized: P ≤ 0.042 for every dropped isolate except *A. elegans* (P = 0.14). Without *R. clarus*: P = 0.042 (within family 0.20).
  - Episporic within family: P ≤ 0.036 except without *A. spinosa* (0.16) or *R. clarus* (0.36).
  - "Holds without *R. clarus*" is true only for raw unsterilized pools, unrestricted.
- **DROP.** "Heavy ornamentation changed relative abundance rather than which taxa were present." Raw unsterilized Jaccard: heavy ornamentation F(1,67) = 1.75, P = 0.043; wall investment P = 0.071. Membership shifts too. [S results_list_trait_checks.R]
- **HOLDS (raw-pool version).** The trait signal does not come from the compartment subtraction: it appears in raw unsterilized pools, is absent from raw sterilized pools, and differs between them (P = 0.012, above).
- **HOLDS.** Reduced sterilization efficacy on heavily ornamented spores is not supported. [B 10]
  - Sterilization effect 0.014 vs 0.033 (t(26) = −0.41, P = 0.74).
  - Share of unsterilized reads classed episporic 0.71 vs 0.51 (t(26) = 1.21, P = 0.24), opposite to the failure prediction.
  - No trait signal in sterilized pools, and the trait signal is present in unsterilized pools, which sterilization cannot affect.
  - *Drop the soil-reads test (0.020 vs 0.053, P = 0.41): it depends on the soils, which don't resemble their own spores.*
- **HOLDS.** Spore traits are only weakly correlated with AMF phylogenetic axes (ornamentation |r| ≤ 0.34; volume r = −0.55 with phylogenetic PC2).

### Endobacteria and taxa (Discussion). These don't depend on the compartment definitions.
- **HOLDS.** *Ca.* Glomeribacter gigasporarum in two new AMF families: *Sg. constrictum* (Glomeraceae; 2 sterile pools, 18–31% of reads) and *E. infrequens* (Entrophosporaceae; 1 sterile pool, 4.9%). To our knowledge, the first records from these families and from cultured isolates outside Gigasporaceae. Previous non-Gigasporaceae records were Diversisporaceae, Paraglomeraceae and Ambisporaceae field spores (Lastovetsky et al. 2024). Exact-match species assignment; zero reads in negative controls; no plate-neighbour carryover.
- **HOLDS.** Also detected in *Ce. pellucida* MN408A (sterile, 21%), an isolate previously reported to host it (Mondo et al. 2012; Lastovetsky et al. 2018).
- **HOLDS.** Absent from all 6 *Gigaspora* isolates (34 pools) and from *Ra. verrucosa* HA150A and VA105B, both earlier reported as hosts. Consistent with loss of a nonessential symbiont in culture.
- **HOLDS.** One CaGg genotype is shared across hosts from three families and NEON soils. The four ASVs are identical in V4 (V3-only differences). Lastovetsky et al. 2024's CaGg-positive spore carries a related genotype, 97.0% identical over 200 bp of V4; ours is absent from all 84 of their spores.
- **HOLDS.** *A. koskei* carries a distinct, low-abundance genotype (1 unsterile pool, 0.23%; 21–22 nt different).
- **HOLDS.** Glomeribacter co-occurred with Mycoplasmatales (candidate CaMg) in 8 of 9 positive spore pools (Fisher OR = 17.1, 95% CI 2.2–777, P = 0.001, n = 136 pools).
- **HOLDS.** 65 Mycoplasmatales ASVs (79 counting NEON and controls), unassigned at genus level, occur in 48 of 136 pools and 20 of 28 isolates. These are candidate Moeniiplasma; reference-tree placement is still to do.
- **NEW (Discussion).** Lineages not detected in any soil include predatory myxobacteria (Haliangiales, Polyangiales, *Herpetosiphon*), Lysobacterales and Burkholderiales, alongside CaGg and the Mycoplasmatales. [S neutral_not_in_source_taxa.csv]
- **DROP.** *Bradyrhizobium*. On the corrected compartments the ASV-level model fails (separation), and at genus level no genus differs between compartments at FDR 0.05 (153 genera tested). [B 11]
- Ask Lily about the ecology of these taxa.
