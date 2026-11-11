# Before vs after the R/05 filter fix and the new tree (2026-11-11)

Old = tables at git HEAD (a04d396; 9,741 ASVs, 150 pools, NJ tree from the MAFFT server). New = the 2026-11-09 run (13,266 ASVs, 151 pools, DECIPHER ME tree, TN93+F, 10 rounds). Script: `R/sandbox_2026-11-11/compare_pre_post_R05_fix.R`. Every numeric cell of 28 tables was matched (15,074 values): `compare_all_numeric.csv`; P values that cross 0.05: `compare_P_crossing_0.05.csv`.

Bray-Curtis and Jaccard ignore the tree, so their shifts measure the restored ASVs alone. They barely move. Most of the movement is in weighted UniFrac and reflects the more accurate ME tree (corrected distances, every ASV covered).

## Unchanged in substance

| Result | Old | New |
|---|---|---|
| Spore pools; ASVs | 150; 9,741 | 151; 13,266 |
| Episporic / endosporic compartment ASVs | 3,398 / 5,394 | 4,681 / 7,294 |
| Sterilization given isolate, wUniFrac R² [CI], P | 0.0060 [0.0004, 0.0116], 0.27 | 0.0040 [−0.0008, 0.0087], 0.71 |
| Isolate total, all pools, wUniFrac R² | 0.365 | 0.389 |
| Identity total adj. R², episporic / endosporic (wUniFrac) | 0.126 / 0.281 | 0.145 / 0.308 |
| Isolate within species, endosporic adj. R² [CI] | 0.156 [0.017, 0.295] | 0.164 [0.010, 0.319] |
| Isolate within species tests, episporic / endosporic / unsterilized / sterilized P | 0.011 / 0.0001 / 0.025 / 0.0001 | 0.006 / 0.0001 / 0.040 / 0.0001 |
| Spores vs soil given isolate, wUniFrac R² | 0.017 | 0.020 |
| Identity beyond soil, endosporic adj. R² | 0.221 | 0.245 |
| Richness, episporic − endosporic, HL [CI], P | −59.9 [−105, −18], 0.008 | −63.3 [−112, −15], 0.009 |
| Alpha diversity trait tests | all P ≥ 0.07 | all P ≥ 0.10 |
| Matched-soil overlap, unsterilized vs sterilized (ASV share) | 6.4% vs 3.0%, P = 0.0015 | 5.6% vs 2.4%, P = 0.0085 |
| Spore reads from ASVs in no soil | 42.4% | 44.9% |
| Own soil ranked first | 8 of 140, P = 0.17 | 8 of 141, P = 0.18 |
| CaGg pools; CaGg x Mycoplasmatales OR | 9; 17.1, P = 0.001 | 9; 17.1, P = 0.001 |
| Bray-Curtis trait tests, unsterilized: heavy orn. / wall investment P | 0.025 / 0.018 | 0.024 / 0.018 |

## Changed: compartment contrast CIs now touch zero

| Result (wUniFrac) | Old | New |
|---|---|---|
| Isolate within species, episporic − endosporic [CI]; label-swap P | −0.117 [−0.231, −0.004]; 0.092 | −0.114 [−0.234, 0.006]; 0.084 |
| Same, raw unsterilized − sterilized | −0.129 [−0.248, −0.010]; 0.008 | −0.125 [−0.259, 0.010]; 0.012 |
| Identity total, episporic − endosporic | −0.154 [−0.285, −0.024] | −0.163 [−0.322, −0.005] |

Point estimates are the same; jackknife intervals widened slightly. Bray-Curtis is steady (−0.099 [−0.188, −0.010], P = 0.036).

## New: a surface trait signal under weighted UniFrac (secondary main-text result; Geoff, 2026-11-11)

| Result (wUniFrac) | Old | New |
|---|---|---|
| Traits given phylogeny, episporic, R², P | 0.076, 0.22 | 0.094, 0.043 |
| Traits unique, episporic − endosporic (label-swap P) | 0.003 (0.33) | 0.029 (0.046) |
| Traits total, episporic − endosporic | 0.010 (0.24) | 0.030 (0.032) |
| Traits unique, raw unsterilized − sterilized | 0.037 (0.18) | 0.061 (0.034) |
| Heavy ornamentation unique, raw unsterilized − sterilized | 0.013 (0.26) | 0.024 (0.012) |
| Episporic, any ornamentation vs smooth, within family | P = 0.086 | P = 0.027 |
| Episporic, ornamentation rank, within family | P = 0.12 | P = 0.037 |
| Unsterilized, spore shape | P = 0.089 | P = 0.043 |

Bray-Curtis points the same way, more weakly: traits given phylogeny, episporic, P = 0.09; the raw heavy-ornamentation contrast is P = 0.004 (0.014 before the fix). Jaccard does not show it (all trait contrasts P ≥ 0.086). Jackknife CIs on the trait fractions still include zero.

## Changed: headline ornamentation tests, unsterilized pools, wUniFrac

| Test | Old | New |
|---|---|---|
| Heavy ornamentation, P (within family) | 0.086 (0.049) | 0.058 (0.088) |
| Wall investment, P (within family) | 0.021 (0.041) | 0.032 (0.046) |
| Drop-one: wall investment, max P (drops above 0.05) | 0.057 (1 of 8) | 0.073 (1 of 8) |
| Drop-one: heavy ornamentation | 0.19 (7 of 8) | 0.13 (8 of 8) |

## Smaller shifts

* Sloan model, 1,000 reads: above-neutral read share 31% / 28% → 28% / 25% (sterilized / unsterilized); sterilized vs unsterilized still P > 0.5.
* Substrate tests: eight soil-axis tests across distances sit near 0.05 and moved both ways (e.g. sterilized wUniFrac 0.049 → 0.052).
* Episporic − endosporic Shannon: P 0.060 → 0.148; exp(Shannon) stays at P = 0.009.
