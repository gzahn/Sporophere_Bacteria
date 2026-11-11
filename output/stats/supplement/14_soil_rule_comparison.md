# Soil-rule comparison (supplementary; R/14)

Paired = ASVs with > 1 read in the isolate's matched bulk soil removed (locked rule, R/07).
Any = ASVs with > 1 read in any of the 26 INVAM bulk soils removed, for every isolate.
Raw sterilized and unsterilized pools do not depend on the soil rule (validated identical) and are not repeated here.
Full results in 14_soil_rule_comparison.csv.

## Compartment sizes

| set | statistic | paired | any |
|---|---|---|---|
| episporic | pools |        73 |        70 |
| episporic | asvs |     4,681 |     2,708 |
| episporic | reads | 3,060,557 | 1,841,764 |
| episporic | isolates_with_soil |        26 |        28 |
| endosporic | pools |        76 |        75 |
| endosporic | asvs |     7,294 |     3,383 |
| endosporic | reads | 5,940,216 | 2,476,461 |
| endosporic | isolates_with_soil |        26 |        28 |

| set | statistic | paired | any |
|---|---|---|---|
| sterile pools | asv_occurrences_removed_share | 0.019 | 0.645 |
| sterile pools | reads_removed_share | 0.042 | 0.606 |
| unsterile pools | asv_occurrences_removed_share | 0.032 | 0.654 |
| unsterile pools | reads_removed_share | 0.061 | 0.495 |

## Partition of composition (adjusted R²)

| set | distance | result | paired | any | difference |
|---|---|---|---|---|---|
| episporic | Weighted UniFrac | identity_total | 0.145 | 0.107 | -0.038 |
| episporic | Weighted UniFrac | isolate_within_species | 0.050 | 0.021 | -0.029 |
| episporic | Weighted UniFrac | species_beyond_phylogeny_traits | 0.054 | 0.059 | 0.005 |
| episporic | Weighted UniFrac | phylogeny_unique | 0.004 | 0.009 | 0.005 |
| episporic | Weighted UniFrac | traits_unique | 0.042 | 0.021 | -0.021 |
| episporic | Weighted UniFrac | heavy_ornamentation_unique | 0.010 | 0.002 | -0.007 |
| episporic | Weighted UniFrac | wall_investment_unique | 0.015 | 0.007 | -0.008 |
| episporic | Bray-Curtis | identity_total | 0.069 | 0.056 | -0.013 |
| episporic | Bray-Curtis | isolate_within_species | 0.028 | 0.021 | -0.007 |
| episporic | Bray-Curtis | species_beyond_phylogeny_traits | 0.024 | 0.022 | -0.002 |
| episporic | Bray-Curtis | phylogeny_unique | 0.005 | 0.004 | -0.002 |
| episporic | Bray-Curtis | traits_unique | 0.012 | 0.010 | -0.002 |
| episporic | Bray-Curtis | heavy_ornamentation_unique | 0.004 | 0.002 | -0.002 |
| episporic | Bray-Curtis | wall_investment_unique | 0.003 | 0.003 | -0.000 |
| episporic | Jaccard | identity_total | 0.083 | 0.071 | -0.012 |
| episporic | Jaccard | isolate_within_species | 0.032 | 0.028 | -0.003 |
| episporic | Jaccard | species_beyond_phylogeny_traits | 0.031 | 0.027 | -0.004 |
| episporic | Jaccard | phylogeny_unique | 0.008 | 0.006 | -0.002 |
| episporic | Jaccard | traits_unique | 0.012 | 0.010 | -0.002 |
| episporic | Jaccard | heavy_ornamentation_unique | 0.004 | 0.002 | -0.002 |
| episporic | Jaccard | wall_investment_unique | 0.004 | 0.003 | -0.001 |
| episporic | Unweighted UniFrac | identity_total | 0.098 | 0.094 | -0.004 |
| episporic | Unweighted UniFrac | isolate_within_species | 0.027 | 0.028 | 0.001 |
| episporic | Unweighted UniFrac | species_beyond_phylogeny_traits | 0.048 | 0.045 | -0.003 |
| episporic | Unweighted UniFrac | phylogeny_unique | 0.007 | 0.008 | 0.001 |
| episporic | Unweighted UniFrac | traits_unique | 0.016 | 0.012 | -0.004 |
| episporic | Unweighted UniFrac | heavy_ornamentation_unique | 0.008 | 0.007 | -0.000 |
| episporic | Unweighted UniFrac | wall_investment_unique | 0.008 | 0.005 | -0.002 |
| endosporic | Weighted UniFrac | identity_total | 0.308 | 0.263 | -0.046 |
| endosporic | Weighted UniFrac | isolate_within_species | 0.164 | 0.134 | -0.031 |
| endosporic | Weighted UniFrac | species_beyond_phylogeny_traits | 0.106 | 0.080 | -0.026 |
| endosporic | Weighted UniFrac | phylogeny_unique | 0.031 | 0.045 | 0.014 |
| endosporic | Weighted UniFrac | traits_unique | 0.014 | 0.012 | -0.002 |
| endosporic | Weighted UniFrac | heavy_ornamentation_unique | 0.001 | 0.002 | 0.001 |
| endosporic | Weighted UniFrac | wall_investment_unique | 0.007 | 0.010 | 0.003 |
| endosporic | Bray-Curtis | identity_total | 0.215 | 0.154 | -0.061 |
| endosporic | Bray-Curtis | isolate_within_species | 0.127 | 0.081 | -0.046 |
| endosporic | Bray-Curtis | species_beyond_phylogeny_traits | 0.060 | 0.044 | -0.016 |
| endosporic | Bray-Curtis | phylogeny_unique | 0.018 | 0.020 | 0.001 |
| endosporic | Bray-Curtis | traits_unique | 0.012 | 0.011 | -0.001 |
| endosporic | Bray-Curtis | heavy_ornamentation_unique | 0.003 | 0.003 | 0.000 |
| endosporic | Bray-Curtis | wall_investment_unique | 0.006 | 0.004 | -0.001 |
| endosporic | Jaccard | identity_total | 0.185 | 0.149 | -0.036 |
| endosporic | Jaccard | isolate_within_species | 0.105 | 0.078 | -0.027 |
| endosporic | Jaccard | species_beyond_phylogeny_traits | 0.055 | 0.046 | -0.010 |
| endosporic | Jaccard | phylogeny_unique | 0.018 | 0.020 | 0.001 |
| endosporic | Jaccard | traits_unique | 0.012 | 0.010 | -0.002 |
| endosporic | Jaccard | heavy_ornamentation_unique | 0.004 | 0.005 | 0.000 |
| endosporic | Jaccard | wall_investment_unique | 0.004 | 0.003 | -0.002 |
| endosporic | Unweighted UniFrac | identity_total | 0.267 | 0.224 | -0.043 |
| endosporic | Unweighted UniFrac | isolate_within_species | 0.147 | 0.126 | -0.021 |
| endosporic | Unweighted UniFrac | species_beyond_phylogeny_traits | 0.089 | 0.067 | -0.022 |
| endosporic | Unweighted UniFrac | phylogeny_unique | 0.020 | 0.022 | 0.002 |
| endosporic | Unweighted UniFrac | traits_unique | 0.020 | 0.016 | -0.004 |
| endosporic | Unweighted UniFrac | heavy_ornamentation_unique | 0.004 | 0.005 | 0.001 |
| endosporic | Unweighted UniFrac | wall_investment_unique | 0.006 | 0.003 | -0.002 |

## Partition tests

| set | distance | result | paired | any |
|---|---|---|---|---|
| episporic | Weighted UniFrac | traits | phylogeny (traits shuffled among isolates) | F(4,65) = 1.76, R² = 0.094, P = 0.043 | F(4,62) = 1.36, R² = 0.077, P = 0.178 |
| episporic | Weighted UniFrac | phylogeny | traits (phylogeny shuffled among isolates) | F(3,65) = 1.10, R² = 0.044, P = 0.719 | F(3,62) = 1.20, R² = 0.051, P = 0.436 |
| episporic | Weighted UniFrac | isolate | species (pools permuted within species) | F(11,45) = 1.30, R² = 0.170, P = 0.006 | F(11,42) = 1.11, R² = 0.159, P = 0.116 |
| episporic | Weighted UniFrac | isolate (total identity; free permutation) | F(27,45) = 1.45, R² = 0.465, P = <0.001 | F(27,42) = 1.31, R² = 0.456, P = <0.001 |
| episporic | Bray-Curtis | traits | phylogeny (traits shuffled among isolates) | F(4,65) = 1.21, R² = 0.066, P = 0.090 | F(4,62) = 1.17, R² = 0.067, P = 0.115 |
| episporic | Bray-Curtis | phylogeny | traits (phylogeny shuffled among isolates) | F(3,65) = 1.12, R² = 0.046, P = 0.513 | F(3,62) = 1.08, R² = 0.046, P = 0.608 |
| episporic | Bray-Curtis | isolate | species (pools permuted within species) | F(11,45) = 1.15, R² = 0.164, P = 0.003 | F(11,42) = 1.11, R² = 0.167, P = 0.028 |
| episporic | Bray-Curtis | isolate (total identity; free permutation) | F(27,45) = 1.20, R² = 0.418, P = <0.001 | F(27,42) = 1.15, R² = 0.425, P = <0.001 |
| episporic | Jaccard | traits | phylogeny (traits shuffled among isolates) | F(4,65) = 1.22, R² = 0.066, P = 0.141 | F(4,62) = 1.18, R² = 0.067, P = 0.186 |
| episporic | Jaccard | phylogeny | traits (phylogeny shuffled among isolates) | F(3,65) = 1.19, R² = 0.049, P = 0.309 | F(3,62) = 1.13, R² = 0.048, P = 0.432 |
| episporic | Jaccard | isolate | species (pools permuted within species) | F(11,45) = 1.18, R² = 0.165, P = <0.001 | F(11,42) = 1.15, R² = 0.170, P = <0.001 |
| episporic | Jaccard | isolate (total identity; free permutation) | F(27,45) = 1.24, R² = 0.427, P = <0.001 | F(27,42) = 1.20, R² = 0.435, P = <0.001 |
| episporic | Unweighted UniFrac | traits | phylogeny (traits shuffled among isolates) | F(4,65) = 1.29, R² = 0.070, P = 0.252 | F(4,62) = 1.21, R² = 0.069, P = 0.367 |
| episporic | Unweighted UniFrac | phylogeny | traits (phylogeny shuffled among isolates) | F(3,65) = 1.16, R² = 0.047, P = 0.519 | F(3,62) = 1.17, R² = 0.050, P = 0.465 |
| episporic | Unweighted UniFrac | isolate | species (pools permuted within species) | F(11,45) = 1.15, R² = 0.159, P = 0.100 | F(11,42) = 1.15, R² = 0.166, P = 0.053 |
| episporic | Unweighted UniFrac | isolate (total identity; free permutation) | F(27,45) = 1.29, R² = 0.436, P = <0.001 | F(27,42) = 1.26, R² = 0.448, P = <0.001 |
| endosporic | Weighted UniFrac | traits | phylogeny (traits shuffled among isolates) | F(4,68) = 1.25, R² = 0.064, P = 0.881 | F(4,67) = 1.22, R² = 0.063, P = 0.854 |
| endosporic | Weighted UniFrac | phylogeny | traits (phylogeny shuffled among isolates) | F(3,68) = 1.75, R² = 0.068, P = 0.386 | F(3,67) = 2.10, R² = 0.081, P = 0.127 |
| endosporic | Weighted UniFrac | isolate | species (pools permuted within species) | F(11,48) = 2.27, R² = 0.231, P = <0.001 | F(10,48) = 2.05, R² = 0.204, P = <0.001 |
| endosporic | Weighted UniFrac | isolate (total identity; free permutation) | F(27,48) = 2.24, R² = 0.557, P = <0.001 | F(26,48) = 2.01, R² = 0.522, P = <0.001 |
| endosporic | Bray-Curtis | traits | phylogeny (traits shuffled among isolates) | F(4,68) = 1.21, R² = 0.063, P = 0.949 | F(4,67) = 1.20, R² = 0.063, P = 0.828 |
| endosporic | Bray-Curtis | phylogeny | traits (phylogeny shuffled among isolates) | F(3,68) = 1.44, R² = 0.056, P = 0.523 | F(3,67) = 1.47, R² = 0.058, P = 0.193 |
| endosporic | Bray-Curtis | isolate | species (pools permuted within species) | F(11,48) = 1.87, R² = 0.215, P = <0.001 | F(10,48) = 1.55, R² = 0.178, P = <0.001 |
| endosporic | Bray-Curtis | isolate (total identity; free permutation) | F(27,48) = 1.76, R² = 0.497, P = <0.001 | F(26,48) = 1.52, R² = 0.451, P = <0.001 |
| endosporic | Jaccard | traits | phylogeny (traits shuffled among isolates) | F(4,68) = 1.22, R² = 0.063, P = 0.849 | F(4,67) = 1.19, R² = 0.063, P = 0.810 |
| endosporic | Jaccard | phylogeny | traits (phylogeny shuffled among isolates) | F(3,68) = 1.45, R² = 0.056, P = 0.391 | F(3,67) = 1.47, R² = 0.058, P = 0.217 |
| endosporic | Jaccard | isolate | species (pools permuted within species) | F(11,48) = 1.69, R² = 0.202, P = <0.001 | F(10,48) = 1.53, R² = 0.177, P = <0.001 |
| endosporic | Jaccard | isolate (total identity; free permutation) | F(27,48) = 1.63, R² = 0.478, P = <0.001 | F(26,48) = 1.50, R² = 0.448, P = <0.001 |
| endosporic | Unweighted UniFrac | traits | phylogeny (traits shuffled among isolates) | F(4,68) = 1.37, R² = 0.071, P = 0.734 | F(4,67) = 1.29, R² = 0.067, P = 0.770 |
| endosporic | Unweighted UniFrac | phylogeny | traits (phylogeny shuffled among isolates) | F(3,68) = 1.49, R² = 0.058, P = 0.579 | F(3,67) = 1.54, R² = 0.060, P = 0.425 |
| endosporic | Unweighted UniFrac | isolate | species (pools permuted within species) | F(11,48) = 2.08, R² = 0.223, P = <0.001 | F(10,48) = 1.94, R² = 0.204, P = <0.001 |
| endosporic | Unweighted UniFrac | isolate (total identity; free permutation) | F(27,48) = 2.01, R² = 0.531, P = <0.001 | F(26,48) = 1.82, R² = 0.497, P = <0.001 |

## Trait tests (each trait given the other traits and AMF phylogeny; traits shuffled among isolates)

| set | distance | result | strata | paired | any |
|---|---|---|---|---|---|
| episporic | Weighted UniFrac | heavy ornamentation (>= 2 um) vs rest | unrestricted | F(1,65) = 1.65, R² = 0.022, P = 0.183 | F(1,62) = 1.15, R² = 0.016, P = 0.470 |
| episporic | Weighted UniFrac | heavy ornamentation (>= 2 um) vs rest | within family | F(1,61) = 1.92, R² = 0.025, P = 0.067 | F(1,58) = 1.09, R² = 0.015, P = 0.409 |
| episporic | Weighted UniFrac | wall investment (with heavy ornamentation) | unrestricted | F(1,65) = 2.04, R² = 0.027, P = 0.074 | F(1,62) = 1.45, R² = 0.020, P = 0.197 |
| episporic | Weighted UniFrac | wall investment (with heavy ornamentation) | within family | F(1,61) = 1.95, R² = 0.025, P = 0.130 | F(1,58) = 1.37, R² = 0.019, P = 0.351 |
| episporic | Weighted UniFrac | spore volume (with heavy ornamentation) | unrestricted | F(1,65) = 1.17, R² = 0.016, P = 0.525 | F(1,62) = 1.34, R² = 0.019, P = 0.276 |
| episporic | Weighted UniFrac | spore volume (with heavy ornamentation) | within family | F(1,61) = 1.49, R² = 0.020, P = 0.374 | F(1,58) = 1.37, R² = 0.019, P = 0.396 |
| episporic | Weighted UniFrac | spore shape (with heavy ornamentation) | unrestricted | F(1,65) = 2.07, R² = 0.028, P = 0.068 | F(1,62) = 2.06, R² = 0.029, P = 0.034 |
| episporic | Weighted UniFrac | spore shape (with heavy ornamentation) | within family | F(1,61) = 3.02, R² = 0.039, P = 0.030 | F(1,58) = 2.16, R² = 0.030, P = 0.078 |
| episporic | Weighted UniFrac | three-class: low (<= 1 um) vs smooth | unrestricted | F(1,64) = 1.95, R² = 0.026, P = 0.096 | F(1,61) = 2.13, R² = 0.029, P = 0.031 |
| episporic | Weighted UniFrac | three-class: low (<= 1 um) vs smooth | within family | F(1,60) = 2.42, R² = 0.031, P = 0.076 | F(1,57) = 2.35, R² = 0.032, P = 0.049 |
| episporic | Bray-Curtis | heavy ornamentation (>= 2 um) vs rest | unrestricted | F(1,65) = 1.24, R² = 0.017, P = 0.151 | F(1,62) = 1.12, R² = 0.016, P = 0.371 |
| episporic | Bray-Curtis | heavy ornamentation (>= 2 um) vs rest | within family | F(1,61) = 1.29, R² = 0.017, P = 0.018 | F(1,58) = 1.11, R² = 0.016, P = 0.246 |
| episporic | Bray-Curtis | wall investment (with heavy ornamentation) | unrestricted | F(1,65) = 1.23, R² = 0.017, P = 0.162 | F(1,62) = 1.21, R² = 0.017, P = 0.130 |
| episporic | Bray-Curtis | wall investment (with heavy ornamentation) | within family | F(1,61) = 1.21, R² = 0.016, P = 0.311 | F(1,58) = 1.21, R² = 0.017, P = 0.208 |
| episporic | Bray-Curtis | spore volume (with heavy ornamentation) | unrestricted | F(1,65) = 1.25, R² = 0.017, P = 0.128 | F(1,62) = 1.25, R² = 0.018, P = 0.071 |
| episporic | Bray-Curtis | spore volume (with heavy ornamentation) | within family | F(1,61) = 1.30, R² = 0.017, P = 0.203 | F(1,58) = 1.30, R² = 0.018, P = 0.143 |
| episporic | Bray-Curtis | spore shape (with heavy ornamentation) | unrestricted | F(1,65) = 1.34, R² = 0.018, P = 0.047 | F(1,62) = 1.32, R² = 0.019, P = 0.035 |
| episporic | Bray-Curtis | spore shape (with heavy ornamentation) | within family | F(1,61) = 1.44, R² = 0.019, P = 0.065 | F(1,58) = 1.39, R² = 0.020, P = 0.073 |
| episporic | Bray-Curtis | three-class: low (<= 1 um) vs smooth | unrestricted | F(1,64) = 1.21, R² = 0.016, P = 0.208 | F(1,61) = 1.18, R² = 0.017, P = 0.212 |
| episporic | Bray-Curtis | three-class: low (<= 1 um) vs smooth | within family | F(1,60) = 1.19, R² = 0.016, P = 0.435 | F(1,57) = 1.19, R² = 0.017, P = 0.345 |
| episporic | Jaccard | heavy ornamentation (>= 2 um) vs rest | unrestricted | F(1,65) = 1.26, R² = 0.017, P = 0.165 | F(1,62) = 1.16, R² = 0.016, P = 0.348 |
| episporic | Jaccard | heavy ornamentation (>= 2 um) vs rest | within family | F(1,61) = 1.25, R² = 0.017, P = 0.171 | F(1,58) = 1.12, R² = 0.016, P = 0.476 |
| episporic | Jaccard | wall investment (with heavy ornamentation) | unrestricted | F(1,65) = 1.27, R² = 0.017, P = 0.147 | F(1,62) = 1.21, R² = 0.017, P = 0.196 |
| episporic | Jaccard | wall investment (with heavy ornamentation) | within family | F(1,61) = 1.28, R² = 0.017, P = 0.172 | F(1,58) = 1.23, R² = 0.017, P = 0.195 |
| episporic | Unweighted UniFrac | heavy ornamentation (>= 2 um) vs rest | unrestricted | F(1,65) = 1.52, R² = 0.021, P = 0.137 | F(1,62) = 1.48, R² = 0.021, P = 0.119 |
| episporic | Unweighted UniFrac | heavy ornamentation (>= 2 um) vs rest | within family | F(1,61) = 1.43, R² = 0.019, P = 0.210 | F(1,58) = 1.36, R² = 0.019, P = 0.227 |
| episporic | Unweighted UniFrac | wall investment (with heavy ornamentation) | unrestricted | F(1,65) = 1.51, R² = 0.020, P = 0.140 | F(1,62) = 1.35, R² = 0.019, P = 0.204 |
| episporic | Unweighted UniFrac | wall investment (with heavy ornamentation) | within family | F(1,61) = 1.42, R² = 0.019, P = 0.173 | F(1,58) = 1.32, R² = 0.018, P = 0.240 |
| endosporic | Weighted UniFrac | heavy ornamentation (>= 2 um) vs rest | unrestricted | F(1,68) = 1.05, R² = 0.013, P = 0.811 | F(1,67) = 1.13, R² = 0.014, P = 0.717 |
| endosporic | Weighted UniFrac | heavy ornamentation (>= 2 um) vs rest | within family | F(1,64) = 0.99, R² = 0.012, P = 0.862 | F(1,63) = 0.88, R² = 0.011, P = 0.888 |
| endosporic | Weighted UniFrac | wall investment (with heavy ornamentation) | unrestricted | F(1,68) = 1.49, R² = 0.019, P = 0.512 | F(1,67) = 1.71, R² = 0.022, P = 0.320 |
| endosporic | Weighted UniFrac | wall investment (with heavy ornamentation) | within family | F(1,64) = 1.30, R² = 0.015, P = 0.589 | F(1,63) = 1.59, R² = 0.019, P = 0.337 |
| endosporic | Weighted UniFrac | spore volume (with heavy ornamentation) | unrestricted | F(1,68) = 1.59, R² = 0.020, P = 0.443 | F(1,67) = 1.64, R² = 0.021, P = 0.349 |
| endosporic | Weighted UniFrac | spore volume (with heavy ornamentation) | within family | F(1,64) = 1.67, R² = 0.020, P = 0.304 | F(1,63) = 1.71, R² = 0.020, P = 0.259 |
| endosporic | Weighted UniFrac | spore shape (with heavy ornamentation) | unrestricted | F(1,68) = 1.50, R² = 0.019, P = 0.493 | F(1,67) = 1.52, R² = 0.020, P = 0.413 |
| endosporic | Weighted UniFrac | spore shape (with heavy ornamentation) | within family | F(1,64) = 1.71, R² = 0.020, P = 0.298 | F(1,63) = 1.83, R² = 0.022, P = 0.203 |
| endosporic | Weighted UniFrac | three-class: low (<= 1 um) vs smooth | unrestricted | F(1,67) = 3.54, R² = 0.044, P = 0.026 | F(1,66) = 2.26, R² = 0.028, P = 0.140 |
| endosporic | Weighted UniFrac | three-class: low (<= 1 um) vs smooth | within family | F(1,63) = 1.94, R² = 0.022, P = 0.157 | F(1,62) = 1.46, R² = 0.017, P = 0.444 |
| endosporic | Bray-Curtis | heavy ornamentation (>= 2 um) vs rest | unrestricted | F(1,68) = 1.20, R² = 0.016, P = 0.768 | F(1,67) = 1.22, R² = 0.016, P = 0.609 |
| endosporic | Bray-Curtis | heavy ornamentation (>= 2 um) vs rest | within family | F(1,64) = 1.07, R² = 0.013, P = 0.924 | F(1,63) = 1.03, R² = 0.013, P = 0.871 |
| endosporic | Bray-Curtis | wall investment (with heavy ornamentation) | unrestricted | F(1,68) = 1.40, R² = 0.018, P = 0.516 | F(1,67) = 1.30, R² = 0.017, P = 0.469 |
| endosporic | Bray-Curtis | wall investment (with heavy ornamentation) | within family | F(1,64) = 1.30, R² = 0.016, P = 0.660 | F(1,63) = 1.27, R² = 0.016, P = 0.569 |
| endosporic | Bray-Curtis | spore volume (with heavy ornamentation) | unrestricted | F(1,68) = 1.21, R² = 0.016, P = 0.763 | F(1,67) = 1.26, R² = 0.016, P = 0.539 |
| endosporic | Bray-Curtis | spore volume (with heavy ornamentation) | within family | F(1,64) = 1.26, R² = 0.016, P = 0.719 | F(1,63) = 1.26, R² = 0.016, P = 0.573 |
| endosporic | Bray-Curtis | spore shape (with heavy ornamentation) | unrestricted | F(1,68) = 1.23, R² = 0.016, P = 0.738 | F(1,67) = 1.26, R² = 0.016, P = 0.533 |
| endosporic | Bray-Curtis | spore shape (with heavy ornamentation) | within family | F(1,64) = 1.30, R² = 0.016, P = 0.629 | F(1,63) = 1.29, R² = 0.017, P = 0.453 |
| endosporic | Bray-Curtis | three-class: low (<= 1 um) vs smooth | unrestricted | F(1,67) = 2.06, R² = 0.026, P = 0.054 | F(1,66) = 1.53, R² = 0.020, P = 0.188 |
| endosporic | Bray-Curtis | three-class: low (<= 1 um) vs smooth | within family | F(1,63) = 1.59, R² = 0.020, P = 0.228 | F(1,62) = 1.39, R² = 0.018, P = 0.319 |

## Compartment contrasts, episporic − endosporic (label-swap null, 999 relabelings)

| distance | result | paired | any |
|---|---|---|---|
| Weighted UniFrac | identity_total | -0.163 [-0.236, +0.048], P = 0.348 | -0.155 [-0.192, +0.079], P = 0.150 |
| Weighted UniFrac | isolate_within_species | -0.114 [-0.125, +0.027], P = 0.084 | -0.113 [-0.113, +0.046], P = 0.054 |
| Weighted UniFrac | species_beyond_phylogeny_traits | -0.052 [-0.112, +0.071], P = 0.596 | -0.021 [-0.083, +0.078], P = 0.744 |
| Weighted UniFrac | phylogeny_unique | -0.026 [-0.042, +0.004], P = 0.560 | -0.036 [-0.043, +0.013], P = 0.160 |
| Weighted UniFrac | traits_unique | +0.029 [-0.043, +0.028], P = 0.046 | +0.010 [-0.037, +0.029], P = 0.342 |
| Weighted UniFrac | heavy_ornamentation_unique | +0.009 [-0.022, +0.015], P = 0.218 | +0.000 [-0.018, +0.010], P = 0.528 |
| Weighted UniFrac | wall_investment_unique | +0.008 [-0.018, +0.015], P = 0.202 | -0.003 [-0.017, +0.012], P = 0.974 |
| Bray-Curtis | identity_total | -0.146 [-0.157, -0.011], P = 0.098 | -0.098 [-0.125, +0.012], P = 0.304 |
| Bray-Curtis | isolate_within_species | -0.099 [-0.094, -0.009], P = 0.036 | -0.060 [-0.074, +0.004], P = 0.214 |
| Bray-Curtis | species_beyond_phylogeny_traits | -0.037 [-0.050, +0.015], P = 0.394 | -0.022 [-0.042, +0.025], P = 0.572 |
| Bray-Curtis | phylogeny_unique | -0.013 [-0.022, -0.003], P = 0.940 | -0.016 [-0.019, -0.001], P = 0.212 |
| Bray-Curtis | traits_unique | +0.000 [-0.017, +0.005], P = 0.250 | -0.001 [-0.019, +0.004], P = 0.274 |
| Bray-Curtis | heavy_ornamentation_unique | +0.001 [-0.007, +0.002], P = 0.200 | -0.001 [-0.008, +0.001], P = 0.412 |
| Bray-Curtis | wall_investment_unique | -0.002 [-0.009, +0.001], P = 0.434 | -0.001 [-0.010, +0.001], P = 0.186 |
| Jaccard | identity_total | -0.102 [-0.107, +0.020], P = 0.066 | -0.078 [-0.094, +0.023], P = 0.152 |
| Jaccard | isolate_within_species | -0.073 [-0.061, +0.022], P = 0.006 | -0.050 [-0.049, +0.019], P = 0.050 |
| Jaccard | species_beyond_phylogeny_traits | -0.024 [-0.044, +0.010], P = 0.552 | -0.018 [-0.037, +0.012], P = 0.570 |
| Jaccard | phylogeny_unique | -0.010 [-0.018, +0.001], P = 0.754 | -0.014 [-0.018, +0.000], P = 0.324 |
| Jaccard | traits_unique | +0.000 [-0.015, +0.006], P = 0.420 | +0.000 [-0.015, +0.007], P = 0.512 |
| Jaccard | heavy_ornamentation_unique | -0.000 [-0.009, +0.002], P = 0.286 | -0.002 [-0.009, +0.002], P = 0.676 |
| Jaccard | wall_investment_unique | -0.000 [-0.008, +0.003], P = 0.478 | +0.000 [-0.007, +0.004], P = 0.490 |
| Unweighted UniFrac | identity_total | -0.169 [-0.156, +0.054], P = 0.030 | -0.130 [-0.135, +0.052], P = 0.064 |
| Unweighted UniFrac | isolate_within_species | -0.120 [-0.088, +0.041], P = 0.006 | -0.098 [-0.078, +0.036], P = 0.010 |
| Unweighted UniFrac | species_beyond_phylogeny_traits | -0.041 [-0.065, +0.043], P = 0.350 | -0.022 [-0.058, +0.035], P = 0.654 |
| Unweighted UniFrac | phylogeny_unique | -0.013 [-0.023, +0.005], P = 0.510 | -0.015 [-0.025, +0.008], P = 0.510 |
| Unweighted UniFrac | traits_unique | -0.003 [-0.031, +0.014], P = 0.670 | -0.003 [-0.030, +0.020], P = 0.838 |
| Unweighted UniFrac | heavy_ornamentation_unique | +0.004 [-0.019, +0.009], P = 0.252 | +0.002 [-0.021, +0.012], P = 0.438 |
| Unweighted UniFrac | wall_investment_unique | +0.002 [-0.009, +0.010], P = 0.638 | +0.002 [-0.009, +0.009], P = 0.590 |

## Drop-one sensitivity (largest P after dropping any one ornamented isolate; drops with P > 0.05)

| set | distance | result | strata | paired | any |
|---|---|---|---|---|---|
| episporic | Weighted UniFrac | heavy ornamentation (>= 2 um) vs rest | within family | 0.221 (7) | 0.744 (8) |
| episporic | Weighted UniFrac | heavy ornamentation (>= 2 um) vs rest | unrestricted | 0.305 (8) | 0.761 (8) |
| episporic | Weighted UniFrac | wall investment (with heavy ornamentation) | within family | 0.192 (8) | 0.464 (8) |
| episporic | Weighted UniFrac | wall investment (with heavy ornamentation) | unrestricted | 0.111 (6) | 0.261 (8) |
| episporic | Bray-Curtis | heavy ornamentation (>= 2 um) vs rest | within family | 0.245 (2) | 0.384 (8) |
| episporic | Bray-Curtis | heavy ornamentation (>= 2 um) vs rest | unrestricted | 0.294 (8) | 0.472 (8) |
| episporic | Bray-Curtis | wall investment (with heavy ornamentation) | within family | 0.507 (8) | 0.320 (8) |
| episporic | Bray-Curtis | wall investment (with heavy ornamentation) | unrestricted | 0.240 (8) | 0.187 (8) |

## Sterilization efficacy (heavily ornamented vs other isolates)

| distance | result | paired | any |
|---|---|---|---|
| Weighted UniFrac | sterilization_effect | 0.007 vs 0.022, P = 0.747 (within family 0.546) | 0.007 vs 0.022, P = 0.747 (within family 0.546) |
| Bray-Curtis | sterilization_effect | 0.005 vs 0.036, P = 0.581 (within family 0.281) | 0.005 vs 0.036, P = 0.581 (within family 0.281) |
| none | episporic_read_share | 0.675 vs 0.517, P = 0.331 (within family 0.265) | 0.276 vs 0.316, P = 0.766 (within family 0.761) |

