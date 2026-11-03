# Soil-rule comparison (supplementary; R/14)

Paired = ASVs with > 1 read in the isolate's matched bulk soil removed (locked rule, R/07).
Any = ASVs with > 1 read in any of the 26 INVAM bulk soils removed, for every isolate.
Raw sterilized and unsterilized pools do not depend on the soil rule (validated identical) and are not repeated here.
Full results in 14_soil_rule_comparison.csv.

## Compartment sizes

| set | statistic | paired | any |
|---|---|---|---|
| episporic | pools |        74 |        71 |
| episporic | asvs |     3,398 |     2,030 |
| episporic | reads | 2,302,719 | 1,328,798 |
| episporic | isolates_with_soil |        26 |        28 |
| endosporic | pools |        75 |        74 |
| endosporic | asvs |     5,394 |     2,572 |
| endosporic | reads | 4,761,395 | 1,952,715 |
| endosporic | isolates_with_soil |        26 |        28 |

| set | statistic | paired | any |
|---|---|---|---|
| sterile pools | asv_occurrences_removed_share | 0.022 | 0.635 |
| sterile pools | reads_removed_share | 0.050 | 0.615 |
| unsterile pools | asv_occurrences_removed_share | 0.034 | 0.647 |
| unsterile pools | reads_removed_share | 0.075 | 0.532 |

## Partition of composition (adjusted R²)

| set | distance | result | paired | any | difference |
|---|---|---|---|---|---|
| episporic | Weighted UniFrac | identity_total | 0.126 | 0.107 | -0.019 |
| episporic | Weighted UniFrac | isolate_within_species | 0.039 | 0.005 | -0.034 |
| episporic | Weighted UniFrac | species_beyond_phylogeny_traits | 0.061 | 0.074 | 0.013 |
| episporic | Weighted UniFrac | phylogeny_unique | 0.007 | 0.010 | 0.003 |
| episporic | Weighted UniFrac | traits_unique | 0.023 | 0.023 | -0.001 |
| episporic | Weighted UniFrac | heavy_ornamentation_unique | 0.001 | 0.001 | -0.001 |
| episporic | Weighted UniFrac | wall_investment_unique | 0.009 | 0.006 | -0.003 |
| episporic | Bray-Curtis | identity_total | 0.065 | 0.051 | -0.014 |
| episporic | Bray-Curtis | isolate_within_species | 0.029 | 0.022 | -0.007 |
| episporic | Bray-Curtis | species_beyond_phylogeny_traits | 0.021 | 0.018 | -0.003 |
| episporic | Bray-Curtis | phylogeny_unique | 0.005 | 0.003 | -0.002 |
| episporic | Bray-Curtis | traits_unique | 0.010 | 0.009 | -0.001 |
| episporic | Bray-Curtis | heavy_ornamentation_unique | 0.004 | 0.002 | -0.002 |
| episporic | Bray-Curtis | wall_investment_unique | 0.004 | 0.004 | 0.000 |
| episporic | Jaccard | identity_total | 0.077 | 0.064 | -0.013 |
| episporic | Jaccard | isolate_within_species | 0.030 | 0.026 | -0.004 |
| episporic | Jaccard | species_beyond_phylogeny_traits | 0.029 | 0.025 | -0.004 |
| episporic | Jaccard | phylogeny_unique | 0.008 | 0.005 | -0.002 |
| episporic | Jaccard | traits_unique | 0.011 | 0.009 | -0.002 |
| episporic | Jaccard | heavy_ornamentation_unique | 0.004 | 0.002 | -0.001 |
| episporic | Jaccard | wall_investment_unique | 0.004 | 0.004 | -0.001 |
| episporic | Unweighted UniFrac | identity_total | 0.086 | 0.081 | -0.005 |
| episporic | Unweighted UniFrac | isolate_within_species | 0.019 | 0.020 | 0.001 |
| episporic | Unweighted UniFrac | species_beyond_phylogeny_traits | 0.046 | 0.044 | -0.002 |
| episporic | Unweighted UniFrac | phylogeny_unique | 0.006 | 0.006 | -0.000 |
| episporic | Unweighted UniFrac | traits_unique | 0.013 | 0.010 | -0.003 |
| episporic | Unweighted UniFrac | heavy_ornamentation_unique | 0.005 | 0.004 | -0.001 |
| episporic | Unweighted UniFrac | wall_investment_unique | 0.007 | 0.005 | -0.002 |
| endosporic | Weighted UniFrac | identity_total | 0.281 | 0.245 | -0.035 |
| endosporic | Weighted UniFrac | isolate_within_species | 0.156 | 0.130 | -0.026 |
| endosporic | Weighted UniFrac | species_beyond_phylogeny_traits | 0.092 | 0.070 | -0.023 |
| endosporic | Weighted UniFrac | phylogeny_unique | 0.022 | 0.039 | 0.017 |
| endosporic | Weighted UniFrac | traits_unique | 0.020 | 0.014 | -0.006 |
| endosporic | Weighted UniFrac | heavy_ornamentation_unique | 0.004 | 0.003 | -0.002 |
| endosporic | Weighted UniFrac | wall_investment_unique | 0.003 | 0.007 | 0.004 |
| endosporic | Bray-Curtis | identity_total | 0.211 | 0.147 | -0.064 |
| endosporic | Bray-Curtis | isolate_within_species | 0.130 | 0.083 | -0.047 |
| endosporic | Bray-Curtis | species_beyond_phylogeny_traits | 0.060 | 0.041 | -0.019 |
| endosporic | Bray-Curtis | phylogeny_unique | 0.014 | 0.016 | 0.002 |
| endosporic | Bray-Curtis | traits_unique | 0.010 | 0.009 | -0.001 |
| endosporic | Bray-Curtis | heavy_ornamentation_unique | 0.004 | 0.005 | 0.001 |
| endosporic | Bray-Curtis | wall_investment_unique | 0.006 | 0.005 | -0.001 |
| endosporic | Jaccard | identity_total | 0.177 | 0.138 | -0.039 |
| endosporic | Jaccard | isolate_within_species | 0.101 | 0.075 | -0.027 |
| endosporic | Jaccard | species_beyond_phylogeny_traits | 0.053 | 0.041 | -0.012 |
| endosporic | Jaccard | phylogeny_unique | 0.017 | 0.019 | 0.001 |
| endosporic | Jaccard | traits_unique | 0.012 | 0.009 | -0.002 |
| endosporic | Jaccard | heavy_ornamentation_unique | 0.005 | 0.006 | 0.001 |
| endosporic | Jaccard | wall_investment_unique | 0.005 | 0.003 | -0.002 |
| endosporic | Unweighted UniFrac | identity_total | 0.282 | 0.236 | -0.046 |
| endosporic | Unweighted UniFrac | isolate_within_species | 0.154 | 0.135 | -0.018 |
| endosporic | Unweighted UniFrac | species_beyond_phylogeny_traits | 0.093 | 0.066 | -0.027 |
| endosporic | Unweighted UniFrac | phylogeny_unique | 0.022 | 0.024 | 0.002 |
| endosporic | Unweighted UniFrac | traits_unique | 0.023 | 0.019 | -0.004 |
| endosporic | Unweighted UniFrac | heavy_ornamentation_unique | 0.005 | 0.007 | 0.002 |
| endosporic | Unweighted UniFrac | wall_investment_unique | 0.004 | 0.002 | -0.002 |

## Partition tests

| set | distance | result | paired | any |
|---|---|---|---|---|
| episporic | Weighted UniFrac | traits | phylogeny (traits shuffled among isolates) | F(4,66) = 1.42, R² = 0.076, P = 0.218 | F(4,63) = 1.39, R² = 0.077, P = 0.155 |
| episporic | Weighted UniFrac | phylogeny | traits (phylogeny shuffled among isolates) | F(3,66) = 1.17, R² = 0.047, P = 0.595 | F(3,63) = 1.23, R² = 0.051, P = 0.402 |
| episporic | Weighted UniFrac | isolate | species (pools permuted within species) | F(11,46) = 1.23, R² = 0.162, P = 0.011 | F(11,43) = 1.02, R² = 0.144, P = 0.202 |
| episporic | Weighted UniFrac | isolate (total identity; free permutation) | F(27,46) = 1.39, R² = 0.449, P = <0.001 | F(27,43) = 1.31, R² = 0.452, P = <0.001 |
| episporic | Bray-Curtis | traits | phylogeny (traits shuffled among isolates) | F(4,66) = 1.18, R² = 0.064, P = 0.138 | F(4,63) = 1.15, R² = 0.065, P = 0.128 |
| episporic | Bray-Curtis | phylogeny | traits (phylogeny shuffled among isolates) | F(3,66) = 1.13, R² = 0.046, P = 0.458 | F(3,63) = 1.07, R² = 0.045, P = 0.618 |
| episporic | Bray-Curtis | isolate | species (pools permuted within species) | F(11,46) = 1.16, R² = 0.163, P = 0.002 | F(11,43) = 1.12, R² = 0.166, P = 0.021 |
| episporic | Bray-Curtis | isolate (total identity; free permutation) | F(27,46) = 1.19, R² = 0.411, P = <0.001 | F(27,43) = 1.14, R² = 0.417, P = <0.001 |
| episporic | Jaccard | traits | phylogeny (traits shuffled among isolates) | F(4,66) = 1.19, R² = 0.064, P = 0.213 | F(4,63) = 1.15, R² = 0.065, P = 0.280 |
| episporic | Jaccard | phylogeny | traits (phylogeny shuffled among isolates) | F(3,66) = 1.18, R² = 0.048, P = 0.305 | F(3,63) = 1.12, R² = 0.047, P = 0.441 |
| episporic | Jaccard | isolate | species (pools permuted within species) | F(11,46) = 1.17, R² = 0.163, P = 0.001 | F(11,43) = 1.14, R² = 0.167, P = <0.001 |
| episporic | Jaccard | isolate (total identity; free permutation) | F(27,46) = 1.23, R² = 0.419, P = <0.001 | F(27,43) = 1.18, R² = 0.425, P = <0.001 |
| episporic | Unweighted UniFrac | traits | phylogeny (traits shuffled among isolates) | F(4,66) = 1.23, R² = 0.066, P = 0.316 | F(4,63) = 1.16, R² = 0.065, P = 0.430 |
| episporic | Unweighted UniFrac | phylogeny | traits (phylogeny shuffled among isolates) | F(3,66) = 1.15, R² = 0.046, P = 0.487 | F(3,63) = 1.14, R² = 0.048, P = 0.490 |
| episporic | Unweighted UniFrac | isolate | species (pools permuted within species) | F(11,46) = 1.11, R² = 0.153, P = 0.169 | F(11,43) = 1.11, R² = 0.160, P = 0.133 |
| episporic | Unweighted UniFrac | isolate (total identity; free permutation) | F(27,46) = 1.25, R² = 0.424, P = <0.001 | F(27,43) = 1.23, R² = 0.435, P = <0.001 |
| endosporic | Weighted UniFrac | traits | phylogeny (traits shuffled among isolates) | F(4,67) = 1.37, R² = 0.071, P = 0.770 | F(4,66) = 1.25, R² = 0.065, P = 0.824 |
| endosporic | Weighted UniFrac | phylogeny | traits (phylogeny shuffled among isolates) | F(3,67) = 1.53, R² = 0.060, P = 0.547 | F(3,66) = 1.94, R² = 0.076, P = 0.139 |
| endosporic | Weighted UniFrac | isolate | species (pools permuted within species) | F(11,47) = 2.14, R² = 0.229, P = <0.001 | F(10,47) = 1.98, R² = 0.205, P = <0.001 |
| endosporic | Weighted UniFrac | isolate (total identity; free permutation) | F(27,47) = 2.07, R² = 0.543, P = <0.001 | F(26,47) = 1.91, R² = 0.514, P = <0.001 |
| endosporic | Bray-Curtis | traits | phylogeny (traits shuffled among isolates) | F(4,67) = 1.18, R² = 0.062, P = 0.969 | F(4,66) = 1.16, R² = 0.062, P = 0.892 |
| endosporic | Bray-Curtis | phylogeny | traits (phylogeny shuffled among isolates) | F(3,67) = 1.34, R² = 0.053, P = 0.725 | F(3,66) = 1.39, R² = 0.056, P = 0.304 |
| endosporic | Bray-Curtis | isolate | species (pools permuted within species) | F(11,47) = 1.87, R² = 0.219, P = <0.001 | F(10,47) = 1.55, R² = 0.181, P = <0.001 |
| endosporic | Bray-Curtis | isolate (total identity; free permutation) | F(27,47) = 1.73, R² = 0.499, P = <0.001 | F(26,47) = 1.49, R² = 0.451, P = <0.001 |
| endosporic | Jaccard | traits | phylogeny (traits shuffled among isolates) | F(4,67) = 1.21, R² = 0.064, P = 0.838 | F(4,66) = 1.17, R² = 0.063, P = 0.818 |
| endosporic | Jaccard | phylogeny | traits (phylogeny shuffled among isolates) | F(3,67) = 1.41, R² = 0.056, P = 0.415 | F(3,66) = 1.44, R² = 0.058, P = 0.209 |
| endosporic | Jaccard | isolate | species (pools permuted within species) | F(11,47) = 1.65, R² = 0.202, P = <0.001 | F(10,47) = 1.49, R² = 0.176, P = <0.001 |
| endosporic | Jaccard | isolate (total identity; free permutation) | F(27,47) = 1.59, R² = 0.477, P = <0.001 | F(26,47) = 1.45, R² = 0.445, P = <0.001 |
| endosporic | Unweighted UniFrac | traits | phylogeny (traits shuffled among isolates) | F(4,67) = 1.42, R² = 0.074, P = 0.687 | F(4,66) = 1.34, R² = 0.071, P = 0.714 |
| endosporic | Unweighted UniFrac | phylogeny | traits (phylogeny shuffled among isolates) | F(3,67) = 1.53, R² = 0.060, P = 0.557 | F(3,66) = 1.58, R² = 0.063, P = 0.407 |
| endosporic | Unweighted UniFrac | isolate | species (pools permuted within species) | F(11,47) = 2.13, R² = 0.227, P = <0.001 | F(10,47) = 2.01, R² = 0.210, P = <0.001 |
| endosporic | Unweighted UniFrac | isolate (total identity; free permutation) | F(27,47) = 2.07, R² = 0.544, P = <0.001 | F(26,47) = 1.87, R² = 0.508, P = <0.001 |

## Trait tests (each trait given the other traits and AMF phylogeny; traits shuffled among isolates)

| set | distance | result | strata | paired | any |
|---|---|---|---|---|---|
| episporic | Weighted UniFrac | heavy ornamentation (>= 2 um) vs rest | unrestricted | F(1,66) = 1.09, R² = 0.015, P = 0.600 | F(1,63) = 1.04, R² = 0.014, P = 0.625 |
| episporic | Weighted UniFrac | heavy ornamentation (>= 2 um) vs rest | within family | F(1,62) = 1.39, R² = 0.018, P = 0.281 | F(1,59) = 1.05, R² = 0.014, P = 0.461 |
| episporic | Weighted UniFrac | wall investment (with heavy ornamentation) | unrestricted | F(1,66) = 1.60, R² = 0.021, P = 0.189 | F(1,63) = 1.38, R² = 0.019, P = 0.266 |
| episporic | Weighted UniFrac | wall investment (with heavy ornamentation) | within family | F(1,62) = 1.56, R² = 0.020, P = 0.250 | F(1,59) = 1.38, R² = 0.019, P = 0.325 |
| episporic | Weighted UniFrac | spore volume (with heavy ornamentation) | unrestricted | F(1,66) = 1.13, R² = 0.015, P = 0.549 | F(1,63) = 1.31, R² = 0.018, P = 0.327 |
| episporic | Weighted UniFrac | spore volume (with heavy ornamentation) | within family | F(1,62) = 1.37, R² = 0.018, P = 0.441 | F(1,59) = 1.36, R² = 0.018, P = 0.398 |
| episporic | Weighted UniFrac | spore shape (with heavy ornamentation) | unrestricted | F(1,66) = 1.65, R² = 0.022, P = 0.167 | F(1,63) = 1.85, R² = 0.026, P = 0.063 |
| episporic | Weighted UniFrac | spore shape (with heavy ornamentation) | within family | F(1,62) = 2.47, R² = 0.032, P = 0.033 | F(1,59) = 1.97, R² = 0.027, P = 0.083 |
| episporic | Weighted UniFrac | three-class: low (<= 1 um) vs smooth | unrestricted | F(1,65) = 1.73, R² = 0.023, P = 0.133 | F(1,62) = 2.01, R² = 0.028, P = 0.038 |
| episporic | Weighted UniFrac | three-class: low (<= 1 um) vs smooth | within family | F(1,61) = 2.05, R² = 0.026, P = 0.086 | F(1,58) = 2.60, R² = 0.034, P = 0.010 |
| episporic | Bray-Curtis | heavy ornamentation (>= 2 um) vs rest | unrestricted | F(1,66) = 1.25, R² = 0.017, P = 0.119 | F(1,63) = 1.12, R² = 0.016, P = 0.345 |
| episporic | Bray-Curtis | heavy ornamentation (>= 2 um) vs rest | within family | F(1,62) = 1.29, R² = 0.017, P = 0.018 | F(1,59) = 1.09, R² = 0.015, P = 0.344 |
| episporic | Bray-Curtis | wall investment (with heavy ornamentation) | unrestricted | F(1,66) = 1.25, R² = 0.017, P = 0.110 | F(1,63) = 1.26, R² = 0.018, P = 0.056 |
| episporic | Bray-Curtis | wall investment (with heavy ornamentation) | within family | F(1,62) = 1.24, R² = 0.016, P = 0.199 | F(1,59) = 1.26, R² = 0.018, P = 0.082 |
| episporic | Bray-Curtis | spore volume (with heavy ornamentation) | unrestricted | F(1,66) = 1.18, R² = 0.016, P = 0.251 | F(1,63) = 1.20, R² = 0.017, P = 0.114 |
| episporic | Bray-Curtis | spore volume (with heavy ornamentation) | within family | F(1,62) = 1.22, R² = 0.016, P = 0.302 | F(1,59) = 1.25, R² = 0.018, P = 0.182 |
| episporic | Bray-Curtis | spore shape (with heavy ornamentation) | unrestricted | F(1,66) = 1.21, R² = 0.016, P = 0.167 | F(1,63) = 1.21, R² = 0.017, P = 0.124 |
| episporic | Bray-Curtis | spore shape (with heavy ornamentation) | within family | F(1,62) = 1.28, R² = 0.017, P = 0.171 | F(1,59) = 1.26, R² = 0.018, P = 0.172 |
| episporic | Bray-Curtis | three-class: low (<= 1 um) vs smooth | unrestricted | F(1,65) = 1.20, R² = 0.016, P = 0.220 | F(1,62) = 1.16, R² = 0.016, P = 0.239 |
| episporic | Bray-Curtis | three-class: low (<= 1 um) vs smooth | within family | F(1,61) = 1.16, R² = 0.015, P = 0.491 | F(1,58) = 1.17, R² = 0.016, P = 0.372 |
| episporic | Jaccard | heavy ornamentation (>= 2 um) vs rest | unrestricted | F(1,66) = 1.25, R² = 0.017, P = 0.170 | F(1,63) = 1.14, R² = 0.016, P = 0.369 |
| episporic | Jaccard | heavy ornamentation (>= 2 um) vs rest | within family | F(1,62) = 1.22, R² = 0.016, P = 0.226 | F(1,59) = 1.09, R² = 0.015, P = 0.619 |
| episporic | Jaccard | wall investment (with heavy ornamentation) | unrestricted | F(1,66) = 1.28, R² = 0.017, P = 0.106 | F(1,63) = 1.23, R² = 0.017, P = 0.123 |
| episporic | Jaccard | wall investment (with heavy ornamentation) | within family | F(1,62) = 1.29, R² = 0.017, P = 0.115 | F(1,59) = 1.26, R² = 0.018, P = 0.114 |
| episporic | Unweighted UniFrac | heavy ornamentation (>= 2 um) vs rest | unrestricted | F(1,66) = 1.33, R² = 0.018, P = 0.252 | F(1,63) = 1.26, R² = 0.018, P = 0.268 |
| episporic | Unweighted UniFrac | heavy ornamentation (>= 2 um) vs rest | within family | F(1,62) = 1.16, R² = 0.015, P = 0.464 | F(1,59) = 1.19, R² = 0.016, P = 0.390 |
| episporic | Unweighted UniFrac | wall investment (with heavy ornamentation) | unrestricted | F(1,66) = 1.45, R² = 0.019, P = 0.166 | F(1,63) = 1.33, R² = 0.019, P = 0.208 |
| episporic | Unweighted UniFrac | wall investment (with heavy ornamentation) | within family | F(1,62) = 1.37, R² = 0.018, P = 0.180 | F(1,59) = 1.30, R² = 0.018, P = 0.222 |
| endosporic | Weighted UniFrac | heavy ornamentation (>= 2 um) vs rest | unrestricted | F(1,67) = 1.31, R² = 0.017, P = 0.630 | F(1,66) = 1.19, R² = 0.016, P = 0.675 |
| endosporic | Weighted UniFrac | heavy ornamentation (>= 2 um) vs rest | within family | F(1,63) = 1.40, R² = 0.017, P = 0.620 | F(1,62) = 1.08, R² = 0.013, P = 0.782 |
| endosporic | Weighted UniFrac | wall investment (with heavy ornamentation) | unrestricted | F(1,67) = 1.20, R² = 0.016, P = 0.707 | F(1,66) = 1.46, R² = 0.019, P = 0.462 |
| endosporic | Weighted UniFrac | wall investment (with heavy ornamentation) | within family | F(1,63) = 1.01, R² = 0.012, P = 0.834 | F(1,62) = 1.32, R² = 0.016, P = 0.590 |
| endosporic | Weighted UniFrac | spore volume (with heavy ornamentation) | unrestricted | F(1,67) = 1.65, R² = 0.022, P = 0.402 | F(1,66) = 1.67, R² = 0.022, P = 0.317 |
| endosporic | Weighted UniFrac | spore volume (with heavy ornamentation) | within family | F(1,63) = 1.83, R² = 0.022, P = 0.237 | F(1,62) = 1.74, R² = 0.022, P = 0.270 |
| endosporic | Weighted UniFrac | spore shape (with heavy ornamentation) | unrestricted | F(1,67) = 1.42, R² = 0.019, P = 0.545 | F(1,66) = 1.36, R² = 0.018, P = 0.530 |
| endosporic | Weighted UniFrac | spore shape (with heavy ornamentation) | within family | F(1,63) = 1.50, R² = 0.018, P = 0.427 | F(1,62) = 1.40, R² = 0.017, P = 0.526 |
| endosporic | Weighted UniFrac | three-class: low (<= 1 um) vs smooth | unrestricted | F(1,66) = 3.14, R² = 0.040, P = 0.034 | F(1,65) = 1.99, R² = 0.026, P = 0.186 |
| endosporic | Weighted UniFrac | three-class: low (<= 1 um) vs smooth | within family | F(1,62) = 1.80, R² = 0.022, P = 0.240 | F(1,61) = 1.42, R² = 0.018, P = 0.522 |
| endosporic | Bray-Curtis | heavy ornamentation (>= 2 um) vs rest | unrestricted | F(1,67) = 1.26, R² = 0.017, P = 0.687 | F(1,66) = 1.32, R² = 0.018, P = 0.414 |
| endosporic | Bray-Curtis | heavy ornamentation (>= 2 um) vs rest | within family | F(1,63) = 1.18, R² = 0.015, P = 0.827 | F(1,62) = 1.17, R² = 0.015, P = 0.695 |
| endosporic | Bray-Curtis | wall investment (with heavy ornamentation) | unrestricted | F(1,67) = 1.42, R² = 0.019, P = 0.478 | F(1,66) = 1.32, R² = 0.018, P = 0.415 |
| endosporic | Bray-Curtis | wall investment (with heavy ornamentation) | within family | F(1,63) = 1.30, R² = 0.016, P = 0.658 | F(1,62) = 1.27, R² = 0.017, P = 0.555 |
| endosporic | Bray-Curtis | spore volume (with heavy ornamentation) | unrestricted | F(1,67) = 1.22, R² = 0.016, P = 0.750 | F(1,66) = 1.27, R² = 0.017, P = 0.497 |
| endosporic | Bray-Curtis | spore volume (with heavy ornamentation) | within family | F(1,63) = 1.26, R² = 0.016, P = 0.722 | F(1,62) = 1.27, R² = 0.017, P = 0.566 |
| endosporic | Bray-Curtis | spore shape (with heavy ornamentation) | unrestricted | F(1,67) = 1.19, R² = 0.016, P = 0.779 | F(1,66) = 1.22, R² = 0.016, P = 0.588 |
| endosporic | Bray-Curtis | spore shape (with heavy ornamentation) | within family | F(1,63) = 1.25, R² = 0.016, P = 0.707 | F(1,62) = 1.23, R² = 0.016, P = 0.556 |
| endosporic | Bray-Curtis | three-class: low (<= 1 um) vs smooth | unrestricted | F(1,66) = 2.02, R² = 0.026, P = 0.061 | F(1,65) = 1.40, R² = 0.019, P = 0.287 |
| endosporic | Bray-Curtis | three-class: low (<= 1 um) vs smooth | within family | F(1,62) = 1.55, R² = 0.019, P = 0.295 | F(1,61) = 1.32, R² = 0.017, P = 0.456 |

## Compartment contrasts, episporic − endosporic (label-swap null, 999 relabelings)

| distance | result | paired | any |
|---|---|---|---|
| Weighted UniFrac | identity_total | -0.154 [-0.201, +0.039], P = 0.256 | -0.138 [-0.189, +0.036], P = 0.276 |
| Weighted UniFrac | isolate_within_species | -0.117 [-0.127, +0.029], P = 0.092 | -0.126 [-0.117, +0.023], P = 0.032 |
| Weighted UniFrac | species_beyond_phylogeny_traits | -0.032 [-0.077, +0.052], P = 0.642 | +0.004 [-0.066, +0.052], P = 0.708 |
| Weighted UniFrac | phylogeny_unique | -0.015 [-0.035, +0.007], P = 0.868 | -0.029 [-0.033, +0.016], P = 0.098 |
| Weighted UniFrac | traits_unique | +0.003 [-0.047, +0.019], P = 0.328 | +0.009 [-0.042, +0.023], P = 0.218 |
| Weighted UniFrac | heavy_ornamentation_unique | -0.003 [-0.022, +0.018], P = 0.920 | -0.002 [-0.021, +0.015], P = 0.774 |
| Weighted UniFrac | wall_investment_unique | +0.006 [-0.018, +0.015], P = 0.380 | -0.001 [-0.016, +0.014], P = 0.828 |
| Bray-Curtis | identity_total | -0.146 [-0.150, -0.032], P = 0.068 | -0.096 [-0.114, -0.012], P = 0.194 |
| Bray-Curtis | isolate_within_species | -0.101 [-0.093, -0.015], P = 0.024 | -0.060 [-0.074, -0.002], P = 0.208 |
| Bray-Curtis | species_beyond_phylogeny_traits | -0.038 [-0.044, -0.003], P = 0.130 | -0.023 [-0.028, +0.004], P = 0.200 |
| Bray-Curtis | phylogeny_unique | -0.009 [-0.018, -0.001], P = 0.884 | -0.013 [-0.017, +0.000], P = 0.252 |
| Bray-Curtis | traits_unique | +0.000 [-0.016, +0.004], P = 0.248 | +0.000 [-0.016, +0.004], P = 0.180 |
| Bray-Curtis | heavy_ornamentation_unique | -0.000 [-0.007, +0.001], P = 0.176 | -0.003 [-0.009, +0.000], P = 0.516 |
| Bray-Curtis | wall_investment_unique | -0.002 [-0.010, +0.000], P = 0.372 | -0.001 [-0.010, +0.001], P = 0.128 |
| Jaccard | identity_total | -0.100 [-0.105, +0.018], P = 0.086 | -0.073 [-0.087, +0.020], P = 0.156 |
| Jaccard | isolate_within_species | -0.071 [-0.059, +0.019], P = 0.010 | -0.049 [-0.051, +0.017], P = 0.072 |
| Jaccard | species_beyond_phylogeny_traits | -0.024 [-0.038, +0.009], P = 0.500 | -0.015 [-0.028, +0.010], P = 0.622 |
| Jaccard | phylogeny_unique | -0.009 [-0.017, +0.000], P = 0.850 | -0.013 [-0.018, +0.000], P = 0.376 |
| Jaccard | traits_unique | -0.001 [-0.015, +0.006], P = 0.532 | -0.001 [-0.014, +0.007], P = 0.628 |
| Jaccard | heavy_ornamentation_unique | -0.002 [-0.010, +0.001], P = 0.384 | -0.004 [-0.010, +0.001], P = 0.824 |
| Jaccard | wall_investment_unique | -0.001 [-0.009, +0.003], P = 0.380 | +0.001 [-0.007, +0.003], P = 0.392 |
| Unweighted UniFrac | identity_total | -0.196 [-0.167, +0.055], P = 0.012 | -0.155 [-0.145, +0.050], P = 0.028 |
| Unweighted UniFrac | isolate_within_species | -0.134 [-0.094, +0.037], P = 0.004 | -0.115 [-0.086, +0.035], P = 0.006 |
| Unweighted UniFrac | species_beyond_phylogeny_traits | -0.046 [-0.067, +0.045], P = 0.234 | -0.021 [-0.057, +0.039], P = 0.698 |
| Unweighted UniFrac | phylogeny_unique | -0.016 [-0.027, +0.003], P = 0.594 | -0.018 [-0.031, +0.008], P = 0.512 |
| Unweighted UniFrac | traits_unique | -0.010 [-0.037, +0.014], P = 0.920 | -0.009 [-0.035, +0.021], P = 0.966 |
| Unweighted UniFrac | heavy_ornamentation_unique | -0.000 [-0.024, +0.009], P = 0.384 | -0.003 [-0.026, +0.011], P = 0.564 |
| Unweighted UniFrac | wall_investment_unique | +0.002 [-0.009, +0.009], P = 0.584 | +0.003 [-0.009, +0.009], P = 0.476 |

## Drop-one sensitivity (largest P after dropping any one ornamented isolate; drops with P > 0.05)

| set | distance | result | strata | paired | any |
|---|---|---|---|---|---|
| episporic | Weighted UniFrac | heavy ornamentation (>= 2 um) vs rest | within family | 0.543 (8) | 0.583 (8) |
| episporic | Weighted UniFrac | heavy ornamentation (>= 2 um) vs rest | unrestricted | 0.764 (8) | 0.725 (8) |
| episporic | Weighted UniFrac | wall investment (with heavy ornamentation) | within family | 0.356 (8) | 0.519 (8) |
| episporic | Weighted UniFrac | wall investment (with heavy ornamentation) | unrestricted | 0.269 (8) | 0.417 (8) |
| episporic | Bray-Curtis | heavy ornamentation (>= 2 um) vs rest | within family | 0.339 (2) | 0.533 (8) |
| episporic | Bray-Curtis | heavy ornamentation (>= 2 um) vs rest | unrestricted | 0.272 (8) | 0.487 (8) |
| episporic | Bray-Curtis | wall investment (with heavy ornamentation) | within family | 0.349 (8) | 0.140 (8) |
| episporic | Bray-Curtis | wall investment (with heavy ornamentation) | unrestricted | 0.164 (6) | 0.095 (7) |

## Sterilization efficacy (heavily ornamented vs other isolates)

| distance | result | paired | any |
|---|---|---|---|
| Weighted UniFrac | sterilization_effect | 0.030 vs 0.012, P = 0.612 (within family 0.662) | 0.030 vs 0.012, P = 0.612 (within family 0.662) |
| Bray-Curtis | sterilization_effect | 0.014 vs 0.033, P = 0.737 (within family 0.338) | 0.014 vs 0.033, P = 0.737 (within family 0.338) |
| none | episporic_read_share | 0.713 vs 0.513, P = 0.249 (within family 0.197) | 0.289 vs 0.303, P = 0.911 (within family 0.897) |

