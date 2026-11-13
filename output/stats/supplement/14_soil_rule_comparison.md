# Soil-rule comparison (supplementary; R/14)

Paired = ASVs with > 1 read in the isolate's matched bulk soil removed (locked rule, R/07).
Any = ASVs with > 1 read in any of the 28 INVAM bulk soils removed, for every isolate.
Raw sterilized and unsterilized pools do not depend on the soil rule (validated identical) and are not repeated here.
Full results in 14_soil_rule_comparison.csv.

## Compartment sizes

| set | statistic | paired | any |
|---|---|---|---|
| episporic | pools |        72 |      70 |
| episporic | asvs |     1,010 |     556 |
| episporic | reads | 1,193,870 | 701,915 |
| episporic | isolates_with_soil |        28 |      28 |
| endosporic | pools |        68 |      65 |
| endosporic | asvs |       653 |     422 |
| endosporic | reads |   870,832 | 473,552 |
| endosporic | isolates_with_soil |        28 |      28 |

| set | statistic | paired | any |
|---|---|---|---|
| sterile pools | asv_occurrences_removed_share | 0.570 | 0.750 |
| sterile pools | reads_removed_share | 0.681 | 0.827 |
| unsterile pools | asv_occurrences_removed_share | 0.621 | 0.839 |
| unsterile pools | reads_removed_share | 0.687 | 0.799 |

## Partition of composition (adjusted R²)

| set | distance | result | paired | any | difference |
|---|---|---|---|---|---|
| episporic | Weighted UniFrac | identity_total | 0.175 | 0.161 | -0.014 |
| episporic | Weighted UniFrac | isolate_within_species | 0.072 | 0.074 | 0.002 |
| episporic | Weighted UniFrac | species_beyond_phylogeny_traits | 0.065 | 0.043 | -0.022 |
| episporic | Weighted UniFrac | phylogeny_unique | 0.007 | 0.015 | 0.009 |
| episporic | Weighted UniFrac | traits_unique | 0.023 | 0.020 | -0.004 |
| episporic | Weighted UniFrac | heavy_ornamentation_unique | 0.005 | 0.008 | 0.004 |
| episporic | Weighted UniFrac | wall_investment_unique | 0.002 | 0.011 | 0.009 |
| episporic | Bray-Curtis | identity_total | 0.144 | 0.159 | 0.016 |
| episporic | Bray-Curtis | isolate_within_species | 0.071 | 0.081 | 0.010 |
| episporic | Bray-Curtis | species_beyond_phylogeny_traits | 0.040 | 0.040 | 0.000 |
| episporic | Bray-Curtis | phylogeny_unique | 0.011 | 0.013 | 0.002 |
| episporic | Bray-Curtis | traits_unique | 0.022 | 0.026 | 0.005 |
| episporic | Bray-Curtis | heavy_ornamentation_unique | 0.007 | 0.007 | 0.001 |
| episporic | Bray-Curtis | wall_investment_unique | 0.003 | 0.004 | 0.001 |
| episporic | Jaccard | identity_total | 0.072 | 0.065 | -0.006 |
| episporic | Jaccard | isolate_within_species | 0.033 | 0.034 | 0.001 |
| episporic | Jaccard | species_beyond_phylogeny_traits | 0.022 | 0.018 | -0.004 |
| episporic | Jaccard | phylogeny_unique | 0.005 | 0.005 | -0.000 |
| episporic | Jaccard | traits_unique | 0.011 | 0.011 | -0.001 |
| episporic | Jaccard | heavy_ornamentation_unique | 0.004 | 0.004 | -0.000 |
| episporic | Jaccard | wall_investment_unique | 0.002 | 0.002 | -0.001 |
| episporic | Unweighted UniFrac | identity_total | 0.115 | 0.095 | -0.020 |
| episporic | Unweighted UniFrac | isolate_within_species | 0.036 | 0.031 | -0.005 |
| episporic | Unweighted UniFrac | species_beyond_phylogeny_traits | 0.045 | 0.034 | -0.011 |
| episporic | Unweighted UniFrac | phylogeny_unique | 0.003 | 0.010 | 0.006 |
| episporic | Unweighted UniFrac | traits_unique | 0.026 | 0.018 | -0.008 |
| episporic | Unweighted UniFrac | heavy_ornamentation_unique | 0.006 | 0.002 | -0.004 |
| episporic | Unweighted UniFrac | wall_investment_unique | 0.001 | 0.002 | 0.001 |
| endosporic | Weighted UniFrac | identity_total | 0.422 | 0.349 | -0.073 |
| endosporic | Weighted UniFrac | isolate_within_species | 0.085 | 0.072 | -0.013 |
| endosporic | Weighted UniFrac | species_beyond_phylogeny_traits | 0.082 | 0.085 | 0.002 |
| endosporic | Weighted UniFrac | phylogeny_unique | 0.220 | 0.157 | -0.064 |
| endosporic | Weighted UniFrac | traits_unique | 0.092 | 0.063 | -0.029 |
| endosporic | Weighted UniFrac | heavy_ornamentation_unique | 0.041 | 0.035 | -0.006 |
| endosporic | Weighted UniFrac | wall_investment_unique | 0.054 | 0.041 | -0.013 |
| endosporic | Bray-Curtis | identity_total | 0.207 | 0.162 | -0.045 |
| endosporic | Bray-Curtis | isolate_within_species | 0.106 | 0.056 | -0.050 |
| endosporic | Bray-Curtis | species_beyond_phylogeny_traits | 0.057 | 0.061 | 0.005 |
| endosporic | Bray-Curtis | phylogeny_unique | 0.019 | 0.020 | 0.002 |
| endosporic | Bray-Curtis | traits_unique | 0.028 | 0.030 | 0.002 |
| endosporic | Bray-Curtis | heavy_ornamentation_unique | 0.007 | 0.005 | -0.002 |
| endosporic | Bray-Curtis | wall_investment_unique | 0.013 | 0.012 | -0.001 |
| endosporic | Jaccard | identity_total | 0.138 | 0.140 | 0.002 |
| endosporic | Jaccard | isolate_within_species | 0.044 | 0.032 | -0.012 |
| endosporic | Jaccard | species_beyond_phylogeny_traits | 0.048 | 0.053 | 0.006 |
| endosporic | Jaccard | phylogeny_unique | 0.023 | 0.028 | 0.005 |
| endosporic | Jaccard | traits_unique | 0.027 | 0.035 | 0.008 |
| endosporic | Jaccard | heavy_ornamentation_unique | 0.007 | 0.008 | 0.001 |
| endosporic | Jaccard | wall_investment_unique | 0.014 | 0.017 | 0.003 |
| endosporic | Unweighted UniFrac | identity_total | 0.190 | 0.204 | 0.014 |
| endosporic | Unweighted UniFrac | isolate_within_species | 0.042 | 0.024 | -0.018 |
| endosporic | Unweighted UniFrac | species_beyond_phylogeny_traits | 0.047 | 0.060 | 0.014 |
| endosporic | Unweighted UniFrac | phylogeny_unique | 0.077 | 0.090 | 0.013 |
| endosporic | Unweighted UniFrac | traits_unique | 0.041 | 0.050 | 0.008 |
| endosporic | Unweighted UniFrac | heavy_ornamentation_unique | 0.010 | 0.012 | 0.002 |
| endosporic | Unweighted UniFrac | wall_investment_unique | 0.010 | 0.018 | 0.008 |

## Partition tests

| set | distance | result | paired | any |
|---|---|---|---|---|
| episporic | Weighted UniFrac | traits | phylogeny (traits shuffled among isolates) | F(4,64) = 1.41, R² = 0.076, P = 0.312 | F(4,62) = 1.34, R² = 0.074, P = 0.368 |
| episporic | Weighted UniFrac | phylogeny | traits (phylogeny shuffled among isolates) | F(3,64) = 1.16, R² = 0.047, P = 0.736 | F(3,62) = 1.35, R² = 0.056, P = 0.375 |
| episporic | Weighted UniFrac | isolate | species (pools permuted within species) | F(11,44) = 1.43, R² = 0.183, P = 0.003 | F(11,42) = 1.42, R² = 0.191, P = 0.009 |
| episporic | Weighted UniFrac | isolate (total identity; free permutation) | F(27,44) = 1.56, R² = 0.488, P = <0.001 | F(27,42) = 1.49, R² = 0.489, P = <0.001 |
| episporic | Bray-Curtis | traits | phylogeny (traits shuffled among isolates) | F(4,64) = 1.38, R² = 0.075, P = 0.210 | F(4,62) = 1.45, R² = 0.081, P = 0.180 |
| episporic | Bray-Curtis | phylogeny | traits (phylogeny shuffled among isolates) | F(3,64) = 1.25, R² = 0.051, P = 0.495 | F(3,62) = 1.30, R² = 0.054, P = 0.424 |
| episporic | Bray-Curtis | isolate | species (pools permuted within species) | F(11,44) = 1.41, R² = 0.188, P = <0.001 | F(11,42) = 1.47, R² = 0.196, P = <0.001 |
| episporic | Bray-Curtis | isolate (total identity; free permutation) | F(27,44) = 1.44, R² = 0.469, P = <0.001 | F(27,42) = 1.48, R² = 0.488, P = <0.001 |
| episporic | Jaccard | traits | phylogeny (traits shuffled among isolates) | F(4,64) = 1.19, R² = 0.066, P = 0.168 | F(4,62) = 1.18, R² = 0.067, P = 0.218 |
| episporic | Jaccard | phylogeny | traits (phylogeny shuffled among isolates) | F(3,64) = 1.12, R² = 0.047, P = 0.505 | F(3,62) = 1.11, R² = 0.048, P = 0.489 |
| episporic | Jaccard | isolate | species (pools permuted within species) | F(11,44) = 1.18, R² = 0.170, P = <0.001 | F(11,42) = 1.18, R² = 0.175, P = 0.002 |
| episporic | Jaccard | isolate (total identity; free permutation) | F(27,44) = 1.20, R² = 0.425, P = <0.001 | F(27,42) = 1.18, R² = 0.431, P = <0.001 |
| episporic | Unweighted UniFrac | traits | phylogeny (traits shuffled among isolates) | F(4,64) = 1.46, R² = 0.079, P = 0.070 | F(4,62) = 1.31, R² = 0.074, P = 0.107 |
| episporic | Unweighted UniFrac | phylogeny | traits (phylogeny shuffled among isolates) | F(3,64) = 1.08, R² = 0.044, P = 0.758 | F(3,62) = 1.22, R² = 0.051, P = 0.286 |
| episporic | Unweighted UniFrac | isolate | species (pools permuted within species) | F(11,44) = 1.20, R² = 0.165, P = 0.012 | F(11,42) = 1.16, R² = 0.168, P = 0.057 |
| episporic | Unweighted UniFrac | isolate (total identity; free permutation) | F(27,44) = 1.34, R² = 0.451, P = <0.001 | F(27,42) = 1.27, R² = 0.449, P = <0.001 |
| endosporic | Weighted UniFrac | traits | phylogeny (traits shuffled among isolates) | F(4,60) = 2.99, R² = 0.133, P = 0.007 | F(4,57) = 2.20, R² = 0.111, P = 0.040 |
| endosporic | Weighted UniFrac | phylogeny | traits (phylogeny shuffled among isolates) | F(3,60) = 7.21, R² = 0.240, P = <0.001 | F(3,57) = 4.88, R² = 0.185, P = <0.001 |
| endosporic | Weighted UniFrac | isolate | species (pools permuted within species) | F(11,41) = 1.69, R² = 0.160, P = <0.001 | F(10,39) = 1.54, R² = 0.157, P = 0.032 |
| endosporic | Weighted UniFrac | isolate (total identity; free permutation) | F(26,41) = 2.89, R² = 0.647, P = <0.001 | F(25,39) = 2.37, R² = 0.603, P = <0.001 |
| endosporic | Bray-Curtis | traits | phylogeny (traits shuffled among isolates) | F(4,60) = 1.47, R² = 0.084, P = 0.277 | F(4,57) = 1.48, R² = 0.088, P = 0.097 |
| endosporic | Bray-Curtis | phylogeny | traits (phylogeny shuffled among isolates) | F(3,60) = 1.41, R² = 0.060, P = 0.408 | F(3,57) = 1.42, R² = 0.064, P = 0.174 |
| endosporic | Bray-Curtis | isolate | species (pools permuted within species) | F(11,41) = 1.63, R² = 0.212, P = <0.001 | F(10,39) = 1.33, R² = 0.173, P = 0.010 |
| endosporic | Bray-Curtis | isolate (total identity; free permutation) | F(26,41) = 1.67, R² = 0.515, P = <0.001 | F(25,39) = 1.50, R² = 0.490, P = <0.001 |
| endosporic | Jaccard | traits | phylogeny (traits shuffled among isolates) | F(4,60) = 1.46, R² = 0.083, P = 0.020 | F(4,57) = 1.57, R² = 0.093, P = 0.006 |
| endosporic | Jaccard | phylogeny | traits (phylogeny shuffled among isolates) | F(3,60) = 1.50, R² = 0.064, P = 0.029 | F(3,57) = 1.59, R² = 0.070, P = 0.012 |
| endosporic | Jaccard | isolate | species (pools permuted within species) | F(11,41) = 1.24, R² = 0.176, P = 0.001 | F(10,39) = 1.18, R² = 0.159, P = 0.018 |
| endosporic | Jaccard | isolate (total identity; free permutation) | F(26,41) = 1.41, R² = 0.473, P = <0.001 | F(25,39) = 1.42, R² = 0.476, P = <0.001 |
| endosporic | Unweighted UniFrac | traits | phylogeny (traits shuffled among isolates) | F(4,60) = 1.74, R² = 0.093, P = 0.011 | F(4,57) = 1.86, R² = 0.102, P = 0.004 |
| endosporic | Unweighted UniFrac | phylogeny | traits (phylogeny shuffled among isolates) | F(3,60) = 2.80, R² = 0.113, P = <0.001 | F(3,57) = 3.06, R² = 0.126, P = <0.001 |
| endosporic | Unweighted UniFrac | isolate | species (pools permuted within species) | F(11,41) = 1.24, R² = 0.165, P = 0.044 | F(10,39) = 1.15, R² = 0.143, P = 0.187 |
| endosporic | Unweighted UniFrac | isolate (total identity; free permutation) | F(26,41) = 1.60, R² = 0.504, P = <0.001 | F(25,39) = 1.66, R² = 0.515, P = <0.001 |

## Trait tests (each trait given the other traits and AMF phylogeny; traits shuffled among isolates)

| set | distance | result | strata | paired | any |
|---|---|---|---|---|---|
| episporic | Weighted UniFrac | heavy ornamentation (>= 2 um) vs rest | unrestricted | F(1,64) = 1.33, R² = 0.018, P = 0.443 | F(1,62) = 1.56, R² = 0.021, P = 0.227 |
| episporic | Weighted UniFrac | heavy ornamentation (>= 2 um) vs rest | within family | F(1,60) = 1.77, R² = 0.023, P = 0.141 | F(1,58) = 1.71, R² = 0.023, P = 0.158 |
| episporic | Weighted UniFrac | wall investment (with heavy ornamentation) | unrestricted | F(1,64) = 1.13, R² = 0.015, P = 0.670 | F(1,62) = 1.72, R² = 0.024, P = 0.142 |
| episporic | Weighted UniFrac | wall investment (with heavy ornamentation) | within family | F(1,60) = 1.13, R² = 0.015, P = 0.628 | F(1,58) = 1.79, R² = 0.024, P = 0.120 |
| episporic | Weighted UniFrac | spore volume (with heavy ornamentation) | unrestricted | F(1,64) = 1.38, R² = 0.019, P = 0.392 | F(1,62) = 1.14, R² = 0.016, P = 0.575 |
| episporic | Weighted UniFrac | spore volume (with heavy ornamentation) | within family | F(1,60) = 1.46, R² = 0.019, P = 0.260 | F(1,58) = 1.33, R² = 0.018, P = 0.358 |
| episporic | Weighted UniFrac | spore shape (with heavy ornamentation) | unrestricted | F(1,64) = 1.42, R² = 0.019, P = 0.355 | F(1,62) = 1.38, R² = 0.019, P = 0.352 |
| episporic | Weighted UniFrac | spore shape (with heavy ornamentation) | within family | F(1,60) = 1.34, R² = 0.017, P = 0.392 | F(1,58) = 1.47, R² = 0.019, P = 0.252 |
| episporic | Weighted UniFrac | three-class: low (<= 1 um) vs smooth | unrestricted | F(1,63) = 1.51, R² = 0.020, P = 0.290 | F(1,61) = 1.47, R² = 0.020, P = 0.298 |
| episporic | Weighted UniFrac | three-class: low (<= 1 um) vs smooth | within family | F(1,59) = 0.84, R² = 0.011, P = 0.880 | F(1,57) = 1.01, R² = 0.013, P = 0.636 |
| episporic | Bray-Curtis | heavy ornamentation (>= 2 um) vs rest | unrestricted | F(1,64) = 1.44, R² = 0.020, P = 0.204 | F(1,62) = 1.48, R² = 0.021, P = 0.218 |
| episporic | Bray-Curtis | heavy ornamentation (>= 2 um) vs rest | within family | F(1,60) = 1.51, R² = 0.020, P = 0.148 | F(1,58) = 1.57, R² = 0.021, P = 0.145 |
| episporic | Bray-Curtis | wall investment (with heavy ornamentation) | unrestricted | F(1,64) = 1.21, R² = 0.017, P = 0.503 | F(1,62) = 1.24, R² = 0.017, P = 0.462 |
| episporic | Bray-Curtis | wall investment (with heavy ornamentation) | within family | F(1,60) = 1.28, R² = 0.017, P = 0.452 | F(1,58) = 1.34, R² = 0.018, P = 0.402 |
| episporic | Bray-Curtis | spore volume (with heavy ornamentation) | unrestricted | F(1,64) = 1.20, R² = 0.016, P = 0.562 | F(1,62) = 1.26, R² = 0.018, P = 0.459 |
| episporic | Bray-Curtis | spore volume (with heavy ornamentation) | within family | F(1,60) = 1.18, R² = 0.016, P = 0.599 | F(1,58) = 1.23, R² = 0.017, P = 0.545 |
| episporic | Bray-Curtis | spore shape (with heavy ornamentation) | unrestricted | F(1,64) = 1.23, R² = 0.017, P = 0.470 | F(1,62) = 1.28, R² = 0.018, P = 0.423 |
| episporic | Bray-Curtis | spore shape (with heavy ornamentation) | within family | F(1,60) = 1.21, R² = 0.016, P = 0.536 | F(1,58) = 1.22, R² = 0.017, P = 0.530 |
| episporic | Bray-Curtis | three-class: low (<= 1 um) vs smooth | unrestricted | F(1,63) = 1.71, R² = 0.023, P = 0.072 | F(1,61) = 1.68, R² = 0.023, P = 0.127 |
| episporic | Bray-Curtis | three-class: low (<= 1 um) vs smooth | within family | F(1,59) = 1.32, R² = 0.018, P = 0.393 | F(1,57) = 1.28, R² = 0.017, P = 0.472 |
| episporic | Jaccard | heavy ornamentation (>= 2 um) vs rest | unrestricted | F(1,64) = 1.29, R² = 0.018, P = 0.096 | F(1,62) = 1.26, R² = 0.018, P = 0.147 |
| episporic | Jaccard | heavy ornamentation (>= 2 um) vs rest | within family | F(1,60) = 1.37, R² = 0.019, P = 0.068 | F(1,58) = 1.28, R² = 0.018, P = 0.183 |
| episporic | Jaccard | wall investment (with heavy ornamentation) | unrestricted | F(1,64) = 1.16, R² = 0.016, P = 0.348 | F(1,62) = 1.12, R² = 0.016, P = 0.420 |
| episporic | Jaccard | wall investment (with heavy ornamentation) | within family | F(1,60) = 1.16, R² = 0.016, P = 0.300 | F(1,58) = 1.13, R² = 0.016, P = 0.373 |
| episporic | Unweighted UniFrac | heavy ornamentation (>= 2 um) vs rest | unrestricted | F(1,64) = 1.41, R² = 0.019, P = 0.202 | F(1,62) = 1.12, R² = 0.016, P = 0.508 |
| episporic | Unweighted UniFrac | heavy ornamentation (>= 2 um) vs rest | within family | F(1,60) = 1.94, R² = 0.026, P = 0.013 | F(1,58) = 1.22, R² = 0.017, P = 0.394 |
| episporic | Unweighted UniFrac | wall investment (with heavy ornamentation) | unrestricted | F(1,64) = 1.09, R² = 0.015, P = 0.643 | F(1,62) = 1.15, R² = 0.016, P = 0.452 |
| episporic | Unweighted UniFrac | wall investment (with heavy ornamentation) | within family | F(1,60) = 1.17, R² = 0.016, P = 0.435 | F(1,58) = 1.24, R² = 0.017, P = 0.255 |
| endosporic | Weighted UniFrac | heavy ornamentation (>= 2 um) vs rest | unrestricted | F(1,60) = 4.42, R² = 0.048, P = 0.013 | F(1,57) = 3.56, R² = 0.044, P = 0.019 |
| endosporic | Weighted UniFrac | heavy ornamentation (>= 2 um) vs rest | within family | F(1,56) = 3.26, R² = 0.034, P = 0.006 | F(1,53) = 2.91, R² = 0.035, P = 0.012 |
| endosporic | Weighted UniFrac | wall investment (with heavy ornamentation) | unrestricted | F(1,60) = 5.49, R² = 0.060, P = 0.005 | F(1,57) = 4.03, R² = 0.050, P = 0.010 |
| endosporic | Weighted UniFrac | wall investment (with heavy ornamentation) | within family | F(1,56) = 4.91, R² = 0.050, P = 0.020 | F(1,53) = 3.52, R² = 0.042, P = 0.036 |
| endosporic | Weighted UniFrac | spore volume (with heavy ornamentation) | unrestricted | F(1,60) = 7.78, R² = 0.085, P = <0.001 | F(1,57) = 5.22, R² = 0.065, P = <0.001 |
| endosporic | Weighted UniFrac | spore volume (with heavy ornamentation) | within family | F(1,56) = 8.52, R² = 0.088, P = 0.001 | F(1,53) = 5.21, R² = 0.062, P = 0.007 |
| endosporic | Weighted UniFrac | spore shape (with heavy ornamentation) | unrestricted | F(1,60) = 4.95, R² = 0.054, P = 0.006 | F(1,57) = 3.81, R² = 0.047, P = 0.011 |
| endosporic | Weighted UniFrac | spore shape (with heavy ornamentation) | within family | F(1,56) = 5.80, R² = 0.060, P = 0.008 | F(1,53) = 3.65, R² = 0.044, P = 0.022 |
| endosporic | Weighted UniFrac | three-class: low (<= 1 um) vs smooth | unrestricted | F(1,59) = 2.33, R² = 0.025, P = 0.160 | F(1,56) = 2.45, R² = 0.030, P = 0.093 |
| endosporic | Weighted UniFrac | three-class: low (<= 1 um) vs smooth | within family | F(1,55) = 1.06, R² = 0.011, P = 0.755 | F(1,52) = 1.38, R² = 0.016, P = 0.452 |
| endosporic | Bray-Curtis | heavy ornamentation (>= 2 um) vs rest | unrestricted | F(1,60) = 1.45, R² = 0.021, P = 0.357 | F(1,57) = 1.33, R² = 0.020, P = 0.403 |
| endosporic | Bray-Curtis | heavy ornamentation (>= 2 um) vs rest | within family | F(1,56) = 1.38, R² = 0.019, P = 0.422 | F(1,53) = 1.24, R² = 0.018, P = 0.612 |
| endosporic | Bray-Curtis | wall investment (with heavy ornamentation) | unrestricted | F(1,60) = 1.81, R² = 0.026, P = 0.058 | F(1,57) = 1.73, R² = 0.026, P = 0.055 |
| endosporic | Bray-Curtis | wall investment (with heavy ornamentation) | within family | F(1,56) = 1.66, R² = 0.023, P = 0.276 | F(1,53) = 1.60, R² = 0.023, P = 0.149 |
| endosporic | Bray-Curtis | spore volume (with heavy ornamentation) | unrestricted | F(1,60) = 1.87, R² = 0.027, P = 0.019 | F(1,57) = 1.70, R² = 0.025, P = 0.043 |
| endosporic | Bray-Curtis | spore volume (with heavy ornamentation) | within family | F(1,56) = 1.80, R² = 0.025, P = 0.207 | F(1,53) = 1.65, R² = 0.024, P = 0.159 |
| endosporic | Bray-Curtis | spore shape (with heavy ornamentation) | unrestricted | F(1,60) = 1.31, R² = 0.019, P = 0.594 | F(1,57) = 1.28, R² = 0.019, P = 0.489 |
| endosporic | Bray-Curtis | spore shape (with heavy ornamentation) | within family | F(1,56) = 1.28, R² = 0.018, P = 0.709 | F(1,53) = 1.26, R² = 0.018, P = 0.524 |
| endosporic | Bray-Curtis | three-class: low (<= 1 um) vs smooth | unrestricted | F(1,59) = 1.32, R² = 0.019, P = 0.603 | F(1,56) = 1.34, R² = 0.020, P = 0.416 |
| endosporic | Bray-Curtis | three-class: low (<= 1 um) vs smooth | within family | F(1,55) = 1.56, R² = 0.022, P = 0.528 | F(1,52) = 1.57, R² = 0.023, P = 0.232 |

## Compartment contrasts, episporic − endosporic (label-swap null, 999 relabelings)

| distance | result | paired | any |
|---|---|---|---|
| Weighted UniFrac | identity_total | -0.248 [-0.381, -0.092], P = 0.972 | -0.188 [-0.355, -0.004], P = 0.968 |
| Weighted UniFrac | isolate_within_species | -0.013 [-0.096, +0.049], P = 0.700 | +0.002 [-0.089, +0.073], P = 0.732 |
| Weighted UniFrac | species_beyond_phylogeny_traits | -0.017 [-0.156, +0.017], P = 0.128 | -0.042 [-0.194, +0.015], P = 0.242 |
| Weighted UniFrac | phylogeny_unique | -0.213 [-0.188, -0.067], P = 0.008 | -0.141 [-0.121, -0.009], P = 0.008 |
| Weighted UniFrac | traits_unique | -0.069 [-0.066, +0.014], P = 0.030 | -0.044 [-0.041, +0.038], P = 0.030 |
| Weighted UniFrac | heavy_ornamentation_unique | -0.036 [-0.049, +0.017], P = 0.248 | -0.027 [-0.046, +0.037], P = 0.408 |
| Weighted UniFrac | wall_investment_unique | -0.052 [-0.054, +0.002], P = 0.064 | -0.030 [-0.041, +0.017], P = 0.224 |
| Bray-Curtis | identity_total | -0.063 [-0.233, -0.071], P = 0.028 | -0.003 [-0.211, -0.025], P = 0.016 |
| Bray-Curtis | isolate_within_species | -0.035 [-0.114, -0.034], P = 0.056 | +0.026 [-0.083, +0.014], P = 0.018 |
| Bray-Curtis | species_beyond_phylogeny_traits | -0.017 [-0.078, -0.019], P = 0.048 | -0.021 [-0.091, -0.019], P = 0.062 |
| Bray-Curtis | phylogeny_unique | -0.008 [-0.023, +0.003], P = 0.600 | -0.007 [-0.021, +0.008], P = 0.794 |
| Bray-Curtis | traits_unique | -0.006 [-0.039, -0.005], P = 0.062 | -0.003 [-0.043, -0.004], P = 0.040 |
| Bray-Curtis | heavy_ornamentation_unique | -0.000 [-0.011, +0.008], P = 0.234 | +0.002 [-0.014, +0.004], P = 0.098 |
| Bray-Curtis | wall_investment_unique | -0.009 [-0.017, -0.000], P = 0.996 | -0.008 [-0.020, -0.001], P = 0.566 |
| Jaccard | identity_total | -0.066 [-0.157, -0.061], P = 0.074 | -0.075 [-0.180, -0.066], P = 0.090 |
| Jaccard | isolate_within_species | -0.011 [-0.055, -0.003], P = 0.158 | +0.002 [-0.051, +0.010], P = 0.118 |
| Jaccard | species_beyond_phylogeny_traits | -0.025 [-0.065, -0.027], P = 0.036 | -0.035 [-0.081, -0.028], P = 0.132 |
| Jaccard | phylogeny_unique | -0.017 [-0.026, -0.008], P = 0.912 | -0.023 [-0.034, -0.012], P = 0.940 |
| Jaccard | traits_unique | -0.016 [-0.034, -0.011], P = 0.222 | -0.025 [-0.048, -0.017], P = 0.312 |
| Jaccard | heavy_ornamentation_unique | -0.003 [-0.008, +0.002], P = 0.510 | -0.004 [-0.011, +0.002], P = 0.428 |
| Jaccard | wall_investment_unique | -0.012 [-0.014, -0.003], P = 0.398 | -0.016 [-0.021, -0.005], P = 0.602 |
| Unweighted UniFrac | identity_total | -0.075 [-0.159, -0.011], P = 0.812 | -0.109 [-0.185, -0.014], P = 0.848 |
| Unweighted UniFrac | isolate_within_species | -0.006 [-0.045, +0.046], P = 0.764 | +0.007 [-0.047, +0.043], P = 0.696 |
| Unweighted UniFrac | species_beyond_phylogeny_traits | -0.001 [-0.074, +0.001], P = 0.066 | -0.026 [-0.092, +0.003], P = 0.442 |
| Unweighted UniFrac | phylogeny_unique | -0.074 [-0.067, -0.023], P = 0.012 | -0.081 [-0.076, -0.022], P = 0.022 |
| Unweighted UniFrac | traits_unique | -0.015 [-0.046, +0.017], P = 0.968 | -0.031 [-0.043, +0.017], P = 0.234 |
| Unweighted UniFrac | heavy_ornamentation_unique | -0.004 [-0.019, +0.014], P = 0.982 | -0.010 [-0.017, +0.010], P = 0.390 |
| Unweighted UniFrac | wall_investment_unique | -0.008 [-0.010, +0.005], P = 0.148 | -0.015 [-0.018, +0.003], P = 0.124 |

## Drop-one sensitivity (largest P after dropping any one ornamented isolate; drops with P > 0.05)

| set | distance | result | strata | paired | any |
|---|---|---|---|---|---|
| episporic | Weighted UniFrac | heavy ornamentation (>= 2 um) vs rest | within family | 0.203 (8) | 0.316 (8) |
| episporic | Weighted UniFrac | heavy ornamentation (>= 2 um) vs rest | unrestricted | 0.559 (8) | 0.439 (8) |
| episporic | Weighted UniFrac | wall investment (with heavy ornamentation) | within family | 0.736 (8) | 0.325 (7) |
| episporic | Weighted UniFrac | wall investment (with heavy ornamentation) | unrestricted | 0.784 (8) | 0.436 (7) |
| episporic | Bray-Curtis | heavy ornamentation (>= 2 um) vs rest | within family | 0.196 (8) | 0.331 (7) |
| episporic | Bray-Curtis | heavy ornamentation (>= 2 um) vs rest | unrestricted | 0.270 (8) | 0.423 (8) |
| episporic | Bray-Curtis | wall investment (with heavy ornamentation) | within family | 0.507 (8) | 0.476 (8) |
| episporic | Bray-Curtis | wall investment (with heavy ornamentation) | unrestricted | 0.564 (8) | 0.540 (8) |

## Sterilization efficacy (heavily ornamented vs other isolates)

| distance | result | paired | any |
|---|---|---|---|
| Weighted UniFrac | sterilization_effect | 0.112 vs 0.047, P = 0.355 (within family 0.281) | 0.112 vs 0.047, P = 0.355 (within family 0.281) |
| Bray-Curtis | sterilization_effect | 0.082 vs 0.043, P = 0.663 (within family 0.631) | 0.082 vs 0.043, P = 0.663 (within family 0.631) |
| none | episporic_read_share | 0.253 vs 0.272, P = 0.901 (within family 0.907) | 0.138 vs 0.190, P = 0.699 (within family 0.566) |

