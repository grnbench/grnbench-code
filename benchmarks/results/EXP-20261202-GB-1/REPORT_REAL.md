# Engine mass test on real datasets - 40 planned datasets

- completed without a top-level error: 40
- with a requested-model reference score: 40
- completed without a requested-model score: 0
- refused as expected (not raw counts): 0
- permanent errors: 0
- missing or retryable: 0
- doublet calling fell back to the heuristic (scrublet failed) in 0/40 datasets (baseline or auto arm)

## Detection vs curated metadata

| check | n | correct |
|---|---|---|
| organism | 40 | 100% |
| technology | 40 | 95% |

## Reference recovery (CollecTRI evaluation half, AUPRC ratio; 1 = random)

| model | n | auto > baseline | auto = baseline | mean auto | mean baseline | mean rules |
|---|---|---|---|---|---|---|
| pearson_signed | 40 | 35% | 55% | 1.37 | 1.35 | 1.31 |
| spearman_signed | 40 | 32% | 55% | 1.39 | 1.38 | 1.33 |
| clr | 40 | 35% | 40% | 1.32 | 1.32 | 1.32 |

## Models (CollecTRI evaluation half; unit = dataset)

### AUPRC ratio (1 = random)

| model | n | mean auto | median auto | mean baseline | auto > baseline | s per dataset (auto) |
|---|---|---|---|---|---|---|
| regdiffusion_motif | 40 | 1.624 | 1.595 | 1.619 | 11/40 | 3 |
| pearson_motif | 40 | 1.546 | 1.533 | 1.541 | 10/40 | 3 |
| mutual_info | 40 | 1.477 | 1.446 | 1.473 | 11/40 | 6 |
| pearson_cistarget | 40 | 1.444 | 1.410 | 1.434 | 11/40 | 59 |
| regdiffusion | 40 | 1.423 | 1.393 | 1.411 | 12/40 | 584 |
| community | 40 | 1.397 | 1.395 | 1.393 | 10/40 | 55 |
| motif_prior | 40 | 1.384 | 1.352 | 1.391 | 5/40 | 3 |
| spearman_signed | 40 | 1.383 | 1.360 | 1.377 | 12/40 | 2 |
| propr_rho | 40 | 1.382 | 1.372 | 1.377 | 10/40 | 2 |
| pcnet | 40 | 1.366 | 1.288 | 1.347 | 11/40 | 31 |
| pearson_signed | 40 | 1.366 | 1.333 | 1.355 | 11/40 | 2 |
| bicor | 40 | 1.361 | 1.334 | 1.350 | 11/40 | 2 |
| wgcna_tom | 40 | 1.354 | 1.328 | 1.336 | 9/40 | 2 |
| clr | 40 | 1.324 | 1.327 | 1.323 | 9/40 | 30 |
| mrnet | 40 | 1.276 | 1.235 | 1.273 | 13/40 | 5 |
| grnboost2_motif | 40 | 1.256 | 1.260 | 1.255 | 9/40 | 3 |
| grnboost2_cistarget | 40 | 1.218 | 1.204 | 1.219 | 8/40 | 54 |
| genie3 | 40 | 1.165 | 1.169 | 1.160 | 8/40 | 2529 |
| ppcor | 40 | 1.163 | 1.136 | 1.149 | 8/40 | 5 |
| random_forest | 40 | 1.160 | 1.165 | 1.158 | 11/40 | 647 |
| gradient_boosting | 40 | 1.160 | 1.146 | 1.158 | 8/40 | 727 |
| extra_trees | 40 | 1.155 | 1.134 | 1.150 | 12/40 | 498 |
| lasso | 40 | 1.137 | 1.129 | 1.140 | 4/40 | 19 |
| grnboost2 | 40 | 1.120 | 1.116 | 1.120 | 9/40 | 41 |
| tigress | 40 | 1.094 | 1.076 | 1.096 | 6/40 | 64 |
| bbsr | 40 | 1.064 | 1.066 | 1.062 | 10/40 | 30 |
| aracne_dpi | 40 | 1.045 | 1.033 | 1.042 | 13/40 | 6 |
| aracne3 | 39 | 1.028 | 1.020 | 1.027 | 8/39 | 45 |

#### Declared comparisons, AUPRC ratio, auto pipeline (paired t, Holm over 14 directed hypotheses; intervals per pair, not adjusted for multiplicity)

| A | B | n | mean A-B | 95% interval, per pair, not adjusted for multiplicity | p(A>B) Holm | p(B>A) Holm | supported |
|---|---|---|---|---|---|---|---|
| pearson_motif | pearson_signed | 40 | +0.180 | [+0.149, +0.210] | 8.49e-14 | 1 | pearson_motif |
| grnboost2_motif | grnboost2 | 40 | +0.135 | [+0.119, +0.152] | 8.01e-19 | 1 | grnboost2_motif |
| regdiffusion_motif | regdiffusion | 40 | +0.201 | [+0.164, +0.239] | 1.71e-12 | 1 | regdiffusion_motif |
| grnboost2_cistarget | grnboost2 | 40 | +0.098 | [+0.087, +0.109] | 1.64e-19 | 1 | grnboost2_cistarget |
| pearson_motif | motif_prior | 40 | +0.162 | [+0.101, +0.223] | 1.56e-05 | 1 | pearson_motif |
| grnboost2 | pearson_signed | 40 | -0.246 | [-0.314, -0.177] | 1 | 4.66e-08 | pearson_signed |
| regdiffusion | pearson_signed | 40 | +0.057 | [-0.001, +0.115] | 0.217 | 1 | unresolved |

#### Declared comparisons, AUPRC ratio, baseline pipeline (paired t, Holm over 14 directed hypotheses; intervals per pair, not adjusted for multiplicity)

| A | B | n | mean A-B | 95% interval, per pair, not adjusted for multiplicity | p(A>B) Holm | p(B>A) Holm | supported |
|---|---|---|---|---|---|---|---|
| pearson_motif | pearson_signed | 40 | +0.187 | [+0.158, +0.216] | 5.01e-15 | 1 | pearson_motif |
| grnboost2_motif | grnboost2 | 40 | +0.136 | [+0.121, +0.151] | 1.01e-19 | 1 | grnboost2_motif |
| regdiffusion_motif | regdiffusion | 40 | +0.209 | [+0.173, +0.245] | 1.59e-13 | 1 | regdiffusion_motif |
| grnboost2_cistarget | grnboost2 | 40 | +0.100 | [+0.089, +0.111] | 5.12e-20 | 1 | grnboost2_cistarget |
| pearson_motif | motif_prior | 40 | +0.151 | [+0.092, +0.210] | 3.23e-05 | 1 | pearson_motif |
| grnboost2 | pearson_signed | 40 | -0.235 | [-0.299, -0.172] | 1 | 2.28e-08 | pearson_signed |
| regdiffusion | pearson_signed | 40 | +0.056 | [+0.006, +0.106] | 0.122 | 1 | unresolved |

### EPR (1 = random)

| model | n | mean auto | median auto | mean baseline | auto > baseline | s per dataset (auto) |
|---|---|---|---|---|---|---|
| regdiffusion | 40 | 2.775 | 2.728 | 2.687 | 14/40 | 584 |
| regdiffusion_motif | 40 | 2.748 | 2.520 | 2.731 | 8/40 | 3 |
| pearson_cistarget | 40 | 2.735 | 2.645 | 2.728 | 11/40 | 59 |
| pearson_motif | 40 | 2.350 | 2.196 | 2.378 | 6/40 | 3 |
| grnboost2_cistarget | 40 | 2.297 | 2.325 | 2.353 | 8/40 | 54 |
| propr_rho | 40 | 2.256 | 2.288 | 2.219 | 10/40 | 2 |
| mutual_info | 40 | 2.242 | 2.183 | 2.216 | 13/40 | 6 |
| community | 40 | 2.224 | 2.323 | 2.227 | 6/40 | 55 |
| pearson_signed | 40 | 2.205 | 2.172 | 2.161 | 10/40 | 2 |
| spearman_signed | 40 | 2.173 | 2.024 | 2.145 | 12/40 | 2 |
| bicor | 40 | 2.165 | 2.167 | 2.135 | 13/40 | 2 |
| pcnet | 40 | 2.152 | 1.844 | 2.084 | 12/40 | 31 |
| mrnet | 40 | 2.048 | 1.922 | 2.024 | 8/40 | 5 |
| wgcna_tom | 40 | 2.041 | 1.732 | 1.970 | 10/40 | 2 |
| clr | 40 | 2.026 | 1.985 | 2.003 | 9/40 | 30 |
| grnboost2_motif | 40 | 1.897 | 1.828 | 1.921 | 8/40 | 3 |
| bbsr | 40 | 1.788 | 1.832 | 1.801 | 9/40 | 30 |
| motif_prior | 40 | 1.609 | 1.571 | 1.608 | 9/40 | 3 |
| lasso | 40 | 1.595 | 1.585 | 1.579 | 8/40 | 19 |
| ppcor | 40 | 1.587 | 1.509 | 1.523 | 7/40 | 5 |
| tigress | 40 | 1.532 | 1.499 | 1.523 | 11/40 | 64 |
| aracne_dpi | 40 | 1.446 | 1.376 | 1.428 | 10/40 | 6 |
| grnboost2 | 40 | 1.328 | 1.304 | 1.352 | 9/40 | 41 |
| gradient_boosting | 40 | 1.237 | 1.243 | 1.242 | 6/40 | 727 |
| aracne3 | 39 | 1.205 | 1.145 | 1.216 | 9/39 | 45 |
| genie3 | 40 | 1.170 | 1.195 | 1.155 | 11/40 | 2529 |
| random_forest | 40 | 1.145 | 1.157 | 1.133 | 10/40 | 647 |
| extra_trees | 40 | 1.059 | 1.066 | 1.028 | 12/40 | 498 |

#### Declared comparisons, EPR, auto pipeline (paired t, Holm over 14 directed hypotheses; intervals per pair, not adjusted for multiplicity)

| A | B | n | mean A-B | 95% interval, per pair, not adjusted for multiplicity | p(A>B) Holm | p(B>A) Holm | supported |
|---|---|---|---|---|---|---|---|
| pearson_motif | pearson_signed | 40 | +0.145 | [+0.016, +0.273] | 0.129 | 1 | unresolved |
| grnboost2_motif | grnboost2 | 40 | +0.569 | [+0.496, +0.642] | 9.15e-18 | 1 | grnboost2_motif |
| regdiffusion_motif | regdiffusion | 40 | -0.028 | [-0.177, +0.122] | 1 | 1 | unresolved |
| grnboost2_cistarget | grnboost2 | 40 | +0.968 | [+0.853, +1.084] | 1.07e-18 | 1 | grnboost2_cistarget |
| pearson_motif | motif_prior | 40 | +0.741 | [+0.520, +0.963] | 2.53e-07 | 1 | pearson_motif |
| grnboost2 | pearson_signed | 40 | -0.877 | [-1.123, -0.632] | 1 | 6.36e-08 | pearson_signed |
| regdiffusion | pearson_signed | 40 | +0.570 | [+0.353, +0.787] | 2.3e-05 | 1 | regdiffusion |

#### Declared comparisons, EPR, baseline pipeline (paired t, Holm over 14 directed hypotheses; intervals per pair, not adjusted for multiplicity)

| A | B | n | mean A-B | 95% interval, per pair, not adjusted for multiplicity | p(A>B) Holm | p(B>A) Holm | supported |
|---|---|---|---|---|---|---|---|
| pearson_motif | pearson_signed | 40 | +0.217 | [+0.105, +0.329] | 0.00156 | 1 | pearson_motif |
| grnboost2_motif | grnboost2 | 40 | +0.570 | [+0.495, +0.645] | 2.56e-17 | 1 | grnboost2_motif |
| regdiffusion_motif | regdiffusion | 40 | +0.044 | [-0.100, +0.188] | 1 | 1 | unresolved |
| grnboost2_cistarget | grnboost2 | 40 | +1.002 | [+0.874, +1.129] | 8.89e-18 | 1 | grnboost2_cistarget |
| pearson_motif | motif_prior | 40 | +0.771 | [+0.554, +0.988] | 6.63e-08 | 1 | pearson_motif |
| grnboost2 | pearson_signed | 40 | -0.810 | [-1.035, -0.585] | 1 | 5.14e-08 | pearson_signed |
| regdiffusion | pearson_signed | 40 | +0.525 | [+0.341, +0.709] | 5.39e-06 | 1 | regdiffusion |

### Per dataset, AUPRC ratio (auto pipeline)

| dataset | spearman_signed | pearson_signed | mutual_info | clr | aracne3 | ppcor | lasso | random_forest | genie3 | grnboost2 | regdiffusion | motif_prior | pearson_motif | grnboost2_motif | regdiffusion_motif | pearson_cistarget | grnboost2_cistarget | bicor | wgcna_tom | propr_rho | aracne_dpi | mrnet | tigress | bbsr | pcnet | extra_trees | gradient_boosting | community |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 10x-3-v2__homo-sapiens__breast__44941fdb | 1.96 | 1.79 | 2.14 | 1.59 | 1.04 | 1.13 | 1.18 | 1.22 | 1.22 | 1.15 | 1.80 | 1.45 | 1.91 | 1.30 | 1.95 | 1.91 | 1.29 | 1.78 | 1.75 | 1.75 | 1.16 | 1.72 | 1.13 | 1.13 | 1.64 | 1.21 | 1.21 | 1.80 |
| 10x-3-v2__homo-sapiens__cortex-of-kidney__2fc9c59f | 1.52 | 1.38 | 1.52 | 1.33 | 1.01 | 1.14 | 1.12 | 1.12 | 1.12 | 1.09 | 1.41 | 1.46 | 1.56 | 1.21 | 1.63 | 1.52 | 1.19 | 1.38 | 1.33 | 1.42 | 1.01 | 1.27 | 1.04 | 1.02 | 1.35 | 1.11 | 1.16 | 1.48 |
| 10x-3-v2__homo-sapiens__duodenum__ee195b7d | 1.44 | 1.28 | 1.48 | 1.46 | 1.04 | 1.13 | 1.19 | 1.29 | 1.31 | 1.21 | 1.43 | 1.24 | 1.40 | 1.28 | 1.52 | 1.38 | 1.29 | 1.27 | 1.16 | 1.25 | 1.03 | 1.34 | 1.16 | 1.09 | 1.12 | 1.29 | 1.26 | 1.45 |
| 10x-3-v2__homo-sapiens__entorhinal-cortex__06b91002 | 1.47 | 1.28 | 1.37 | 1.26 | 1.00 | 1.22 | 1.12 | 1.08 | 1.08 | 1.05 | 1.55 | 1.51 | 1.57 | 1.19 | 1.81 | 1.41 | 1.11 | 1.28 | 1.27 | 1.32 | 1.01 | 1.20 | 1.06 | 1.05 | 2.05 | 1.07 | 1.06 | 1.47 |
| 10x-3-v2__homo-sapiens__entorhinal-cortex__f9ad5649 | 1.16 | 1.15 | 1.10 | 1.07 | 1.00 | 1.00 | 1.13 | 1.11 | 1.11 | 1.09 | 1.09 | 1.41 | 1.38 | 1.23 | 1.42 | 1.19 | 1.14 | 1.15 | 1.05 | 1.16 | 1.00 | 1.02 | 1.06 | 1.02 | 0.88 | 1.10 | 1.10 | 1.15 |
| 10x-3-v2__homo-sapiens__kidney__4c6f9f26 | 1.16 | 1.20 | 1.30 | 1.30 | 1.02 | 1.13 | 1.16 | 1.25 | 1.25 | 1.20 | 1.38 | 1.23 | 1.34 | 1.31 | 1.51 | 1.35 | 1.32 | 1.21 | 1.11 | 1.22 | 1.04 | 1.17 | 1.14 | 1.07 | 1.06 | 1.24 | 1.23 | 1.33 |
| 10x-3-v2__homo-sapiens__peripheral-zone-of-prostate__df287f8d | 1.15 | 1.16 | 1.49 | 1.37 | 1.01 | 1.04 | 1.10 | 1.16 | 1.17 | 1.08 | 1.19 | 1.26 | 1.31 | 1.18 | 1.33 | 1.25 | 1.17 | 1.16 | 1.17 | 1.15 | 1.01 | 1.29 | 1.05 | 1.03 | 1.20 | 1.12 | 1.14 | 1.24 |
| 10x-3-v2__homo-sapiens__peripheral-zone-of-prostate__ea426edb | 1.32 | 1.32 | 1.70 | 1.40 | 1.03 | 1.09 | 1.13 | 1.17 | 1.17 | 1.12 | 1.32 | 1.27 | 1.44 | 1.21 | 1.46 | 1.38 | 1.19 | 1.31 | 1.34 | 1.33 | 1.04 | 1.37 | 1.03 | 1.02 | 1.35 | 1.14 | 1.15 | 1.37 |
| 10x-3-v2__homo-sapiens__superior-frontal-gyrus__1492eb6b | 1.37 | 1.32 | 1.08 | 1.17 | 1.00 | 1.20 | 1.13 | 1.03 | 1.03 | 1.05 | 1.16 | 1.69 | 1.66 | 1.22 | 1.62 | 1.54 | 1.18 | 1.32 | 1.27 | 1.42 | 1.01 | 1.04 | 1.08 | 1.08 | 1.12 | 1.03 | 1.06 | 1.31 |
| 10x-3-v2__homo-sapiens__superior-frontal-gyrus__b94e3bdf | 1.74 | 1.43 | 1.45 | 1.21 | 1.00 | 1.00 | 1.17 | 1.03 | 1.03 | 1.05 | 1.58 | 1.50 | 1.67 | 1.18 | 1.87 | 1.44 | 1.15 | 1.43 | 1.53 | 1.48 | 1.01 | 1.23 | 1.07 | 1.05 | 2.09 | 1.02 | 1.08 | 1.61 |
| 10x-3-v2__mus-musculus__spinal-cord__8ef59750 | 1.26 | 1.27 | 1.27 | 1.11 | - | 1.27 | 1.24 | 1.12 | 1.12 | 1.08 | 1.15 | 1.36 | 1.44 | 1.17 | 1.41 | 1.31 | 1.11 | 1.27 | 1.33 | 1.27 | 1.00 | 1.18 | 1.07 | 1.01 | 1.56 | 1.11 | 1.11 | 1.27 |
| 10x-3-v3__homo-sapiens__chest-wall__743473de | 1.46 | 1.38 | 1.32 | 1.23 | 1.01 | 1.11 | 1.05 | 1.19 | 1.20 | 1.18 | 1.40 | 1.35 | 1.55 | 1.35 | 1.57 | 1.47 | 1.28 | 1.39 | 1.51 | 1.42 | 1.02 | 1.17 | 1.12 | 1.05 | 1.42 | 1.20 | 1.17 | 1.40 |
| 10x-3-v3__homo-sapiens__colon__4269074c | 1.38 | 1.35 | 1.68 | 1.40 | 1.01 | 1.12 | 1.11 | 1.22 | 1.23 | 1.17 | 1.38 | 1.31 | 1.48 | 1.29 | 1.51 | 1.46 | 1.28 | 1.35 | 1.41 | 1.41 | 1.04 | 1.45 | 1.11 | 1.07 | 1.29 | 1.18 | 1.21 | 1.42 |
| 10x-3-v3__homo-sapiens__liver__ef0d813e | 1.43 | 1.85 | 1.34 | 1.39 | 1.00 | 1.19 | 1.12 | 1.21 | 1.23 | 1.15 | 1.68 | 1.36 | 1.86 | 1.24 | 1.77 | 1.82 | 1.24 | 1.73 | 1.94 | 1.77 | 1.04 | 1.23 | 1.12 | 1.14 | 1.90 | 1.23 | 1.19 | 1.59 |
| 10x-3-v3__homo-sapiens__primary-motor-cortex__9b686bb6 | 1.02 | 1.03 | 1.02 | 0.99 | 1.03 | 1.10 | 1.02 | 1.09 | 1.08 | 1.08 | 1.09 | 1.18 | 1.14 | 1.15 | 1.19 | 1.08 | 1.14 | 1.02 | 0.94 | 1.06 | 1.01 | 0.99 | 1.06 | 1.01 | 0.93 | 1.11 | 1.11 | 1.08 |
| 10x-3-v3__homo-sapiens__prostate-gland__20de8570 | 1.70 | 1.74 | 1.82 | 1.50 | 1.05 | 1.16 | 1.08 | 1.14 | 1.13 | 1.13 | 1.55 | 1.48 | 1.95 | 1.31 | 1.76 | 1.78 | 1.27 | 1.75 | 1.92 | 1.73 | 1.10 | 1.51 | 1.08 | 1.05 | 1.83 | 1.12 | 1.14 | 1.56 |
| 10x-3-v3__homo-sapiens__respiratory-airway__b25f3834 | 1.16 | 1.55 | 1.39 | 1.45 | 1.02 | 1.28 | 1.14 | 1.21 | 1.22 | 1.13 | 1.71 | 1.47 | 1.74 | 1.26 | 1.86 | 1.63 | 1.23 | 1.56 | 1.33 | 1.53 | 1.02 | 1.23 | 1.06 | 1.03 | 1.82 | 1.23 | 1.21 | 1.50 |
| 10x-3-v3__homo-sapiens__respiratory-airway__eec804b9 | 1.32 | 1.68 | 1.76 | 1.39 | 1.05 | 1.20 | 1.15 | 1.27 | 1.28 | 1.13 | 1.57 | 1.48 | 1.81 | 1.27 | 1.79 | 1.71 | 1.20 | 1.68 | 1.79 | 1.66 | 1.03 | 1.43 | 1.04 | 1.05 | 2.20 | 1.33 | 1.27 | 1.53 |
| 10x-3-v3__homo-sapiens__retina__d95ab381 | 1.06 | 1.06 | 1.17 | 1.15 | 1.00 | 1.14 | 1.07 | 1.03 | 1.03 | 1.07 | 1.17 | 1.77 | 1.52 | 1.28 | 1.70 | 1.13 | 1.17 | 1.06 | 0.89 | 1.11 | 1.00 | 1.14 | 1.07 | 1.00 | 0.85 | 1.04 | 1.05 | 1.14 |
| 10x-3-v3__homo-sapiens__telencephalon__6fc37633 | 1.41 | 1.35 | 1.28 | 1.11 | 1.01 | 1.10 | 1.10 | 1.08 | 1.08 | 1.10 | 1.15 | 1.48 | 1.53 | 1.25 | 1.45 | 1.36 | 1.18 | 1.35 | 1.48 | 1.38 | 1.01 | 1.14 | 1.06 | 1.10 | 1.41 | 1.08 | 1.11 | 1.32 |
| 10x-3-v3__mus-musculus__autopod-skin__1398f3a9 | 1.41 | 1.38 | 1.52 | 1.28 | 1.02 | 1.21 | 1.22 | 1.23 | 1.23 | 1.18 | 1.43 | 1.50 | 1.65 | 1.40 | 1.74 | 1.45 | 1.30 | 1.38 | 1.34 | 1.46 | 1.03 | 1.28 | 1.16 | 1.07 | 1.21 | 1.22 | 1.27 | 1.41 |
| 10x-3-v3__mus-musculus__autopod-skin__389b1fd4 | 1.36 | 1.35 | 1.68 | 1.34 | 1.03 | 1.08 | 1.16 | 1.14 | 1.14 | 1.12 | 1.50 | 1.35 | 1.53 | 1.29 | 1.67 | 1.43 | 1.25 | 1.35 | 1.34 | 1.37 | 1.04 | 1.29 | 1.11 | 1.07 | 1.22 | 1.13 | 1.16 | 1.37 |
| 10x-3-v3__mus-musculus__autopod-skin__5bc26721 | 1.88 | 1.82 | 2.31 | 1.50 | 1.04 | 1.29 | 1.31 | 1.18 | 1.18 | 1.17 | 1.73 | 1.64 | 2.14 | 1.47 | 2.13 | 1.95 | 1.38 | 1.82 | 2.00 | 1.97 | 1.10 | 1.68 | 1.18 | 1.14 | 1.64 | 1.16 | 1.23 | 1.71 |
| 10x-3-v3__mus-musculus__epididymal-fat-pad__e2529f66 | 1.31 | 1.15 | 1.50 | 1.39 | 1.02 | 1.08 | 1.16 | 1.05 | 1.05 | 1.07 | 1.23 | 1.38 | 1.36 | 1.17 | 1.45 | 1.23 | 1.15 | 1.15 | 1.07 | 1.20 | 1.02 | 1.26 | 1.07 | 1.02 | 1.10 | 1.04 | 1.10 | 1.31 |
| 10x-3-v3__mus-musculus__ovary__c32b7e3d | 1.81 | 1.76 | 1.95 | 1.39 | 1.08 | 1.26 | 1.27 | 1.28 | 1.29 | 1.22 | 1.57 | 1.28 | 1.79 | 1.35 | 1.65 | 1.80 | 1.35 | 1.75 | 1.87 | 1.83 | 1.11 | 1.50 | 1.14 | 1.16 | 1.73 | 1.31 | 1.31 | 1.77 |
| 10x-3-v3__mus-musculus__primary-motor-cortex__4ec57620 | 1.04 | 1.02 | 1.07 | 1.16 | 1.01 | 1.13 | 1.02 | 1.10 | 1.10 | 1.09 | 1.17 | 1.32 | 1.23 | 1.22 | 1.39 | 1.14 | 1.23 | 1.02 | 0.96 | 1.05 | 1.00 | 1.07 | 1.06 | 1.00 | 0.95 | 1.11 | 1.13 | 1.13 |
| 10x-5-v1__homo-sapiens__lung__62315937 | 1.38 | 1.26 | 1.44 | 1.27 | 1.00 | 1.12 | 1.11 | 1.15 | 1.15 | 1.10 | 1.26 | 1.50 | 1.54 | 1.27 | 1.57 | 1.38 | 1.21 | 1.26 | 1.30 | 1.29 | 1.03 | 1.23 | 1.06 | 1.04 | 1.34 | 1.12 | 1.14 | 1.31 |
| 10x-5-v1__homo-sapiens__lung__7b3368a5 | 1.66 | 1.42 | 2.02 | 1.65 | 1.03 | 1.20 | 1.15 | 1.15 | 1.15 | 1.13 | 1.56 | 1.63 | 1.80 | 1.37 | 1.97 | 1.59 | 1.28 | 1.42 | 1.33 | 1.53 | 1.05 | 1.60 | 1.08 | 1.07 | 1.28 | 1.12 | 1.16 | 1.71 |
| 10x-multiome__homo-sapiens__brain__00f15b43 | 1.19 | 1.22 | 1.07 | 1.09 | 1.00 | 1.08 | 1.06 | 1.09 | 1.10 | 1.05 | 1.24 | 1.30 | 1.37 | 1.17 | 1.42 | 1.25 | 1.13 | 1.23 | 1.16 | 1.19 | 1.01 | 1.08 | 1.08 | 1.04 | 1.09 | 1.14 | 1.06 | 1.13 |
| 10x-multiome__homo-sapiens__brain__5662e542 | 1.11 | 1.04 | 1.30 | 1.58 | 1.06 | 1.48 | 1.04 | 1.05 | 1.05 | 1.03 | 1.84 | 1.29 | 1.20 | 1.14 | 1.92 | 1.15 | 1.14 | 1.04 | 0.90 | 1.02 | 1.09 | 1.24 | 1.05 | 1.00 | 0.94 | 1.06 | 1.07 | 1.39 |
| 10x-multiome__homo-sapiens__brain__bdc7e498 | 1.28 | 1.20 | 1.33 | 1.26 | 1.00 | 1.28 | 1.05 | 1.09 | 1.10 | 1.07 | 1.37 | 1.32 | 1.37 | 1.18 | 1.55 | 1.30 | 1.15 | 1.24 | 1.13 | 1.15 | 1.02 | 1.21 | 1.07 | 1.06 | 1.16 | 1.08 | 1.14 | 1.28 |
| 10x-multiome__homo-sapiens__cranial-neural-crest__805832dc | 1.12 | 1.09 | 1.21 | 1.26 | 1.04 | 1.12 | 1.19 | 1.12 | 1.15 | 1.11 | 1.38 | 1.10 | 1.12 | 1.13 | 1.36 | 1.13 | 1.13 | 1.09 | 1.00 | 1.10 | 1.01 | 1.17 | 1.14 | 1.07 | 0.91 | 1.11 | 1.13 | 1.23 |
| cel-seq2__homo-sapiens__bronchial-mucosa__d2bc2703 | 1.57 | 1.37 | 1.65 | 1.52 | 1.06 | 1.18 | 1.23 | 1.32 | 1.34 | 1.22 | 1.76 | 1.48 | 1.64 | 1.37 | 2.02 | 1.47 | 1.33 | 1.37 | 1.24 | 1.41 | 1.11 | 1.39 | 1.18 | 1.16 | 1.18 | 1.29 | 1.32 | 1.49 |
| cel-seq2__homo-sapiens__pancreas__b07e5164 | 1.21 | 1.24 | 1.21 | 1.20 | 1.03 | 1.10 | 1.20 | 1.22 | 1.23 | 1.21 | 1.22 | 1.25 | 1.37 | 1.33 | 1.39 | 1.34 | 1.29 | 1.24 | 1.18 | 1.19 | 1.04 | 1.15 | 1.17 | 1.08 | 1.19 | 1.23 | 1.26 | 1.29 |
| patch-seq__mus-musculus__primary-motor-cortex__341a0702 | 1.18 | 1.23 | 1.09 | 1.14 | 1.08 | 1.15 | 1.07 | 1.18 | 1.19 | 1.13 | 1.31 | 1.28 | 1.38 | 1.21 | 1.45 | 1.27 | 1.19 | 1.20 | 1.25 | 1.22 | 1.09 | 1.07 | 1.11 | 1.11 | 1.29 | 1.18 | 1.15 | 1.15 |
| patch-seq__mus-musculus__primary-motor-cortex__bf6a5c78 | 1.17 | 1.31 | 1.08 | 1.12 | 1.01 | 1.13 | 1.14 | 1.19 | 1.18 | 1.08 | 1.25 | 1.41 | 1.57 | 1.27 | 1.49 | 1.40 | 1.17 | 1.29 | 1.32 | 1.29 | 1.07 | 1.07 | 1.14 | 1.12 | 1.22 | 1.13 | 1.11 | 1.17 |
| smart-seq2__homo-sapiens__cerebral-cortex__774c18c5 | 1.36 | 1.36 | 1.49 | 1.32 | 1.04 | 1.12 | 1.12 | 1.17 | 1.17 | 1.08 | 1.38 | 1.26 | 1.45 | 1.18 | 1.47 | 1.42 | 1.17 | 1.36 | 1.36 | 1.38 | 1.03 | 1.30 | 1.06 | 1.07 | 1.29 | 1.15 | 1.13 | 1.43 |
| smart-seq2__mus-musculus__brown-adipose-tissue__8f1bc86b | 1.35 | 1.47 | 1.79 | 1.45 | 1.07 | 1.20 | 1.12 | 1.25 | 1.25 | 1.18 | 1.50 | 1.28 | 1.60 | 1.30 | 1.65 | 1.57 | 1.29 | 1.47 | 1.41 | 1.51 | 1.13 | 1.39 | 1.08 | 1.07 | 1.56 | 1.25 | 1.24 | 1.45 |
| smart-seq2__mus-musculus__diaphragm__cbd62079 | 1.60 | 1.51 | 1.91 | 1.54 | 1.08 | 1.35 | 1.21 | 1.24 | 1.25 | 1.16 | 1.64 | 1.25 | 1.57 | 1.26 | 1.63 | 1.52 | 1.24 | 1.48 | 1.45 | 1.50 | 1.13 | 1.53 | 1.11 | 1.07 | 1.45 | 1.24 | 1.19 | 1.58 |
| smart-seq2__mus-musculus__kidney__524179b0 | 1.88 | 1.85 | 1.79 | 1.60 | 1.05 | 1.18 | 1.17 | 1.20 | 1.19 | 1.13 | 1.80 | 1.27 | 1.89 | 1.27 | 1.89 | 1.85 | 1.24 | 1.82 | 2.04 | 1.80 | 1.09 | 1.41 | 1.08 | 1.10 | 1.83 | 1.18 | 1.10 | 1.56 |

### Model errors

- cxg__10x-3-v2__mus-musculus__spinal-cord__8ef59750 / aracne3_baseline: MethodError: ARACNe3 kept no edges: its pruning (FDR, FWER or FPR threshold, then MaxEnt) removed every pair; relax it with extra_args, e.g. ['--alpha', '0.2'] or ['--noMaxEnt']
- cxg__10x-3-v2__mus-musculus__spinal-cord__8ef59750 / aracne3_auto: MethodError: ARACNe3 kept no edges: its pruning (FDR, FWER or FPR threshold, then MaxEnt) removed every pair; relax it with extra_args, e.g. ['--alpha', '0.2'] or ['--noMaxEnt']

### Negative control (random)

Not a comparison: a seeded uniform random weight on the same candidate pairs as the models (D-037); it is in no declared comparison and no Holm family. How to read it: its AUPRC ratio and EPR are the empirical null, whose level depends on the number of evaluation positives (close to 1 with hundreds, higher and noisier with tens), so it checks for a gross universe or evaluation error and is not a test against 1. It is one fixed draw per universe: when the auto and baseline arms share a gene set their control scores are identical, not two independent nulls. Positives = evaluation pairs in the candidate universe per context, min-max over the datasets.

| control | n | mean AUPRC ratio auto | median auto | mean AUPRC ratio baseline | mean EPR auto | mean EPR baseline | positives auto (min-max) | positives baseline (min-max) |
|---|---|---|---|---|---|---|---|---|
| random_baseline | 40 | 1.001 | 0.999 | 1.005 | 1.020 | 1.019 | 1315-3451 | 1315-3445 |

## Per dataset

| dataset | truth | detected | ref edges | outcome | Pearson auto/base | CLR auto/base | s |
|---|---|---|---|---|---|---|---|
| cxg__10x-3-v2__homo-sapiens__breast__44941fdb | 10x 3' v2 human | umi human | 20396 | ok, scored | 1.79/1.77 | 1.59/1.58 | 11671.9 |
| cxg__10x-3-v2__homo-sapiens__cortex-of-kidney__2fc9c59f | 10x 3' v2 human | umi human | 27041 | ok, scored | 1.38/1.38 | 1.33/1.34 | 15390.8 |
| cxg__10x-3-v2__homo-sapiens__duodenum__ee195b7d | 10x 3' v2 human | umi human | 26785 | ok, scored | 1.28/1.28 | 1.46/1.46 | 17502.8 |
| cxg__10x-3-v2__homo-sapiens__entorhinal-cortex__06b9100 | 10x 3' v2 human | umi human | 27002 | ok, scored | 1.28/1.28 | 1.30/1.26 | 11576.9 |
| cxg__10x-3-v2__homo-sapiens__entorhinal-cortex__f9ad564 | 10x 3' v2 human | umi human | 27002 | ok, scored | 1.15/1.15 | 1.07/1.07 | 11609.0 |
| cxg__10x-3-v2__homo-sapiens__kidney__4c6f9f26 | 10x 3' v2 human | umi human | 27041 | ok, scored | 1.20/1.19 | 1.30/1.28 | 12640.3 |
| cxg__10x-3-v2__homo-sapiens__peripheral-zone-of-prostat | 10x 3' v2 human | umi human | 24465 | ok, scored | 1.16/1.15 | 1.37/1.33 | 10901.1 |
| cxg__10x-3-v2__homo-sapiens__peripheral-zone-of-prostat | 10x 3' v2 human | umi human | 24590 | ok, scored | 1.33/1.28 | 1.40/1.37 | 12112.9 |
| cxg__10x-3-v2__homo-sapiens__superior-frontal-gyrus__14 | 10x 3' v2 human | umi human | 27002 | ok, scored | 1.32/1.32 | 1.17/1.17 | 11561.8 |
| cxg__10x-3-v2__homo-sapiens__superior-frontal-gyrus__b9 | 10x 3' v2 human | umi human | 27002 | ok, scored | 1.43/1.43 | 1.21/1.21 | 11191.4 |
| cxg__10x-3-v2__mus-musculus__spinal-cord__8ef59750 | 10x 3' v2 mouse | umi mouse | 24191 | ok, scored | 1.27/1.27 | 1.10/1.11 | 10249.5 |
| cxg__10x-3-v3__homo-sapiens__chest-wall__743473de | 10x 3' v3 human | umi human | 26986 | ok, scored | 1.38/1.38 | 1.23/1.23 | 9491.6 |
| cxg__10x-3-v3__homo-sapiens__colon__4269074c | 10x 3' v3 human | umi human | 26981 | ok, scored | 1.35/1.38 | 1.40/1.42 | 12072.9 |
| cxg__10x-3-v3__homo-sapiens__liver__ef0d813e | 10x 3' v3 human | umi human | 26986 | ok, scored | 1.85/1.51 | 1.39/1.28 | 12234.3 |
| cxg__10x-3-v3__homo-sapiens__primary-motor-cortex__9b68 | 10x 3' v3 human | umi human | 26602 | ok, scored | 1.04/1.04 | 0.99/1.04 | 9243.6 |
| cxg__10x-3-v3__homo-sapiens__prostate-gland__20de8570 | 10x 3' v3 human | umi human | 26829 | ok, scored | 1.77/1.74 | 1.50/1.51 | 8291.4 |
| cxg__10x-3-v3__homo-sapiens__respiratory-airway__b25f38 | 10x 3' v3 human | umi human | 26826 | ok, scored | 1.55/1.47 | 1.52/1.46 | 7897.9 |
| cxg__10x-3-v3__homo-sapiens__respiratory-airway__eec804 | 10x 3' v3 human | umi human | 26826 | ok, scored | 1.68/1.68 | 1.41/1.39 | 7667.1 |
| cxg__10x-3-v3__homo-sapiens__retina__d95ab381 | 10x 3' v3 human | umi human | 27102 | ok, scored | 1.04/1.06 | 1.02/1.15 | 25097.1 |
| cxg__10x-3-v3__homo-sapiens__telencephalon__6fc37633 | 10x 3' v3 human | umi human | 27063 | ok, scored | 1.35/1.35 | 1.11/1.11 | 10550.0 |
| cxg__10x-3-v3__mus-musculus__autopod-skin__1398f3a9 | 10x 3' v3 mouse | umi mouse | 28284 | ok, scored | 1.38/1.38 | 1.28/1.28 | 8245.4 |
| cxg__10x-3-v3__mus-musculus__autopod-skin__389b1fd4 | 10x 3' v3 mouse | umi mouse | 28284 | ok, scored | 1.35/1.35 | 1.34/1.34 | 14212.3 |
| cxg__10x-3-v3__mus-musculus__autopod-skin__5bc26721 | 10x 3' v3 mouse | umi mouse | 28284 | ok, scored | 1.82/1.82 | 1.50/1.50 | 9518.4 |
| cxg__10x-3-v3__mus-musculus__epididymal-fat-pad__e2529f | 10x 3' v3 mouse | umi mouse | 26448 | ok, scored | 1.15/1.15 | 1.31/1.39 | 10062.5 |
| cxg__10x-3-v3__mus-musculus__ovary__c32b7e3d | 10x 3' v3 mouse | umi mouse | 23480 | ok, scored | 1.76/1.76 | 1.41/1.39 | 8906.2 |
| cxg__10x-3-v3__mus-musculus__primary-motor-cortex__4ec5 | 10x 3' v3 mouse | umi mouse | 27741 | ok, scored | 1.02/1.02 | 1.16/1.16 | 26331.1 |
| cxg__10x-5-v1__homo-sapiens__lung__62315937 | 10x 5' v1 human | umi human | 20834 | ok, scored | 1.26/1.26 | 1.27/1.27 | 13877.6 |
| cxg__10x-5-v1__homo-sapiens__lung__7b3368a5 | 10x 5' v1 human | umi human | 19445 | ok, scored | 1.42/1.42 | 1.65/1.65 | 10412.4 |
| cxg__10x-multiome__homo-sapiens__brain__00f15b43 | 10x multiome human | umi human | 26853 | ok, scored | 1.22/1.17 | 1.09/1.10 | 15467.0 |
| cxg__10x-multiome__homo-sapiens__brain__5662e542 | 10x multiome human | umi human | 26853 | ok, scored | 1.02/1.09 | 1.58/1.58 | 7836.4 |
| cxg__10x-multiome__homo-sapiens__brain__bdc7e498 | 10x multiome human | umi human | 26853 | ok, scored | 1.20/1.20 | 1.26/1.24 | 8298.8 |
| cxg__10x-multiome__homo-sapiens__cranial-neural-crest__ | 10x multiome human | umi human | 26866 | ok, scored | 1.13/1.10 | 1.26/1.27 | 15445.1 |
| cxg__cel-seq2__homo-sapiens__bronchial-mucosa__d2bc2703 | CEL-seq2 human | umi human | 20819 | ok, scored | 1.38/1.36 | 1.52/1.57 | 14633.1 |
| cxg__cel-seq2__homo-sapiens__pancreas__b07e5164 | CEL-seq2 human | umi human | 21909 | ok, scored | 1.31/1.25 | 1.20/1.20 | 16642.1 |
| cxg__patch-seq__mus-musculus__primary-motor-cortex__341 | Patch-seq mouse | None mouse | 27590 | ok, scored | 1.23/1.23 | 1.14/1.14 | 12073.3 |
| cxg__patch-seq__mus-musculus__primary-motor-cortex__bf6 | Patch-seq mouse | None mouse | 27590 | ok, scored | 1.31/1.31 | 1.12/1.12 | 14214.6 |
| cxg__smart-seq2__homo-sapiens__cerebral-cortex__774c18c | Smart-seq2 human | full_length human | 27029 | ok, scored | 1.36/1.36 | 1.32/1.32 | 14968.8 |
| cxg__smart-seq2__mus-musculus__brown-adipose-tissue__8f | Smart-seq2 mouse | full_length mouse | 27064 | ok, scored | 1.47/1.47 | 1.45/1.45 | 11899.9 |
| cxg__smart-seq2__mus-musculus__diaphragm__cbd62079 | Smart-seq2 mouse | full_length mouse | 27064 | ok, scored | 1.51/1.51 | 1.54/1.54 | 8685.4 |
| cxg__smart-seq2__mus-musculus__kidney__524179b0 | Smart-seq2 mouse | full_length mouse | 27064 | ok, scored | 1.86/1.85 | 1.60/1.60 | 7750.0 |
