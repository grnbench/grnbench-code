# EXP-20261016-LM-1 knockdown scores

- screen: k562.h5ad; truth tables verified against truth.json: yes
- inference: code 881175ce804bcdbdeeec0edd0eacc6425ecf98b4; 37664 control cells, 37457 after QC, 3000 after the cap (3000, seed 0, applied); 8248 genes; 538 regulators (CollecTRI sources in the genes)
- units analysed: 109; excluded: 0
- permutations: 10000 joint TF-label draws, seed 0; Holm over 24 directed hypotheses, separately for the t and for the permutation p-values, alpha 0.05

## Arms (mean over units; random expectation: AUPRC ratio 1.171 (expected AP of a random order, mean over units), hit rate = prevalence 0.0566)

| arm | AUPRC ratio | top-50 hit rate | top-200 hit rate | seconds |
|---|---|---|---|---|
| response_propensity | 11.460 | 0.2659 | 0.2270 |  |
| pearson_signed | 1.746 | 0.0963 | 0.0828 | 3.5 |
| propensity:pearson_signed | 2.973 | 0.1248 | 0.1320 |  |
| pearson_motif | 1.921 | 0.0855 | 0.0771 | 9.3 |
| propensity:pearson_motif | 1.702 | 0.0772 | 0.0724 |  |
| pearson_motif_genetf | 1.764 | 0.0794 | 0.0727 | 14.7 |
| propensity:pearson_motif_genetf | 1.350 | 0.0662 | 0.0542 |  |
| grnboost2 | 1.262 | 0.0495 | 0.0509 | 423.1 |
| propensity:grnboost2 | 1.667 | 0.0961 | 0.0998 |  |
| grnboost2_motif | 1.286 | 0.0525 | 0.0526 | 426.4 |
| propensity:grnboost2_motif | 1.651 | 0.0947 | 0.0925 |  |
| grnboost2_motif_genetf | 1.230 | 0.0472 | 0.0502 | 431.0 |
| propensity:grnboost2_motif_genetf | 1.578 | 0.0925 | 0.0862 |  |
| regdiffusion | 1.509 | 0.0801 | 0.0715 | 2228.2 |
| propensity:regdiffusion | 1.029 | 0.0642 | 0.0613 |  |
| regdiffusion_motif | 1.735 | 0.0720 | 0.0692 | 2233.0 |
| propensity:regdiffusion_motif | 1.257 | 0.0481 | 0.0452 |  |
| regdiffusion_motif_genetf | 1.576 | 0.0691 | 0.0651 | 2238.9 |
| propensity:regdiffusion_motif_genetf | 1.114 | 0.0506 | 0.0455 |  |
| collectri | 2.098 | 0.0651 | 0.0594 |  |
| propensity:collectri | 1.810 | 0.0694 | 0.0722 |  |

## Primary family (AUPRC ratio)

| hypothesis | mean contrast | 95% interval | Holm p_t | Holm p_perm | Holm p_t (reverse) | Holm p_perm (reverse) | verdict |
|---|---|---|---|---|---|---|---|
| H1a pearson_motif > pearson_signed | +0.1750 | [-0.261, +0.611] | 1 | 0.438 | 1 | 1 | inconclusive |
| H1a grnboost2_motif > grnboost2 | +0.0245 | [-0.038, +0.087] | 1 | 1 | 1 | 1 | inconclusive |
| H1a regdiffusion_motif > regdiffusion | +0.2258 | [-0.209, +0.660] | 1 | 0.0192 | 1 | 1 | inconclusive |
| H1b pearson_motif > pearson_motif_genetf | +0.1570 | [-0.027, +0.341] | 0.795 | 1 | 1 | 1 | inconclusive |
| H1b grnboost2_motif > grnboost2_motif_genetf | +0.0568 | [+0.008, +0.106] | 0.229 | 1 | 1 | 1 | inconclusive |
| H1b regdiffusion_motif > regdiffusion_motif_genetf | +0.1588 | [+0.017, +0.300] | 0.253 | 0.338 | 1 | 1 | inconclusive |
| H2 pearson_signed > own propensity | -1.2275 | [-1.990, -0.465] | 1 | 1 | 0.0203 | 1 | inconclusive |
| H2 pearson_motif > own propensity | +0.2188 | [-0.105, +0.542] | 1 | 0.525 | 1 | 1 | inconclusive |
| H2 grnboost2 > own propensity | -0.4051 | [-0.624, -0.187] | 1 | 1 | 0.00447 | 1 | inconclusive |
| H2 grnboost2_motif > own propensity | -0.3645 | [-0.561, -0.168] | 1 | 1 | 0.00447 | 1 | inconclusive |
| H2 regdiffusion > own propensity | +0.4803 | [+0.168, +0.793] | 0.0289 | 1 | 1 | 1 | inconclusive |
| H2 regdiffusion_motif > own propensity | +0.4774 | [+0.177, +0.777] | 0.022 | 0.532 | 1 | 1 | inconclusive |

## Decision rule, this screen

A result needs the same verdict in the design and the replication screen (`combine`).

- pearson_motif: H1a inconclusive; reported as inconclusive, never as no difference.
- grnboost2_motif: H1a inconclusive; reported as inconclusive, never as no difference.
- regdiffusion_motif: H1a inconclusive; reported as inconclusive, never as no difference.
- pearson_signed: H2 inconclusive; reported as inconclusive, never as no difference.
- pearson_motif: H2 inconclusive; reported as inconclusive, never as no difference.
- grnboost2: H2 inconclusive; reported as inconclusive, never as no difference.
- grnboost2_motif: H2 inconclusive; reported as inconclusive, never as no difference.
- regdiffusion: H2 inconclusive; reported as inconclusive, never as no difference.
- regdiffusion_motif: H2 inconclusive; reported as inconclusive, never as no difference.
- H2 is inconclusive for every model: no evidence, in either screen, that networks inferred from control cells predict knockdown responses beyond gene propensity (reported as inconclusive, never as no difference).

## Secondary (outside Holm; unadjusted p)

| contrast | mean contrast | p_t | p_perm |
|---|---|---|---|
| S pearson_signed > response propensity | -9.7148 | 1 | 0.148 |
| S pearson_motif > response propensity | -9.5398 | 1 | 0.025 |
| S grnboost2 > response propensity | -10.1986 | 1 | 0.133 |
| S grnboost2_motif > response propensity | -10.1741 | 1 | 0.14 |
| S regdiffusion > response propensity | -9.9514 | 1 | 0.129 |
| S regdiffusion_motif > response propensity | -9.7256 | 1 | 0.0266 |
| S collectri > own propensity | +0.2886 | 0.333 | 0.0003 |

### top-50 hit rate family

| hypothesis | mean contrast | 95% interval | Holm p_t | Holm p_perm | Holm p_t (reverse) | Holm p_perm (reverse) | verdict |
|---|---|---|---|---|---|---|---|
| H1a pearson_motif > pearson_signed | -0.0108 | [-0.019, -0.002] | 1 | 1 | 0.104 | 1 | inconclusive |
| H1a grnboost2_motif > grnboost2 | +0.0029 | [-0.002, +0.008] | 1 | 1 | 1 | 1 | inconclusive |
| H1a regdiffusion_motif > regdiffusion | -0.0082 | [-0.015, -0.001] | 1 | 1 | 0.236 | 1 | inconclusive |
| H1b pearson_motif > pearson_motif_genetf | +0.0061 | [+0.002, +0.010] | 0.0599 | 1 | 1 | 1 | inconclusive |
| H1b grnboost2_motif > grnboost2_motif_genetf | +0.0053 | [+0.002, +0.009] | 0.04 | 1 | 1 | 1 | inconclusive |
| H1b regdiffusion_motif > regdiffusion_motif_genetf | +0.0029 | [-0.001, +0.007] | 1 | 1 | 1 | 1 | inconclusive |
| H2 pearson_signed > own propensity | -0.0284 | [-0.048, -0.009] | 1 | 1 | 0.0491 | 1 | inconclusive |
| H2 pearson_motif > own propensity | +0.0083 | [-0.007, +0.023] | 1 | 1 | 1 | 1 | inconclusive |
| H2 grnboost2 > own propensity | -0.0466 | [-0.068, -0.026] | 1 | 1 | 0.000292 | 1 | inconclusive |
| H2 grnboost2_motif > own propensity | -0.0422 | [-0.061, -0.023] | 1 | 1 | 0.000237 | 1 | inconclusive |
| H2 regdiffusion > own propensity | +0.0159 | [+0.000, +0.032] | 0.378 | 1 | 1 | 1 | inconclusive |
| H2 regdiffusion_motif > own propensity | +0.0239 | [+0.009, +0.038] | 0.0168 | 1 | 1 | 1 | inconclusive |

### top-200 hit rate family

| hypothesis | mean contrast | 95% interval | Holm p_t | Holm p_perm | Holm p_t (reverse) | Holm p_perm (reverse) | verdict |
|---|---|---|---|---|---|---|---|
| H1a pearson_motif > pearson_signed | -0.0056 | [-0.010, -0.001] | 1 | 1 | 0.0945 | 1 | inconclusive |
| H1a grnboost2_motif > grnboost2 | +0.0017 | [-0.001, +0.004] | 1 | 1 | 1 | 1 | inconclusive |
| H1a regdiffusion_motif > regdiffusion | -0.0023 | [-0.005, +0.001] | 1 | 1 | 1 | 1 | inconclusive |
| H1b pearson_motif > pearson_motif_genetf | +0.0044 | [+0.002, +0.007] | 0.00908 | 1 | 1 | 1 | inconclusive |
| H1b grnboost2_motif > grnboost2_motif_genetf | +0.0023 | [+0.001, +0.004] | 0.0377 | 1 | 1 | 1 | inconclusive |
| H1b regdiffusion_motif > regdiffusion_motif_genetf | +0.0041 | [+0.002, +0.006] | 0.00743 | 0.367 | 1 | 1 | inconclusive |
| H2 pearson_signed > own propensity | -0.0492 | [-0.067, -0.032] | 1 | 1 | 2.43e-06 | 1 | inconclusive |
| H2 pearson_motif > own propensity | +0.0047 | [-0.005, +0.014] | 1 | 1 | 1 | 1 | inconclusive |
| H2 grnboost2 > own propensity | -0.0489 | [-0.067, -0.031] | 1 | 1 | 7.36e-06 | 1 | inconclusive |
| H2 grnboost2_motif > own propensity | -0.0400 | [-0.056, -0.024] | 1 | 1 | 2.73e-05 | 1 | inconclusive |
| H2 regdiffusion > own propensity | +0.0102 | [+0.000, +0.020] | 0.397 | 1 | 1 | 1 | inconclusive |
| H2 regdiffusion_motif > own propensity | +0.0240 | [+0.014, +0.034] | 0.000137 | 1 | 1 | 1 | inconclusive |

### Stratum essential (AUPRC ratio)

62 units.

| hypothesis | mean contrast | 95% interval | Holm p_t | Holm p_perm | Holm p_t (reverse) | Holm p_perm (reverse) | verdict |
|---|---|---|---|---|---|---|---|
| H1a pearson_motif > pearson_signed | -0.1039 | [-0.240, +0.032] | 1 | 1 | 1 | 1 | inconclusive |
| H1a grnboost2_motif > grnboost2 | -0.0095 | [-0.026, +0.007] | 1 | 1 | 1 | 1 | inconclusive |
| H1a regdiffusion_motif > regdiffusion | +0.0002 | [-0.047, +0.047] | 1 | 1 | 1 | 1 | inconclusive |
| H1b pearson_motif > pearson_motif_genetf | -0.0580 | [-0.265, +0.149] | 1 | 1 | 1 | 1 | inconclusive |
| H1b grnboost2_motif > grnboost2_motif_genetf | +0.0075 | [+0.000, +0.015] | 0.474 | 1 | 1 | 1 | inconclusive |
| H1b regdiffusion_motif > regdiffusion_motif_genetf | +0.0278 | [-0.034, +0.090] | 1 | 1 | 1 | 1 | inconclusive |
| H2 pearson_signed > own propensity | -1.5444 | [-2.459, -0.629] | 1 | 1 | 0.0142 | 1 | inconclusive |
| H2 pearson_motif > own propensity | -0.1204 | [-0.336, +0.095] | 1 | 1 | 1 | 1 | inconclusive |
| H2 grnboost2 > own propensity | -0.5724 | [-0.781, -0.364] | 1 | 1 | 9.95e-06 | 1 | inconclusive |
| H2 grnboost2_motif > own propensity | -0.5532 | [-0.759, -0.348] | 1 | 1 | 1.45e-05 | 1 | inconclusive |
| H2 regdiffusion > own propensity | +0.2053 | [+0.006, +0.405] | 0.463 | 1 | 1 | 1 | inconclusive |
| H2 regdiffusion_motif > own propensity | +0.1438 | [-0.103, +0.391] | 1 | 1 | 1 | 1 | inconclusive |

### Stratum non_essential (AUPRC ratio)

47 units.

| hypothesis | mean contrast | 95% interval | Holm p_t | Holm p_perm | Holm p_t (reverse) | Holm p_perm (reverse) | verdict |
|---|---|---|---|---|---|---|---|
| H1a pearson_motif > pearson_signed | +0.5429 | [-0.465, +1.551] | 1 | 0.35 | 1 | 1 | inconclusive |
| H1a grnboost2_motif > grnboost2 | +0.0694 | [-0.077, +0.216] | 1 | 1 | 1 | 1 | inconclusive |
| H1a regdiffusion_motif > regdiffusion | +0.5234 | [-0.498, +1.544] | 1 | 0.048 | 1 | 1 | inconclusive |
| H1b pearson_motif > pearson_motif_genetf | +0.4406 | [+0.122, +0.760] | 0.0902 | 1 | 1 | 1 | inconclusive |
| H1b grnboost2_motif > grnboost2_motif_genetf | +0.1218 | [+0.009, +0.235] | 0.375 | 1 | 1 | 1 | inconclusive |
| H1b regdiffusion_motif > regdiffusion_motif_genetf | +0.3316 | [+0.014, +0.649] | 0.411 | 0.933 | 1 | 1 | inconclusive |
| H2 pearson_signed > own propensity | -0.8095 | [-2.133, +0.514] | 1 | 1 | 1 | 1 | inconclusive |
| H2 pearson_motif > own propensity | +0.6663 | [-0.022, +1.355] | 0.546 | 1 | 1 | 1 | inconclusive |
| H2 grnboost2 > own propensity | -0.1844 | [-0.613, +0.244] | 1 | 1 | 1 | 1 | inconclusive |
| H2 grnboost2_motif > own propensity | -0.1156 | [-0.480, +0.248] | 1 | 1 | 1 | 1 | inconclusive |
| H2 regdiffusion > own propensity | +0.8432 | [+0.167, +1.519] | 0.171 | 1 | 1 | 1 | inconclusive |
| H2 regdiffusion_motif > own propensity | +0.9174 | [+0.311, +1.524] | 0.0459 | 1 | 1 | 1 | inconclusive |

### Stratum usable_in_both_screens (AUPRC ratio)

41 units.

| hypothesis | mean contrast | 95% interval | Holm p_t | Holm p_perm | Holm p_t (reverse) | Holm p_perm (reverse) | verdict |
|---|---|---|---|---|---|---|---|
| H1a pearson_motif > pearson_signed | -0.0924 | [-0.295, +0.111] | 1 | 1 | 1 | 1 | inconclusive |
| H1a grnboost2_motif > grnboost2 | -0.0129 | [-0.037, +0.012] | 1 | 1 | 1 | 1 | inconclusive |
| H1a regdiffusion_motif > regdiffusion | +0.0256 | [-0.042, +0.093] | 1 | 1 | 1 | 1 | inconclusive |
| H1b pearson_motif > pearson_motif_genetf | -0.0871 | [-0.401, +0.227] | 1 | 1 | 1 | 1 | inconclusive |
| H1b grnboost2_motif > grnboost2_motif_genetf | +0.0071 | [-0.001, +0.015] | 0.898 | 1 | 1 | 1 | inconclusive |
| H1b regdiffusion_motif > regdiffusion_motif_genetf | +0.0329 | [-0.060, +0.126] | 1 | 0.677 | 1 | 1 | inconclusive |
| H2 pearson_signed > own propensity | -1.7048 | [-3.045, -0.365] | 1 | 1 | 0.154 | 1 | inconclusive |
| H2 pearson_motif > own propensity | -0.1901 | [-0.442, +0.062] | 1 | 1 | 1 | 1 | inconclusive |
| H2 grnboost2 > own propensity | -0.4486 | [-0.540, -0.358] | 1 | 1 | 2.66e-11 | 1 | inconclusive |
| H2 grnboost2_motif > own propensity | -0.4406 | [-0.530, -0.351] | 1 | 1 | 2.66e-11 | 1 | inconclusive |
| H2 regdiffusion > own propensity | +0.0909 | [-0.043, +0.225] | 1 | 1 | 1 | 1 | inconclusive |
| H2 regdiffusion_motif > own propensity | +0.0068 | [-0.262, +0.276] | 1 | 1 | 1 | 1 | inconclusive |

### Stratum total_within_0.9_1.1 (AUPRC ratio)

82 units.

| hypothesis | mean contrast | 95% interval | Holm p_t | Holm p_perm | Holm p_t (reverse) | Holm p_perm (reverse) | verdict |
|---|---|---|---|---|---|---|---|
| H1a pearson_motif > pearson_signed | +0.2700 | [-0.311, +0.851] | 1 | 0.557 | 1 | 1 | inconclusive |
| H1a grnboost2_motif > grnboost2 | +0.0331 | [-0.051, +0.117] | 1 | 1 | 1 | 1 | inconclusive |
| H1a regdiffusion_motif > regdiffusion | +0.3125 | [-0.267, +0.892] | 1 | 0.0264 | 1 | 1 | inconclusive |
| H1b pearson_motif > pearson_motif_genetf | +0.1987 | [-0.046, +0.444] | 0.939 | 1 | 1 | 1 | inconclusive |
| H1b grnboost2_motif > grnboost2_motif_genetf | +0.0737 | [+0.008, +0.139] | 0.274 | 1 | 1 | 1 | inconclusive |
| H1b regdiffusion_motif > regdiffusion_motif_genetf | +0.2031 | [+0.015, +0.391] | 0.31 | 0.373 | 1 | 1 | inconclusive |
| H2 pearson_signed > own propensity | -1.2174 | [-2.222, -0.213] | 1 | 1 | 0.199 | 1 | inconclusive |
| H2 pearson_motif > own propensity | +0.3431 | [-0.084, +0.770] | 0.939 | 0.764 | 1 | 1 | inconclusive |
| H2 grnboost2 > own propensity | -0.3343 | [-0.623, -0.046] | 1 | 1 | 0.249 | 1 | inconclusive |
| H2 grnboost2_motif > own propensity | -0.2878 | [-0.546, -0.029] | 1 | 1 | 0.282 | 1 | inconclusive |
| H2 regdiffusion > own propensity | +0.5756 | [+0.162, +0.989] | 0.0802 | 1 | 1 | 1 | inconclusive |
| H2 regdiffusion_motif > own propensity | +0.5832 | [+0.186, +0.980] | 0.0542 | 0.764 | 1 | 1 | inconclusive |

Essential = the TF is perturbed in the design screen (check P5); the strata run the same family on their own units, with the propensity controls built from all regulators of each network.

Stratum total_within_0.9_1.1 is the sensitivity analysis declared in check P9 (the family without the TFs whose relative core-adjusted total is outside [0.9, 1.1]); descriptive, it never changes a primary verdict.

### TF detection in the inference cells vs the unit's score (Spearman, descriptive)

| arm | n | rho |
|---|---|---|
| response_propensity | 109 | +0.012 |
| pearson_signed | 109 | +0.245 |
| propensity:pearson_signed | 109 | +0.107 |
| pearson_motif | 109 | +0.193 |
| propensity:pearson_motif | 109 | +0.070 |
| pearson_motif_genetf | 109 | +0.411 |
| propensity:pearson_motif_genetf | 109 | +0.047 |
| grnboost2 | 109 | +0.121 |
| propensity:grnboost2 | 109 | -0.097 |
| grnboost2_motif | 109 | +0.087 |
| propensity:grnboost2_motif | 109 | -0.106 |
| grnboost2_motif_genetf | 109 | +0.117 |
| propensity:grnboost2_motif_genetf | 109 | -0.075 |
| regdiffusion | 109 | +0.307 |
| propensity:regdiffusion | 109 | +0.224 |
| regdiffusion_motif | 109 | +0.217 |
| propensity:regdiffusion_motif | 109 | +0.061 |
| regdiffusion_motif_genetf | 109 | +0.382 |
| propensity:regdiffusion_motif_genetf | 109 | +0.041 |
| collectri | 109 | +0.049 |
| propensity:collectri | 109 | +0.019 |

Not measured here: effect of the preprocessing choices, of the seeds, and of the responder rule on the verdicts.
