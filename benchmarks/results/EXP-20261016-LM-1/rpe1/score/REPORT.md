# EXP-20261016-LM-1 knockdown scores

- screen: rpe1.h5ad; truth tables verified against truth.json: yes
- inference: code 881175ce804bcdbdeeec0edd0eacc6425ecf98b4; 5742 control cells, 5742 after QC, 3000 after the cap (3000, seed 0, applied); 8749 genes; 548 regulators (CollecTRI sources in the genes)
- units analysed: 73; excluded: 0
- permutations: 10000 joint TF-label draws, seed 0; Holm over 24 directed hypotheses, separately for the t and for the permutation p-values, alpha 0.05

## Arms (mean over units; random expectation: AUPRC ratio 1.055 (expected AP of a random order, mean over units), hit rate = prevalence 0.1228)

| arm | AUPRC ratio | top-50 hit rate | top-200 hit rate | seconds |
|---|---|---|---|---|
| response_propensity | 4.598 | 0.5144 | 0.4342 |  |
| pearson_signed | 1.936 | 0.2688 | 0.2338 | 4.0 |
| propensity:pearson_signed | 2.929 | 0.3849 | 0.3527 |  |
| pearson_motif | 1.710 | 0.2370 | 0.2168 | 10.2 |
| propensity:pearson_motif | 2.082 | 0.2844 | 0.2751 |  |
| pearson_motif_genetf | 1.664 | 0.2422 | 0.2164 | 15.7 |
| propensity:pearson_motif_genetf | 1.564 | 0.2318 | 0.2027 |  |
| grnboost2 | 1.115 | 0.1104 | 0.1089 | 469.4 |
| propensity:grnboost2 | 1.015 | 0.1181 | 0.1334 |  |
| grnboost2_motif | 1.061 | 0.1129 | 0.1112 | 472.6 |
| propensity:grnboost2_motif | 1.025 | 0.1205 | 0.1308 |  |
| grnboost2_motif_genetf | 1.060 | 0.1129 | 0.1111 | 477.6 |
| propensity:grnboost2_motif_genetf | 1.024 | 0.1148 | 0.1264 |  |
| regdiffusion | 1.279 | 0.2032 | 0.1751 | 2470.3 |
| propensity:regdiffusion | 0.876 | 0.1178 | 0.1229 |  |
| regdiffusion_motif | 1.207 | 0.1853 | 0.1683 | 2475.3 |
| propensity:regdiffusion_motif | 0.948 | 0.0948 | 0.1105 |  |
| regdiffusion_motif_genetf | 1.226 | 0.1911 | 0.1699 | 2481.4 |
| propensity:regdiffusion_motif_genetf | 1.013 | 0.1195 | 0.1194 |  |
| collectri | 1.178 | 0.1391 | 0.1275 |  |
| propensity:collectri | 1.653 | 0.2096 | 0.1866 |  |

## Primary family (AUPRC ratio)

| hypothesis | mean contrast | 95% interval | Holm p_t | Holm p_perm | Holm p_t (reverse) | Holm p_perm (reverse) | verdict |
|---|---|---|---|---|---|---|---|
| H1a pearson_motif > pearson_signed | -0.2260 | [-0.424, -0.028] | 1 | 1 | 0.275 | 1 | inconclusive |
| H1a grnboost2_motif > grnboost2 | -0.0542 | [-0.148, +0.040] | 1 | 1 | 1 | 0.492 | inconclusive |
| H1a regdiffusion_motif > regdiffusion | -0.0719 | [-0.175, +0.031] | 1 | 1 | 1 | 1 | inconclusive |
| H1b pearson_motif > pearson_motif_genetf | +0.0461 | [-0.018, +0.111] | 1 | 1 | 1 | 1 | inconclusive |
| H1b grnboost2_motif > grnboost2_motif_genetf | +0.0009 | [-0.012, +0.014] | 1 | 1 | 1 | 1 | inconclusive |
| H1b regdiffusion_motif > regdiffusion_motif_genetf | -0.0194 | [-0.078, +0.039] | 1 | 1 | 1 | 1 | inconclusive |
| H2 pearson_signed > own propensity | -0.9923 | [-1.575, -0.410] | 1 | 1 | 0.0123 | 1 | inconclusive |
| H2 pearson_motif > own propensity | -0.3716 | [-0.714, -0.029] | 1 | 1 | 0.338 | 1 | inconclusive |
| H2 grnboost2 > own propensity | +0.0997 | [-0.023, +0.223] | 1 | 1 | 1 | 1 | inconclusive |
| H2 grnboost2_motif > own propensity | +0.0358 | [-0.035, +0.106] | 1 | 1 | 1 | 1 | inconclusive |
| H2 regdiffusion > own propensity | +0.4022 | [+0.209, +0.596] | 0.00109 | 1 | 1 | 1 | inconclusive |
| H2 regdiffusion_motif > own propensity | +0.2587 | [+0.118, +0.399] | 0.00541 | 1 | 1 | 1 | inconclusive |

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
| S pearson_signed > response propensity | -2.6612 | 1 | 0.173 |
| S pearson_motif > response propensity | -2.8872 | 1 | 0.353 |
| S grnboost2 > response propensity | -3.4829 | 1 | 0.113 |
| S grnboost2_motif > response propensity | -3.5371 | 1 | 0.435 |
| S regdiffusion > response propensity | -3.3190 | 1 | 0.702 |
| S regdiffusion_motif > response propensity | -3.3909 | 1 | 0.828 |
| S collectri > own propensity | -0.4753 | 1 | 0.0059 |

### top-50 hit rate family

| hypothesis | mean contrast | 95% interval | Holm p_t | Holm p_perm | Holm p_t (reverse) | Holm p_perm (reverse) | verdict |
|---|---|---|---|---|---|---|---|
| H1a pearson_motif > pearson_signed | -0.0318 | [-0.050, -0.014] | 1 | 1 | 0.00916 | 1 | inconclusive |
| H1a grnboost2_motif > grnboost2 | +0.0025 | [-0.003, +0.008] | 1 | 1 | 1 | 1 | inconclusive |
| H1a regdiffusion_motif > regdiffusion | -0.0178 | [-0.029, -0.007] | 1 | 1 | 0.0181 | 1 | inconclusive |
| H1b pearson_motif > pearson_motif_genetf | -0.0052 | [-0.015, +0.005] | 1 | 1 | 1 | 1 | inconclusive |
| H1b grnboost2_motif > grnboost2_motif_genetf | -0.0000 | [-0.006, +0.006] | 1 | 1 | 1 | 1 | inconclusive |
| H1b regdiffusion_motif > regdiffusion_motif_genetf | -0.0058 | [-0.016, +0.005] | 1 | 1 | 1 | 1 | inconclusive |
| H2 pearson_signed > own propensity | -0.1162 | [-0.161, -0.071] | 1 | 1 | 2.75e-05 | 0.629 | inconclusive |
| H2 pearson_motif > own propensity | -0.0474 | [-0.085, -0.009] | 1 | 1 | 0.144 | 1 | inconclusive |
| H2 grnboost2 > own propensity | -0.0077 | [-0.032, +0.016] | 1 | 1 | 1 | 1 | inconclusive |
| H2 grnboost2_motif > own propensity | -0.0077 | [-0.032, +0.016] | 1 | 1 | 1 | 1 | inconclusive |
| H2 regdiffusion > own propensity | +0.0853 | [+0.043, +0.128] | 0.0018 | 1 | 1 | 1 | inconclusive |
| H2 regdiffusion_motif > own propensity | +0.0905 | [+0.048, +0.133] | 0.000735 | 1 | 1 | 1 | inconclusive |

### top-200 hit rate family

| hypothesis | mean contrast | 95% interval | Holm p_t | Holm p_perm | Holm p_t (reverse) | Holm p_perm (reverse) | verdict |
|---|---|---|---|---|---|---|---|
| H1a pearson_motif > pearson_signed | -0.0169 | [-0.027, -0.007] | 1 | 1 | 0.0143 | 1 | inconclusive |
| H1a grnboost2_motif > grnboost2 | +0.0023 | [-0.001, +0.005] | 1 | 1 | 1 | 1 | inconclusive |
| H1a regdiffusion_motif > regdiffusion | -0.0068 | [-0.012, -0.001] | 1 | 1 | 0.131 | 1 | inconclusive |
| H1b pearson_motif > pearson_motif_genetf | +0.0005 | [-0.005, +0.006] | 1 | 1 | 1 | 1 | inconclusive |
| H1b grnboost2_motif > grnboost2_motif_genetf | +0.0001 | [-0.002, +0.002] | 1 | 1 | 1 | 1 | inconclusive |
| H1b regdiffusion_motif > regdiffusion_motif_genetf | -0.0016 | [-0.006, +0.003] | 1 | 1 | 1 | 1 | inconclusive |
| H2 pearson_signed > own propensity | -0.1190 | [-0.154, -0.084] | 1 | 1 | 4.34e-08 | 1 | inconclusive |
| H2 pearson_motif > own propensity | -0.0582 | [-0.086, -0.030] | 1 | 1 | 0.00119 | 1 | inconclusive |
| H2 grnboost2 > own propensity | -0.0245 | [-0.042, -0.007] | 1 | 1 | 0.0643 | 1 | inconclusive |
| H2 grnboost2_motif > own propensity | -0.0197 | [-0.037, -0.002] | 1 | 1 | 0.219 | 1 | inconclusive |
| H2 regdiffusion > own propensity | +0.0522 | [+0.021, +0.083] | 0.0143 | 1 | 1 | 1 | inconclusive |
| H2 regdiffusion_motif > own propensity | +0.0577 | [+0.027, +0.089] | 0.00414 | 1 | 1 | 1 | inconclusive |

### Stratum usable_in_both_screens (AUPRC ratio)

41 units.

| hypothesis | mean contrast | 95% interval | Holm p_t | Holm p_perm | Holm p_t (reverse) | Holm p_perm (reverse) | verdict |
|---|---|---|---|---|---|---|---|
| H1a pearson_motif > pearson_signed | -0.0848 | [-0.190, +0.021] | 1 | 1 | 1 | 1 | inconclusive |
| H1a grnboost2_motif > grnboost2 | -0.0172 | [-0.055, +0.021] | 1 | 1 | 1 | 1 | inconclusive |
| H1a regdiffusion_motif > regdiffusion | -0.0120 | [-0.093, +0.069] | 1 | 1 | 1 | 1 | inconclusive |
| H1b pearson_motif > pearson_motif_genetf | +0.0289 | [-0.037, +0.094] | 1 | 1 | 1 | 1 | inconclusive |
| H1b grnboost2_motif > grnboost2_motif_genetf | -0.0054 | [-0.019, +0.008] | 1 | 1 | 1 | 1 | inconclusive |
| H1b regdiffusion_motif > regdiffusion_motif_genetf | +0.0201 | [-0.046, +0.086] | 1 | 1 | 1 | 1 | inconclusive |
| H2 pearson_signed > own propensity | -0.9906 | [-1.366, -0.616] | 1 | 1 | 4.82e-05 | 1 | inconclusive |
| H2 pearson_motif > own propensity | -0.4154 | [-0.640, -0.190] | 1 | 1 | 0.0068 | 1 | inconclusive |
| H2 grnboost2 > own propensity | +0.0212 | [-0.083, +0.125] | 1 | 1 | 1 | 1 | inconclusive |
| H2 grnboost2_motif > own propensity | -0.0099 | [-0.089, +0.069] | 1 | 1 | 1 | 1 | inconclusive |
| H2 regdiffusion > own propensity | +0.2891 | [+0.120, +0.458] | 0.0142 | 1 | 1 | 1 | inconclusive |
| H2 regdiffusion_motif > own propensity | +0.2078 | [+0.052, +0.364] | 0.11 | 1 | 1 | 1 | inconclusive |

### Stratum total_within_0.9_1.1 (AUPRC ratio)

41 units.

| hypothesis | mean contrast | 95% interval | Holm p_t | Holm p_perm | Holm p_t (reverse) | Holm p_perm (reverse) | verdict |
|---|---|---|---|---|---|---|---|
| H1a pearson_motif > pearson_signed | -0.2495 | [-0.502, +0.003] | 1 | 1 | 0.497 | 1 | inconclusive |
| H1a grnboost2_motif > grnboost2 | -0.0988 | [-0.268, +0.070] | 1 | 1 | 1 | 0.168 | inconclusive |
| H1a regdiffusion_motif > regdiffusion | -0.1278 | [-0.312, +0.057] | 1 | 1 | 1 | 1 | inconclusive |
| H1b pearson_motif > pearson_motif_genetf | +0.0279 | [-0.038, +0.094] | 1 | 1 | 1 | 1 | inconclusive |
| H1b grnboost2_motif > grnboost2_motif_genetf | -0.0005 | [-0.024, +0.023] | 1 | 1 | 1 | 1 | inconclusive |
| H1b regdiffusion_motif > regdiffusion_motif_genetf | -0.0181 | [-0.116, +0.080] | 1 | 1 | 1 | 1 | inconclusive |
| H2 pearson_signed > own propensity | -1.5780 | [-2.245, -0.911] | 1 | 1 | 0.000283 | 1 | inconclusive |
| H2 pearson_motif > own propensity | -0.6293 | [-0.977, -0.282] | 1 | 1 | 0.00844 | 1 | inconclusive |
| H2 grnboost2 > own propensity | +0.2260 | [+0.016, +0.436] | 0.355 | 1 | 1 | 1 | inconclusive |
| H2 grnboost2_motif > own propensity | +0.1100 | [-0.004, +0.224] | 0.527 | 1 | 1 | 1 | inconclusive |
| H2 regdiffusion > own propensity | +0.4965 | [+0.202, +0.791] | 0.0164 | 1 | 1 | 1 | inconclusive |
| H2 regdiffusion_motif > own propensity | +0.2871 | [+0.105, +0.470] | 0.0301 | 1 | 1 | 1 | inconclusive |

Stratum total_within_0.9_1.1 is the sensitivity analysis declared in check P9 (the family without the TFs whose relative core-adjusted total is outside [0.9, 1.1]); descriptive, it never changes a primary verdict.

### TF detection in the inference cells vs the unit's score (Spearman, descriptive)

| arm | n | rho |
|---|---|---|
| response_propensity | 73 | -0.014 |
| pearson_signed | 73 | +0.235 |
| propensity:pearson_signed | 73 | -0.087 |
| pearson_motif | 73 | +0.228 |
| propensity:pearson_motif | 73 | -0.053 |
| pearson_motif_genetf | 73 | +0.273 |
| propensity:pearson_motif_genetf | 73 | +0.001 |
| grnboost2 | 73 | +0.382 |
| propensity:grnboost2 | 73 | +0.071 |
| grnboost2_motif | 73 | +0.380 |
| propensity:grnboost2_motif | 73 | +0.115 |
| grnboost2_motif_genetf | 73 | +0.356 |
| propensity:grnboost2_motif_genetf | 73 | +0.108 |
| regdiffusion | 73 | +0.398 |
| propensity:regdiffusion | 73 | +0.142 |
| regdiffusion_motif | 73 | +0.320 |
| propensity:regdiffusion_motif | 73 | +0.163 |
| regdiffusion_motif_genetf | 73 | +0.410 |
| propensity:regdiffusion_motif_genetf | 73 | +0.131 |
| collectri | 73 | +0.002 |
| propensity:collectri | 73 | +0.112 |

Not measured here: effect of the preprocessing choices, of the seeds, and of the responder rule on the verdicts.
