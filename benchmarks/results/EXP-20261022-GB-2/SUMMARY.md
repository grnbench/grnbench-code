# Candidate study - SUMMARY

EXPLORATORY. Descriptive means only; no p-values, no claims. Unit = task (dataset x condition); eval = AUPRC ratio on the CollecTRI evaluation half, mean of the evaluation methods (1 = random).

## Per condition

| condition | ok | skipped | error | baseline | engine_auto | engine_auto_noref | rules | oracle engine+baseline | oracle all | noref worse than baseline |
|---|---|---|---|---|---|---|---|---|---|---|
| clean | 78 | 0 | 2 | 1.346 | 1.404 | 1.255 | 1.293 | 1.417 | 1.480 | 38/78 |
| doublets_20 | 17 | 0 | 0 | 1.368 | 1.403 | 1.260 | 1.280 | 1.409 | 1.475 | 10/17 |
| damaged_15 | 17 | 0 | 0 | 1.398 | 1.486 | 1.297 | 1.342 | 1.494 | 1.566 | 8/17 |

## Variants: mean (eval_mean - baseline eval_mean), n tasks in brackets

| variant | clean | doublets_20 | damaged_15 |
|---|---|---|---|
| base+batch=center_per_batch | -0.280 [65] | -0.307 [14] | -0.324 [14] |
| base+batch=combat | -0.277 [65] | -0.300 [14] | -0.322 [14] |
| base+cell_qc_thresholds=mad | -0.025 [78] | -0.030 [17] | -0.023 [17] |
| base+cell_qc_thresholds=mad_per_batch | -0.022 [78] | -0.040 [17] | -0.033 [17] |
| base+context_scope=per_cell_type | +0.008 [78] | +0.001 [17] | +0.040 [17] |
| base+context_scope=selected_type | +0.008 [78] | +0.022 [17] | +0.036 [17] |
| base+doublets=scrublet | -0.002 [78] | -0.006 [17] | -0.002 [17] |
| base+gene_filter=min_cells_drop_qc_genes | +0.009 [78] | +0.011 [17] | +0.026 [17] |
| base+hvg=tf_plus_2000 | +0.046 [78] | +0.062 [17] | +0.061 [17] |
| base+hvg=tf_plus_500 | -0.042 [78] | -0.049 [17] | -0.047 [17] |
| base+normalization=pearson_residuals | -0.318 [78] | -0.329 [17] | -0.348 [17] |
| base+sparsity=metacells | -0.069 [78] | -0.089 [17] | -0.098 [17] |

## Variants vs baseline on shared genes: mean (pair_eval_mean - pair_base_eval_mean), both on TF x the genes the variant and the baseline share, n tasks in brackets

| variant | clean | doublets_20 | damaged_15 |
|---|---|---|---|
| base+batch=center_per_batch | -0.280 [65] | -0.307 [14] | -0.324 [14] |
| base+batch=combat | -0.277 [65] | -0.300 [14] | -0.322 [14] |
| base+cell_qc_thresholds=mad | -0.006 [78] | -0.005 [17] | -0.005 [17] |
| base+cell_qc_thresholds=mad_per_batch | -0.004 [78] | -0.012 [17] | -0.006 [17] |
| base+context_scope=per_cell_type | -0.037 [78] | -0.028 [17] | -0.045 [17] |
| base+context_scope=selected_type | -0.012 [78] | -0.006 [17] | -0.028 [17] |
| base+doublets=scrublet | -0.002 [78] | -0.005 [17] | -0.004 [17] |
| base+gene_filter=min_cells_drop_qc_genes | +0.002 [78] | +0.001 [17] | +0.003 [17] |
| base+hvg=tf_plus_2000 | +0.005 [78] | +0.004 [17] | +0.008 [17] |
| base+hvg=tf_plus_500 | -0.004 [78] | -0.004 [17] | -0.005 [17] |
| base+normalization=pearson_residuals | -0.318 [78] | -0.329 [17] | -0.348 [17] |
| base+sparsity=metacells | -0.028 [78] | -0.041 [17] | -0.032 [17] |

## Selection rules: mean (chosen - baseline) eval, wins/losses vs baseline

Tasks where the baseline itself failed (QC gate refusal or error) are left out of the mean; `+k` counts those where the rule still produced a scored network.

Baseline failed: clean 0/78, doublets_20 0/17, damaged_15 0/17

| rule | clean | doublets_20 | damaged_15 |
|---|---|---|---|
| with reference: selection half, engine pool | +0.058 (33/8) | +0.034 (6/2) | +0.087 (9/0) |
| with reference: selection half, all candidates | +0.119 (72/5) | +0.088 (15/1) | +0.135 (15/1) |
| with reference: selection half, all candidates, judged on shared genes | +0.037 (62/15) | +0.010 (10/6) | +0.032 (13/3) |
| no reference: shipped (stability - depth - batch), engine pool | -0.091 (12/38) | -0.108 (3/10) | -0.101 (4/8) |
| no reference: stability - depth leakage, engine pool | -0.085 (13/38) | -0.108 (3/10) | -0.101 (4/8) |
| no reference: stability - depth leakage, all candidates | -0.100 (22/56) | -0.139 (3/14) | -0.204 (4/13) |
| no reference: stability only, all candidates | -0.185 (18/60) | -0.211 (2/15) | -0.313 (2/15) |

Variants skipped (option unavailable): batch=harmony, normalization=scran

## Task errors

- cxg__10x-3-v3__homo-sapiens__neural-tube__b62f728b__clean: TypeError: Can't implicitly convert non-string objects to strings
- cxg__10x-5-v2__homo-sapiens__cerebrospinal-fluid__0bf30b02__clean: TypeError: Can't implicitly convert non-string objects to strings
