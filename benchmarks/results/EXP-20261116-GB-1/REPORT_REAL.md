# Engine mass test on real datasets - 1 planned datasets

- completed without a top-level error: 1
- with a requested-model reference score: 1
- completed without a requested-model score: 0
- refused as expected (not raw counts): 0
- permanent errors: 0
- missing or retryable: 0
- doublet calling fell back to the heuristic (scrublet failed) in 0/1 datasets (baseline or auto arm)

## Detection vs curated metadata

| check | n | correct |
|---|---|---|
| organism | 1 | 100% |
| technology | 1 | 100% |

## Reference recovery (CollecTRI evaluation half, AUPRC ratio; 1 = random)

| model | n | auto > baseline | auto = baseline | mean auto | mean baseline | mean rules |
|---|---|---|---|---|---|---|
| pearson_signed | 1 | 0% | 100% | 1.60 | 1.60 | 2.02 |
| spearman_signed | 1 | 0% | 100% | 1.67 | 1.67 | 2.05 |
| clr | 1 | 0% | 100% | 1.48 | 1.48 | 1.46 |

## Models (CollecTRI evaluation half; unit = dataset)

### AUPRC ratio (1 = random)

| model | n | mean auto | median auto | mean baseline | auto > baseline | s per dataset (auto) |
|---|---|---|---|---|---|---|
| pearson_motif | 1 | 1.882 | 1.882 | 1.882 | 0/1 | 2 |
| pearson_signed | 1 | 1.599 | 1.599 | 1.599 | 0/1 | 1 |

### EPR (1 = random)

| model | n | mean auto | median auto | mean baseline | auto > baseline | s per dataset (auto) |
|---|---|---|---|---|---|---|
| pearson_motif | 1 | 3.054 | 3.054 | 3.054 | 0/1 | 2 |
| pearson_signed | 1 | 2.964 | 2.964 | 2.964 | 0/1 | 1 |

### Per dataset, AUPRC ratio (auto pipeline)

| dataset | pearson_signed | pearson_motif |
|---|---|---|
| 10x-5-v1__homo-sapiens__bone-marrow__965386e9 | 1.60 | 1.88 |

## Per dataset

| dataset | truth | detected | ref edges | outcome | Pearson auto/base | CLR auto/base | s |
|---|---|---|---|---|---|---|---|
| cxg__10x-5-v1__homo-sapiens__bone-marrow__965386e9 | 10x 5' v1 human | umi human | 24394 | ok, scored | 1.60/1.60 | 1.48/1.48 | 4124.1 |
