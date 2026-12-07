# grnbench run - visualization index

## Scores across datasets

- [scores_auprc_ratio_auto.png](scores_auprc_ratio_auto.png) (n = 1 datasets) - built from `rows/*.json (auto/auprc_ratio)`
- [scores_auprc_ratio_baseline.png](scores_auprc_ratio_baseline.png) (n = 1 datasets) - built from `rows/*.json (baseline/auprc_ratio)`
- [scores_epr_auto.png](scores_epr_auto.png) (n = 1 datasets) - built from `rows/*.json (auto/epr)`
- [scores_epr_baseline.png](scores_epr_baseline.png) (n = 1 datasets) - built from `rows/*.json (baseline/epr)`

## Per dataset: cxg__10x-5-v1__homo-sapiens__bone-marrow__965386e9

- [decisions_cxg__10x-5-v1__homo-sapiens__bone-marrow__965386e9.md](decisions_cxg__10x-5-v1__homo-sapiens__bone-marrow__965386e9.md) - built from `decisions.json`
- [pr_cxg__10x-5-v1__homo-sapiens__bone-marrow__965386e9.png](pr_cxg__10x-5-v1__homo-sapiens__bone-marrow__965386e9.png) (n = 20000 edges) - built from `artifacts/cxg__10x-5-v1__homo-sapiens__bone-marrow__965386e9/auto/ctx0`
- [network_cxg__10x-5-v1__homo-sapiens__bone-marrow__965386e9.png](network_cxg__10x-5-v1__homo-sapiens__bone-marrow__965386e9.png) (n = 60 edges) - built from `pearson_motif.tsv.gz`
- [tf_recovery_cxg__10x-5-v1__homo-sapiens__bone-marrow__965386e9.png](tf_recovery_cxg__10x-5-v1__homo-sapiens__bone-marrow__965386e9.png) (n = up to 30 TFs) - built from `artifacts/cxg__10x-5-v1__homo-sapiens__bone-marrow__965386e9/auto`
- [calibration_cxg__10x-5-v1__homo-sapiens__bone-marrow__965386e9.png](calibration_cxg__10x-5-v1__homo-sapiens__bone-marrow__965386e9.png) (n = 20000 edges) - built from `pearson_motif.tsv.gz`
- [motif_lift_cxg__10x-5-v1__homo-sapiens__bone-marrow__965386e9_pearson_signed.png](motif_lift_cxg__10x-5-v1__homo-sapiens__bone-marrow__965386e9_pearson_signed.png) (n = shared TFs) - built from `pearson_signed.tsv.gz vs pearson_motif.tsv.gz`

## Not produced

- Scores across datasets: fewer than 2 datasets with both pearson_motif and pearson_signed scored (from rows/*.json (pearson_motif vs pearson_signed))
- Per dataset: cxg__10x-5-v1__homo-sapiens__bone-marrow__965386e9: no stability figure (fewer than 2 contexts with edges)
- Per dataset: cxg__10x-5-v1__homo-sapiens__bone-marrow__965386e9: no QC/embeddings (no tasks.json path for the raw data)
