# Sizing decision (rule (d))

- larger sizing dataset: cxg__10x-3-v2__mus-musculus__spinal-cord__989a76f9
- P = 131.4 s; T before = 10616.0 s; T after = 10616.0 s; budget 4 h

## Not run at default settings: too slow (0)
- none

## Availability, to investigate before the main job (0)
- none

## Budget table (seconds over both arms, larger dataset; a combined method net of its base)
- genie3: 7261.7 (standalone 7261.7)
- random_forest: 729.6 (standalone 729.6)
- extra_trees: 660.7 (standalone 660.7)
- regdiffusion: 591.2 (standalone 591.2)
- gradient_boosting: 573.6 (standalone 573.6)
- grnboost2: 85.5 (standalone 85.5)
- community: 83.6 (standalone 83.6)
- aracne3: 79.4 (standalone 79.4)
- tigress: 76.6 (standalone 76.6)
- pearson_cistarget: 63.9 (standalone 66.3)
- grnboost2_cistarget: 54.4 (standalone 139.9)
- bbsr: 50.5 (standalone 50.5)
- clr: 49.3 (standalone 49.3)
- pcnet: 46.8 (standalone 46.8)
- lasso: 26.1 (standalone 26.1)
- aracne_dpi: 8.7 (standalone 8.7)
- mrnet: 8.3 (standalone 8.3)
- mutual_info: 7.9 (standalone 7.9)
- ppcor: 5.9 (standalone 5.9)
- motif_prior: 4.6 (standalone 4.6)
- spearman_signed: 3.0 (standalone 3.0)
- bicor: 2.6 (standalone 2.6)
- wgcna_tom: 2.6 (standalone 2.6)
- pearson_signed: 2.4 (standalone 2.4)
- propr_rho: 2.4 (standalone 2.4)
- pearson_motif: 2.2 (standalone 4.6)
- grnboost2_motif: 1.0 (standalone 86.5)
- regdiffusion_motif: 0.0 (standalone 537.0)

## Removed for the budget (0)
- none

## Final: 28 methods

MODELS=spearman_signed+pearson_signed+mutual_info+clr+aracne3+ppcor+lasso+random_forest+genie3+grnboost2+regdiffusion+motif_prior+pearson_motif+grnboost2_motif+regdiffusion_motif+pearson_cistarget+grnboost2_cistarget+bicor+wgcna_tom+propr_rho+aracne_dpi+mrnet+tigress+bbsr+pcnet+extra_trees+gradient_boosting+community
