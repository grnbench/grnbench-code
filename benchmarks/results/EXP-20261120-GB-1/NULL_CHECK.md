# EXP-20261120-GB-1: V1 and V2 again with independent draws (post hoc; the registered verdicts stand)

`random_baseline`: 20 seeds per dataset. Shuffled truth: 50 shuffles per dataset on the saved edges of pearson_signed,genie3 (datasets of at most 200 genes). Bands as registered: AUPRC / expected random AUPRC in (0.7, 1.4), AUROC in (0.45, 0.55).

| check | family | draws | median ratio | 5th-95th ratio | median AUROC | 5th-95th AUROC | in both bands |
|---|---|---|---|---|---|---|---|
| V1 | beeline_curated | 600 | 0.982 | 0.77-1.32 | 0.501 | 0.352-0.648 | yes |
| V1 | beeline_synthetic | 3600 | 0.929 | 0.628-1.58 | 0.495 | 0.331-0.659 | yes |
| V1 | sergio | 600 | 0.985 | 0.852-1.18 | 0.501 | 0.463-0.539 | yes |
| V1 | sergio_stability | 240 | 0.983 | 0.893-1.14 | 0.498 | 0.468-0.53 | yes |
| V1 | sergio_tflist | 600 | 0.992 | 0.882-1.15 | 0.499 | 0.459-0.537 | yes |
| V2 | beeline_curated | 3000 | 0.96 | 0.708-1.37 | 0.505 | 0.333-0.68 | yes |
| V2 | beeline_synthetic | 18000 | 0.862 | 0.579-1.52 | 0.486 | 0.309-0.664 | yes |
| V2 | sergio | 2500 | 1.01 | 0.774-1.64 | 0.482 | 0.402-0.559 | yes |
| V2 | sergio_stability | 1200 | 0.903 | 0.642-1.69 | 0.376 | 0.278-0.483 | NO |
| V2 | sergio_tflist | 2500 | 1 | 0.783-1.35 | 0.504 | 0.403-0.596 | yes |
| V2b | beeline_curated | 3000 | 0.96 | 0.708-1.37 | 0.505 | 0.333-0.68 | yes |
| V2b | beeline_synthetic | 18000 | 0.906 | 0.584-1.62 | 0.5 | 0.32-0.681 | yes |
| V2b | sergio | 2500 | 0.997 | 0.746-1.39 | 0.504 | 0.397-0.588 | yes |
| V2b | sergio_stability | 1200 | 0.991 | 0.785-1.37 | 0.503 | 0.415-0.584 | yes |
