# Confirmatory comparisons (CONFIRM_FAMILY)

Primary condition: `clean`; other conditions are secondary. Paired t over datasets, one-sided per direction (each direction its own hypothesis), Holm over the directed hypotheses of each condition. Arms: baseline, noref_shipped, ref_geneset_preserving.

### clean

| A | B | n | excluded | mean A-B | 95% interval | p(A>B) Holm | p(B>A) Holm | supported |
|---|---|---|---|---|---|---|---|---|
| baseline | noref_shipped | 78 | 0 | +0.091 | [+0.054, +0.128] | 7.95e-06 | 1 | baseline |
| ref_geneset_preserving | baseline | 78 | 0 | +0.094 | [+0.066, +0.121] | 4.21e-09 | 1 | ref_geneset_preserving |

### doublets_20

| A | B | n | excluded | mean A-B | 95% interval | p(A>B) Holm | p(B>A) Holm | supported |
|---|---|---|---|---|---|---|---|---|
| baseline | noref_shipped | 17 | 0 | +0.108 | [+0.026, +0.191] | 0.0197 | 1 | baseline |
| ref_geneset_preserving | baseline | 17 | 0 | +0.073 | [+0.027, +0.120] | 0.00816 | 1 | ref_geneset_preserving |

### damaged_15

| A | B | n | excluded | mean A-B | 95% interval | p(A>B) Holm | p(B>A) Holm | supported |
|---|---|---|---|---|---|---|---|---|
| baseline | noref_shipped | 17 | 0 | +0.101 | [-0.013, +0.216] | 0.118 | 1 | unresolved |
| ref_geneset_preserving | baseline | 17 | 0 | +0.136 | [+0.070, +0.202] | 0.000916 | 1 | ref_geneset_preserving |
