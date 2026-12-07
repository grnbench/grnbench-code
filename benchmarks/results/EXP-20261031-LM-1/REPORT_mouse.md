# EXP-20261031-LM-1: D-030 convergence on vs off, Pearson motif lift (n = 5 mouse C6 datasets)

Null control (harness without snapshot) vs off, max |diff| over every score: 0 (PASS)

| endpoint | arm | mean off | mean on | on - off [95% CI] | p (on > off) | p (on < off) | datasets up / down | reading |
|---|---|---|---|---|---|---|---|---|
| lift auprc_ratio | auto | +0.1886 | +0.1595 | -0.0291 [-0.0523, -0.0059] | 0.987 | 0.0127 | 0 / 5 | changes beyond the margin |
| pearson_signed auprc_ratio | auto | +1.4996 | +1.4996 | +0.0000 (no variance) | | | 0 / 0 | zero_variance_unresolved |
| lift auprc_ratio | baseline | +0.1941 | +0.1634 | -0.0307 [-0.0518, -0.0097] | 0.992 | 0.00771 | 0 / 5 | changes beyond the margin |
| pearson_signed auprc_ratio | baseline | +1.5032 | +1.5032 | +0.0000 (no variance) | | | 0 / 0 | zero_variance_unresolved |
| lift epr | auto | +0.2119 | +0.1615 | -0.0505 [-0.1492, +0.0483] | 0.886 | 0.114 | 1 / 3 | interval includes 0 |
| pearson_signed epr | auto | +2.6255 | +2.6255 | +0.0000 (no variance) | | | 0 / 0 | zero_variance_unresolved |
| lift epr | baseline | +0.3429 | +0.2996 | -0.0432 [-0.1548, +0.0683] | 0.829 | 0.171 | 1 / 3 | interval includes 0 |
| pearson_signed epr | baseline | +2.6392 | +2.6392 | +0.0000 (no variance) | | | 0 / 0 | zero_variance_unresolved |

Per dataset (auto arm, AUPRC ratio):

| dataset | genes in cisTarget off | on | lift off | lift on | on - off | eval edges off | on |
|---|---|---|---|---|---|---|---|
| autopod-skin__1398f3a9 | 875 | 919 | +0.2699 | +0.2490 | -0.0209 | 14109 | 14109 |
| autopod-skin__5bc26721 | 795 | 843 | +0.3229 | +0.2630 | -0.0599 | 14109 | 14109 |
| ovary__c32b7e3d | 1009 | 1043 | -0.0016 | -0.0328 | -0.0312 | 11807 | 11807 |
| primary-motor-cortex__4ec57620 | 943 | 980 | +0.2215 | +0.2108 | -0.0107 | 14045 | 14045 |
| brown-adipose-tissue__8f1bc86b | 1082 | 1138 | +0.1303 | +0.1076 | -0.0226 | 13493 | 13493 |

Positive control: genes newly in cisTarget, median 5.0% (range 3.4-6.0%) of the genes already in it.
Context: off at this code vs the committed C6 rows, max |diff| 0.00268 (main's #86 changes the correlation matrix; not a gate).
