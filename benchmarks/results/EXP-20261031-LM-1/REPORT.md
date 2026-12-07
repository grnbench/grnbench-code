# EXP-20261031-LM-1: D-030 convergence on vs off, Pearson motif lift (n = 15 human C6 datasets)

Null control (harness without snapshot) vs off, max |diff| over every score: 0 (PASS)

| endpoint | arm | mean off | mean on | on - off [95% CI] | p (on > off) | p (on < off) | datasets up / down | reading |
|---|---|---|---|---|---|---|---|---|
| lift auprc_ratio | auto | +0.2081 | +0.1834 | -0.0247 [-0.0313, -0.0180] | 1 | 7.3e-07 | 0 / 15 | changes beyond the margin |
| pearson_signed auprc_ratio | auto | +1.3459 | +1.3459 | +0.0000 (no variance) | | | 0 / 0 | zero_variance_unresolved |
| lift auprc_ratio | baseline | +0.1979 | +0.1780 | -0.0199 [-0.0252, -0.0146] | 1 | 6.16e-07 | 0 / 15 | changes beyond the margin |
| pearson_signed auprc_ratio | baseline | +1.3104 | +1.3104 | +0.0000 (no variance) | | | 0 / 0 | zero_variance_unresolved |
| lift epr | auto | +0.0679 | +0.0116 | -0.0564 [-0.0958, -0.0169] | 0.996 | 0.00419 | 1 / 11 | interval excludes 0 |
| pearson_signed epr | auto | +2.1706 | +2.1706 | +0.0000 (no variance) | | | 0 / 0 | zero_variance_unresolved |
| lift epr | baseline | +0.0945 | +0.0458 | -0.0487 [-0.0808, -0.0167] | 0.997 | 0.00286 | 2 / 10 | interval excludes 0 |
| pearson_signed epr | baseline | +2.0479 | +2.0479 | +0.0000 (no variance) | | | 0 / 0 | zero_variance_unresolved |

Per dataset (auto arm, AUPRC ratio):

| dataset | genes in cisTarget off | on | lift off | lift on | on - off | eval edges off | on |
|---|---|---|---|---|---|---|---|
| breast__44941fdb | 903 | 973 | +0.2367 | +0.1848 | -0.0519 | 10158 | 10158 |
| cortex-of-kidney__2fc9c59f | 911 | 948 | +0.1805 | +0.1563 | -0.0242 | 13488 | 13488 |
| duodenum__ee195b7d | 907 | 957 | +0.4017 | +0.3597 | -0.0420 | 13355 | 13355 |
| entorhinal-cortex__f9ad5649 | 966 | 1011 | +0.2371 | +0.2184 | -0.0187 | 13469 | 13469 |
| kidney__4c6f9f26 | 974 | 1017 | +0.2062 | +0.1884 | -0.0178 | 13488 | 13488 |
| peripheral-zone-of-prostate__ea426edb | 1015 | 1056 | +0.0916 | +0.0760 | -0.0156 | 12267 | 12267 |
| superior-frontal-gyrus__1492eb6b | 846 | 892 | +0.3835 | +0.3547 | -0.0288 | 13469 | 13469 |
| chest-wall__743473de | 1032 | 1073 | +0.1674 | +0.1453 | -0.0221 | 13459 | 13459 |
| colon__4269074c | 983 | 1021 | +0.1415 | +0.1183 | -0.0232 | 13457 | 13457 |
| liver__ef0d813e | 1006 | 1054 | +0.0142 | -0.0184 | -0.0325 | 13459 | 13459 |
| respiratory-airway__b25f3834 | 913 | 965 | +0.2187 | +0.1820 | -0.0368 | 13496 | 13496 |
| retina__d95ab381 | 766 | 788 | +0.4527 | +0.4389 | -0.0138 | 13515 | 13515 |
| telencephalon__6fc37633 | 828 | 850 | +0.1808 | +0.1573 | -0.0235 | 13499 | 13499 |
| brain__00f15b43 | 989 | 1017 | +0.0896 | +0.0800 | -0.0096 | 13415 | 13415 |
| brain__5662e542 | 971 | 1003 | +0.1193 | +0.1097 | -0.0096 | 13415 | 13415 |

Positive control: genes newly in cisTarget, median 4.1% (range 2.7-7.8%) of the genes already in it.
Context: off at this code vs the committed C6 rows, max |diff| 0.00285 (main's #86 changes the correlation matrix; not a gate).
