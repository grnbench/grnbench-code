| decision | value | reason |
|---|---|---|
| identifier_mapping | keep | rules recommendation |
| cell_calling | as_provided | rules recommendation |
| ambient_rna | none | rules recommendation |
| cell_qc_thresholds | mad | rules recommendation |
| doublets | none | rules recommendation |
| gene_filter | min_cells | rules recommendation |
| context_scope | pooled | rules recommendation |
| normalization | cpm_log1p | rules recommendation |
| batch | none | rules recommendation |
| confounders | none | rules recommendation |
| sparsity | single_cells | rules recommendation |
| hvg | tf_plus_1000 | rules recommendation |
| regulators | user_file | rules recommendation |
| subsample | none | rules recommendation |
| pseudotime | none | rules recommendation |
| candidate (baseline) | baseline | chosen for the baseline arm |
| candidate (rules) | recommended | chosen for the rules arm |
| candidate (auto) | gene_filter=min_cells_drop_qc_genes | chosen for the auto arm |
| candidate (auto_noref) | baseline | chosen for the auto_noref arm |
| candidate (oracle) | recommended | chosen for the oracle arm |
