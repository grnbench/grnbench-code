| decision | value | reason |
|---|---|---|
| identifier_mapping | ensembl_to_symbol | rules recommendation |
| cell_calling | as_provided | rules recommendation |
| ambient_rna | none | rules recommendation |
| cell_qc_thresholds | mad | rules recommendation |
| doublets | scrublet | rules recommendation |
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
| warning (baseline) | - | ambient_rna: best option 'DecontX' is unavailable (missing: r:celda); using 'none'. |
| warning (baseline) | - | doublets: best option 'scDblFinder' is unavailable (missing: r:scDblFinder); using 'none'. |
| warning (baseline) | - | pseudotime: best option 'Diffusion pseudotime' is unavailable (planned in grnbench, not implemented yet); using 'none'. |
| candidate (rules) | recommended | chosen for the rules arm |
| warning (rules) | - | ambient_rna: best option 'DecontX' is unavailable (missing: r:celda); using 'none'. |
| warning (rules) | - | doublets: best option 'scDblFinder' is unavailable (missing: r:scDblFinder); using 'scrublet'. |
| warning (rules) | - | pseudotime: best option 'Diffusion pseudotime' is unavailable (planned in grnbench, not implemented yet); using 'none'. |
| candidate (auto) | baseline | chosen for the auto arm |
| warning (auto) | - | ambient_rna: best option 'DecontX' is unavailable (missing: r:celda); using 'none'. |
| warning (auto) | - | doublets: best option 'scDblFinder' is unavailable (missing: r:scDblFinder); using 'none'. |
| warning (auto) | - | pseudotime: best option 'Diffusion pseudotime' is unavailable (planned in grnbench, not implemented yet); using 'none'. |
| candidate (auto_noref) | baseline | chosen for the auto_noref arm |
| warning (auto_noref) | - | ambient_rna: best option 'DecontX' is unavailable (missing: r:celda); using 'none'. |
| warning (auto_noref) | - | doublets: best option 'scDblFinder' is unavailable (missing: r:scDblFinder); using 'none'. |
| warning (auto_noref) | - | pseudotime: best option 'Diffusion pseudotime' is unavailable (planned in grnbench, not implemented yet); using 'none'. |
| candidate (oracle) | recommended | chosen for the oracle arm |
| warning (oracle) | - | ambient_rna: best option 'DecontX' is unavailable (missing: r:celda); using 'none'. |
| warning (oracle) | - | doublets: best option 'scDblFinder' is unavailable (missing: r:scDblFinder); using 'scrublet'. |
| warning (oracle) | - | pseudotime: best option 'Diffusion pseudotime' is unavailable (planned in grnbench, not implemented yet); using 'none'. |
