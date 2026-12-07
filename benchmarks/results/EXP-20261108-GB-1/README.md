# EXP-20261108-GB-1: plan A/B of `main` before and after #187 (D-038) on the cluster's real datasets

Record: [EXP-20261108-GB-1](../../../experiments/EXP-20261108-GB-1.md) (exploratory; plans only, no model,
no score). One Bocconi HPC job (Slurm 746921) ran `hpc/plan_ab.sbatch` (`list`, `run`, `execute`, `compare`)
with the main tree `CODE_COMMIT_main` (before #187) and the new tree `CODE_COMMIT_new` (after #187).

| file | what | how it was made |
|---|---|---|
| `COMPARE.md`, `compare.json` | the report and its data (293 datasets, all identical) | written by the job's last step, `plan_ab.py compare` at `CODE_COMMIT_main`, copied byte for byte |
| `CODE_COMMIT_main`, `CODE_COMMIT_new` | the two trees the job ran | written by the job |
| `datasets.json` | every dataset the job listed, with file size and `~/...` path | written by the job's `list`/`run` step |
| `SHA256SUMS` | sha256 of every file under `rows/` (586 run rows, 293 per tree; no execute rows, because no plan differs) | computed on the fetched copy |
| `rows_check.py`, `rows_check.txt` | which `grnbench` file each tree imported, exact equality of facts and plans between the trees, and the plans of the 23 datasets that sit in two roots (added 2026-11-10) | the script was run on the fetched copy of the rows; the text is its output, counts only |

Not here: the rows themselves (`rows/main`, `rows/new`, about 8 MB) and the per-child logs (`logs/run`): they
stay on GB's cluster account in `~/gb_runs/EXP-20261108-GB-1`. The Slurm log of the job
(`logs/gb-plan-ab_746921.out`, below the main-tree checkout `~/grnbench-b1-before`) was not fetched. No data
file and no processed matrix left the cluster.
