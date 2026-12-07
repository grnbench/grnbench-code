# EXP-20261025-GB-1: plan A/B of `main` vs #161 + #162 + #163 on the cluster's real datasets

Record: [EXP-20261025-GB-1](../../../experiments/EXP-20261025-GB-1.md) (exploratory; plans and cleaned
matrices only, no model, no score). One Bocconi HPC job (Slurm 718092) ran `hpc/plan_ab.sbatch`
(`list`, `run`, `execute`, `compare`) with the main tree `CODE_COMMIT_main` and the new tree
`CODE_COMMIT_new`.

| file | what | how it was made |
|---|---|---|
| `COMPARE.md`, `compare.json` | the report and its data (`compare.json` is about 0.75 MB; per context both trees ran, both trees' status, shape and sha256 of X, `var_names` and `obs_names` are in `execute.shared`) | regenerated from the unchanged fetched rows with this PR's `benchmarks/plan_ab.py`: `python benchmarks/plan_ab.py compare --out <a copy of the fetched OUT>`, on 2026-10-25 and again on 2026-10-26 (record section 3, deviations 2026-10-25 and 2026-10-26: the classifier was extended after the run, then after review) |
| `COMPARE_job718092.md` | the job's own report, unchanged (17 datasets with UNEXPLAINED differences) | written by the job's last step, `plan_ab.py compare` at `CODE_COMMIT_main`, copied byte for byte (including the blank line at its end, which that version of the code wrote) |
| `CODE_COMMIT_main`, `CODE_COMMIT_new` | the two trees the job ran | written by the job |
| `datasets.json` | every dataset the job listed, with file size and `~/...` path | written by the job's `run` step |
| `SHA256SUMS` | sha256 of every file under `rows/` and `exec/` (580 run rows, 30 execute rows) | computed on the fetched copy; on the cluster, `cd ~/gb_runs/EXP-20261025-GB-1 && sha256sum -c SHA256SUMS` checks them |

Not here: the rows themselves (`rows/main`, `rows/new`, `exec/main`, `exec/new`, about 9 MB) and the
per-child logs (`logs/run`, `logs/execute`): they stay on GB's cluster account in
`~/gb_runs/EXP-20261025-GB-1`. The Slurm log of the job was not fetched: `sbatch` writes it to
`logs/gb-plan-ab_718092.out` below the folder the job was submitted from (the main-tree checkout,
record section 2). No data file and no processed matrix left the cluster.

Check before trusting a rerun of `compare`: run with the job's own code on the same rows, it reprints
`COMPARE_job718092.md` and the job's `compare.json` byte for byte (checked on 2026-10-25 on Windows
apart from line endings, which this PR's code now writes as LF on every OS).
