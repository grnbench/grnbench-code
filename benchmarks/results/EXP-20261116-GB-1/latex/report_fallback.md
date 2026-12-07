# EXP-20261116-GB-1: report (text fallback, no TeX engine found)

- experiment: EXP-20261116-GB-1
- type: exploratory (a completion of EXP-20261022-GB-1; it does not feed a headline claim)
- owner: GB (agent-prepared)   issue: #273   registered: 2026-11-16 (the commit that adds this file, before the job is submitted)
- datasets (rows): 1
- models: pearson_motif, pearson_signed
- arms: auto, baseline
- code: branch `gb/c8-complete-120` = the C8 run commit `7e4bcb6` + `17f56c2` (the 5 lines of `src/grnbench/pipeline.py` of #171 as on `main`, and its test, appended to `tests/test_features_pipeline.py`; the docs of that squash commit are not taken) + the commit that adds this record. Nothing else differs from `7e4bcb6`. `hpc/hpc.sh sync` writes the commit to `GIT_COMMIT`; the job copies it into the results as `CODE_COMMIT`. At `17f56c2`, `python -m pytest -q -p no:cacheprovider tests/test_features_pipeline.py`: 13 passed (Windows, Python 3.11, venv from the lock).
- code commit (run folder): b362247f86f0ab2ca212faae172b7b4d16d8c6b3
- environment: conda env `grnbench` on the cluster (the one of C8), Python 3.11, `requirements/lock-py311.txt`; no extra packages.
- machine: Bocconi HPC, partition/QOS `stud`, 8 CPUs, one job.
- run folder: EXP-20261116-GB-1
- generated: 2026-11-18 17:23
