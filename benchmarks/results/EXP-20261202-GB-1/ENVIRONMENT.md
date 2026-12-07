# Environment of EXP-20261202-GB-1 (measured 2026-12-02): conda env `grnbench-lm1repro` against `requirements/lock-py311.txt`

Python 3.11.17. Lock: 132 packages; environment: 129 packages.

## In the lock, missing in the environment (9)
- colorama==0.4.6 (Windows only, marker in the lock: not a real gap)
- hatchling==1.32.4
- loompy==3.0.8
- numpy-groupies==0.16.8
- pathspec==1.1.1
- setuptools==84.2.1
- tomlkit==0.15.1
- trove-classifiers==2026.9.21.13
- wheel==0.48.0

## In the environment, not in the lock (6)
- an editable install of grnbench from another code copy (`~/grnbench-lm1-repro`); the job files set
  `PYTHONPATH=$REPO_DIR/src`, so the code that runs is the one in `~/grnbench-gb1/src`
- filelock 4.0.3
- pexpect 4.9.0
- ptyprocess 0.7.0
- regdiffusion 0.2.3 (the lock header's optional install line)
- torch 2.14.0+cpu (the lock header's optional install line)

## Different version (5), lock -> environment
- certifi: 2026.11.20 -> 2026.7.22
- msgpack: 1.2.4 -> 1.2.2
- pillow: 13.0.0 -> 12.3.0
- streamlit: 1.67.0 -> 1.64.0
- tornado: 6.6.1 -> 6.5.10

The numerical packages (numpy, scipy, pandas, scikit-learn, scanpy, anndata, arboreto) are identical to the lock.
The packages missing or different are interface, packaging or Windows-only libraries that a `real_bench` run does not use.
