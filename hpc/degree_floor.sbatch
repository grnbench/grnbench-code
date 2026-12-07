#!/bin/bash
#SBATCH --job-name=lm-degree
#SBATCH --partition=stud
#SBATCH --qos=stud
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.out
#
# EXP-20261105-LM-1: benchmarks/degree_floor.py run on a registered run's kept artifacts.
#   sbatch --export=ALL,RUN=$HOME/grnbench_artifacts_LM/EXP-20261002-LM-1,OUT=$HOME/lm_runs/EXP-20261105-LM-1,GRNBENCH_CISTARGET_DIR=$HOME/grnbench_data_lm1/cistarget hpc/degree_floor.sbatch
# Optional: MODELS='a+b' (sbatch --export splits on ','), TASKS='t1+t2', G1_TOL (default 1e-9), COMMITTED (default C6), EXPERIMENT. Resumable: finished datasets are skipped.
set -uo pipefail
export PYTHONUTF8=1 PYTHONWARNINGS=ignore OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
REPO_DIR="${REPO_DIR:-$SLURM_SUBMIT_DIR}"
source "${CONDA_SH:-/software/miniconda3/etc/profile.d/conda.sh}" && conda activate "${ENV_NAME:-grnbench}" || exit 1
cd "$REPO_DIR" || exit 1
export PYTHONPATH="$REPO_DIR/src${PYTHONPATH:+:$PYTHONPATH}"
mkdir -p "${OUT:?set OUT}"
[ -f GIT_COMMIT ] && cp GIT_COMMIT "$OUT/CODE_COMMIT"
echo "code $(cat GIT_COMMIT 2>/dev/null || echo unknown)  python $(python --version 2>&1)  node $(hostname)"
EXTRA=()
[ -n "${MODELS:-}" ] && EXTRA+=(--models "${MODELS//+/,}")
[ -n "${TASKS:-}" ] && EXTRA+=(--tasks "${TASKS//+/,}")
[ -n "${G1_TOL:-}" ] && EXTRA+=(--g1-tol "$G1_TOL")
python benchmarks/degree_floor.py run --run "${RUN:?set RUN}" --committed "${COMMITTED:-benchmarks/results/EXP-20261002-LM-1}" \
       --experiment "${EXPERIMENT:-EXP-20261105-LM-1}" --out "$OUT" --jobs "${SLURM_CPUS_PER_TASK:-8}" ${EXTRA[@]+"${EXTRA[@]}"}
