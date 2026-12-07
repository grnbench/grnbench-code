#!/bin/bash
#SBATCH --job-name=gb-plan-ab
#SBATCH --partition=stud
#SBATCH --qos=stud
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.out
#
# Plan A/B of two code trees on every real dataset of the given roots (EXP-20261025-GB-1): one job runs
# `benchmarks/plan_ab.py run` (both trees, interleaved, largest files first), then `execute` (both trees,
# only where the with-TF plans differ), then `compare`. No model, no score. Each dataset runs in a fresh
# child interpreter that imports grnbench from the tree's src/ first; rows are resumable, so resubmitting
# the same command only runs what is missing. --mem and --time on the command line override the headers.
#
#   MAIN_DIR  checkout whose benchmarks/plan_ab.py runs and whose src/ is the "main" tree
#   NEW_DIR   checkout whose src/ is the "new" tree (only src/ is used)
#   OUT       results folder (rows/, exec/, logs/, compare.json, COMPARE.md, CODE_COMMIT_main/new)
#   ROOTS     NAME=DATA_ROOT:REFS_DIR entries separated by spaces or '+' (sbatch --export splits on ',')
#   WORKERS   child processes at once (default: CPUs of the job)
#   BIG_MB    files above this many MB run one at a time (default 1000)
#   MAX_RUNNING_MB  files running at once total at most this many MB (default 0 = no limit)
#   TIMEOUT / EXEC_TIMEOUT  seconds per child in run / execute (default 7200 / 14400)
#   EXEC_WORKERS / EXEC_MAX_RUNNING_MB  the same two limits for execute (default: WORKERS / MAX_RUNNING_MB)
#   EXEC_MAX  execute at most this many differing datasets, largest first (default 0 = all)
#
#   sbatch --mem=64G --time=24:00:00 --export=ALL,MAIN_DIR=$HOME/grnbench-planab-main,NEW_DIR=$HOME/grnbench-planab-new,OUT=$HOME/gb_runs/EXP-20261025-GB-1,WORKERS=8,BIG_MB=1000,MAX_RUNNING_MB=3000,EXEC_MAX_RUNNING_MB=2000,ROOTS=lm2repro=$HOME/grnbench_data_lm2repro:$HOME/grnbench_data_lm2repro/references+... \
#          hpc/plan_ab.sbatch
#   (the full ROOTS of EXP-20261025-GB-1 are in its record, section 2)
set -uo pipefail
export PYTHONUTF8=1 PYTHONWARNINGS=ignore PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
unset PYTHONPATH        # each child puts its own tree first; the parent never imports grnbench

ENV_NAME="${ENV_NAME:-grnbench}"
CONDA_SH="${CONDA_SH:-/software/miniconda3/etc/profile.d/conda.sh}"
MAIN_DIR="${MAIN_DIR:?set MAIN_DIR to the main tree checkout (it holds benchmarks/plan_ab.py)}"
NEW_DIR="${NEW_DIR:?set NEW_DIR to the new tree checkout}"
OUT="${OUT:?set OUT to the results folder}"
ROOTS="${ROOTS:?set ROOTS to NAME=DATA_ROOT:REFS_DIR entries}"
MAIN_DIR="${MAIN_DIR/#\~/$HOME}"; NEW_DIR="${NEW_DIR/#\~/$HOME}"; OUT="${OUT/#\~/$HOME}"
WORKERS="${WORKERS:-${SLURM_CPUS_PER_TASK:-8}}"
BIG_MB="${BIG_MB:-1000}"
MAX_RUNNING_MB="${MAX_RUNNING_MB:-0}"
TIMEOUT="${TIMEOUT:-7200}"
EXEC_TIMEOUT="${EXEC_TIMEOUT:-14400}"
EXEC_WORKERS="${EXEC_WORKERS:-$WORKERS}"
EXEC_MAX_RUNNING_MB="${EXEC_MAX_RUNNING_MB:-$MAX_RUNNING_MB}"
EXEC_MAX="${EXEC_MAX:-0}"
for d in "$MAIN_DIR" "$NEW_DIR"; do
  [ -d "$d/src/grnbench" ] || { echo "no src/grnbench under $d" >&2; exit 1; }
done
[ -f "$MAIN_DIR/benchmarks/plan_ab.py" ] || { echo "no benchmarks/plan_ab.py under $MAIN_DIR" >&2; exit 1; }

# shellcheck disable=SC1090
source "$CONDA_SH" && conda activate "$ENV_NAME" || {
  echo "cannot activate conda env '$ENV_NAME' - run: bash hpc/setup_env.sh" >&2; exit 1; }

commit_of() { cat "$1/GIT_COMMIT" 2>/dev/null || git -C "$1" rev-parse HEAD 2>/dev/null || echo unknown; }
mkdir -p "$OUT"
commit_of "$MAIN_DIR" > "$OUT/CODE_COMMIT_main"
commit_of "$NEW_DIR" > "$OUT/CODE_COMMIT_new"
cd "$OUT" || exit 1
# Bash before 4.4 (macOS ships 3.2) calls an empty array unbound under `set -u` and stops: every array
# expansion below is guarded as ${NAME[@]+...}, which expands to nothing for an empty array.
ROOT_ARGS=()
for r in ${ROOTS//+/ }; do ROOT_ARGS+=(--root "$r"); done
SCRIPT="$MAIN_DIR/benchmarks/plan_ab.py"
echo "node $(hostname)  cpus ${SLURM_CPUS_PER_TASK:-?}  workers $WORKERS/$EXEC_WORKERS  big_mb $BIG_MB" \
     "max_running_mb $MAX_RUNNING_MB/$EXEC_MAX_RUNNING_MB  timeout $TIMEOUT/$EXEC_TIMEOUT  exec_max $EXEC_MAX"
echo "main $(cat "$OUT/CODE_COMMIT_main")  new $(cat "$OUT/CODE_COMMIT_new")  python $(python --version 2>&1)"
echo "roots: ${ROOTS//+/ }"

python "$SCRIPT" list ${ROOT_ARGS[@]+"${ROOT_ARGS[@]}"} --big-mb "$BIG_MB"
python "$SCRIPT" run --src "$MAIN_DIR/src" --tag main --src "$NEW_DIR/src" --tag new ${ROOT_ARGS[@]+"${ROOT_ARGS[@]}"} \
       --out "$OUT" --workers "$WORKERS" --big-mb "$BIG_MB" --max-running-mb "$MAX_RUNNING_MB" --timeout "$TIMEOUT"
s_run=$?
EXTRA=()
[ "$EXEC_MAX" != 0 ] && EXTRA+=(--max "$EXEC_MAX")
python "$SCRIPT" execute --src-main "$MAIN_DIR/src" --src-new "$NEW_DIR/src" ${ROOT_ARGS[@]+"${ROOT_ARGS[@]}"} \
       --out "$OUT" --workers "$EXEC_WORKERS" --big-mb "$BIG_MB" --max-running-mb "$EXEC_MAX_RUNNING_MB" \
       --timeout "$EXEC_TIMEOUT" ${EXTRA[@]+"${EXTRA[@]}"}
s_exec=$?
python "$SCRIPT" compare --out "$OUT"
s_cmp=$?
rm -rf "$OUT/tmp"
echo "exit codes: run $s_run  execute $s_exec  compare $s_cmp"
[ "$s_run" = 0 ] && [ "$s_exec" = 0 ] && [ "$s_cmp" = 0 ]
