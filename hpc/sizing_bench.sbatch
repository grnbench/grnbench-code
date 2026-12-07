#!/bin/bash
#SBATCH --job-name=gb-sizing
#SBATCH --partition=stud
#SBATCH --qos=stud
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.out
#
# Step 1 of EXP-20261202-GB-1: size every method alone.  One `real_bench.py run` per method and sizing dataset, both
# arms, with --keep-artifacts (as the main run), each under `timeout`, PAR at a time (default 8), one thread each and
# each pinned to its own CPU of the allocation (the CPU list is read from the job's own affinity), fastest methods
# first (a guess; it only changes the order of scheduling).  Rows go to $OUT/sizing/<method>/ds<i>/ ; each run's exit
# status, wall seconds and limit are appended to $OUT/sizing/runs.tsv, also when the limit is hit (timeout exits 124).
# Resumable: a run whose last line in runs.tsv is exit 0, 124, or 137 at or after the limit, and whose folder still
# exists, is not repeated (to repeat a method's sizing, delete its folder; the last line per method and dataset counts).
# A run that could not reach its limit before the job's wall time is not started ("defer"): resubmit.
#
#   python benchmarks/real_bench.py plan --data-root $S --out $OUT/sizing/real_tasks.json     # 2 sizing datasets
#   bash hpc/hpc.sh submit "--export=ALL,ENV_NAME=...,REPO_DIR=\$HOME/...,OUT=\$HOME/...,TASKS=...,REFS=...,GRNBENCH_ARACNE3_BIN=...,GRNBENCH_CISTARGET_DIR=...,TMPDIR=\$HOME/gb_tmp hpc/sizing_bench.sbatch"
#   python benchmarks/results/EXP-20261202-GB-1/sizing_decision.py $OUT/sizing
#
# Variables: OUT, TASKS, REFS, REPO_DIR, ENV_NAME (as engine_bench.sbatch); N_DATASETS (2); LIMIT_SECONDS (16200); PAR (8);
# ONLY_METHODS (names joined by '+', for a short smoke job); WALL_SECONDS (86400) and MARGIN_SECONDS (300) for the
# deadline guard; DRY_RUN=1 prints the commands and nothing else (no conda, nothing written); PREFLIGHT=0 and
# ALLOW_UNPINNED=1 exist for tests with stubs only; CPU_LIST overrides the affinity (tests).
# 56 runs of up to 4 h 30 min, 8 at a time, can need more than one 24 h job: submit again, finished runs are skipped.
set -uo pipefail
export PYTHONUTF8=1 PYTHONWARNINGS=ignore OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
JOB_START=$(date +%s)

REPO_DIR="${REPO_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
ENV_NAME="${ENV_NAME:-grnbench}"
CONDA_SH="${CONDA_SH:-/software/miniconda3/etc/profile.d/conda.sh}"
OUT="${OUT:?set OUT to the experiment run folder (sizing rows go to \$OUT/sizing)}"
TASKS="${TASKS:-$OUT/sizing/real_tasks.json}"
REFS="${REFS:-}"
N_DATASETS="${N_DATASETS:-2}"
LIMIT_SECONDS="${LIMIT_SECONDS:-16200}"     # 4 h 30 min per run
PAR="${PAR:-8}"
MAX_ATTEMPTS="${MAX_ATTEMPTS:-1}"
WALL_SECONDS="${WALL_SECONDS:-86400}"
MARGIN_SECONDS="${MARGIN_SECONDS:-300}"
DRY_RUN="${DRY_RUN:-0}"
PREFLIGHT="${PREFLIGHT:-1}"
ALLOW_UNPINNED="${ALLOW_UNPINNED:-0}"
ONLY_METHODS="${ONLY_METHODS:-}"
SIZING="$OUT/sizing"
RUNS="$SIZING/runs.tsv"
WORK="${TMPDIR:-/tmp}/gb_sizing_${SLURM_JOB_ID:-0}"
DEADLINE=$((JOB_START + WALL_SECONDS - MARGIN_SECONDS))

# the 28 registered methods, fastest first (the same 28 as sizing_decision.py; random_baseline is the runner's
# negative control and is scored in every run, so it is not listed)
ALL_METHODS=(spearman_signed pearson_signed bicor propr_rho clr mutual_info pearson_motif motif_prior pearson_cistarget
             wgcna_tom mrnet aracne_dpi pcnet ppcor lasso aracne3 extra_trees random_forest gradient_boosting genie3
             grnboost2 grnboost2_motif grnboost2_cistarget tigress bbsr community regdiffusion regdiffusion_motif)
METHODS=("${ALL_METHODS[@]}")
if [ -n "$ONLY_METHODS" ]; then
  IFS='+' read -ra want <<< "$ONLY_METHODS"
  for w in "${want[@]}"; do
    case " ${ALL_METHODS[*]} " in *" $w "*) ;; *) echo "ONLY_METHODS: unknown method '$w'" >&2; exit 1;; esac
  done
  METHODS=()
  for m in "${ALL_METHODS[@]}"; do case " ${want[*]} " in *" $m "*) METHODS+=("$m");; esac; done
fi

# the CPUs of this job (from its own affinity, e.g. "0-3,8,10-11"), never assumed to be 0-7
cpu_list() {
  local spec="${CPU_LIST:-}" part a b
  if [ -z "$spec" ] && command -v taskset >/dev/null 2>&1; then spec=$(taskset -pc $$ | sed 's/.*: //'); fi
  [ -z "$spec" ] && spec="0-$(($(nproc) - 1))"
  IFS=',' read -ra parts <<< "$spec"
  for part in "${parts[@]}"; do
    case "$part" in
      *-*) a="${part%-*}"; b="${part#*-}"; seq "$a" "$b";;
      *) echo "$part";;
    esac
  done
}
CPUS=($(cpu_list))
if [ "${#CPUS[@]}" -lt "$PAR" ]; then
  echo "only ${#CPUS[@]} CPUs for PAR=$PAR: PAR lowered to ${#CPUS[@]}" >&2
  PAR="${#CPUS[@]}"
fi
echo "nproc $(nproc 2>/dev/null)  affinity $(taskset -pc $$ 2>/dev/null | sed 's/.*: //')  slots ${CPUS[*]:0:$PAR}"

TOTAL=$((${#METHODS[@]} * N_DATASETS))
ITEM_M=(); ITEM_D=()
for m in "${METHODS[@]}"; do for ((i = 0; i < N_DATASETS; i++)); do ITEM_M+=("$m"); ITEM_D+=("$i"); done; done

command_for() {   # method, dataset index, slot
  local m="$1" i="$2" s="$3" pin="taskset -c ${CPUS[$3]} "
  if [ "$DRY_RUN" != 1 ] && ! command -v taskset >/dev/null 2>&1; then pin=""; fi
  local cmd="timeout -k 60 $LIMIT_SECONDS ${pin}python benchmarks/real_bench.py run --tasks $TASKS --index $i --chunk 1"
  [ -n "$REFS" ] && cmd="$cmd --refs $REFS"
  echo "$cmd --out $SIZING/$m/ds$i --models $m --keep-artifacts --jobs 1 --workroot $WORK/${m}_$i --max-attempts $MAX_ATTEMPTS"
}

if [ "$DRY_RUN" = 1 ]; then
  for ((k = 0; k < TOTAL; k++)); do command_for "${ITEM_M[k]}" "${ITEM_D[k]}" $((k % PAR)); done
  exit 0
fi

# shellcheck disable=SC1090
source "$CONDA_SH" && conda activate "$ENV_NAME" || {
  echo "cannot activate conda env '$ENV_NAME' - run: bash hpc/setup_env.sh" >&2; exit 1; }
cd "$REPO_DIR" || { echo "cannot cd to REPO_DIR" >&2; exit 1; }
export PYTHONPATH="$REPO_DIR/src${PYTHONPATH:+:$PYTHONPATH}"
if ! command -v taskset >/dev/null 2>&1 && [ "$ALLOW_UNPINNED" != 1 ]; then
  echo "taskset not found: runs cannot be pinned to one CPU each" >&2; exit 1
fi

if [ "$PREFLIGHT" = 1 ]; then       # fail before any run, not after hours
  case " ${METHODS[*]} " in *" aracne3 "*)
    if [ -z "${GRNBENCH_ARACNE3_BIN:-}" ] || [ ! -x "$GRNBENCH_ARACNE3_BIN" ]; then
      echo "preflight: the ARACNe3 binary (GRNBENCH_ARACNE3_BIN) is not set or not executable" >&2; exit 1
    fi;;
  esac
  if [ -z "${GRNBENCH_CISTARGET_DIR:-}" ] || ! compgen -G "$GRNBENCH_CISTARGET_DIR/*.feather" >/dev/null \
     || ! compgen -G "$GRNBENCH_CISTARGET_DIR/*.tbl" >/dev/null; then
    echo "preflight: GRNBENCH_CISTARGET_DIR has no .feather and .tbl files" >&2; exit 1
  fi
  python -c "import json,sys; p=json.load(open(sys.argv[1])); t=p['tasks'] if isinstance(p,dict) else p; sys.exit(0 if len(t)==int(sys.argv[2]) else 1)" \
    "$TASKS" "$N_DATASETS" || { echo "preflight: $TASKS does not list $N_DATASETS tasks" >&2; exit 1; }
  python -c "import grnbench,os,sys; p=os.path.realpath(grnbench.__file__); r=os.path.realpath(sys.argv[1]); sys.exit(0 if p.startswith(r+os.sep) else 1)" \
    "$REPO_DIR/src" || { echo "preflight: grnbench does not import from $REPO_DIR/src" >&2; exit 1; }
fi

mkdir -p "$SIZING" "$WORK" || { echo "cannot create $SIZING or $WORK" >&2; exit 1; }
trap 'rm -rf "$WORK"' EXIT
[ -f GIT_COMMIT ] && cp GIT_COMMIT "$OUT/CODE_COMMIT"
if [ ! -f "$RUNS" ]; then
  printf 'method\tdataset\texit_status\twall_seconds\tlimit_seconds\n' > "$RUNS" || { echo "cannot write $RUNS" >&2; exit 1; }
fi
: > "$WORK/bad" || exit 1
echo "code $(cat GIT_COMMIT 2>/dev/null || echo unknown)  python $(python --version 2>&1)  runs $TOTAL  parallel $PAR  limit ${LIMIT_SECONDS}s  deadline in $((DEADLINE - $(date +%s)))s"

done_already() {   # method, dataset index: last line exit 0, 124, or 137 at or after the limit, and the folder exists
  [ -d "$SIZING/$1/ds$2" ] || return 1
  awk -F'\t' -v m="$1" -v d="$2" 'NR > 1 && NF >= 4 && $1 == m && $2 == d { st = $3; w = $4; l = ($5 == "" ? 16200 : $5); f = 1 }
    END { if (!f) exit 1; exit !(st == 0 || st == 124 || (st == 137 && w + 0 >= l + 0)) }' "$RUNS"
}

run_one() {   # method, dataset index, slot
  local m="$1" i="$2" s="$3" t0 t1 st wall
  mkdir -p "$SIZING/$m/ds$i" || { echo "$m ds$i: cannot create folder" >> "$WORK/bad"; return; }
  t0=$(date +%s)
  $(command_for "$m" "$i" "$s") > "$SIZING/$m/ds$i/run.log" 2>&1
  st=$?
  t1=$(date +%s)
  wall=$((t1 - t0))
  printf '%s\t%s\t%s\t%s\t%s\n' "$m" "$i" "$st" "$wall" "$LIMIT_SECONDS" >> "$RUNS"
  if [ "$st" != 0 ] && [ "$st" != 124 ] && ! { [ "$st" = 137 ] && [ "$wall" -ge "$LIMIT_SECONDS" ]; }; then
    echo "$m ds$i: exit status $st after ${wall}s" >> "$WORK/bad"
  fi
  rm -rf "$WORK/${m}_$i"
}

worker() {   # slot s runs the items k = s, s + PAR, ... one after the other, on its own CPU
  local s="$1" k m i now
  for ((k = s; k < TOTAL; k += PAR)); do
    m="${ITEM_M[k]}"; i="${ITEM_D[k]}"
    if done_already "$m" "$i"; then echo "skip $m ds$i (already recorded)"; continue; fi
    now=$(date +%s)
    if [ $((now + LIMIT_SECONDS + 60)) -gt "$DEADLINE" ]; then
      echo "defer $m ds$i (could not reach its limit before the job's wall time; resubmit)"; continue
    fi
    echo "start $m ds$i on CPU ${CPUS[s]}"
    run_one "$m" "$i" "$s"
  done
}

for ((s = 0; s < PAR; s++)); do worker "$s" & done
wait
if [ -s "$WORK/bad" ]; then
  echo "runs that ended with a status other than 0 or over the limit:" >&2
  cat "$WORK/bad" >&2
  exit 1
fi
echo "done; runs recorded in $RUNS"
exit 0
