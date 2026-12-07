# External Usability Test Protocol: grnbench

**Document Status**: READY FOR INDEPENDENT HUMAN EVALUATION
**Execution Status**: PENDING — NOT EXECUTED (Awaiting real, uninvolved human participant)
**Target Version**: the exact release-candidate wheel supplied by the coordinator

---

## 1. Overview and Purpose

This protocol specifies a standardized, task-based usability evaluation of `grnbench` conducted by an uninvolved external evaluator (a person with basic bioinformatics or Python literacy who is not an author of the codebase).

The evaluation tests whether a user can, without developer intervention:
1. Install `grnbench` cleanly in an isolated environment.
2. Launch and navigate the interface and command-line entry points.
3. Generate and ingest approved synthetic benchmark assets.
4. Run context-aware data preprocessing and inspect QC gates.
5. Execute side-by-side GRN inference models.
6. Inspect diagnostics, retention ledgers, and cross-method edge agreement.
7. Export and review the generated HTML and JSON benchmark reports.
8. Encounter, comprehend, and recover from an intentional error condition.

---

## 2. Participant Privacy, Consent, and Data Protection

To preserve team and participant privacy and prevent confidential or personal information leaks:
- **Pseudonymization**: The participant must be assigned an anonymous identifier (e.g., `Evaluator-01`, `Tester-A`).
- **No Private Data**: Participants must never record or disclose real names, email addresses, student IDs, GitHub handles, institutional affiliations, or internal hostnames.
- **Path Sanitization**: All file paths recorded in reports must use relative paths or generic root placeholders (e.g., `~/grnbench_usability_eval/` or `/tmp/usability/`). Never record home directories with personal usernames (e.g., `C:\Users\<Name>\...` or `/home/<Name>/...`).
- **Synthetic Assets Only**: Usability evaluations must use only public or generated synthetic assets (`grnbench demo`). Do not upload or test proprietary patient or experimental datasets.

---

## 3. Environment Prerequisites

- **Operating System**: macOS, Linux, or Windows.
- **Python**: Python 3.11 (standard CPython).
- **Workspace**: A clean, dedicated temporary folder outside any development git clone (e.g., `~/grnbench_eval/` or `/tmp/grnbench_eval/`).

---

## 4. Sequential Tasks

Record the start time, end time, clarity score (1–5), and any errors or confusion encountered for each task in `EVIDENCE_FORM.md`.

### Task 1 — Installation and Environment Setup
**Goal**: Create an isolated virtual environment and install `grnbench` with UI support.
- **Steps**:
  ```bash
  mkdir grnbench_test && cd grnbench_test
  python3.11 -m venv .venv
  source .venv/bin/activate       # On Windows: .venv\Scripts\activate
  # The coordinator places the release-candidate wheel in this directory.
  # Keep the quotes: shells such as zsh interpret unquoted square brackets.
  python -m pip install './grnbench-<VERSION>-py3-none-any.whl[ui]'
  ```
- **Expected Outcome**: `pip install` completes with exit code 0; `grnbench version` outputs version number.
- **Target Duration**: < 5 minutes.

### Task 2 — Interface and Command Verification
**Goal**: Verify that CLI entry points and graphical interface launch cleanly.
- **Steps**:
  1. Run `grnbench --help` to inspect top-level commands.
  2. Run `grnbench ui` in a terminal.
- **Expected Outcome**: Streamlit server opens locally at `http://localhost:8501` showing the grnbench interactive workflow.
- **Target Duration**: < 2 minutes.

### Task 3 — Ingest Approved Synthetic Demo Data
**Goal**: Generate self-contained synthetic benchmark assets.
- **Steps**:
  ```bash
  grnbench demo --out demo_data
  ```
- **Expected Outcome**: Directory `demo_data/` is created containing `counts.h5ad` (1,500 cells × 2,000 genes), `demo_data/tfs.txt` (30 transcription factors), `gold.tsv` (450 ground-truth edges), and `README.md`.
- **Target Duration**: < 1 minute.

### Task 4 — Preprocessing and QC Gate Inspection
**Goal**: Execute data cleaning and inspect automated QC gates.
- **Steps**:
  ```bash
  grnbench prep demo_data/counts.h5ad --out runs/prep --tf-list demo_data/tfs.txt
  ```
- **Expected Outcome**: Preprocessing completes with strategy `cpm_log1p`. QC gates report pass/warn status. Wrote `runs/prep/processed.h5ad`, `runs/prep/diagnostics.json`, and `runs/prep/report.md`.
- **Target Duration**: < 2 minutes.

### Task 5 — Side-by-Side Model Comparison
**Goal**: Infer gene regulatory networks using multiple built-in inference models.
- **Steps**:
  ```bash
  grnbench infer runs/prep/processed.h5ad --out runs/infer --tf-list demo_data/tfs.txt --methods spearman_signed,pearson_signed,clr
  ```
- **Expected Outcome**: Generates 3 edge lists in `runs/infer/` (`spearman_signed.edges.tsv.gz`, `pearson_signed.edges.tsv.gz`, `clr.edges.tsv.gz`).
- **Target Duration**: < 3 minutes.

### Task 6 — Evaluation and Diagnostics
**Goal**: Benchmark inferred models against the ground truth and inspect cross-method agreement.
- **Steps**:
  ```bash
  grnbench eval runs/infer/*.edges.tsv.gz --gold demo_data/gold.tsv --out runs/eval
  ```
- **Expected Outcome**: Generates evaluation scores (AUPRC, AUPRC-ratio, EPR, AUROC) and cross-method Jaccard overlap matrix.
- **Target Duration**: < 2 minutes.

### Task 7 — Report Export and Visual Inspection
**Goal**: Open and review the standalone HTML report.
- **Steps**:
  1. Open `runs/eval/eval_report.html` in a web browser.
  2. Inspect the evaluation score table, reachability metrics, and cross-method edge overlap.
- **Expected Outcome**: Browser displays formatted, interactive HTML report with no broken asset links or rendering errors.
- **Target Duration**: < 2 minutes.

### Task 8 — Intentional Error Injection and Recovery
**Goal**: Test error handling and recovery when invalid input is provided.
- **Steps**:
  1. Execute a command with an intentionally non-existent data file:
     ```bash
     grnbench run --data missing_counts.h5ad --out runs/test_error --gold demo_data/gold.tsv
     ```
  2. Verify that the system terminates cleanly with a human-readable error message (e.g., `data file does not exist`) and no raw Python crash traceback.
  3. Re-run with the complete valid command and verify recovery:
     ```bash
     grnbench run --data demo_data/counts.h5ad --out runs/test_recovery \
       --tf-list demo_data/tfs.txt --gold demo_data/gold.tsv \
       --methods spearman_signed --skip-nulls
     ```
- **Expected Outcome**: Clear error explanation, zero unhandled crash, successful subsequent recovery.
- **Target Duration**: < 2 minutes.

---

## 5. Metrics and Clarity Scoring

For each task, the evaluator records:
1. **Time to Complete (seconds/minutes)**.
2. **Task Completion**: `PASS` (completed without assistance), `FAIL` (unable to complete), or `ASSISTED` (completed after consulting external documentation).
3. **Clarity Rating** (1–5 Likert scale):
   - `5` — Completely clear, intuitive, and self-explanatory.
   - `4` — Clear with minor hesitation.
   - `3` — Acceptable; required re-reading instructions.
   - `2` — Confusing or ambiguous prompt/message.
   - `1` — Completely unintelligible or misleading.
4. **Observed Errors & Friction**: Exact error messages, CLI output, or unexpected behavior.

---

## 6. Pass/Fail Decision Criteria

The usability test is declared a **PASS** if and only if:
1. **Zero Blockers**: All 8 tasks achieve `PASS` status.
2. **Clarity Floor**: Mean clarity rating across all tasks is $\ge 4.0$, with no task scoring `1`.
3. **Error Recovery**: Task 8 recovers cleanly with zero unhandled tracebacks.
4. **Validation**: All output files pass automated verification via `python docs/usability/validate_usability_run.py <run_dir>`.
