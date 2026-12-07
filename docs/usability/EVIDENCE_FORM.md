# External Usability Evaluation: Evidence Form

> **STATUS: PENDING — UNEXECUTED**
> *Notice: In accordance with project integrity rules, this form is blank and unexecuted. No external usability test has been simulated or fabricated. A real, uninvolved human participant must execute this test and record their observations here.*

---

## 1. Session Information

- **Evaluator Pseudonym**: `[E.g., Evaluator-A]` *(Do NOT record real names, emails, or personal handles)*
- **Evaluation Date**: `YYYY-MM-DD`
- **Host OS & Architecture**: `[E.g., macOS 14.x arm64 / Ubuntu 22.04 x86_64 / Windows 11 x64]`
- **Python Version**: `[E.g., Python 3.11.x]`
- **Installation Mode**: `[Wheel / Source Checkout / Editable]`
- **Installed grnbench Version**: `[Output of grnbench version]`

---

## 2. Task-by-Task Evidence Ledger

| Task # | Task Description | Time (mm:ss) | Outcome (PASS / FAIL / ASSISTED) | Clarity Score (1-5) | Notes / Friction / Observed Messages |
|---|---|---|---|---|---|
| **Task 1** | Virtualenv creation & installation | `[ : ]` | `[ ]` | `[ ]` | |
| **Task 2** | UI launch (`grnbench ui`) and help check | `[ : ]` | `[ ]` | `[ ]` | |
| **Task 3** | Ingest sample/synthetic demo data (`grnbench demo`) | `[ : ]` | `[ ]` | `[ ]` | |
| **Task 4** | Preprocessing execution & QC gate inspection | `[ : ]` | `[ ]` | `[ ]` | |
| **Task 5** | Multi-model inference comparison (>= 3 methods) | `[ : ]` | `[ ]` | `[ ]` | |
| **Task 6** | Benchmark evaluation & diagnostics inspection | `[ : ]` | `[ ]` | `[ ]` | |
| **Task 7** | HTML report review (`eval_report.html`) | `[ : ]` | `[ ]` | `[ ]` | |
| **Task 8** | Intentional error injection & recovery | `[ : ]` | `[ ]` | `[ ]` | |

---

## 3. Qualitative Evaluation & Feedback

### 3.1 Clarity and Self-Explanation
- *Were command-line arguments and defaults intuitive?*
  `[ ]`
- *Were warnings, QC gate verdicts, and error messages helpful and actionable?*
  `[ ]`

### 3.2 Error Comprehension and Recovery (Task 8)
- *Observed error message for missing/invalid input*:
  ```text
  [Paste exact CLI error output here]
  ```
- *Did the program crash with an unhandled Python traceback?* `[Yes / No]`
- *Did you understand how to fix the error without developer help?* `[Yes / No]`

### 3.3 Documentation and Interface Gaps
- *List any commands, terms, or interface elements that were confusing or undocumented*:
  `[ ]`

---

## 4. Automated Run Validation

Run the output validation script against your test run directory:
```bash
python docs/usability/validate_usability_run.py <path_to_run_dir>
```

- **Validation Output**:
  ```text
  [Paste output of validate_usability_run.py here]
  ```
- **Validation Exit Code**: `[0 / 1]`

---

## 5. Final Verdict & Sign-off

- **All 8 Tasks Passed**: `[ ] YES  [ ] NO`
- **Mean Clarity Score $\ge 4.0$**: `[ ] YES  [ ] NO` (Mean: `____`)
- **Overall Result**: `[ ] PASS  [ ] FAIL`
- **Evaluator Signature / Pseudonym**: `______________________`
- **Date Signed**: `YYYY-MM-DD`
