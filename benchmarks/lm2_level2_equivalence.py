"""D-026 Level 2 check for a reproduction of EXP-20260925-LM-2 (C4's route to `reproduced`).

Level 2 (another platform, D-026 in .projectos/DECISIONS.md) holds when all three are true:
1. the same task set and the same n per declared comparison;
2. the same direction and the same Holm decision for every declared comparison (the
   "Declared comparisons" tables of the two REPORT_REAL.md files): n, the Holm decision and the
   sign of "mean A-B" as printed (positive, negative or zero; a value that prints as 0 is its own
   class) must all match, so an unresolved comparison whose mean changed sign is a difference; the
   sign is read from the printed 3-decimal value (+0.0004 and -0.0004 are both "zero"), a cell that
   cannot be read as a number is never "the same", and --expected-rows pins how many declared rows
   each report must hold;
3. the mean paired difference between the rerun's and the committed per-dataset primary values,
   within +-delta (default 0.02, AUPRC-ratio units, D-026), by two one-sided t tests at alpha.

The per-dataset primary value is pearson_motif minus pearson_signed, AUPRC ratio, auto arm (the
record's H1). Planner choices that flipped and the number of primary inputs outside rtol 1e-6 are
listed and do not decide. The rule is the one registered before the run in section 4c of
experiments/EXP-20260925-LM-2.md; this script only computes it.

    python benchmarks/lm2_level2_equivalence.py COMMITTED_DIR RERUN_DIR [--delta 0.02] [--json OUT]
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
from scipy import stats

DEFAULT_DELTA = 0.02
ALPHA = 0.05
MODEL_A, MODEL_B = "pearson_motif", "pearson_signed"
_KEY = "m_{model}_auto_auprc_ratio"
_CHOICE_SUFFIXES = ("_candidate", "_doublets")


def load_rows(folder) -> dict[str, dict]:
    rows = {}
    for path in sorted((Path(folder) / "rows").glob("*.json")):
        row = json.loads(path.read_text(encoding="utf-8"))
        rows[row["task"]] = row
    return rows


def _sign(cell: str) -> str:
    """Direction of the printed 'mean A-B': 'positive', 'negative' or 'zero' (a value that prints as
    0, for example +0.000 or -0.000, is its own class); 'unreadable' when the cell is not a number."""
    try:
        value = float(cell)
    except ValueError:
        return "unreadable"
    if value != value:                            # nan parses as a float but is no direction
        return "unreadable"
    return "positive" if value > 0 else "negative" if value < 0 else "zero"


def declared_rows(report_text: str) -> dict[tuple, tuple]:
    """(table heading, A, B) -> (n, supported, sign of mean A-B) from the 'Declared comparisons'
    tables. The sign is compared as well as n and the Holm decision, because an unresolved comparison
    keeps the same Holm decision whichever way its mean points (D-026: same direction)."""
    out, heading = {}, None
    for line in report_text.splitlines():
        if line.startswith("#### "):
            heading = line[5:].strip() if "Declared comparisons" in line else None
        elif heading and line.startswith("|"):
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            if len(cells) == 8 and re.fullmatch(r"\d+", cells[2]):
                out[(heading, cells[0], cells[1])] = (int(cells[2]), cells[7], _sign(cells[3]))
    return out


def tost_equivalence(diffs, delta: float, alpha: float = ALPHA) -> dict:
    """Two one-sided t tests that the mean of ``diffs`` lies within +-delta."""
    d = np.asarray(diffs, dtype=float)
    n = len(d)
    mean, se = float(d.mean()), float(d.std(ddof=1) / np.sqrt(n))
    if se == 0:                                  # every difference identical: the t test is degenerate
        p_lower, p_upper = (0.0 if mean > -delta else 1.0), (0.0 if mean < delta else 1.0)
    else:
        p_lower = float(1 - stats.t.cdf((mean + delta) / se, n - 1))   # H0: mean <= -delta
        p_upper = float(stats.t.cdf((mean - delta) / se, n - 1))       # H0: mean >= +delta
    p = max(p_lower, p_upper)
    return {"n": n, "mean_diff": mean, "se": se, "delta": delta, "alpha": alpha,
            "p_lower": p_lower, "p_upper": p_upper, "p_tost": p, "equivalent": bool(p < alpha)}


def _effect(row: dict) -> float:
    return row[_KEY.format(model=MODEL_A)] - row[_KEY.format(model=MODEL_B)]


def check(committed, rerun, delta: float = DEFAULT_DELTA, alpha: float = ALPHA,
          expected_rows: int | None = None) -> dict:
    a, b = load_rows(committed), load_rows(rerun)
    tasks_same = sorted(a) == sorted(b)
    result = {"tasks_committed": len(a), "tasks_rerun": len(b), "tasks_same": tasks_same}
    ra = declared_rows((Path(committed) / "REPORT_REAL.md").read_text(encoding="utf-8"))
    rb = declared_rows((Path(rerun) / "REPORT_REAL.md").read_text(encoding="utf-8"))
    # a sign that could not be read is never "the same", even when both reports have it (nan, text)
    unreadable = any(v[2] == "unreadable" for v in list(ra.values()) + list(rb.values()))
    # the number of declared rows is pinned when the caller knows it (8 for EXP-20260925-LM-2)
    rows_ok = expected_rows is None or (len(ra) == expected_rows and len(rb) == expected_rows)
    result["comparisons_same"] = ra == rb and bool(ra) and not unreadable and rows_ok
    result["comparisons_differing"] = sorted(
        f"{k}: committed (n, decision, sign) {ra.get(k)}, rerun {rb.get(k)}"
        for k in set(ra) | set(rb) if ra.get(k) != rb.get(k))
    if unreadable:
        result["comparisons_differing"].append("a sign cell could not be read as a number (never counts as the same)")
    if not rows_ok:
        result["comparisons_differing"].append(
            f"expected {expected_rows} declared rows, found {len(ra)} (committed) and {len(rb)} (rerun)")
    result["comparisons_checked"] = len(ra)
    result["expected_rows"] = expected_rows
    if not tasks_same:
        result.update(equivalence=None, level2=False)
        return result
    tasks = sorted(a)
    diffs = [_effect(b[t]) - _effect(a[t]) for t in tasks]
    eq = tost_equivalence(diffs, delta, alpha)
    result["equivalence"] = eq
    result["committed_mean_effect"] = float(np.mean([_effect(a[t]) for t in tasks]))
    result["rerun_mean_effect"] = float(np.mean([_effect(b[t]) for t in tasks]))
    inputs = [(t, m) for t in tasks for m in (MODEL_A, MODEL_B)]
    result["primary_inputs"] = len(inputs)
    result["primary_inputs_outside_rtol_1e-6"] = sum(
        not np.isclose(b[t][_KEY.format(model=m)], a[t][_KEY.format(model=m)], rtol=1e-6, atol=0)
        for t, m in inputs)
    flipped = {}
    for t in tasks:
        fields = [k for k in a[t] if k.endswith(_CHOICE_SUFFIXES) and a[t].get(k) != b[t].get(k)]
        if fields:
            flipped[t] = fields
    result["planner_choices_flipped"] = flipped
    result["level2"] = bool(result["comparisons_same"] and eq["equivalent"])
    return result


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("committed")
    ap.add_argument("rerun")
    ap.add_argument("--delta", type=float, default=DEFAULT_DELTA)
    ap.add_argument("--expected-rows", type=int, default=None,
                    help="number of declared comparison rows each report must hold (8 for EXP-20260925-LM-2)")
    ap.add_argument("--json", dest="json_out")
    args = ap.parse_args(argv)
    r = check(args.committed, args.rerun, args.delta, expected_rows=args.expected_rows)
    print(f"tasks: {'same' if r['tasks_same'] else 'DIFFERENT'} "
          f"({r['tasks_committed']} committed, {r['tasks_rerun']} rerun)")
    print(f"declared comparisons: {'same n, same direction and same Holm decision' if r['comparisons_same'] else 'DIFFERENT'} "
          f"({r['comparisons_checked']} rows checked"
          f"{'' if r['expected_rows'] is None else ', ' + str(r['expected_rows']) + ' expected'})")
    for key in r["comparisons_differing"]:
        print(f"  differs: {key}")
    eq = r.get("equivalence")
    if eq:
        print(f"primary: mean paired difference rerun - committed {eq['mean_diff']:+.5f} "
              f"(se {eq['se']:.5f}, n = {eq['n']}); TOST margin {eq['delta']}, alpha {eq['alpha']}: "
              f"p = {eq['p_tost']:.3g}, {'equivalent' if eq['equivalent'] else 'NOT equivalent'}")
        print(f"mean effect: committed {r['committed_mean_effect']:+.4f}, rerun {r['rerun_mean_effect']:+.4f}")
        print(f"listed, not deciding: primary inputs outside rtol 1e-6: "
              f"{r['primary_inputs_outside_rtol_1e-6']} of {r['primary_inputs']}; "
              f"datasets with flipped planner choices: {len(r['planner_choices_flipped'])}")
        for t, fields in r["planner_choices_flipped"].items():
            print(f"  {t}: {', '.join(fields)}")
    print(f"verdict: level 2 {'MET' if r['level2'] else 'NOT MET'}")
    if args.json_out:
        Path(args.json_out).write_text(json.dumps(r, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return 0 if r["level2"] else 1


if __name__ == "__main__":
    sys.exit(main())
