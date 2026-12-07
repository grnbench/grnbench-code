"""D-026 Level 2 check for the second-person reproduction of EXP-20261022-GB-1 (C8).

The check is deliberately fail-closed.  It requires the same registered 120-task plan, the same
119 scored tasks (therefore the same unscored task), the same n/direction/Holm decision in all four
declared report rows, and TOST equivalence of the per-dataset primary EPR lift within +/-0.02.

    python benchmarks/c8_level2_equivalence.py COMMITTED_DIR RERUN_DIR \
      --committed-tasks COMMITTED_TASKS.json --rerun-tasks RERUN_TASKS.json \
      --json LEVEL2.json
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
EXPECTED_COMPARISONS = 4
MODEL_A, MODEL_B = "pearson_motif", "pearson_signed"
_KEY = "m_{model}_auto_epr"


def load_rows(folder: str | Path) -> dict[str, dict]:
    rows: dict[str, dict] = {}
    for path in sorted((Path(folder) / "rows").glob("*.json")):
        row = json.loads(path.read_text(encoding="utf-8"))
        if row.get("status") == "completed":
            rows[row["task"]] = row
    return rows


def load_task_ids(path: str | Path) -> list[str]:
    payload = json.loads(Path(path).read_text(encoding="utf-8"))
    tasks = payload.get("tasks")
    if not isinstance(tasks, list):
        raise ValueError(f"{path}: tasks must be a list")
    ids = [task.get("id") for task in tasks]
    if any(not isinstance(task_id, str) or not task_id for task_id in ids):
        raise ValueError(f"{path}: every task needs a non-empty string id")
    if len(set(ids)) != len(ids):
        raise ValueError(f"{path}: duplicate task ids")
    if payload.get("task_count") != len(ids):
        raise ValueError(f"{path}: task_count does not match tasks")
    return sorted(ids)


def _sign(cell: str) -> str:
    try:
        value = float(cell)
    except ValueError:
        return "unreadable"
    if not np.isfinite(value):
        return "unreadable"
    return "positive" if value > 0 else "negative" if value < 0 else "zero"


def declared_rows(report_text: str) -> dict[tuple[str, str, str], tuple[int, str, str]]:
    out: dict[tuple[str, str, str], tuple[int, str, str]] = {}
    heading: str | None = None
    for line in report_text.splitlines():
        if line.startswith("#### "):
            heading = line[5:].strip() if "Declared comparisons" in line else None
        elif heading and line.startswith("|"):
            cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
            if len(cells) == 8 and re.fullmatch(r"\d+", cells[2]):
                out[(heading, cells[0], cells[1])] = (int(cells[2]), cells[7], _sign(cells[3]))
    return out


def tost_equivalence(diffs, delta: float, alpha: float = ALPHA) -> dict:
    d = np.asarray(diffs, dtype=float)
    if len(d) < 2 or not np.all(np.isfinite(d)):
        return {"n": len(d), "delta": delta, "alpha": alpha, "equivalent": False}
    mean = float(d.mean())
    se = float(d.std(ddof=1) / np.sqrt(len(d)))
    if se == 0:
        p_lower = 0.0 if mean > -delta else 1.0
        p_upper = 0.0 if mean < delta else 1.0
    else:
        p_lower = float(1 - stats.t.cdf((mean + delta) / se, len(d) - 1))
        p_upper = float(stats.t.cdf((mean - delta) / se, len(d) - 1))
    p_tost = max(p_lower, p_upper)
    return {"n": len(d), "mean_diff": mean, "se": se, "delta": delta, "alpha": alpha,
            "p_lower": p_lower, "p_upper": p_upper, "p_tost": p_tost,
            "equivalent": bool(p_tost < alpha)}


def _effect(row: dict) -> float:
    return float(row[_KEY.format(model=MODEL_A)]) - float(row[_KEY.format(model=MODEL_B)])


def check(committed: str | Path, rerun: str | Path, committed_tasks: str | Path,
          rerun_tasks: str | Path, delta: float = DEFAULT_DELTA,
          alpha: float = ALPHA, expected_rows: int = EXPECTED_COMPARISONS) -> dict:
    committed_plan = load_task_ids(committed_tasks)
    rerun_plan = load_task_ids(rerun_tasks)
    a, b = load_rows(committed), load_rows(rerun)
    planned_same = committed_plan == rerun_plan
    scored_same = sorted(a) == sorted(b)
    planned_set = set(committed_plan)
    result = {
        "planned_tasks_committed": len(committed_plan),
        "planned_tasks_rerun": len(rerun_plan),
        "planned_tasks_same": planned_same,
        "scored_tasks_committed": len(a),
        "scored_tasks_rerun": len(b),
        "scored_tasks_same": scored_same,
        "unscored_committed": sorted(planned_set - set(a)),
        "unscored_rerun": sorted(set(rerun_plan) - set(b)),
    }

    ra = declared_rows((Path(committed) / "REPORT_REAL.md").read_text(encoding="utf-8"))
    rb = declared_rows((Path(rerun) / "REPORT_REAL.md").read_text(encoding="utf-8"))
    unreadable = any(value[2] == "unreadable" for value in [*ra.values(), *rb.values()])
    rows_ok = len(ra) == expected_rows and len(rb) == expected_rows
    result["comparisons_same"] = bool(ra) and ra == rb and rows_ok and not unreadable
    result["comparisons_checked"] = len(ra)
    result["expected_rows"] = expected_rows
    result["comparisons_differing"] = sorted(
        f"{key}: committed (n, decision, sign) {ra.get(key)}, rerun {rb.get(key)}"
        for key in set(ra) | set(rb) if ra.get(key) != rb.get(key)
    )
    if unreadable:
        result["comparisons_differing"].append("a mean sign is unreadable")
    if not rows_ok:
        result["comparisons_differing"].append(
            f"expected {expected_rows} declared rows, found {len(ra)} committed and {len(rb)} rerun")

    identity_ok = planned_same and scored_same and set(a) <= planned_set and set(b) <= set(rerun_plan)
    if not identity_ok:
        result.update(equivalence=None, level2=False)
        return result
    tasks = sorted(a)
    diffs = [_effect(b[task]) - _effect(a[task]) for task in tasks]
    equivalence = tost_equivalence(diffs, delta, alpha)
    result["equivalence"] = equivalence
    result["committed_mean_effect"] = float(np.mean([_effect(a[task]) for task in tasks]))
    result["rerun_mean_effect"] = float(np.mean([_effect(b[task]) for task in tasks]))
    result["primary_inputs"] = 2 * len(tasks)
    result["primary_inputs_outside_rtol_1e-6"] = sum(
        not np.isclose(float(b[task][_KEY.format(model=model)]),
                       float(a[task][_KEY.format(model=model)]), rtol=1e-6, atol=0)
        for task in tasks for model in (MODEL_A, MODEL_B)
    )
    result["level2"] = bool(result["comparisons_same"] and equivalence["equivalent"])
    return result


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("committed")
    parser.add_argument("rerun")
    parser.add_argument("--committed-tasks", required=True)
    parser.add_argument("--rerun-tasks", required=True)
    parser.add_argument("--delta", type=float, default=DEFAULT_DELTA)
    parser.add_argument("--expected-rows", type=int, default=EXPECTED_COMPARISONS)
    parser.add_argument("--json", dest="json_out")
    args = parser.parse_args(argv)
    result = check(args.committed, args.rerun, args.committed_tasks, args.rerun_tasks,
                   args.delta, expected_rows=args.expected_rows)
    print(f"registered tasks: {'same' if result['planned_tasks_same'] else 'DIFFERENT'} "
          f"({result['planned_tasks_committed']} committed, {result['planned_tasks_rerun']} rerun)")
    print(f"scored tasks: {'same' if result['scored_tasks_same'] else 'DIFFERENT'} "
          f"({result['scored_tasks_committed']} committed, {result['scored_tasks_rerun']} rerun)")
    print(f"unscored tasks: committed {result['unscored_committed']}; rerun {result['unscored_rerun']}")
    print(f"declared comparisons: {'same' if result['comparisons_same'] else 'DIFFERENT'} "
          f"({result['comparisons_checked']} checked, {result['expected_rows']} expected)")
    for difference in result["comparisons_differing"]:
        print(f"  differs: {difference}")
    equivalence = result.get("equivalence")
    if equivalence:
        print(f"primary EPR lift: mean paired difference rerun - committed "
              f"{equivalence['mean_diff']:+.6f} (se {equivalence['se']:.6f}, n = {equivalence['n']}); "
              f"TOST margin {equivalence['delta']}, p = {equivalence['p_tost']:.3g}: "
              f"{'equivalent' if equivalence['equivalent'] else 'NOT equivalent'}")
        print(f"mean effect: committed {result['committed_mean_effect']:+.6f}, "
              f"rerun {result['rerun_mean_effect']:+.6f}")
        print(f"listed, not deciding: primary inputs outside rtol 1e-6: "
              f"{result['primary_inputs_outside_rtol_1e-6']} of {result['primary_inputs']}")
    print(f"verdict: level 2 {'MET' if result['level2'] else 'NOT MET'}")
    if args.json_out:
        Path(args.json_out).write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return 0 if result["level2"] else 1


if __name__ == "__main__":
    sys.exit(main())
