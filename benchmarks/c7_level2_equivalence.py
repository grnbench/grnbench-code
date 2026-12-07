"""D-026 Level 2 check for a reproduction of EXP-20261003-LM-1 (C7's route to `reproduced`).

Level 2 (another platform, D-026 in .projectos/DECISIONS.md) holds when all of these are true:
1. the same task set (ids, dataset, condition) and the same n and exclusions per declared
   comparison: the 3 conditions x 2 pairs of ``CONFIRM.json`` (6 rows, pinned by --expected-rows);
2. the same direction and the same Holm decision for every one of those comparisons: ``n``,
   ``excluded``, ``supported`` and the sign of the printed ``mean A-B`` (3 decimals; a value that
   prints as 0 is its own class; a value that is not a number is never "the same");
3. for each of the two registered primaries (condition ``clean``: baseline - noref_shipped and
   ref_geneset_preserving - baseline, both on ``eval_mean``, the AUPRC ratio), the mean paired
   difference between the rerun's and the committed per-dataset value lies within +-delta
   (default 0.02, AUPRC-ratio units, D-026) by two one-sided t tests at alpha 0.05. The two
   primaries are co-primary: both must be equivalent (an intersection, so no multiplicity
   adjustment is needed);
4. non-vacuity (the check could have failed): the rerun folder is not the committed folder; both
   folders carry the same ``CODE_COMMIT``; every primary has the expected n (20) of finite values
   in both folders; the committed per-dataset effects are not all equal to zero; and the per-dataset
   effects recomputed from the rows agree with the ``diff`` printed in each ``CONFIRM.json``
   (a stale summary file cannot pass).

The per-dataset values come from ``candidate_study.CONFIRM_ARMS`` applied to the rows, the same code
``candidate_study.py confirm`` uses. Planner choices that flipped and the number of primary inputs
outside rtol 1e-6 are listed and do not decide. The rule is the one registered before the run in
section 4c of experiments/EXP-20261003-LM-1.md; this script only computes it.

    python benchmarks/c7_level2_equivalence.py COMMITTED_DIR RERUN_DIR [--delta 0.02] [--json OUT]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import candidate_study as cs  # noqa: E402

DEFAULT_DELTA = 0.02
ALPHA = 0.05
EXPECTED_N = 20
EXPECTED_ROWS = 6
PRIMARY_CONDITION = "clean"
PRIMARIES = [("baseline", "noref_shipped"), ("ref_geneset_preserving", "baseline")]
_ARMS = ("baseline", "noref_shipped", "ref_geneset_preserving")


def load_rows(folder) -> dict[str, dict]:
    rows = {}
    for path in sorted((Path(folder) / "rows").glob("*.json")):
        row = json.loads(path.read_text(encoding="utf-8"))
        rows[row["task"]] = row
    return rows


def _sign(value) -> str:
    """Direction of the printed 'mean A-B' (3 decimals): 'positive', 'negative' or 'zero' (a value
    that prints as 0 is its own class); 'unreadable' when it is not a finite number."""
    try:
        printed = float(f"{float(value):+.3f}")
    except (TypeError, ValueError):
        return "unreadable"
    if printed != printed:
        return "unreadable"
    return "positive" if printed > 0 else "negative" if printed < 0 else "zero"


def declared(folder) -> dict[tuple, tuple]:
    """(condition, A, B) -> (n, excluded, supported, sign of mean A-B) from CONFIRM.json."""
    data = json.loads((Path(folder) / "CONFIRM.json").read_text(encoding="utf-8"))
    out = {}
    for cond, recs in data.items():
        for r in recs:
            out[(cond, r["a"], r["b"])] = (r.get("n"), r.get("excluded"), r.get("supported"),
                                           _sign(r.get("diff")))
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


def effects(rows: dict[str, dict], a: str, b: str, condition: str = PRIMARY_CONDITION) -> dict[str, float]:
    """dataset -> value(arm a) - value(arm b) for the tasks of ``condition`` that ran and have both."""
    out = {}
    for row in rows.values():
        if row.get("condition") != condition or row.get("error") or row.get("skipped"):
            continue
        va, vb = cs._val(row, cs.CONFIRM_ARMS[a](row)), cs._val(row, cs.CONFIRM_ARMS[b](row))
        if np.isfinite(va) and np.isfinite(vb):
            out[row["dataset"]] = va - vb
    return out


def _code_commit(folder) -> str | None:
    path = Path(folder) / "CODE_COMMIT"
    return path.read_text(encoding="utf-8").strip() if path.is_file() else None


def check(committed, rerun, delta: float = DEFAULT_DELTA, alpha: float = ALPHA,
          expected_rows: int | None = EXPECTED_ROWS, expected_n: int | None = EXPECTED_N) -> dict:
    a, b = load_rows(committed), load_rows(rerun)
    ids_same = sorted(a) == sorted(b)
    meta = lambda rows: {t: (r.get("dataset"), r.get("condition"), bool(r.get("error")),    # noqa: E731
                             bool(r.get("skipped"))) for t, r in rows.items()}
    tasks_same = ids_same and meta(a) == meta(b)
    result = {"tasks_committed": len(a), "tasks_rerun": len(b), "tasks_same": tasks_same}

    da, db = declared(committed), declared(rerun)
    rows_ok = expected_rows is None or (len(da) == expected_rows and len(db) == expected_rows)
    unreadable = any(v[3] == "unreadable" for v in list(da.values()) + list(db.values()))
    result["comparisons_same"] = da == db and bool(da) and not unreadable and rows_ok
    result["comparisons_differing"] = sorted(
        f"{k}: committed (n, excluded, decision, sign) {da.get(k)}, rerun {db.get(k)}"
        for k in set(da) | set(db) if da.get(k) != db.get(k))
    if unreadable:
        result["comparisons_differing"].append("a sign cell could not be read as a number (never counts as the same)")
    if not rows_ok:
        result["comparisons_differing"].append(
            f"expected {expected_rows} declared rows, found {len(da)} (committed) and {len(db)} (rerun)")
    result["comparisons_checked"] = len(da)
    result["expected_rows"] = expected_rows

    # non-vacuity: facts that must hold for an equivalence to mean something
    problems = []
    if Path(committed).resolve() == Path(rerun).resolve():
        problems.append("the rerun folder is the committed folder")
    ca, cb = _code_commit(committed), _code_commit(rerun)
    if ca is None or cb is None:
        problems.append("a CODE_COMMIT file is missing")
    elif ca != cb:
        problems.append(f"CODE_COMMIT differs: committed {ca}, rerun {cb}")
    result["code_commit"] = {"committed": ca, "rerun": cb}

    if not tasks_same:
        result.update(equivalence=None, level2=False, non_vacuity_problems=problems)
        return result

    eqs, summary = {}, {}
    for pa, pb in PRIMARIES:
        key = f"{pa} - {pb} | eval_mean | {PRIMARY_CONDITION}"
        ea, eb = effects(a, pa, pb), effects(b, pa, pb)
        if sorted(ea) != sorted(eb):
            problems.append(f"{key}: the datasets with a finite value differ between the folders")
            continue
        if expected_n is not None and not (len(ea) == len(eb) == expected_n):
            problems.append(f"{key}: expected n = {expected_n}, found {len(ea)} (committed) and {len(eb)} (rerun)")
        if len(ea) < 3:
            problems.append(f"{key}: fewer than 3 datasets")
            continue
        if not np.any(np.asarray(list(ea.values())) != 0):
            problems.append(f"{key}: every committed per-dataset effect is zero")
        for label, eff, folder in (("committed", ea, committed), ("rerun", eb, rerun)):
            printed = next((r for r in json.loads((Path(folder) / "CONFIRM.json").read_text(encoding="utf-8"))
                            .get(PRIMARY_CONDITION, []) if (r["a"], r["b"]) == (pa, pb)), None)
            mean = float(np.mean(list(eff.values())))
            if printed is None or not np.isclose(mean, printed["diff"], rtol=0, atol=1e-9):
                problems.append(f"{key}: the {label} rows give mean {mean:+.9f}, CONFIRM.json says "
                                f"{None if printed is None else printed['diff']}")
        diffs = [eb[d] - ea[d] for d in sorted(ea)]
        eqs[key] = tost_equivalence(diffs, delta, alpha)
        summary[key] = {"committed_mean_effect": float(np.mean(list(ea.values()))),
                        "rerun_mean_effect": float(np.mean(list(eb.values())))}
    result["equivalence"] = eqs
    result["mean_effects"] = summary
    result["non_vacuity_problems"] = problems

    # listed, not deciding
    tasks = sorted(a)
    inputs = outside = 0
    flipped = {}
    for t in tasks:
        if a[t].get("condition") != PRIMARY_CONDITION or a[t].get("error") or a[t].get("skipped"):
            continue
        fields = []
        for arm in _ARMS:
            pick_a, pick_b = cs.CONFIRM_ARMS[arm](a[t]), cs.CONFIRM_ARMS[arm](b[t])
            va, vb = cs._val(a[t], pick_a), cs._val(b[t], pick_b)
            inputs += 1
            outside += not np.isclose(vb, va, rtol=1e-6, atol=0, equal_nan=True)
            if pick_a != pick_b:
                fields.append(f"{arm}: {pick_a} -> {pick_b}")
        if fields:
            flipped[t] = fields
    result["primary_inputs"] = inputs
    result["primary_inputs_outside_rtol_1e-6"] = int(outside)
    result["planner_choices_flipped"] = flipped
    result["level2"] = bool(result["comparisons_same"] and len(eqs) == len(PRIMARIES)
                            and all(e["equivalent"] for e in eqs.values()) and not problems)
    return result


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("committed")
    ap.add_argument("rerun")
    ap.add_argument("--delta", type=float, default=DEFAULT_DELTA)
    ap.add_argument("--expected-rows", type=int, default=EXPECTED_ROWS,
                    help="declared comparison rows each CONFIRM.json must hold (6 for EXP-20261003-LM-1)")
    ap.add_argument("--expected-n", type=int, default=EXPECTED_N,
                    help="datasets each primary must have (20 for EXP-20261003-LM-1)")
    ap.add_argument("--json", dest="json_out")
    args = ap.parse_args(argv)
    r = check(args.committed, args.rerun, args.delta, expected_rows=args.expected_rows,
              expected_n=args.expected_n)
    print(f"tasks: {'same' if r['tasks_same'] else 'DIFFERENT'} "
          f"({r['tasks_committed']} committed, {r['tasks_rerun']} rerun)")
    print(f"declared comparisons: {'same n, exclusions, direction and Holm decision' if r['comparisons_same'] else 'DIFFERENT'} "
          f"({r['comparisons_checked']} rows checked, {r['expected_rows']} expected)")
    for key in r["comparisons_differing"]:
        print(f"  differs: {key}")
    for key, eq in (r.get("equivalence") or {}).items():
        print(f"primary {key}: mean paired difference rerun - committed {eq['mean_diff']:+.5f} "
              f"(se {eq['se']:.5f}, n = {eq['n']}); TOST margin {eq['delta']}, alpha {eq['alpha']}: "
              f"p = {eq['p_tost']:.3g}, {'equivalent' if eq['equivalent'] else 'NOT equivalent'}")
        m = r["mean_effects"].get(key)
        if m:
            print(f"  mean effect: committed {m['committed_mean_effect']:+.4f}, rerun {m['rerun_mean_effect']:+.4f}")
    cc = r["code_commit"]
    print(f"code commit: committed {cc['committed']}, rerun {cc['rerun']}")
    print("non-vacuity: " + ("all checks hold" if not r["non_vacuity_problems"] else "FAILED"))
    for p in r["non_vacuity_problems"]:
        print(f"  problem: {p}")
    if r.get("equivalence") is not None:
        print(f"listed, not deciding: primary inputs outside rtol 1e-6: "
              f"{r['primary_inputs_outside_rtol_1e-6']} of {r['primary_inputs']}; "
              f"datasets with flipped planner choices: {len(r['planner_choices_flipped'])}")
        for t, fields in r["planner_choices_flipped"].items():
            print(f"  {t}: {'; '.join(fields)}")
    print(f"verdict: level 2 {'MET' if r['level2'] else 'NOT MET'}")
    if args.json_out:
        Path(args.json_out).write_text(json.dumps(r, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return 0 if r["level2"] else 1


if __name__ == "__main__":
    sys.exit(main())
