"""EXP-20261202-GB-1, fourth amendment R2: three exploratory transformations of the primary table, and their diff.

    python exploratory_checks.py tables RUN_DIR --tables TABLES_DIR --out DIR [--tasks real_tasks.json]
    python exploratory_checks.py diff REGISTERED_COMPARISON_JSON EXPLORATORY_COMPARISON_JSON --name NAME --out DIR

``tables`` writes, for the primary family only (auprc_ratio, baseline arm), long tables ``unit,method,score`` for
``grnbench compare`` and ``exploratory_notes.json``:

- ``exploratory_failure_as_random.csv``: every listed method (``RUN_CONFIG.json``, never ``random_baseline``) on every
  dataset of N_scored of the family; a method with no finite score on a dataset gets 1.0 there (the AUPRC ratio of a
  random ranking). Rule (c) removes neither a method nor a dataset. The notes list every cell set to 1.0.
- ``exploratory_one_unit_per_group.csv``: the registered table (``table_auprc_ratio_baseline.csv``), datasets grouped by
  the organism and tissue fields of the id (``<assay>__<organism>__<tissue>__<hash>``); the unit is
  ``<organism>__<tissue>``, the score the mean over the group's datasets. An id with fewer than four ``__`` fields, or an
  empty field, is an error.
- ``exploratory_log.csv``: the registered table with every score replaced by its natural logarithm; not written (and an
  older file of that name in ``--out`` is removed), and said so in the notes and on the console, when any score is zero,
  negative or not finite.

The datasets re-derived from the run folder (and ``--tasks``) must be exactly those of the registered family, read from
``listing_auprc_ratio_baseline.json`` (kept datasets plus those removed by the complete-case step), else exit code 2.

``diff`` compares two ``comparison.json`` files (pairs matched as unordered) and writes
``exploratory_decisions_<NAME>.csv`` (a, b, registered, exploratory, changed) and ``.json`` (counts). A decision is the
Holm-supported winner or ``unresolved``; ``registered`` is empty for a pair not in the registered family. Everything
here is exploratory: it never replaces or relabels a registered decision.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import math
import re
import sys
from pathlib import Path

import pandas as pd

PRIMARY_METRIC, PRIMARY_ARM = "auprc_ratio", "baseline"
PRIMARY = f"{PRIMARY_METRIC}_{PRIMARY_ARM}"


class ExploratoryError(ValueError):
    """An input the exploratory checks refuse."""


def _load_build_tables():
    spec = importlib.util.spec_from_file_location("gb1_build_tables_for_exploratory", Path(__file__).with_name("build_tables.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _csv_text(header: list[str], records: list[list]) -> str:
    import io
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(header)
    w.writerows(records)
    return buf.getvalue()


def _write(path: Path, text: str) -> None:
    path.write_text(text, encoding="utf-8", newline="\n")


# --------------------------------------------------------------------------- tables

def failure_as_random(run_dir, tasks_path=None) -> tuple[list[list], list[list[str]]]:
    """Rows ``[unit, method, score]`` for every listed method on every dataset of N_scored of the primary family, and
    the ``[unit, method]`` cells that were set to 1.0 (no finite score there)."""
    bt = _load_build_tables()
    models, planned, rows = bt._load(Path(run_dir), Path(tasks_path) if tasks_path else None)
    completed = {t: rows[t] for t in planned if t in rows and bt._completed(rows[t])}
    _, scored = bt._family(models, completed, PRIMARY_METRIC, PRIMARY_ARM)
    records, cells = [], []
    for t in sorted(scored):
        for m in sorted(models):
            v = scored[t].get(f"m_{m}_{PRIMARY_ARM}_{PRIMARY_METRIC}")
            if bt._finite(v):
                records.append([bt._unit(t), m, bt._fmt(v)])
            else:
                records.append([bt._unit(t), m, bt._fmt(1.0)])
                cells.append([bt._unit(t), m])
    return records, cells


def check_units_match_listing(units: set[str], listing_path: Path) -> None:
    """The datasets re-derived from the run (RUN_CONFIG, tasks file, rows) must be exactly the registered family's
    N_scored datasets: the kept ones plus those removed by the complete-case step (``build_tables.py`` listing)."""
    if not listing_path.exists():
        raise ExploratoryError(f"no registered listing {listing_path.name} next to the table")
    listing = json.loads(listing_path.read_text(encoding="utf-8"))
    expected = set(listing["kept_datasets"]) | {d["dataset"] for d in listing["datasets_dropped"]}
    if units != expected:
        missing, extra = sorted(expected - units), sorted(units - expected)
        raise ExploratoryError(
            f"the datasets re-derived from the run ({len(units)}) differ from the registered family's listing "
            f"({len(expected)}, {listing_path.name}): {len(missing)} missing {missing[:3]}, "
            f"{len(extra)} not in the registered family {extra[:3]}; check the run folder and --tasks")


def _split_unit(unit: str) -> str:
    parts = unit.split("__")
    if len(parts) < 4 or not all(parts[:4]):
        raise ExploratoryError(f"unit id {unit!r} is not <assay>__<organism>__<tissue>__<hash> "
                               "(need at least four non-empty '__'-separated fields)")
    return f"{parts[1]}__{parts[2]}"


def group_table(table: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, list[str]]]:
    """Mean score per (organism__tissue, method). Returns the grouped long table and group -> datasets."""
    keys = {u: _split_unit(u) for u in sorted(table["unit"].unique())}
    groups: dict[str, list[str]] = {}
    for u, g in keys.items():
        groups.setdefault(g, []).append(u)
    t = table.copy()
    t["unit"] = t["unit"].map(keys)
    grouped = t.groupby(["unit", "method"], sort=True, as_index=False)["score"].mean()
    return grouped, {g: groups[g] for g in sorted(groups)}


def run_tables(run_dir, tables_dir, out_dir, tasks_path=None) -> dict:
    tp = Path(tables_dir) / f"table_{PRIMARY}.csv"
    if not tp.exists():
        raise ExploratoryError(f"no registered primary table {tp.name} in {tables_dir} (the family was not tested)")
    registered = pd.read_csv(tp, dtype={"unit": str, "method": str})
    if list(registered.columns) != ["unit", "method", "score"]:
        raise ExploratoryError(f"{tp.name}: columns are not unit,method,score")
    # everything is computed before anything is written
    far_records, far_cells = failure_as_random(run_dir, tasks_path)
    check_units_match_listing({r[0] for r in far_records}, Path(tables_dir) / f"listing_{PRIMARY}.json")
    grouped, groups = group_table(registered)
    scores = registered["score"].astype(float)
    notes = {
        "label": "exploratory, never a registered decision",
        "family": PRIMARY,
        "failure_as_random": {
            "n_datasets": len({r[0] for r in far_records}), "n_methods": len({r[1] for r in far_records}),
            "n_cells_set_to_one": len(far_cells), "cells_set_to_one": far_cells},
        "one_unit_per_group": {"n_groups": len(groups), "groups": groups},
        "log": {},
    }
    log_text = None
    non_finite = ~scores.map(math.isfinite)
    n_nonpositive, n_non_finite = int(((scores <= 0) & ~non_finite).sum()), int(non_finite.sum())
    if n_nonpositive or n_non_finite:
        why = ([f"{n_nonpositive} score(s) zero or negative"] if n_nonpositive else []) + \
              ([f"{n_non_finite} score(s) not finite"] if n_non_finite else [])
        notes["log"] = {"written": False, "reason": f"{', '.join(why)}: the log check is not run"}
    else:
        log_text = _csv_text(["unit", "method", "score"],
                             [[u, m, repr(math.log(float(s)))] for u, m, s in registered[["unit", "method", "score"]].itertuples(index=False)])
        notes["log"] = {"written": True, "reason": None}
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    _write(out / "exploratory_failure_as_random.csv", _csv_text(["unit", "method", "score"], far_records))
    _write(out / "exploratory_one_unit_per_group.csv",
           _csv_text(["unit", "method", "score"], [[u, m, repr(float(s))] for u, m, s in grouped.itertuples(index=False)]))
    if log_text is not None:
        _write(out / "exploratory_log.csv", log_text)
    else:                                                # a log table of an earlier run into the same --out is stale
        (out / "exploratory_log.csv").unlink(missing_ok=True)
    _write(out / "exploratory_notes.json", json.dumps(notes, indent=1, sort_keys=True) + "\n")
    return notes


# --------------------------------------------------------------------------- diff

def _decisions(path) -> dict[frozenset, tuple[str, str, str]]:
    comp = json.loads(Path(path).read_text(encoding="utf-8"))
    out = {}
    for p in comp["pairs"]:
        key = frozenset((p["a"], p["b"]))
        if len(key) != 2 or key in out:
            raise ExploratoryError(f"{Path(path).name}: duplicate or degenerate pair {p['a']}/{p['b']}")
        out[key] = (*sorted((p["a"], p["b"])), p.get("winner") or "unresolved")
    return out


def diff(registered_path, exploratory_path) -> tuple[list[list], dict]:
    reg, exp = _decisions(registered_path), _decisions(exploratory_path)
    recs = []
    counts = {"pairs_registered": len(reg), "pairs_exploratory": len(exp),
              "supported_registered": sum(1 for v in reg.values() if v[2] != "unresolved"),
              "supported_exploratory": sum(1 for v in exp.values() if v[2] != "unresolved"),
              "changed": 0, "supported_to_unresolved": 0, "unresolved_to_supported": 0, "winner_flipped": 0,
              "not_in_registered": 0, "not_in_exploratory": 0}
    for key in sorted(set(reg) | set(exp), key=lambda k: tuple(sorted(k))):
        a, b = sorted(key)
        r = reg[key][2] if key in reg else ""
        e = exp[key][2] if key in exp else ""
        if not r:
            counts["not_in_registered"] += 1
        if not e:
            counts["not_in_exploratory"] += 1
        changed = ""
        if r and e:
            changed = int(r != e)
            if r != e:
                counts["changed"] += 1
                if e == "unresolved":
                    counts["supported_to_unresolved"] += 1
                elif r == "unresolved":
                    counts["unresolved_to_supported"] += 1
                else:
                    counts["winner_flipped"] += 1
        recs.append([a, b, r, e, changed])
    return recs, counts


def run_diff(registered_path, exploratory_path, name, out_dir) -> dict:
    if not re.fullmatch(r"[A-Za-z0-9_-]+", name):
        raise ExploratoryError("--name may only contain letters, digits, '_' and '-'")
    recs, counts = diff(registered_path, exploratory_path)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    _write(out / f"exploratory_decisions_{name}.csv", _csv_text(["a", "b", "registered", "exploratory", "changed"], recs))
    _write(out / f"exploratory_decisions_{name}.json", json.dumps(counts, indent=1, sort_keys=True) + "\n")
    return counts


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("tables")
    t.add_argument("run_dir")
    t.add_argument("--tables", required=True)
    t.add_argument("--out", required=True)
    t.add_argument("--tasks", default=None)
    d = sub.add_parser("diff")
    d.add_argument("registered")
    d.add_argument("exploratory")
    d.add_argument("--name", required=True)
    d.add_argument("--out", required=True)
    a = p.parse_args(argv)
    try:
        if a.cmd == "tables":
            notes = run_tables(a.run_dir, a.tables, a.out, a.tasks)
            f, g, lg = notes["failure_as_random"], notes["one_unit_per_group"], notes["log"]
            print(f"failure_as_random: {f['n_datasets']} datasets x {f['n_methods']} methods, "
                  f"{f['n_cells_set_to_one']} cells set to 1.0")
            print(f"one_unit_per_group: {g['n_groups']} groups")
            print("log: written" if lg["written"] else f"log: NOT written ({lg['reason']})")
        else:
            c = run_diff(a.registered, a.exploratory, a.name, a.out)
            print(f"{a.name}: pairs {c['pairs_registered']} registered / {c['pairs_exploratory']} exploratory; "
                  f"supported {c['supported_registered']} / {c['supported_exploratory']}; changed {c['changed']} "
                  f"(supported->unresolved {c['supported_to_unresolved']}, unresolved->supported "
                  f"{c['unresolved_to_supported']}, flipped {c['winner_flipped']}); "
                  f"not in registered {c['not_in_registered']}")
    except (OSError, ValueError, KeyError) as exc:      # ExploratoryError is a ValueError
        print(f"exploratory_checks: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
