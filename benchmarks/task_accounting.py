"""Account for every task of a registered task list against the rows a run wrote (rule (e) of a record).

    python benchmarks/task_accounting.py TASKS_JSON RUN_DIR [--datasets TSV] [--out DIR]

TASKS_JSON is the registered task list (a JSON list of objects with ``id``, ``dataset`` and
``condition``, as ``candidate_study.py plan`` writes it). RUN_DIR holds ``rows/<task>.json``; a row whose
``error`` is empty is a completed task, a row with an ``error`` is a permanent error (nothing is hidden or
reclassified), and a listed task without a row is missing. Every task is in exactly one of the three, so
completed + errors + missing = the size of the list; a row that is not in the list is reported as
``unlisted`` and makes the script exit with 1.

Writes ``MISSING.tsv`` (every task without a score: status ``missing`` or ``error``, with the error class
and, when ``--datasets`` is given, the dataset's file size in bytes) and ``ACCOUNTING.json`` (the counts,
overall and per condition, the error classes, and the sha256 of the task list) into ``--out`` (default
RUN_DIR). The numbers in a record come from these two files, not from hand.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path


def error_class(error) -> str:
    """The exception name when the text starts with one (``ZeroDivisionError: ...``), else the first words."""
    text = str(error).strip().splitlines()[0] if str(error).strip() else ""
    head = text.split(":", 1)[0].strip()
    return head if head and " " not in head else text[:60]


def dataset_sizes(tsv) -> dict[str, int]:
    """Task dataset id (``cxg__`` + the folder with ``/`` as ``__``) -> file size in bytes."""
    sizes = {}
    with open(tsv, encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            sizes["cxg__" + row["folder"].replace("/", "__")] = int(row["filesize"])
    return sizes


def account(tasks_path, run_dir, datasets=None) -> dict:
    raw = Path(tasks_path).read_bytes()
    tasks = json.loads(raw)
    ids = [t["id"] for t in tasks]
    if len(set(ids)) != len(ids):
        raise ValueError(f"{tasks_path}: duplicate task ids in the registered list")
    rows = {}
    for path in sorted((Path(run_dir) / "rows").glob("*.json")):
        row = json.loads(path.read_text(encoding="utf-8"))
        rows[row.get("task", path.stem)] = row
    sizes = dataset_sizes(datasets) if datasets else {}
    listed = set(ids)
    result = {"tasks_sha256": hashlib.sha256(raw).hexdigest(), "tasks": len(ids), "rows": len(rows),
              "unlisted": sorted(set(rows) - listed), "completed": 0, "errors": 0, "missing": 0,
              "by_condition": {}, "error_classes": {}, "without_score": []}
    classes = Counter()
    for t in tasks:
        row = rows.get(t["id"])
        cond = result["by_condition"].setdefault(t["condition"], {"tasks": 0, "completed": 0,
                                                                  "errors": 0, "missing": 0})
        cond["tasks"] += 1
        if row is not None and not row.get("error"):
            status, detail = "completed", ""
        elif row is not None:
            status, detail = "errors", error_class(row["error"])
            classes[detail] += 1
        else:
            status, detail = "missing", ""
        result[status] += 1
        cond[status] += 1
        if status != "completed":
            result["without_score"].append({"task": t["id"], "dataset": t["dataset"],
                                            "condition": t["condition"],
                                            "status": "error" if status == "errors" else "missing",
                                            "error_class": detail,
                                            "file_size_bytes": sizes.get(t["dataset"], "")})
    result["error_classes"] = dict(classes)
    result["consistent"] = (result["completed"] + result["errors"] + result["missing"] == result["tasks"]
                            and not result["unlisted"])
    return result


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("tasks")
    ap.add_argument("run_dir")
    ap.add_argument("--datasets", help="EXP-...datasets.tsv (columns folder, filesize), for the sizes")
    ap.add_argument("--out", help="where to write MISSING.tsv and ACCOUNTING.json (default RUN_DIR)")
    args = ap.parse_args(argv)
    r = account(args.tasks, args.run_dir, args.datasets)
    out = Path(args.out or args.run_dir)
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "MISSING.tsv", "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["task", "dataset", "condition", "status", "error_class", "file_size_bytes"])
        for w in r["without_score"]:
            writer.writerow([w["task"], w["dataset"], w["condition"], w["status"], w["error_class"],
                             w["file_size_bytes"]])
    summary = {k: v for k, v in r.items() if k != "without_score"}
    (out / "ACCOUNTING.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"tasks {r['tasks']} (sha256 {r['tasks_sha256'][:12]}), rows {r['rows']}")
    print(f"completed {r['completed']}, permanent errors {r['errors']}, missing {r['missing']}; "
          f"sum {r['completed'] + r['errors'] + r['missing']}")
    for cond, c in r["by_condition"].items():
        print(f"  {cond}: {c['tasks']} tasks, completed {c['completed']}, errors {c['errors']}, "
              f"missing {c['missing']}")
    for cls, n in r["error_classes"].items():
        print(f"  error class {cls}: {n}")
    if r["unlisted"]:
        print(f"UNLISTED rows (not in the task list): {len(r['unlisted'])}")
    print("consistent" if r["consistent"] else "INCONSISTENT")
    return 0 if r["consistent"] else 1


if __name__ == "__main__":
    sys.exit(main())
