"""EXP-20261202-GB-1: Jaccard overlap of the top edges of every two methods, from the kept edge lists (descriptive).

    python benchmarks/results/EXP-20261202-GB-1/edge_jaccard.py ARTIFACTS_DIR --top 1000 --out DIR

Reads ``ARTIFACTS_DIR/<task>/<arm>/ctx<i>/<method>.tsv.gz`` (what ``real_bench --keep-artifacts`` writes: columns
source, target, weight, already sorted by weight, descending, with a stable sort). Definition fixed in the record
(amendment A2):

* per context and arm, between every two methods, on the sets of directed (source, target) pairs, sign ignored, of
  each method's first ``top`` kept edges, in the order of the kept file (the runner's own ranking);
* a list with fewer than ``top`` edges uses all its edges (reported in ``short_lists``);
* two empty lists: not defined, left out and reported (``empty_pairs``); one empty and one not: 0;
* the methods are those of the run (``RUN_CONFIG.json`` or ``--methods``), never the files found; the contexts are the
  context folders, so a context where every method failed is still seen; a method with no kept file in a context (it
  failed there) is counted in ``missing_lists`` and the pair is not defined there;
* units are the tables' unit ids (task id without ``cxg__``); only the planned tasks (``real_tasks.json``) are read;
* the per-dataset value is the mean over the contexts where it is defined; the summary is the mean and the median
  over datasets;
* ties at the cut: lists whose ``top``-th and (``top``+1)-th weights are equal are reported (``tie_lists``).
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import re
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

_CTX = re.compile(r"^ctx(\d+)$")


def _read_top(path: Path, top: int):
    df = pd.read_csv(path, sep="\t", nrows=top + 1, dtype={"source": str, "target": str})
    n = len(df)
    tie = bool(n > top and float(df["weight"].iloc[top - 1]) == float(df["weight"].iloc[top]))
    pairs = frozenset(zip(df["source"].iloc[:top], df["target"].iloc[:top]))
    return pairs, min(n, top), tie


def _unit(task_id: str) -> str:
    """The unit id of ``build_tables.py`` (the task id without the ``cxg__`` prefix)."""
    return task_id[len("cxg__"):] if task_id.startswith("cxg__") else task_id


def _config_methods(art: Path) -> list[str]:
    cfg = art.parent / "RUN_CONFIG.json"
    if not cfg.exists():
        raise ValueError(f"no method list: pass methods or put RUN_CONFIG.json next to {art.name}")
    models = json.loads(cfg.read_text(encoding="utf-8"))["scientific_config"].get("models", [])
    return [m for m in models if m != "random_baseline"]


def _planned_tasks(art: Path):
    tp = next((p for p in (art.parent / "real_tasks.json", art.parent / "tasks.json") if p.exists()), None)
    if tp is None:
        return None
    payload = json.loads(tp.read_text(encoding="utf-8"))
    return [str(t["id"]) for t in (payload["tasks"] if isinstance(payload, dict) else payload)]


def compute(artifacts_dir, top: int = 1000, methods=None, tasks=None) -> dict:
    """``methods``: the run's method list (default: ``RUN_CONFIG.json`` next to the artifacts folder), never the
    files found; ``tasks``: the planned task ids (default: ``real_tasks.json`` next to it, else every folder)."""
    art = Path(artifacts_dir)
    if not art.is_dir():
        raise ValueError(f"{art.name}: not a folder")
    methods = list(methods) if methods is not None else _config_methods(art)
    tasks = list(tasks) if tasks is not None else _planned_tasks(art)
    wanted = set(methods)
    lists = {}                         # (unit, arm, ctx) -> {method: pairs}; a key exists for every context folder
    arms = set()
    notes = {"short_lists": [], "empty_pairs": [], "tie_lists": [], "missing_lists": []}
    for task_dir in sorted(p for p in art.iterdir() if p.is_dir()):
        if tasks is not None and task_dir.name not in tasks:
            continue
        unit = _unit(task_dir.name)
        for arm_dir in sorted(p for p in task_dir.iterdir() if p.is_dir()):
            for ctx_dir in sorted(p for p in arm_dir.iterdir() if p.is_dir() and _CTX.match(p.name)):
                ctx = int(_CTX.match(ctx_dir.name).group(1))
                arms.add(arm_dir.name)
                by_m = lists.setdefault((unit, arm_dir.name, ctx), {})
                for m in methods:
                    f = ctx_dir / f"{m}.tsv.gz"
                    if not f.exists():
                        continue
                    pairs, n, tie = _read_top(f, top)
                    by_m[m] = pairs
                    if n < top:
                        notes["short_lists"].append({"unit": unit, "arm": arm_dir.name, "context": ctx,
                                                     "method": m, "n_edges": n})
                    if tie:
                        notes["tie_lists"].append({"unit": unit, "arm": arm_dir.name, "context": ctx, "method": m})
    values = {}                       # (unit, arm, a, b) -> [jaccard per defined context]
    for (unit, arm, ctx), by_m in sorted(lists.items()):
        for m in methods:
            if m not in by_m:
                notes["missing_lists"].append({"unit": unit, "arm": arm, "context": ctx, "method": m})
        for a, b in combinations(sorted(by_m), 2):
            sa, sb = by_m[a], by_m[b]
            union = len(sa | sb)
            if union == 0:
                notes["empty_pairs"].append({"unit": unit, "arm": arm, "context": ctx, "method_a": a, "method_b": b})
                continue
            values.setdefault((unit, arm, a, b), []).append(len(sa & sb) / union)
    by_dataset = [{"unit": u, "arm": arm, "method_a": a, "method_b": b, "n_contexts": len(v),
                   "jaccard": float(np.mean(v))}
                  for (u, arm, a, b), v in sorted(values.items(), key=lambda kv: (kv[0][1], kv[0][2], kv[0][3], kv[0][0]))]
    grouped = {}
    for r in by_dataset:
        grouped.setdefault((r["arm"], r["method_a"], r["method_b"]), []).append(r["jaccard"])
    summary = [{"arm": arm, "method_a": a, "method_b": b, "n_datasets": len(v),
                "mean": float(np.mean(v)), "median": float(np.median(v))} for (arm, a, b), v in sorted(grouped.items())]
    return {"top": top, "methods": methods, "by_dataset": by_dataset, "summary": summary, "notes": notes}


def _csv_text(header, records) -> str:
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(header)
    w.writerows(records)
    return buf.getvalue()


def write(res: dict, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    h1 = ["unit", "arm", "method_a", "method_b", "n_contexts", "jaccard"]
    (out / "jaccard_by_dataset.csv").write_text(_csv_text(h1, [[r[k] if k != "jaccard" else repr(r[k]) for k in h1]
                                                               for r in res["by_dataset"]]), encoding="utf-8", newline="\n")
    h2 = ["arm", "method_a", "method_b", "n_datasets", "mean", "median"]
    (out / "jaccard_summary.csv").write_text(_csv_text(h2, [[r[k] if k not in ("mean", "median") else repr(r[k]) for k in h2]
                                                            for r in res["summary"]]), encoding="utf-8", newline="\n")
    n = res["notes"]
    payload = {"top": res["top"], **{k: n[k] for k in sorted(n)},
               "counts": {k: len(n[k]) for k in sorted(n)}}
    (out / "jaccard_notes.json").write_text(json.dumps(payload, indent=1, sort_keys=True) + "\n",
                                            encoding="utf-8", newline="\n")


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("artifacts_dir")
    p.add_argument("--top", type=int, default=1000)
    p.add_argument("--methods", default=None, help="comma-separated; default: RUN_CONFIG.json next to the artifacts")
    p.add_argument("--out", required=True)
    a = p.parse_args(argv)
    if a.top < 1:
        p.error("--top must be at least 1")
    try:
        res = compute(a.artifacts_dir, a.top, a.methods.split(',') if a.methods else None)
    except (OSError, ValueError, KeyError) as exc:
        print(f"edge_jaccard: {exc}", file=sys.stderr)
        return 2
    write(res, Path(a.out))
    n = res["notes"]
    print(f"{len(res['by_dataset'])} dataset-pair values, {len(res['summary'])} method pairs; "
          + ", ".join(f"{k} {len(n[k])}" for k in sorted(n)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
