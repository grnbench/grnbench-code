"""EXP-20261202-GB-1: long tables ``unit,method,score`` for ``grnbench compare``, one per endpoint family.

    python benchmarks/results/EXP-20261202-GB-1/build_tables.py RUN_DIR --out DIR [--tasks real_tasks.json]

Implements rule (c) of the record, as amended 2026-12-02, because ``compare_units`` refuses a table with a missing
score (it does no pairwise deletion):

1. The methods are the ones in the run's ``RUN_CONFIG.json`` (``scientific_config.models``), never the columns that
   happen to exist; ``random_baseline`` is never in a family. The planned datasets are the tasks file's ids.
2. A planned dataset without a row, or whose row has an error status (not completed), is listed missing (rule (e)).
   Per family, a completed dataset on which no listed method has a finite score on the family's arm and metric is
   listed unscored for that family. N_scored = the completed datasets that are not unscored in the family.
3. Per family (AUPRC ratio and EPR, baseline and auto arm): a method with no finite score on more than 10% of
   N_scored datasets (``10 * n_bad > N_scored``; more than 4 when N_scored = 40) leaves the family, with the reason.
   A method absent from every row has no finite score everywhere.
4. Then every dataset where any remaining method has no finite score is left out (complete cases), with the methods
   that caused it.
5. Fewer than 3 datasets or fewer than 2 methods kept: no table, "not tested".

Output is deterministic: sorted, no timestamps, no absolute paths. Descriptive files: ``seconds.csv`` and
``vs_control.csv`` (each method's score next to the random negative control, ``nc_`` columns).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

ARMS = ("baseline", "auto")
METRICS = ("auprc_ratio", "epr")
CONTROL = "random_baseline"
MIN_UNITS, MIN_METHODS = 3, 2


def _finite(v) -> bool:
    if isinstance(v, bool) or v is None:
        return False
    try:
        return math.isfinite(float(v))
    except (TypeError, ValueError):
        return False


def _unit(task_id: str) -> str:
    return task_id[len("cxg__"):] if task_id.startswith("cxg__") else task_id


def _load(run: Path, tasks_path: Path | None):
    cfg = json.loads((run / "RUN_CONFIG.json").read_text(encoding="utf-8"))
    models = [m for m in cfg["scientific_config"].get("models", []) if m != CONTROL]
    if not models:
        raise ValueError("RUN_CONFIG.json lists no models")
    tp = tasks_path or next((p for p in (run / "real_tasks.json", run / "tasks.json") if p.exists()), None)
    if tp is None:
        raise FileNotFoundError("no tasks file (real_tasks.json) in the run folder")
    payload = json.loads(Path(tp).read_text(encoding="utf-8"))
    tasks = payload["tasks"] if isinstance(payload, dict) else payload
    planned = sorted(str(t["id"]) for t in tasks)
    rows = {}
    for p in sorted((run / "rows").glob("*.json")):
        row = json.loads(p.read_text(encoding="utf-8"))
        rows[str(row.get("task", p.stem))] = row
    return sorted(set(models), key=models.index), planned, rows


def _completed(row: dict) -> bool:
    """A row the runner finished (``status`` completed). An error status (transient or permanent) is a missing
    dataset under rule (e), never an unscored one; a legacy row without ``status`` counts by its ``error`` field."""
    status = row.get("status")
    return status == "completed" if status else not row.get("error")


def _csv_text(header: list[str], records: list[list]) -> str:
    import io
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(header)
    w.writerows(records)
    return buf.getvalue()


def _fmt(v) -> str:
    return repr(float(v))


def _family(models, completed: dict, metric: str, arm: str) -> tuple[dict, dict]:
    col = lambda m: f"m_{m}_{arm}_{metric}"          # noqa: E731
    # a dataset where no listed method has a finite score on this arm and metric (the pipeline refused it on that
    # arm, fewer than 50 reference edges, ...) is unscored for the family: a dataset-level outcome, not 28 failures
    scored = {t: r for t, r in completed.items() if any(_finite(r.get(col(m))) for m in models)}
    n = len(scored)
    info = {"family": f"{metric}_{arm}", "metric": metric, "arm": arm, "n_scored": n,
            "unscored": sorted(_unit(t) for t in completed if t not in scored),
            "methods_dropped": [], "datasets_dropped": [], "kept_methods": [], "kept_datasets": [],
            "tested": False, "reason_not_tested": None}
    bad = {m: sorted(t for t, r in scored.items() if not _finite(r.get(col(m)))) for m in models}
    for m in models:
        if 10 * len(bad[m]) > n:
            no_column = all(col(m) not in r for r in scored.values())
            reason = ("no column in any row" if no_column else
                      f"no finite score on {len(bad[m])} of {n} datasets (more than 10%)")
            info["methods_dropped"].append({"method": m, "n_nonfinite": len(bad[m]),
                                            "datasets": [_unit(t) for t in bad[m]], "reason": reason})
    dropped = {d["method"] for d in info["methods_dropped"]}
    kept_m = [m for m in models if m not in dropped]
    kept_d = []
    for t in sorted(scored):
        causes = [m for m in kept_m if not _finite(scored[t].get(col(m)))]
        if causes:
            info["datasets_dropped"].append({"dataset": _unit(t), "caused_by": causes})
        else:
            kept_d.append(t)
    info["kept_methods"] = sorted(kept_m)
    info["kept_datasets"] = [_unit(t) for t in kept_d]
    info["n_datasets_kept"], info["n_datasets_removed"] = len(kept_d), len(info["datasets_dropped"])
    k = len(kept_m)
    info["n_pairs"], info["n_directed"] = k * (k - 1) // 2, k * (k - 1)
    if len(kept_d) < MIN_UNITS:
        info["reason_not_tested"] = f"fewer than {MIN_UNITS} datasets kept ({len(kept_d)})"
    elif k < MIN_METHODS:
        info["reason_not_tested"] = f"fewer than {MIN_METHODS} methods kept ({k})"
    else:
        info["tested"] = True
    info["_kept_ids"] = kept_d
    return info, scored


def _listing_md(info: dict) -> str:
    L = [f"# Family {info['metric']} / {info['arm']}", "",
         f"- datasets with a score in this family (N_scored): {info['n_scored']}; unscored here: "
         f"{', '.join(info['unscored']) or 'none'}",
         f"- methods kept: {len(info['kept_methods'])}; datasets kept: {info['n_datasets_kept']}; "
         f"datasets removed by the complete-case step: {info['n_datasets_removed']}",
         f"- pairs: {info['n_pairs']}; directed hypotheses: {info['n_directed']}",
         f"- status: {'tested' if info['tested'] else 'not tested: ' + str(info['reason_not_tested'])}", ""]
    L.append(f"## Methods dropped ({len(info['methods_dropped'])})")
    L += [f"- {d['method']}: {d['reason']}; datasets: {', '.join(d['datasets']) or '-'}" for d in info["methods_dropped"]] or ["- none"]
    L += ["", f"## Datasets dropped ({len(info['datasets_dropped'])})"]
    L += [f"- {d['dataset']}: caused by {', '.join(d['caused_by'])}" for d in info["datasets_dropped"]] or ["- none"]
    return "\n".join(L) + "\n"


def build(run_dir, out_dir, tasks_path=None) -> dict:
    run, out = Path(run_dir), Path(out_dir)
    models, planned, rows = _load(run, Path(tasks_path) if tasks_path else None)
    out.mkdir(parents=True, exist_ok=True)
    completed = {t: rows[t] for t in planned if t in rows and _completed(rows[t])}
    ds = {"n_planned": len(planned), "n_completed": len(completed), "models": models,
          "missing": sorted(_unit(t) for t in planned if t not in completed),
          "not_planned_rows": sorted(_unit(t) for t in rows if t not in set(planned))}
    (out / "datasets.json").write_text(json.dumps(ds, indent=1, sort_keys=True) + "\n", encoding="utf-8", newline="\n")
    infos = {}
    for metric in METRICS:
        for arm in ARMS:
            info, scored = _family(models, completed, metric, arm)
            kept_ids = info.pop("_kept_ids")
            name = f"{metric}_{arm}"
            if info["tested"]:
                recs = [[_unit(t), m, _fmt(scored[t][f"m_{m}_{arm}_{metric}"])]
                        for t in kept_ids for m in info["kept_methods"]]
                (out / f"table_{name}.csv").write_text(_csv_text(["unit", "method", "score"], recs), encoding="utf-8", newline="\n")
            (out / f"listing_{name}.json").write_text(json.dumps(info, indent=1, sort_keys=True) + "\n", encoding="utf-8", newline="\n")
            (out / f"listing_{name}.md").write_text(_listing_md(info), encoding="utf-8", newline="\n")
            infos[name] = info
    secs, vs = [], []
    for t in sorted(completed):
        r = completed[t]
        for m in models:
            for arm in ARMS:
                v = r.get(f"m_{m}_{arm}_seconds")
                errored = 1 if f"m_{m}_{arm}_error" in r else 0      # a 0.0 s failure must not look like a fast method
                secs.append([_unit(t), m, arm, _fmt(v) if _finite(v) else "", errored])
                for metric in METRICS:
                    s, c = r.get(f"m_{m}_{arm}_{metric}"), r.get(f"nc_{CONTROL}_{arm}_{metric}")
                    vs.append([_unit(t), arm, metric, m, _fmt(s) if _finite(s) else "", _fmt(c) if _finite(c) else ""])
    (out / "seconds.csv").write_text(_csv_text(["unit", "method", "arm", "seconds", "errored"], secs), encoding="utf-8", newline="\n")
    (out / "vs_control.csv").write_text(_csv_text(["unit", "arm", "metric", "method", "score", "control_score"], vs),
                                        encoding="utf-8", newline="\n")
    return {"datasets": ds, "families": infos}


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("run_dir")
    p.add_argument("--out", required=True)
    p.add_argument("--tasks", default=None)
    a = p.parse_args(argv)
    try:
        res = build(a.run_dir, a.out, a.tasks)
    except (OSError, ValueError, KeyError) as exc:
        print(f"build_tables: {exc}", file=sys.stderr)
        return 2
    d = res["datasets"]
    print(f"planned {d['n_planned']}, completed {d['n_completed']}, missing {len(d['missing'])}")
    for name, i in res["families"].items():
        print(f"{name}: {'tested' if i['tested'] else 'NOT TESTED (' + str(i['reason_not_tested']) + ')'}; "
              f"methods kept {len(i['kept_methods'])}, dropped {len(i['methods_dropped'])}; "
              f"N_scored {i['n_scored']}, unscored {len(i['unscored'])}; "
              f"datasets kept {i['n_datasets_kept']}, removed {i['n_datasets_removed']}; "
              f"{i['n_pairs']} pairs, {i['n_directed']} directed hypotheses")
    return 0


if __name__ == "__main__":
    sys.exit(main())
