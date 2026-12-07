"""EXP-20261202-GB-1: the sizing, availability and budget decision of rule (d), computed mechanically.

    python benchmarks/results/EXP-20261202-GB-1/sizing_decision.py SIZING_DIR [--methods a,b,...] [--budget-hours 4]

Reads ``SIZING_DIR/runs.tsv`` (columns method, dataset, exit_status, wall_seconds, limit_seconds; one line per run, also
when the limit was hit; the last line per method and dataset is the one that counts, a truncated line is ignored with
a warning) and ``SIZING_DIR/<method>/ds<i>/rows/*.json`` (the row ``real_bench`` writes when a run finishes).
Nothing here reads a score of sets A or B.

* too slow: a run that hit the limit (``timeout`` exits 124; exit 137 at or after the limit counts too), or
  ``m_<method>_<arm>_seconds`` above 2 h (standalone seconds) on a sizing dataset and arm. Not run in the main job.
  A combined method leaves with its base (a slow base takes its ``_motif`` and ``_cistarget`` forms with it).
* availability: a method (not too slow) with no finite AUPRC ratio on a sizing dataset and arm, a killed run (137
  before the limit) or no row, is listed with its error. A method with no row on a sizing dataset and no limit hit
  there is UNRESOLVED: it is never in the list of models and the script exits non-zero naming it.
* budget: on the larger sizing dataset (most cells, ``n_cells_in``), t(m) = baseline + auto seconds of method m, minus
  the base's standalone seconds for a combined method (not below zero: in the main run a base's network is computed once
  and reused by its combined forms, ``real_bench.score_models`` ``cache[base]``), P = median over the completed rows that
  carry the method's seconds of (whole-task ``seconds`` minus the method's standalone seconds), T = P + sum of t(m) over
  the methods kept. Methods are removed slowest first (a base takes its forms with it) while T is above the budget (4 h).
Writes ``decision.json`` and ``decision.md`` into SIZING_DIR and prints the final ``MODELS`` string joined by '+',
in the registered order.
"""
from __future__ import annotations

import argparse
import json
import math
import statistics
import sys
from pathlib import Path

REGISTERED_METHODS = [
    "spearman_signed", "pearson_signed", "mutual_info", "clr", "aracne3", "ppcor", "lasso", "random_forest", "genie3",
    "grnboost2", "regdiffusion", "motif_prior", "pearson_motif", "grnboost2_motif", "regdiffusion_motif",
    "pearson_cistarget", "grnboost2_cistarget", "bicor", "wgcna_tom", "propr_rho", "aracne_dpi", "mrnet", "tigress",
    "bbsr", "pcnet", "extra_trees", "gradient_boosting", "community"]
ARMS = ("baseline", "auto")
LIMIT_EXIT, KILL_EXIT = 124, 137        # `timeout` exits 124 at the limit; 137 = killed (SIGKILL)
DEFAULT_LIMIT = 16200                   # 4 h 30 min, the job's default, when runs.tsv has no limit column
DATASETS = (0, 1)


def _num(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def _base(method: str):
    """The base method of a combined method, from the runner's own ``_split_combined`` (None for a plain method)."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "benchmarks"))
    import real_bench
    base, combiner = real_bench._split_combined(method)
    return base if combiner else None


def _read_runs(sizing: Path, warnings: list) -> dict:
    """{(method, dataset): {exit, wall, limit}}: the last well-formed line per method and dataset wins."""
    path = sizing / "runs.tsv"
    runs = {}
    if not path.exists():
        return runs
    lines = path.read_text(encoding="utf-8").splitlines()
    for n, line in enumerate(lines[1:], start=2):
        f = line.split("\t")
        try:
            if len(f) < 4:
                raise ValueError("too few fields")
            rec = {"exit": int(f[2]), "wall": float(f[3]), "limit": float(f[4]) if len(f) > 4 and f[4] != "" else DEFAULT_LIMIT}
            key = (f[0], int(f[1]))
        except ValueError:
            warnings.append(f"ignored a truncated or malformed line {n} of runs.tsv")
            continue
        runs[key] = rec
    return runs


def _limit_hit(run) -> bool:
    return bool(run) and (run["exit"] == LIMIT_EXIT or (run["exit"] == KILL_EXIT and run["wall"] >= run["limit"]))


def _killed(run) -> bool:
    return bool(run) and run["exit"] == KILL_EXIT and run["wall"] < run["limit"]


def _read_rows(sizing: Path, methods) -> dict:
    rows = {}
    for m in methods:
        for d in sorted((sizing / m).glob("ds*")):
            files = sorted((d / "rows").glob("*.json")) if (d / "rows").is_dir() else []
            if files:
                rows[(m, int(d.name[2:]))] = json.loads(files[0].read_text(encoding="utf-8"))
    return rows


def decide(sizing_dir, methods=None, budget_hours: float = 4, too_slow_hours: float = 2, datasets=DATASETS) -> dict:
    sizing = Path(sizing_dir)
    methods = list(methods or REGISTERED_METHODS)
    warnings: list[str] = []
    runs, rows = _read_runs(sizing, warnings), _read_rows(sizing, methods)
    limit_s = too_slow_hours * 3600
    base_of = {m: _base(m) for m in methods}

    too_slow, slow = [], set()
    for m in methods:
        if any(_limit_hit(runs.get((m, d))) for d in datasets):
            too_slow.append({"method": m, "reason": "over the limit", "seconds": None})
            slow.add(m)
            continue
        over = []
        for d in datasets:
            row = rows.get((m, d))
            for arm in ARMS:
                s = _num((row or {}).get(f"m_{m}_{arm}_seconds"))
                if s is not None and s > limit_s:
                    over.append((s, row.get("task"), arm))
        if over:
            s, task, arm = max(over, key=lambda x: (x[0], str(x[1]), x[2]))
            too_slow.append({"method": m, "reason": f"above 2 h on {task}, {arm} arm", "seconds": s})
            slow.add(m)
    for m in methods:                                      # a slow base takes its combined forms with it
        if m not in slow and base_of[m] in slow:
            too_slow.append({"method": m, "reason": f"its base {base_of[m]} is too slow", "seconds": None})
            slow.add(m)

    availability, unresolved = [], []
    for m in methods:
        if m in slow:
            continue
        missing = []
        for d in datasets:
            run, row = runs.get((m, d)), rows.get((m, d))
            if _killed(run):
                availability.append({"method": m, "dataset": f"ds{d}", "arm": None,
                                     "error": f"killed run (exit status 137 after {run['wall']:.0f} s, before the limit: "
                                              "memory?)"})
            elif row is None:
                availability.append({"method": m, "dataset": f"ds{d}", "arm": None,
                                     "error": "no run recorded" if run is None else f"no result row (exit status {run['exit']})"})
            for arm in ARMS if row is not None else ():
                if _num(row.get(f"m_{m}_{arm}_auprc_ratio")) is None:
                    availability.append({"method": m, "dataset": row.get("task"), "arm": arm,
                                         "error": str(row.get(f"m_{m}_{arm}_error", "no error recorded"))})
            if row is None:
                missing.append(f"ds{d}")
        if missing:
            unresolved.append({"method": m, "reason": "no result row on " + ", ".join(missing)})
    unresolved_names = {u["method"] for u in unresolved}

    cells = {row.get("task"): int(row.get("n_cells_in", 0)) for row in rows.values()}
    larger = max(cells, key=lambda t: (cells[t], str(t))) if cells else None
    on_larger = {m: row for (m, d), row in rows.items() if row.get("task") == larger}

    def standalone(row, m):
        return sum(_num(row.get(f"m_{m}_{arm}_seconds")) or 0.0 for arm in ARMS)

    def usable(row, m):        # completed, with the method's seconds on both arms and the whole-task seconds
        return (row.get("status") == "completed" and _num(row.get("seconds")) is not None
                and all(_num(row.get(f"m_{m}_{arm}_seconds")) is not None for arm in ARMS))

    resid = [_num(row["seconds"]) - standalone(row, m) for m, row in on_larger.items() if usable(row, m)]
    P = statistics.median(resid) if resid else 0.0
    own = {m: (standalone(on_larger[m], m) if m in on_larger else 0.0) for m in methods}
    t = {}
    for m in methods:
        b = base_of[m]
        t[m] = max(0.0, own[m] - own.get(b, 0.0)) if b else own[m]
    kept = [m for m in methods if m not in slow and m not in unresolved_names]
    T_before = P + sum(t[m] for m in kept)
    removed, T, order = [], T_before, list(kept)
    while T > budget_hours * 3600 and order:
        m = max(order, key=lambda x: (t[x], order.index(x)))
        removed.append({"method": m, "seconds": t[m], "reason": "removed for the budget (slowest first)"})
        order.remove(m)
        T -= t[m]
        for f in [x for x in order if base_of[x] == m]:        # its combined forms leave with the base
            removed.append({"method": f, "seconds": t[f], "reason": f"its base {m} left the run for the budget"})
            order.remove(f)
            T -= t[f]
    final = [m for m in methods if m in order]
    return {"methods": methods, "limit_hours_per_method_arm": too_slow_hours, "budget_hours": budget_hours,
            "too_slow": too_slow, "availability": availability, "unresolved": unresolved, "warnings": warnings,
            "larger_dataset": larger, "P_seconds": P, "T_before_seconds": T_before, "T_after_seconds": T,
            "budget_table": [{"method": m, "t_seconds": t[m], "standalone_seconds": own[m]}
                             for m in sorted(kept, key=lambda x: (-t[x], x))],
            "removed_for_budget": removed, "final_models": final, "models_string": "+".join(final)}


def _md(d: dict) -> str:
    L = ["# Sizing decision (rule (d))", "",
         f"- larger sizing dataset: {d['larger_dataset']}", f"- P = {d['P_seconds']:.1f} s; T before = {d['T_before_seconds']:.1f} s; "
         f"T after = {d['T_after_seconds']:.1f} s; budget {d['budget_hours']} h", ""]
    if d["warnings"]:
        L += ["## Warnings"] + [f"- {w}" for w in d["warnings"]] + [""]
    if d["unresolved"]:
        L += [f"## UNRESOLVED, not in MODELS ({len(d['unresolved'])}): fix and repeat their sizing"]
        L += [f"- {u['method']}: {u['reason']}" for u in d["unresolved"]] + [""]
    L += [f"## Not run at default settings: too slow ({len(d['too_slow'])})"]
    L += [f"- {x['method']}: {x['reason']}" + ("" if x["seconds"] is None else f", {x['seconds']:.1f} s") for x in d["too_slow"]] or ["- none"]
    L += ["", f"## Availability, to investigate before the main job ({len(d['availability'])})"]
    L += [f"- {x['method']} / {x['dataset']} / {x['arm']}: {x['error']}" for x in d["availability"]] or ["- none"]
    L += ["", "## Budget table (seconds over both arms, larger dataset; a combined method net of its base)"]
    L += [f"- {x['method']}: {x['t_seconds']:.1f} (standalone {x['standalone_seconds']:.1f})" for x in d["budget_table"]] or ["- none"]
    L += ["", f"## Removed for the budget ({len(d['removed_for_budget'])})"]
    L += [f"- {x['method']}: {x['seconds']:.1f} s; {x['reason']}" for x in d["removed_for_budget"]] or ["- none"]
    L += ["", f"## Final: {len(d['final_models'])} methods", "", f"MODELS={d['models_string']}"]
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("sizing_dir")
    p.add_argument("--methods", default=None, help="comma-separated; default the 28 registered methods")
    p.add_argument("--budget-hours", type=float, default=4)
    a = p.parse_args(argv)
    try:
        d = decide(a.sizing_dir, a.methods.split(",") if a.methods else None, a.budget_hours)
    except (OSError, ValueError, KeyError) as exc:
        print(f"sizing_decision: {exc}", file=sys.stderr)
        return 2
    text = _md(d)
    out = Path(a.sizing_dir)
    (out / "decision.json").write_text(json.dumps(d, indent=1, sort_keys=True) + "\n", encoding="utf-8", newline="\n")
    (out / "decision.md").write_text(text, encoding="utf-8", newline="\n")
    print(text)
    return 3 if d["unresolved"] else 0


if __name__ == "__main__":
    sys.exit(main())
