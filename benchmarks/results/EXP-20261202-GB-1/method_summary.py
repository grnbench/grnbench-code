"""EXP-20261202-GB-1, fourth amendment R1: one descriptive row per listed method and endpoint family.

    python benchmarks/results/EXP-20261202-GB-1/method_summary.py TABLES_DIR COMPARE_DIR --out DIR

``TABLES_DIR`` is the output of ``build_tables.py`` (``table_<metric>_<arm>.csv``, ``listing_<metric>_<arm>.json``);
``COMPARE_DIR`` holds one ``grnbench compare`` output folder per family, found as the folder whose path (below
COMPARE_DIR) contains ``<metric>_<arm>`` and that has a ``comparison.json``. For each of the four families
(auprc_ratio and epr, baseline and auto arm) that has both a table and a comparison, ``method_summary_<metric>_<arm>.csv``
gets one row per listed method (kept methods plus methods left out by rule (c)):

    method, group, in_family, n_datasets, mean, ci95_low, ci95_high, holm_wins, holm_losses, unresolved,
    n_scored_datasets, n_no_finite_score

The mean and the two-sided 95% Student t interval over datasets are descriptive (one method at a time, not
simultaneous). Win, loss and unresolved counts are those of the family's own ``comparison.json`` (Holm over the family;
a zero-variance pair is unresolved; "unresolved" is never read as "equal"). ``n_scored_datasets`` and
``n_no_finite_score`` come from ``listing_<family>.json`` as ``build_tables.py`` wrote it. Rows are ordered by mean on
the primary family (auprc_ratio, baseline), descending, methods not in that family last, the same order in every file
(alphabetical, with a console line saying so, when the primary family has no table).

Each ``comparison.json`` must belong to the table next to it, else exit code 2: its ``n_units`` equals the number of
units in the table, its ``input.sha256`` (written by ``grnbench compare``) equals the SHA-256 of the table file's bytes,
and its ``n_pairs`` equals k*(k-1)/2 for the table's k methods.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t as student_t

ARMS = ("baseline", "auto")
METRICS = ("auprc_ratio", "epr")
FAMILIES = [f"{m}_{a}" for m in METRICS for a in ARMS]
PRIMARY = "auprc_ratio_baseline"
MOTIF_METHODS = frozenset({"motif_prior", "pearson_motif", "grnboost2_motif", "regdiffusion_motif",
                           "pearson_cistarget", "grnboost2_cistarget"})
COLUMNS = ["method", "group", "in_family", "n_datasets", "mean", "ci95_low", "ci95_high", "holm_wins",
           "holm_losses", "unresolved", "n_scored_datasets", "n_no_finite_score"]


class SummaryError(ValueError):
    """An input that does not fit what ``build_tables.py`` and ``grnbench compare`` write."""


def group_of(method: str) -> str:
    return "motif" if method in MOTIF_METHODS else "expression"


def mean_and_interval(values) -> tuple[float, float | None, float | None]:
    """Mean and two-sided 95% Student t interval over datasets (sd with ddof=1); no interval when n < 2."""
    v = np.asarray(list(values), dtype=float)
    n = len(v)
    if n == 0:
        raise SummaryError("no scores")
    mean = float(v.mean())
    if n < 2:
        return mean, None, None
    half = float(student_t.ppf(0.975, n - 1)) * float(v.std(ddof=1)) / math.sqrt(n)
    return mean, mean - half, mean + half


def pair_counts(comparison: dict, methods: list[str]) -> dict[str, tuple[int, int, int]]:
    """Per method: (pairs won, pairs lost, pairs unresolved) under the comparison's own Holm decisions."""
    if sorted(comparison.get("methods", [])) != sorted(methods):
        raise SummaryError("the comparison's methods differ from the family table's methods")
    counts = {m: [0, 0, 0] for m in methods}
    for p in comparison["pairs"]:
        a, b, w = p["a"], p["b"], p.get("winner")
        if a not in counts or b not in counts:
            raise SummaryError(f"pair {a}/{b} names a method that is not in the family")
        if w is None:
            counts[a][2] += 1
            counts[b][2] += 1
        elif w in (a, b):
            counts[w][0] += 1
            counts[b if w == a else a][1] += 1
        else:
            raise SummaryError(f"pair {a}/{b} has winner {w!r}, which is neither of them")
    for m, (w, l, u) in counts.items():
        if w + l + u != len(methods) - 1:
            raise SummaryError(f"{m}: wins {w} + losses {l} + unresolved {u} != {len(methods) - 1} "
                               "(number of family methods - 1): the pairs of the comparison are incomplete or duplicated")
    return {m: tuple(c) for m, c in counts.items()}


def find_comparison(compare_dir: Path, family: str) -> Path | None:
    hits = sorted(p for p in compare_dir.rglob("comparison.json") if family in p.parent.relative_to(compare_dir).as_posix())
    if len(hits) > 1:
        raise SummaryError(f"{len(hits)} comparison.json files for {family} under {compare_dir}: "
                           + ", ".join(h.parent.relative_to(compare_dir).as_posix() for h in hits))
    return hits[0] if hits else None


def _read_table(path: Path) -> pd.DataFrame:
    t = pd.read_csv(path, dtype={"unit": str, "method": str})
    if list(t.columns) != ["unit", "method", "score"]:
        raise SummaryError(f"{path.name}: columns are not unit,method,score")
    return t


def _no_finite(listing: dict) -> dict[str, int]:
    """Scored datasets without a finite score, per listed method, from ``build_tables.py``'s listing: a dropped method
    carries its own count; a kept method lacks a score exactly on the datasets the complete-case step removed for it."""
    out = {d["method"]: int(d["n_nonfinite"]) for d in listing["methods_dropped"]}
    for m in listing["kept_methods"]:
        out[m] = sum(1 for d in listing["datasets_dropped"] if m in d["caused_by"])
    return out


def check_comparison_belongs_to_table(comparison: dict, table: pd.DataFrame, table_sha256: str) -> None:
    """The comparison must have been computed from this very table. ``grnbench compare`` writes ``n_units``,
    ``n_pairs`` and ``input.sha256`` (the SHA-256 of the scores file it read) into ``comparison.json``."""
    n_units = table["unit"].nunique()
    if comparison.get("n_units") != n_units:
        raise SummaryError(f"the comparison's n_units ({comparison.get('n_units')!r}) differs from the number of "
                           f"units in the table ({n_units}): the comparison was not computed from this table")
    recorded = (comparison.get("input") or {}).get("sha256")
    if not isinstance(recorded, str) or recorded.lower() != table_sha256:
        raise SummaryError("the sha256 of the comparison's input (input.sha256 in comparison.json) is not the sha256 "
                           "of the table file next to it: the comparison was not computed from this table")
    k = table["method"].nunique()
    if comparison.get("n_pairs") != k * (k - 1) // 2:
        raise SummaryError(f"the comparison's n_pairs ({comparison.get('n_pairs')!r}) is not k*(k-1)/2 = "
                           f"{k * (k - 1) // 2} for the {k} methods of the table")


def summarise_family(table: pd.DataFrame, listing: dict, comparison: dict, table_sha256: str) -> dict[str, dict]:
    kept = sorted(listing["kept_methods"])
    if sorted(table["method"].unique()) != kept:
        raise SummaryError("the table's methods differ from the listing's kept methods")
    check_comparison_belongs_to_table(comparison, table, table_sha256)
    counts = pair_counts(comparison, kept)
    nof = _no_finite(listing)
    by_method = {m: g["score"].astype(float).tolist() for m, g in table.groupby("method")}
    rows = {}
    for m in nof:
        row = {"method": m, "group": group_of(m), "n_scored_datasets": int(listing["n_scored"]),
               "n_no_finite_score": nof[m]}
        if m in by_method:
            mean, lo, hi = mean_and_interval(by_method[m])
            w, l, u = counts[m]
            row.update(in_family=1, n_datasets=len(by_method[m]), mean=repr(mean),
                       ci95_low="" if lo is None else repr(lo), ci95_high="" if hi is None else repr(hi),
                       holm_wins=w, holm_losses=l, unresolved=u)
        else:
            row.update(in_family=0, n_datasets=0, mean="", ci95_low="", ci95_high="", holm_wins="", holm_losses="",
                       unresolved="")
        rows[m] = row
    return rows


def run(tables_dir, compare_dir, out_dir) -> list[str]:
    tables, cmp_root, out = Path(tables_dir), Path(compare_dir), Path(out_dir)
    loaded, lines = {}, []
    listings = {}
    for fam in FAMILIES:
        lp = tables / f"listing_{fam}.json"
        if lp.exists():
            listings[fam] = json.loads(lp.read_text(encoding="utf-8"))
    # order: primary family means, descending (ties by name); everything else listed afterwards, by name
    primary_mean: dict[str, float] = {}
    if (tables / f"table_{PRIMARY}.csv").exists():
        pt = _read_table(tables / f"table_{PRIMARY}.csv")
        primary_mean = {m: float(g["score"].mean()) for m, g in pt.groupby("method")}
    else:
        lines.append(f"ordering: the primary family {PRIMARY} has no table (not tested): rows are in alphabetical order")
    all_listed = {m for fam in listings.values() for m in _no_finite(fam)}
    order = sorted(primary_mean, key=lambda m: (-primary_mean[m], m)) + sorted(all_listed - set(primary_mean))
    for fam in FAMILIES:
        tp = tables / f"table_{fam}.csv"
        cp = find_comparison(cmp_root, fam)
        if fam not in listings or not tp.exists():
            lines.append(f"{fam}: skipped (no table: the family was not tested)")
            continue
        if cp is None:
            lines.append(f"{fam}: skipped (no comparison.json under {cmp_root.name}/ whose path contains {fam})")
            continue
        comparison = json.loads(cp.read_text(encoding="utf-8"))
        rows = summarise_family(_read_table(tp), listings[fam], comparison, hashlib.sha256(tp.read_bytes()).hexdigest())
        loaded[fam] = ([rows[m] for m in order if m in rows], comparison)
        n_in = sum(r["in_family"] for r in rows.values())
        n_datasets = next((r["n_datasets"] for r in rows.values() if r["in_family"]), 0)
        supported = sum(1 for p in comparison["pairs"] if p.get("winner") is not None)
        lines.append(f"{fam}: methods in family {n_in}, datasets {n_datasets}, supported pairs {supported}")
    out.mkdir(parents=True, exist_ok=True)
    for fam, (rows, _) in loaded.items():
        with open(out / f"method_summary_{fam}.csv", "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(COLUMNS)
            w.writerows([[r[c] for c in COLUMNS] for r in rows])
    return lines


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("tables_dir")
    p.add_argument("compare_dir")
    p.add_argument("--out", required=True)
    a = p.parse_args(argv)
    try:
        lines = run(a.tables_dir, a.compare_dir, a.out)
    except (OSError, ValueError, KeyError) as exc:      # SummaryError is a ValueError
        print(f"method_summary: {exc}", file=sys.stderr)
        return 2
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
