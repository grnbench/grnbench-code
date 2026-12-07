"""EXP-20261202-GB-1 analysis scripts and sizing job file, on synthetic rows only.

The scripts live next to the experiment's results (``benchmarks/results/EXP-20261202-GB-1/``); the row and
artifact formats are the ones ``real_bench`` writes (``rows/<task>.json``, ``RUN_CONFIG.json``,
``artifacts/<task>/<arm>/ctx<i>/<method>.tsv.gz``). No output of the experiment is read."""
from __future__ import annotations

import csv
import importlib.util
import json
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "benchmarks" / "results" / "EXP-20261202-GB-1"
sys.path.insert(0, str(ROOT / "benchmarks"))
import real_bench  # noqa: E402

from grnbench.eval.comparison import compare_units, scores_from_long  # noqa: E402


def load(name: str):
    spec = importlib.util.spec_from_file_location(f"gb1_{name}", TOOLS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------- build_tables

ARMS, METRICS = ("baseline", "auto"), ("auprc_ratio", "epr")


def write_run(tmp: Path, methods: list[str], n: int, bad: dict[str, set[int]] | None = None,
              skip_rows: set[int] = frozenset(), absent: set[str] = frozenset(), run_models=None,
              refused: set[int] = frozenset(), statuses: dict[int, str] | None = None) -> Path:
    """A run folder with n planned datasets. ``bad[m]`` = dataset indices where m has no finite score;
    ``refused`` = datasets where no method has a baseline-arm score (the pipeline refused them on that arm)."""
    bad = bad or {}
    statuses = statuses or {}
    run = tmp / "run"
    (run / "rows").mkdir(parents=True)
    ids = [f"cxg__d{i:02d}" for i in range(n)]
    (run / "real_tasks.json").write_text(json.dumps({"tasks": [{"id": i} for i in ids]}), encoding="utf-8")
    (run / "RUN_CONFIG.json").write_text(json.dumps(
        {"scientific_config": {"models": list(run_models if run_models is not None else methods)}}), encoding="utf-8")
    for i, tid in enumerate(ids):
        if i in skip_rows:
            continue
        row = {"task": tid, "status": statuses.get(i, "completed"), "seconds": 100.0 + i, "reference_edges": 500}
        for k, m in enumerate(methods):
            if m in absent:
                continue
            for arm in ARMS:
                for metric in METRICS:
                    v = 1.0 + 0.1 * k + 0.01 * i + (0.05 if arm == "auto" else 0) + (0.3 if metric == "epr" else 0)
                    if i in bad.get(m, set()) or (i in refused and arm == "baseline"):
                        v = float("nan")
                    if i in bad.get(m, set()):
                        row[f"m_{m}_{arm}_error"] = "ImportError: no package"
                    row[f"m_{m}_{arm}_{metric}"] = v
                row[f"m_{m}_{arm}_seconds"] = 10.0 * (k + 1)
        for arm in ARMS:
            for metric in METRICS:
                row[f"nc_random_baseline_{arm}_{metric}"] = 1.0
        (run / "rows" / f"{tid}.json").write_text(json.dumps(row), encoding="utf-8")
    return run


def listing(out: Path, metric="auprc_ratio", arm="baseline") -> dict:
    return json.loads((out / f"listing_{metric}_{arm}.json").read_text(encoding="utf-8"))


def test_tables_complete_run_passes_the_tool(tmp_path):
    bt = load("build_tables")
    methods = ["m_a", "m_b", "m_c"]
    run = write_run(tmp_path, methods + ["random_baseline"], 6)
    out = tmp_path / "out"
    bt.build(run, out)
    for metric in METRICS:
        for arm in ARMS:
            table = pd.read_csv(out / f"table_{metric}_{arm}.csv", dtype={"unit": str, "method": str})
            assert list(table.columns) == ["unit", "method", "score"]
            assert set(table["method"]) == set(methods)          # random_baseline is never in a family
            frame = scores_from_long(table)                      # one finite score per unit and method
            res = compare_units(frame)
            assert res["n_pairs"] == 3 and res["n_directed_hypotheses"] == 6 and res["n_units"] == 6
            info = listing(out, metric, arm)
            assert info["tested"] and info["n_scored"] == 6 and info["methods_dropped"] == []
    assert (out / "seconds.csv").exists() and (out / "vs_control.csv").exists()


def test_tables_are_deterministic_and_carry_no_absolute_path(tmp_path):
    bt = load("build_tables")
    run = write_run(tmp_path, ["m_a", "m_b"], 4)
    bt.build(run, tmp_path / "o1")
    bt.build(run, tmp_path / "o2")
    for p in sorted((tmp_path / "o1").iterdir()):
        a, b = p.read_bytes(), (tmp_path / "o2" / p.name).read_bytes()
        assert a == b, p.name
        assert str(tmp_path).encode() not in a and b"\\Users" not in a, p.name


def test_a_planned_dataset_without_a_row_is_listed_missing(tmp_path):
    bt = load("build_tables")
    run = write_run(tmp_path, ["m_a", "m_b"], 5, skip_rows={3})
    out = tmp_path / "out"
    bt.build(run, out)
    ds = json.loads((out / "datasets.json").read_text(encoding="utf-8"))
    assert ds["missing"] == ["d03"] and ds["n_planned"] == 5 and ds["n_completed"] == 4
    assert listing(out)["n_scored"] == 4


def test_a_row_with_an_error_status_is_missing_not_unscored(tmp_path):
    bt = load("build_tables")
    run = write_run(tmp_path, ["m_a", "m_b"], 6, statuses={2: "permanent_error", 4: "transient_error"})
    out = tmp_path / "out"
    bt.build(run, out)
    ds = json.loads((out / "datasets.json").read_text(encoding="utf-8"))
    assert ds["missing"] == ["d02", "d04"] and ds["n_completed"] == 4
    info = listing(out)
    assert info["n_scored"] == 4 and info["unscored"] == []


def test_gate_refused_datasets_are_unscored_for_the_family_not_method_failures(tmp_path):
    """The reviewers' case: 35 good rows and 5 rows the pipeline refused on the baseline arm. Before the fix every
    method had 5 failures (more than 4), so every method was dropped and nothing was tested."""
    bt = load("build_tables")
    methods = ["m_a", "m_b", "m_c"]
    run = write_run(tmp_path, methods, 40, refused={0, 1, 2, 3, 4})
    out = tmp_path / "out"
    bt.build(run, out)
    for metric in METRICS:
        info = listing(out, metric, "baseline")
        assert info["n_scored"] == 35 and info["tested"] and info["methods_dropped"] == []
        assert info["unscored"] == ["d00", "d01", "d02", "d03", "d04"]
        assert info["n_datasets_kept"] == 35
        table = pd.read_csv(out / f"table_{metric}_baseline.csv", dtype={"unit": str, "method": str})
        assert scores_from_long(table).shape == (35, 3)
        auto = listing(out, metric, "auto")                       # the auto arm of the same rows was scored
        assert auto["n_scored"] == 40 and auto["unscored"] == []


def test_exactly_four_failures_of_forty_keep_the_method_five_drop_it(tmp_path):
    bt = load("build_tables")
    methods = ["m_a", "m_b", "m_c"]
    run = write_run(tmp_path, methods, 40, bad={"m_a": {0, 1, 2, 3}, "m_b": {10, 11, 12, 13, 14}})
    out = tmp_path / "out"
    bt.build(run, out)
    info = listing(out)
    assert info["n_scored"] == 40
    dropped = {d["method"]: d for d in info["methods_dropped"]}
    assert set(dropped) == {"m_b"} and dropped["m_b"]["n_nonfinite"] == 5
    assert set(info["kept_methods"]) == {"m_a", "m_c"}
    assert sorted(d["dataset"] for d in info["datasets_dropped"]) == ["d00", "d01", "d02", "d03"]
    assert all(d["caused_by"] == ["m_a"] for d in info["datasets_dropped"])
    assert info["n_datasets_kept"] == 36 and info["n_datasets_removed"] == 4
    scores_from_long(pd.read_csv(out / "table_auprc_ratio_baseline.csv", dtype={"unit": str, "method": str}))


@pytest.mark.parametrize("n_scored, failures, kept", [(12, 1, True), (12, 2, False), (10, 1, True), (10, 2, False),
                                                      (30, 3, True), (30, 4, False)])
def test_the_ten_percent_rule_at_a_smaller_n_scored(tmp_path, n_scored, failures, kept):
    bt = load("build_tables")
    run = write_run(tmp_path, ["m_a", "m_b"], n_scored, bad={"m_a": set(range(failures))})
    out = tmp_path / "out"
    bt.build(run, out)
    info = listing(out)
    assert ("m_a" in info["kept_methods"]) is kept
    assert info["n_scored"] == n_scored


def test_dropped_planned_rows_do_not_count_in_the_denominator(tmp_path):
    """Two of 10 planned datasets have no row: N_scored = 8, so one failure (12.5%) drops the method."""
    bt = load("build_tables")
    run = write_run(tmp_path, ["m_a", "m_b"], 10, bad={"m_a": {0}}, skip_rows={8, 9})
    out = tmp_path / "out"
    bt.build(run, out)
    info = listing(out)
    assert info["n_scored"] == 8 and "m_a" not in info["kept_methods"]


def test_non_finite_values_all_count_as_no_score(tmp_path):
    bt = load("build_tables")
    run = write_run(tmp_path, ["m_a", "m_b"], 12)
    for i, bad in enumerate([None, float("inf"), "x", float("-inf")]):
        p = run / "rows" / f"cxg__d{i:02d}.json"
        row = json.loads(p.read_text(encoding="utf-8"))
        row["m_m_a_baseline_auprc_ratio"] = bad          # the column of method "m_a" is m_<method>_<arm>_<metric>
        p.write_text(json.dumps(row), encoding="utf-8")
    out = tmp_path / "out"
    bt.build(run, out)
    info = listing(out)
    assert [d["method"] for d in info["methods_dropped"]] == ["m_a"]        # 4 of 12 is more than 10%
    assert info["methods_dropped"][0]["n_nonfinite"] == 4
    assert listing(out, "epr", "baseline")["methods_dropped"] == []


def test_a_method_absent_from_the_rows_is_dropped_with_a_reason(tmp_path):
    bt = load("build_tables")
    run = write_run(tmp_path, ["m_a", "m_b", "m_c"], 8, absent={"m_c"})
    out = tmp_path / "out"
    bt.build(run, out)
    info = listing(out)
    dropped = {d["method"]: d for d in info["methods_dropped"]}
    assert set(dropped) == {"m_c"} and "no column" in dropped["m_c"]["reason"]
    assert info["kept_methods"] == ["m_a", "m_b"]


def test_methods_come_from_run_config_not_from_the_columns(tmp_path):
    bt = load("build_tables")
    run = write_run(tmp_path, ["m_a", "m_b", "m_extra"], 8, run_models=["m_a", "m_b"])
    out = tmp_path / "out"
    bt.build(run, out)
    assert listing(out)["kept_methods"] == ["m_a", "m_b"]


def test_fewer_than_three_datasets_is_not_tested(tmp_path):
    bt = load("build_tables")
    run = write_run(tmp_path, ["m_a", "m_b"], 6, skip_rows={0, 1, 2, 3})
    out = tmp_path / "out"
    bt.build(run, out)
    info = listing(out)
    assert info["tested"] is False and "fewer than 3" in info["reason_not_tested"]
    assert not (out / "table_auprc_ratio_baseline.csv").exists()
    assert "not tested" in (out / "listing_auprc_ratio_baseline.md").read_text(encoding="utf-8")


def test_a_single_kept_method_is_not_tested(tmp_path):
    """MIN_METHODS is 2: with one method left there is no pair to test (kills the mutant MIN_METHODS = 1)."""
    bt = load("build_tables")
    run = write_run(tmp_path, ["m_a", "m_b"], 12, bad={"m_b": {0, 1}})            # m_b is dropped: 2 of 12 is > 10%
    out = tmp_path / "out"
    bt.build(run, out)
    info = listing(out)
    assert info["kept_methods"] == ["m_a"] and info["tested"] is False
    assert "fewer than 2 methods" in info["reason_not_tested"]
    assert not (out / "table_auprc_ratio_baseline.csv").exists()


def test_scores_are_written_at_full_precision(tmp_path):
    bt = load("build_tables")
    run = write_run(tmp_path, ["m_a", "m_b"], 4)
    value = 1.2345678901234567
    p = run / "rows" / "cxg__d01.json"
    row = json.loads(p.read_text(encoding="utf-8"))
    row["m_m_a_baseline_auprc_ratio"] = value
    p.write_text(json.dumps(row), encoding="utf-8")
    out = tmp_path / "out"
    bt.build(run, out)
    table = pd.read_csv(out / "table_auprc_ratio_baseline.csv", dtype={"unit": str, "method": str})
    got = table[(table["unit"] == "d01") & (table["method"] == "m_a")]["score"].iloc[0]
    assert float(got) == value
    assert str(value) in (out / "table_auprc_ratio_baseline.csv").read_text(encoding="utf-8")


def test_vs_control_and_seconds_outputs(tmp_path):
    bt = load("build_tables")
    run = write_run(tmp_path, ["m_a", "m_b"], 4)
    out = tmp_path / "out"
    bt.build(run, out)
    rows = list(csv.DictReader(open(out / "vs_control.csv", encoding="utf-8")))
    assert {"unit", "arm", "metric", "method", "score", "control_score"} <= set(rows[0])
    assert all(float(r["control_score"]) == 1.0 for r in rows)
    secs = pd.read_csv(out / "seconds.csv")
    assert set(secs.columns) >= {"unit", "method", "arm", "seconds", "errored"} and len(secs) == 4 * 2 * 2


def test_seconds_table_says_when_a_method_errored(tmp_path):
    """A 0.0 s failure must not look like a fast method."""
    bt = load("build_tables")
    run = write_run(tmp_path, ["m_a", "m_b"], 4, bad={"m_a": {1}})
    p = run / "rows" / "cxg__d01.json"
    row = json.loads(p.read_text(encoding="utf-8"))
    row["m_m_a_baseline_seconds"] = 0.0
    row["m_m_a_auto_seconds"] = 0.0
    p.write_text(json.dumps(row), encoding="utf-8")
    out = tmp_path / "out"
    bt.build(run, out)
    secs = pd.read_csv(out / "seconds.csv", dtype={"unit": str, "method": str})
    bad = secs[(secs["unit"] == "d01") & (secs["method"] == "m_a")]
    assert set(bad["errored"]) == {1} and set(bad["seconds"]) == {0.0}
    assert set(secs[secs["method"] == "m_b"]["errored"]) == {0}


# ---------------------------------------------------------------- edge_jaccard

def write_edges(art: Path, task: str, arm: str, ctx: int, method: str, edges: list[tuple]):
    path = art / task / arm / f"ctx{ctx}" / f"{method}.tsv.gz"
    df = pd.DataFrame(edges, columns=["source", "target", "weight"])
    real_bench._write_edges_artifact(df, path)          # the runner's own writer: sorted by weight, stable


def make_ctx(art: Path, task: str, arm: str, ctx: int):
    """The folder the runner makes for a context (processed.h5ad and context.json go there), with no edge file."""
    d = art / task / arm / f"ctx{ctx}"
    d.mkdir(parents=True, exist_ok=True)
    (d / "context.json").write_text("{}", encoding="utf-8")


def jac(ej, art, methods, top=3, tasks=None):
    return ej.compute(art, top=top, methods=methods, tasks=tasks)


def test_jaccard_identical_disjoint_and_partial(tmp_path):
    ej = load("edge_jaccard")
    art = tmp_path / "art"
    write_edges(art, "cxg__d0", "baseline", 0, "a", [("T1", "g1", 3), ("T1", "g2", 2), ("T2", "g3", 1)])
    write_edges(art, "cxg__d0", "baseline", 0, "b", [("T1", "g1", 9), ("T1", "g2", 8), ("T2", "g3", 7)])
    write_edges(art, "cxg__d0", "baseline", 0, "c", [("X", "y", 3), ("X", "z", 2), ("X", "w", 1)])
    write_edges(art, "cxg__d0", "baseline", 0, "d", [("T1", "g1", 3), ("T1", "g2", 2), ("Q", "q", 1)])
    res = jac(ej, art, ["a", "b", "c", "d"])
    got = {(r["method_a"], r["method_b"]): r["jaccard"] for r in res["by_dataset"]}
    assert got[("a", "b")] == 1.0 and got[("a", "c")] == 0.0
    assert got[("a", "d")] == pytest.approx(2 / 4)
    assert res["by_dataset"][0]["unit"] == "d0"                       # the tables' unit id: no "cxg__"


def test_jaccard_ignores_sign_but_not_direction(tmp_path):
    ej = load("edge_jaccard")
    art = tmp_path / "art"
    write_edges(art, "cxg__d0", "baseline", 0, "a", [("T1", "g1", 3.0), ("T1", "g2", 2.0)])
    write_edges(art, "cxg__d0", "baseline", 0, "b", [("T1", "g1", -3.0), ("T1", "g2", -2.0)])
    write_edges(art, "cxg__d0", "baseline", 0, "c", [("g1", "T1", 3.0), ("g2", "T1", 2.0)])
    got = {(r["method_a"], r["method_b"]): r["jaccard"] for r in jac(ej, art, ["a", "b", "c"], top=2)["by_dataset"]}
    assert got[("a", "b")] == 1.0 and got[("a", "c")] == 0.0


def test_jaccard_list_shorter_than_top_uses_all_its_edges_and_is_reported(tmp_path):
    ej = load("edge_jaccard")
    art = tmp_path / "art"
    write_edges(art, "cxg__d0", "baseline", 0, "a", [("T1", "g1", 3), ("T1", "g2", 2)])
    write_edges(art, "cxg__d0", "baseline", 0, "b", [("T1", "g1", 3), ("T1", "g2", 2), ("T1", "g3", 1), ("T1", "g4", 0.5)])
    res = jac(ej, art, ["a", "b"])
    assert res["by_dataset"][0]["jaccard"] == pytest.approx(2 / 3)
    short = res["notes"]["short_lists"]
    assert {"unit": "d0", "arm": "baseline", "context": 0, "method": "a", "n_edges": 2} in short
    assert all(s["method"] != "b" for s in short)


def test_jaccard_two_empty_lists_are_not_defined_one_empty_gives_zero(tmp_path):
    ej = load("edge_jaccard")
    art = tmp_path / "art"
    empty = pd.DataFrame(columns=["source", "target", "weight"])
    for m in ("e1", "e2"):
        p = art / "cxg__d0" / "baseline" / "ctx0" / f"{m}.tsv.gz"
        real_bench._write_edges_artifact(empty, p)
    write_edges(art, "cxg__d0", "baseline", 0, "f", [("T1", "g1", 1.0)])
    res = jac(ej, art, ["e1", "e2", "f"])
    got = {(r["method_a"], r["method_b"]): r["jaccard"] for r in res["by_dataset"]}
    assert ("e1", "e2") not in got                                  # both empty: left out
    assert got[("e1", "f")] == 0.0 and got[("e2", "f")] == 0.0
    assert res["notes"]["empty_pairs"] == [{"unit": "d0", "arm": "baseline", "context": 0,
                                            "method_a": "e1", "method_b": "e2"}]
    assert all(not math.isnan(s["mean"]) for s in res["summary"])


def test_jaccard_ties_at_the_cut_follow_the_kept_file_order_and_are_counted(tmp_path):
    ej = load("edge_jaccard")
    art = tmp_path / "art"
    write_edges(art, "cxg__d0", "baseline", 0, "a", [("T1", "g1", 1.0), ("T1", "g2", 1.0), ("T1", "g3", 1.0)])
    write_edges(art, "cxg__d0", "baseline", 0, "b", [("T1", "g1", 5.0), ("T1", "g2", 4.0), ("T1", "g3", 3.0)])
    res = jac(ej, art, ["a", "b"], top=2)
    assert res["by_dataset"][0]["jaccard"] == 1.0
    assert res["notes"]["tie_lists"] == [{"unit": "d0", "arm": "baseline", "context": 0, "method": "a"}]


def test_jaccard_contexts_mean_then_mean_and_median_over_datasets(tmp_path):
    ej = load("edge_jaccard")
    art = tmp_path / "art"
    write_edges(art, "cxg__d0", "baseline", 0, "a", [("T", "g1", 2), ("T", "g2", 1)])
    write_edges(art, "cxg__d0", "baseline", 0, "b", [("T", "g1", 2), ("T", "g2", 1)])
    write_edges(art, "cxg__d0", "baseline", 1, "a", [("T", "g1", 2), ("T", "g2", 1)])
    write_edges(art, "cxg__d0", "baseline", 1, "b", [("T", "h1", 2), ("T", "h2", 1)])
    write_edges(art, "cxg__d0", "baseline", 2, "a", [("T", "g1", 2), ("T", "g2", 1)])     # ctx2: b has no file
    for task, other in (("cxg__d1", "g"), ("cxg__d2", "h"), ("cxg__d3", "h")):
        write_edges(art, task, "baseline", 0, "a", [("T", "g1", 2), ("T", "g2", 1)])
        write_edges(art, task, "baseline", 0, "b", [("T", f"{other}1", 2), ("T", f"{other}2", 1)])
    res = jac(ej, art, ["a", "b"], top=2)
    by = {(r["unit"], r["arm"]): r for r in res["by_dataset"]}
    assert by[("d0", "baseline")]["jaccard"] == pytest.approx(0.5) and by[("d0", "baseline")]["n_contexts"] == 2
    s = res["summary"][0]
    # datasets: d0 0.5, d1 1.0, d2 0.0, d3 0.0 -> mean 0.375, median 0.25 (a mean in place of the median fails here)
    assert (s["method_a"], s["method_b"], s["n_datasets"]) == ("a", "b", 4)
    assert s["mean"] == pytest.approx(0.375) and s["median"] == pytest.approx(0.25)
    assert res["notes"]["missing_lists"] == [{"unit": "d0", "arm": "baseline", "context": 2, "method": "b"}]


def test_jaccard_a_context_where_every_method_failed_is_still_seen(tmp_path):
    ej = load("edge_jaccard")
    art = tmp_path / "art"
    write_edges(art, "cxg__d0", "baseline", 0, "a", [("T", "g1", 2)])
    write_edges(art, "cxg__d0", "baseline", 0, "b", [("T", "g1", 2)])
    make_ctx(art, "cxg__d0", "baseline", 1)                  # ctx1: the folder exists, no method wrote an edge file
    res = jac(ej, art, ["a", "b"])
    assert res["by_dataset"][0]["n_contexts"] == 1
    miss = res["notes"]["missing_lists"]
    assert {"unit": "d0", "arm": "baseline", "context": 1, "method": "a"} in miss
    assert {"unit": "d0", "arm": "baseline", "context": 1, "method": "b"} in miss


def test_jaccard_methods_come_from_the_configuration_not_from_the_files(tmp_path):
    ej = load("edge_jaccard")
    art = tmp_path / "art"
    write_edges(art, "cxg__d0", "baseline", 0, "a", [("T", "g1", 2)])
    write_edges(art, "cxg__d0", "baseline", 0, "b", [("T", "g1", 2)])
    write_edges(art, "cxg__d0", "baseline", 0, "stray", [("T", "g1", 2)])        # not a method of the run
    res = jac(ej, art, ["a", "b", "never_wrote"])
    assert {(r["method_a"], r["method_b"]) for r in res["by_dataset"]} == {("a", "b")}
    # a configured method that wrote nothing anywhere is a missing list, not silently absent
    assert {"unit": "d0", "arm": "baseline", "context": 0, "method": "never_wrote"} in res["notes"]["missing_lists"]


def test_jaccard_only_planned_tasks(tmp_path):
    ej = load("edge_jaccard")
    art = tmp_path / "art"
    for task in ("cxg__d0", "cxg__stale"):
        write_edges(art, task, "baseline", 0, "a", [("T", "g1", 2)])
        write_edges(art, task, "baseline", 0, "b", [("T", "g1", 2)])
    res = jac(ej, art, ["a", "b"], tasks=["cxg__d0"])
    assert {r["unit"] for r in res["by_dataset"]} == {"d0"}


def test_jaccard_cli_reads_methods_and_tasks_next_to_the_artifacts(tmp_path):
    ej = load("edge_jaccard")
    run = tmp_path / "run"
    art = run / "artifacts"
    write_edges(art, "cxg__d0", "auto", 0, "a", [("T", "g1", 2)])
    write_edges(art, "cxg__d0", "auto", 0, "b", [("T", "g1", 2)])
    (run / "RUN_CONFIG.json").write_text(json.dumps({"scientific_config": {"models": ["a", "b"]}}), encoding="utf-8")
    (run / "real_tasks.json").write_text(json.dumps({"tasks": [{"id": "cxg__d0"}]}), encoding="utf-8")
    out = tmp_path / "out"
    assert ej.main([str(art), "--top", "5", "--out", str(out)]) == 0
    assert {p.name for p in out.iterdir()} == {"jaccard_by_dataset.csv", "jaccard_summary.csv", "jaccard_notes.json"}
    assert ej.main([str(tmp_path / "art_without_config"), "--out", str(tmp_path / "o2")]) == 2


# ---------------------------------------------------------------- sizing_decision

SM = ["m1", "m2", "m3", "m4", "m5", "m6"]
LIMIT = 16200


def sizing_row(task: str, n_cells: int, per_method: dict[str, tuple[float, float]], whole: float,
               nan_methods=(), nan_arms=("baseline", "auto"), status="completed") -> dict:
    row = {"task": task, "status": status, "n_cells_in": n_cells, "seconds": whole}
    for m, (sb, sa) in per_method.items():
        for arm, s in (("baseline", sb), ("auto", sa)):
            row[f"m_{m}_{arm}_seconds"] = s
            nan = m in nan_methods and arm in nan_arms
            row[f"m_{m}_{arm}_auprc_ratio"] = float("nan") if nan else 1.2
            row[f"m_{m}_{arm}_epr"] = 1.0
            if nan:
                row[f"m_{m}_{arm}_error"] = "MethodError: binary not found"
    return row


def write_sizing(tmp: Path, runs: list[tuple], rows: dict, raw_tail: str = "") -> Path:
    """runs: (method, ds, exit, wall[, limit]); rows: {(method, ds): row dict}"""
    sd = tmp / "sizing"
    sd.mkdir()
    with open(sd / "runs.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("method\tdataset\texit_status\twall_seconds\tlimit_seconds\n")
        for r in runs:
            r = tuple(r) if len(r) == 5 else tuple(r) + (LIMIT,)
            fh.write("\t".join(str(x) for x in r) + "\n")
        fh.write(raw_tail)
    for (m, ds), row in rows.items():
        d = sd / m / f"ds{ds}" / "rows"
        d.mkdir(parents=True, exist_ok=True)
        (d / f"{row['task']}.json").write_text(json.dumps(row), encoding="utf-8")
    return sd


def scenario(tmp: Path, t5=(5400, 5400), m1_extra=0.0):
    """m1 fast; m2 hits the limit on the larger dataset; m3 above 2 h on the small one; m4 has no finite score
    (environment); m5 and m6 slow but under 2 h per arm."""
    small, big = "cxg__small", "cxg__big"
    per = {"m1": (100, 100), "m3": (7300, 50), "m4": (50, 50), "m5": t5, "m6": (4500, 4500)}
    runs, rows = [], {}
    for m in SM:
        for ds, task, ncell in ((0, small, 1000), (1, big, 5000)):
            if m == "m2" and ds == 1:
                runs.append((m, ds, 124, LIMIT))
                continue
            if m == "m2":
                per_m = {"m2": (10, 10)}
            elif m == "m3" and ds == 1:
                per_m = {m: (300, 300)}
            else:
                per_m = {m: per[m]}
            t = sum(per_m[m])
            extra = m1_extra if m == "m1" else 0.0
            rows[(m, ds)] = sizing_row(task, ncell, per_m, whole=1000 + t + extra, nan_methods=("m4",))
            runs.append((m, ds, 0, 1000 + t))
    return write_sizing(tmp, runs, rows)


def simple(tmp: Path, times: dict[str, tuple[float, float]], resid: float = 1000.0, extra_runs=(), extra_rows=None,
           nan=None) -> Path:
    """Both datasets for every method, the same seconds on both, whole-task seconds = resid + t."""
    runs, rows = list(extra_runs), dict(extra_rows or {})
    for m, (sb, sa) in times.items():
        for ds, task, ncell in ((0, "cxg__small", 1000), (1, "cxg__big", 5000)):
            if (m, ds) in rows or any(r[0] == m and r[1] == ds for r in runs):
                continue
            kw = (nan or {}).get(m, {})
            rows[(m, ds)] = sizing_row(task, ncell, {m: (sb, sa)}, whole=resid + sb + sa, **kw)
            runs.append((m, ds, 0, resid + sb + sa))
    return write_sizing(tmp, runs, rows)


def test_sizing_limit_hit_and_above_two_hours_are_too_slow(tmp_path):
    sd_mod = load("sizing_decision")
    dec = sd_mod.decide(scenario(tmp_path), methods=SM)
    slow = {d["method"]: d for d in dec["too_slow"]}
    assert set(slow) == {"m2", "m3"}
    assert slow["m2"]["reason"] == "over the limit" and slow["m2"]["seconds"] is None
    assert slow["m3"]["seconds"] == 7300 and "above 2 h" in slow["m3"]["reason"]


def test_sizing_exactly_two_hours_is_not_too_slow_and_one_arm_is_enough(tmp_path):
    sd_mod = load("sizing_decision")
    sd = simple(tmp_path, {"on_the_line": (7200, 7200), "just_over_auto": (10, 7200.1), "just_over_base": (7200.1, 10),
                           "fast": (10, 10)})
    dec = sd_mod.decide(sd, methods=["on_the_line", "just_over_auto", "just_over_base", "fast"])
    slow = {d["method"]: d for d in dec["too_slow"]}
    assert set(slow) == {"just_over_auto", "just_over_base"}
    assert "auto" in slow["just_over_auto"]["reason"] and "baseline" in slow["just_over_base"]["reason"]


def test_sizing_unavailable_method_is_listed_but_stays_in(tmp_path):
    sd_mod = load("sizing_decision")
    dec = sd_mod.decide(scenario(tmp_path), methods=SM)
    av = [a for a in dec["availability"] if a["method"] == "m4"]
    assert av and "binary not found" in av[0]["error"]
    assert "m4" in dec["final_models"] and "m4" not in {d["method"] for d in dec["too_slow"]}


def test_sizing_availability_on_one_arm_only(tmp_path):
    sd_mod = load("sizing_decision")
    sd = simple(tmp_path, {"a": (10, 10), "b": (10, 10)}, nan={"b": {"nan_methods": ("b",), "nan_arms": ("auto",)}})
    dec = sd_mod.decide(sd, methods=["a", "b"])
    arms = {(x["method"], x["arm"]) for x in dec["availability"]}
    assert arms == {("b", "auto")}
    assert len([x for x in dec["availability"] if x["method"] == "b"]) == 2         # one entry per dataset
    assert dec["final_models"] == ["a", "b"]


def test_sizing_budget_removes_the_slowest_first_until_four_hours(tmp_path):
    sd_mod = load("sizing_decision")
    dec = sd_mod.decide(scenario(tmp_path), methods=SM)
    assert dec["larger_dataset"] == "cxg__big" and dec["P_seconds"] == 1000
    assert dec["T_before_seconds"] == 1000 + 200 + 100 + 10800 + 9000
    assert [d["method"] for d in dec["removed_for_budget"]] == ["m5"]
    assert dec["T_after_seconds"] == 1000 + 200 + 100 + 9000
    assert dec["final_models"] == ["m1", "m4", "m6"] and dec["models_string"] == "m1+m4+m6"


def test_sizing_budget_removal_order_with_two_removals(tmp_path):
    sd_mod = load("sizing_decision")
    dec = sd_mod.decide(scenario(tmp_path, t5=(7000, 7000)), methods=SM, budget_hours=2)
    assert [d["method"] for d in dec["removed_for_budget"]] == ["m5", "m6"]
    assert dec["final_models"] == ["m1", "m4"] and dec["T_after_seconds"] == 1300
    (tmp_path / "x").mkdir()
    dec4 = sd_mod.decide(scenario(tmp_path / "x", t5=(7000, 7000)), methods=SM)
    assert [d["method"] for d in dec4["removed_for_budget"]] == ["m5"]


def test_sizing_budget_boundary_equal_keeps_above_removes(tmp_path):
    """T = P + sum t. At exactly 4 h the method stays; one second more and it goes (a 5 h budget would keep it)."""
    sd_mod = load("sizing_decision")
    (tmp_path / "eq").mkdir()
    eq = sd_mod.decide(simple(tmp_path / "eq", {"a": (6700, 6700)}), methods=["a"])           # 1000 + 13400 = 14400
    assert eq["T_before_seconds"] == 14400 and eq["removed_for_budget"] == [] and eq["final_models"] == ["a"]
    (tmp_path / "over").mkdir()
    over = sd_mod.decide(simple(tmp_path / "over", {"a": (6700.5, 6700.5)}), methods=["a"])   # 14401
    assert over["T_before_seconds"] == 14401 and [d["method"] for d in over["removed_for_budget"]] == ["a"]
    assert over["final_models"] == []


def test_sizing_p_is_the_median_not_the_mean_and_uses_completed_rows_only(tmp_path):
    sd_mod = load("sizing_decision")
    # residuals 1000, 1000, 1000, 9000 -> median 1000, mean 3000
    dec = sd_mod.decide(scenario(tmp_path, m1_extra=8000), methods=SM)
    assert dec["P_seconds"] == 1000
    # a row that did not complete, with absurd seconds, and a completed row without the method's seconds
    (tmp_path / "y").mkdir()
    bad_row = sizing_row("cxg__big", 5000, {"zz": (1.0, 1.0)}, whole=99999, status="permanent_error")
    no_secs = sizing_row("cxg__big", 5000, {"yy": (1.0, 1.0)}, whole=77777)
    for k in ("m_yy_baseline_seconds", "m_yy_auto_seconds"):
        del no_secs[k]
    sd = simple(tmp_path / "y", {"a": (10, 10), "b": (10, 10)}, extra_rows={("zz", 1): bad_row, ("yy", 1): no_secs},
                extra_runs=[("zz", 1, 2, 5), ("yy", 1, 0, 5)])
    dec2 = sd_mod.decide(sd, methods=["a", "b", "zz", "yy"])
    assert dec2["P_seconds"] == 1000


def test_sizing_combined_method_costs_its_own_seconds_not_its_bases(tmp_path):
    sd_mod = load("sizing_decision")
    times = {"spearman_signed": (100, 100), "pearson_signed": (1000, 1000), "pearson_motif": (1100, 1100),
             "pearson_cistarget": (1300, 1300), "grnboost2": (4000, 4000)}
    methods = list(times)
    dec = sd_mod.decide(simple(tmp_path, times), methods=methods)
    t = {x["method"]: x["t_seconds"] for x in dec["budget_table"]}
    assert t["pearson_motif"] == 200 and t["pearson_cistarget"] == 600 and t["pearson_signed"] == 2000
    assert dec["T_before_seconds"] == 1000 + 200 + 2000 + 200 + 600 + 8000
    # tighter budget: grnboost2 goes first (8000), then the slowest is pearson_signed (2000): its forms leave with it
    (tmp_path / "b").mkdir()
    tight = sd_mod.decide(simple(tmp_path / "b", times), methods=methods, budget_hours=1)
    removed = {d["method"]: d for d in tight["removed_for_budget"]}
    assert list(removed) == ["grnboost2", "pearson_signed", "pearson_motif", "pearson_cistarget"]
    assert "base" in removed["pearson_motif"]["reason"]
    assert tight["final_models"] == ["spearman_signed"] and tight["T_after_seconds"] == 1200


def test_sizing_combined_uses_standalone_seconds_for_the_two_hour_rule_and_follows_a_slow_base(tmp_path):
    sd_mod = load("sizing_decision")
    # the combined form is above 2 h on its own although its cost beyond the base is small; the base stays
    times = {"pearson_signed": (7000, 7000), "pearson_cistarget": (7300, 7000), "pearson_motif": (7100, 7100)}
    dec = sd_mod.decide(simple(tmp_path, times), methods=list(times), budget_hours=100)
    assert [d["method"] for d in dec["too_slow"]] == ["pearson_cistarget"]
    assert dec["final_models"] == ["pearson_signed", "pearson_motif"]
    # a slow base takes its forms with it
    (tmp_path / "s").mkdir()
    times2 = {"pearson_signed": (7300, 10), "pearson_motif": (50, 50)}
    dec2 = sd_mod.decide(simple(tmp_path / "s", times2), methods=list(times2), budget_hours=100)
    assert {d["method"] for d in dec2["too_slow"]} == {"pearson_signed", "pearson_motif"}
    assert dec2["final_models"] == []


def test_sizing_method_without_status_or_row_is_unresolved_and_never_in_models(tmp_path, capsys):
    sd_mod = load("sizing_decision")
    sd = simple(tmp_path, {"a": (10, 10), "b": (10, 10)},
                extra_runs=[("c", 0, 0, 5), ("c", 1, 1, 5)])          # c: ds0 status but no row; ds1 failed, no row
    dec = sd_mod.decide(sd, methods=["a", "b", "c", "d"])
    assert {u["method"] for u in dec["unresolved"]} == {"c", "d"}
    assert dec["final_models"] == ["a", "b"] and "c" not in dec["models_string"]
    assert sd_mod.main([str(sd), "--methods", "a,b,c,d"]) != 0
    printed = capsys.readouterr().out
    assert "UNRESOLVED" in printed and "c" in printed.split("UNRESOLVED")[1] and "d" in printed.split("UNRESOLVED")[1]


def test_sizing_exit_zero_when_every_method_is_resolved(tmp_path, capsys):
    sd_mod = load("sizing_decision")
    sd = scenario(tmp_path)
    assert sd_mod.main([str(sd), "--methods", ",".join(SM)]) == 0
    printed = capsys.readouterr().out
    assert "MODELS=m1+m4+m6" in printed
    assert (sd / "decision.json").exists() and (sd / "decision.md").exists()


def test_sizing_last_line_per_method_and_dataset_wins(tmp_path):
    sd_mod = load("sizing_decision")
    sd = simple(tmp_path, {"a": (10, 10), "b": (10, 10)})
    with open(sd / "runs.tsv", "a", encoding="utf-8", newline="\n") as fh:
        fh.write(f"a\t0\t124\t{LIMIT}\t{LIMIT}\n")                      # a later line says the limit was hit
    dec = sd_mod.decide(sd, methods=["a", "b"])
    assert [d["method"] for d in dec["too_slow"]] == ["a"]


def test_sizing_a_truncated_last_line_is_ignored_with_a_warning(tmp_path):
    sd_mod = load("sizing_decision")
    sd = simple(tmp_path, {"a": (10, 10)})
    with open(sd / "runs.tsv", "a", encoding="utf-8", newline="\n") as fh:
        fh.write("a\t1\t12")                                              # cut in the middle of a line
    dec = sd_mod.decide(sd, methods=["a"])
    assert dec["final_models"] == ["a"] and dec["warnings"] and "truncated" in dec["warnings"][0]


def test_sizing_exit_137_at_or_after_the_limit_is_over_the_limit_before_it_is_a_killed_run(tmp_path):
    sd_mod = load("sizing_decision")
    runs = [("late", 1, 137, LIMIT + 5, LIMIT), ("early", 1, 137, 900, LIMIT)]
    rows = {("late", 0): sizing_row("cxg__small", 1000, {"late": (10, 10)}, 100),
            ("early", 0): sizing_row("cxg__small", 1000, {"early": (10, 10)}, 100),
            ("ok", 0): sizing_row("cxg__small", 1000, {"ok": (10, 10)}, 100),
            ("ok", 1): sizing_row("cxg__big", 5000, {"ok": (10, 10)}, 100)}
    runs += [("late", 0, 0, 100), ("early", 0, 0, 100), ("ok", 0, 0, 100), ("ok", 1, 0, 100)]
    dec = sd_mod.decide(write_sizing(tmp_path, runs, rows), methods=["late", "early", "ok"])
    assert [d["method"] for d in dec["too_slow"]] == ["late"] and dec["too_slow"][0]["reason"] == "over the limit"
    assert any(a["method"] == "early" and "killed" in a["error"] for a in dec["availability"])
    assert {u["method"] for u in dec["unresolved"]} == {"early"} and "early" not in dec["final_models"]


def test_sizing_models_come_in_the_registered_order(tmp_path):
    sd_mod = load("sizing_decision")
    names = sd_mod.REGISTERED_METHODS
    assert len(names) == 28 and len(set(names)) == 28 and "random_baseline" not in names
    dec = sd_mod.decide(simple(tmp_path, {m: (10, 10) for m in reversed(names)}))     # rows written in reverse
    assert dec["final_models"] == list(names) and dec["models_string"] == "+".join(names)
    assert dec["final_models"] != sorted(names)


# ---------------------------------------------------------------- the sizing job file

JOB = ROOT / "hpc" / "sizing_bench.sbatch"


def _bash():
    bash = shutil.which("bash") or "C:/Program Files/Git/bin/bash.exe"
    if not Path(bash).exists():
        pytest.skip("Bash unavailable")
    return bash


def _dry(tmp_path, **extra):
    env = {**os.environ, "DRY_RUN": "1", "OUT": (tmp_path / "o").as_posix(), "TASKS": "/t/real_tasks.json",
           "REFS": "/refs", "REPO_DIR": tmp_path.as_posix(), "TMPDIR": tmp_path.as_posix(), "CPU_LIST": "0-7",
           **extra}
    return subprocess.run([_bash(), str(JOB)], env=env, capture_output=True, text=True)


def test_sizing_job_dry_run_prints_56_pinned_commands(tmp_path):
    r = _dry(tmp_path)
    assert r.returncode == 0, r.stdout + r.stderr
    cmds = [line for line in r.stdout.splitlines() if line.startswith("timeout ")]
    assert len(cmds) == 56
    assert all("real_bench.py run" in c and "--keep-artifacts" in c and "--jobs 1" in c for c in cmds)
    models = [c.split("--models ")[1].split()[0] for c in cmds]
    assert len(set(models)) == 28 and all(models.count(m) == 2 for m in set(models))
    assert "random_baseline" not in models
    assert sorted({c.split("--index ")[1].split()[0] for c in cmds}) == ["0", "1"]
    assert all("--chunk 1" in c and "16200" in c for c in cmds)
    outs = {c.split("--out ")[1].split()[0] for c in cmds}
    assert len(outs) == 56 and all("/sizing/" in o for o in outs)
    cpus = [c.split("taskset -c ")[1].split()[0] for c in cmds]                  # each slot has its own CPU
    assert set(cpus) == {str(i) for i in range(8)} and all(cpus.count(str(i)) == 7 for i in range(8))
    assert all(len(set(cpus[k:k + 8])) == 8 for k in range(0, 56, 8))
    assert not (tmp_path / "o" / "sizing").exists() or not any((tmp_path / "o" / "sizing").rglob("rows"))


def test_sizing_job_cpu_list_is_read_from_the_affinity_string_not_assumed_zero_to_seven(tmp_path):
    r = _dry(tmp_path, CPU_LIST="4-5,10,12-14", PAR="6")
    cmds = [line for line in r.stdout.splitlines() if line.startswith("timeout ")]
    assert {c.split("taskset -c ")[1].split()[0] for c in cmds} == {"4", "5", "10", "12", "13", "14"}


def test_sizing_job_only_methods_limit_and_par_come_from_the_environment(tmp_path):
    r = _dry(tmp_path, ONLY_METHODS="clr+bicor", LIMIT_SECONDS="60", PAR="2")
    cmds = [line for line in r.stdout.splitlines() if line.startswith("timeout ")]
    assert len(cmds) == 4 and all(" 60 " in c for c in cmds)
    assert {c.split("--models ")[1].split()[0] for c in cmds} == {"clr", "bicor"}
    assert len({c.split("taskset -c ")[1].split()[0] for c in cmds}) == 2
    bad = _dry(tmp_path, ONLY_METHODS="clr+nosuch")
    assert bad.returncode == 1 and "nosuch" in bad.stdout + bad.stderr


def test_sizing_job_is_lf_only_and_parses():
    data = JOB.read_bytes()
    assert b"\r\n" not in data and data.startswith(b"#!/bin/bash")
    assert b"NUMEXPR_NUM_THREADS=1" in data
    r = subprocess.run([_bash(), "-n", str(JOB)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr


def test_sizing_job_method_list_matches_the_decision_script():
    sd_mod = load("sizing_decision")
    text = JOB.read_text(encoding="utf-8")
    for m in sd_mod.REGISTERED_METHODS:
        assert m in text


def _has_timeout() -> bool:
    try:
        r = subprocess.run([_bash(), "-c", "command -v timeout"], capture_output=True, text=True)
    except OSError:
        return False
    return r.returncode == 0


def _stub_env(tmp_path: Path, **extra):
    """A job environment with stub conda and a stub `python` on PATH: bicor runs past its limit, pearson_signed
    exits 137 at once, clr exits 2, the others write a row folder and exit 0."""
    repo = tmp_path / "repo"
    (repo / "src").mkdir(parents=True)
    (repo / "GIT_COMMIT").write_text("abc1234\n")
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    py = bin_dir / "python"
    py.write_text(
        "#!/bin/bash\n"
        'out=""; m=""\n'
        'while [ $# -gt 0 ]; do case "$1" in --out) out="$2"; shift;; --models) m="$2"; shift;; esac; shift; done\n'
        'echo "$m" >> "$STUB_LOG"\n'
        'case "$m" in\n'
        "  bicor) sleep 60; exit 0;;\n"
        "  pearson_signed) exit 137;;\n"
        "  clr) mkdir -p \"$out/rows\"; echo '{}' > \"$out/rows/x.json\"; exit 2;;\n"
        '  *) mkdir -p "$out/rows"; echo \'{}\' > "$out/rows/x.json"; exit 0;;\n'
        "esac\n", encoding="utf-8")
    py.chmod(0o755)
    conda = tmp_path / "conda.sh"
    conda.write_text('conda() { echo "conda $*" >> "$STUB_LOG"; return 0; }\n', encoding="utf-8")
    env = {**os.environ, "PATH": f"{bin_dir.as_posix()}{os.pathsep}{os.environ['PATH']}",
           "CONDA_SH": conda.as_posix(), "REPO_DIR": repo.as_posix(), "OUT": (tmp_path / "out").as_posix(),
           "TASKS": (tmp_path / "t.json").as_posix(), "TMPDIR": tmp_path.as_posix(), "PREFLIGHT": "0",
           "ALLOW_UNPINNED": "1", "CPU_LIST": "0-1", "PAR": "2", "LIMIT_SECONDS": "5", "N_DATASETS": "2",
           "ONLY_METHODS": "spearman_signed+bicor+pearson_signed+clr", "STUB_LOG": (tmp_path / "stub.log").as_posix(),
           "ENV_NAME": "stub-env", **extra}
    return env


def _tsv(tmp_path):
    lines = (tmp_path / "out" / "sizing" / "runs.tsv").read_text(encoding="utf-8").splitlines()
    return lines[0].split("\t"), [l.split("\t") for l in lines[1:]]


@pytest.mark.skipif(not _has_timeout(), reason="`timeout` is not available in the first bash on PATH")
def test_sizing_job_loop_limit_137_resume_and_deadline(tmp_path):
    bash = _bash()
    env = _stub_env(tmp_path)
    r = subprocess.run([bash, str(JOB)], env=env, capture_output=True, text=True, timeout=120)
    header, rows = _tsv(tmp_path)
    assert header == ["method", "dataset", "exit_status", "wall_seconds", "limit_seconds"]
    got = {(m, d): int(s) for m, d, s, _w, _l in rows}
    assert got == {("spearman_signed", "0"): 0, ("spearman_signed", "1"): 0, ("bicor", "0"): 124, ("bicor", "1"): 124,
                   ("pearson_signed", "0"): 137, ("pearson_signed", "1"): 137, ("clr", "0"): 2, ("clr", "1"): 2}
    assert all(l == "5" for *_, l in rows)
    assert r.returncode == 1, r.stdout + r.stderr                       # pearson_signed was killed early, clr exited 2
    assert "activate stub-env" in (tmp_path / "stub.log").read_text(encoding="utf-8")
    assert not list(tmp_path.glob("gb_sizing_*"))                       # the job's own temp folder is removed
    # resume: finished (0) and over-limit (124) runs are skipped; a short 137 and exit 2 are repeated
    (tmp_path / "stub.log").write_text("")
    r2 = subprocess.run([bash, str(JOB)], env=env, capture_output=True, text=True, timeout=120)
    ran = (tmp_path / "stub.log").read_text(encoding="utf-8").split()
    assert ran.count("spearman_signed") == 0 and ran.count("bicor") == 0
    assert ran.count("pearson_signed") == 2 and ran.count("clr") == 2
    assert "skip spearman_signed" in r2.stdout and "skip bicor" in r2.stdout
    # a 137 recorded at or after the limit counts as over the limit and is not repeated
    (tmp_path / "out" / "sizing" / "runs.tsv").write_text(
        "method\tdataset\texit_status\twall_seconds\tlimit_seconds\n"
        "pearson_signed\t0\t137\t9\t5\npearson_signed\t1\t137\t1\t5\n", encoding="utf-8")
    (tmp_path / "stub.log").write_text("")
    subprocess.run([bash, str(JOB)], env={**env, "ONLY_METHODS": "pearson_signed"}, capture_output=True, text=True,
                   timeout=120)
    ran = (tmp_path / "stub.log").read_text(encoding="utf-8").split()
    assert ran.count("pearson_signed") == 1                               # ds0 (137 after 9 s >= 5 s limit) skipped
    # a deleted method folder is a repeat even if the TSV says finished
    shutil.rmtree(tmp_path / "out" / "sizing" / "spearman_signed")
    (tmp_path / "stub.log").write_text("")
    subprocess.run([bash, str(JOB)], env={**env, "ONLY_METHODS": "spearman_signed"}, capture_output=True, text=True,
                   timeout=120)
    assert (tmp_path / "stub.log").read_text(encoding="utf-8").split().count("spearman_signed") == 2


@pytest.mark.skipif(not _has_timeout(), reason="`timeout` is not available in the first bash on PATH")
def test_sizing_job_does_not_start_a_run_that_cannot_reach_its_limit_before_the_wall_time(tmp_path):
    env = _stub_env(tmp_path, WALL_SECONDS="100", MARGIN_SECONDS="10", LIMIT_SECONDS="200",
                    ONLY_METHODS="spearman_signed")
    r = subprocess.run([_bash(), str(JOB)], env=env, capture_output=True, text=True, timeout=60)
    assert "defer spearman_signed" in r.stdout
    assert not (tmp_path / "stub.log").exists() or "spearman_signed" not in (tmp_path / "stub.log").read_text()
    _header, rows = _tsv(tmp_path)
    assert rows == [] and r.returncode == 0                              # deferred, not failed: left to a resubmission


def test_sizing_job_preflight_stops_before_any_run(tmp_path):
    env = _stub_env(tmp_path, PREFLIGHT="1", ONLY_METHODS="spearman_signed+aracne3", GRNBENCH_ARACNE3_BIN=(tmp_path / "no_such_binary").as_posix(),
                    GRNBENCH_CISTARGET_DIR=(tmp_path / "no_such_dir").as_posix())
    r = subprocess.run([_bash(), str(JOB)], env=env, capture_output=True, text=True, timeout=60)
    assert r.returncode == 1 and "ARACNe3" in r.stdout + r.stderr
    assert not (tmp_path / "stub.log").exists() or "spearman_signed" not in (tmp_path / "stub.log").read_text()
