"""E8: a model that failed leaves a missing value in the ``edges`` column; pandas 3 stores it as NaN, which is truthy.

``if not run.edges`` was False for it, so the Benchmark step called ``load_edges(nan)`` and crashed whenever one model
failed or was unavailable. These tests build the runs table both ways (None and NaN) and run on pandas 2 and 3."""
import pandas as pd
import pytest

from grnbench.autoprep import execute_plan
from grnbench.demo import write_demo
from grnbench.ui import logic


@pytest.fixture(scope="module")
def finished(tmp_path_factory):
    d = tmp_path_factory.mktemp("rel_e_p3")
    paths = write_demo(d / "demo", n_cells=900, n_genes=700, n_tfs=12, targets_per_tf=10)
    tfs = paths["tfs"].read_text().split()
    res = logic.analyze(paths["counts"], tf_list=tfs, choices={"context_scope": "pooled"})
    records = execute_plan(res["plan"], paths["counts"], d / "clean", tf_list=tfs)
    runs = logic.run_models(records, ["pearson_signed", "spearman_signed"], d / "models", tf_list=tfs)
    gold = pd.read_csv(paths["gold"], sep="\t")
    return runs, set(zip(gold.source, gold.target)), tfs


def _with_failure(runs, missing, context="all", processed="x.h5ad"):
    failed = pd.DataFrame([{"context": context, "method": "grnboost2", "edges": missing,
                            "error": "RuntimeError: optional dependency is not installed",
                            "processed": processed, "n_edges": None, "seconds": 0.1}])
    return pd.concat([runs, failed], ignore_index=True)


@pytest.mark.parametrize("missing", [None, float("nan"), pd.NA, ""])
def test_benchmark_skips_a_model_that_failed_whatever_the_missing_value_is(finished, missing):
    runs, gold, tfs = finished
    mixed = _with_failure(runs, missing)
    bench = logic.benchmark(mixed, gold, tf_list=tfs)
    assert sorted(bench["method"]) == ["pearson_signed", "spearman_signed"]
    assert bench["AUPRC ratio"].notna().all()


def test_benchmark_of_runs_that_all_failed_is_empty_not_a_crash(finished):
    runs, gold, tfs = finished
    only_failed = _with_failure(runs.iloc[0:0], float("nan"))
    assert len(only_failed) == 1
    assert len(logic.benchmark(only_failed, gold, tf_list=tfs)) == 0


def test_a_failure_with_nan_is_what_pandas_makes_of_none_in_a_text_column(finished):
    runs, _, _ = finished
    mixed = _with_failure(runs, None)
    row = next(mixed[mixed["method"] == "grnboost2"].itertuples(index=False))
    assert row.edges is None or pd.isna(row.edges)          # NaN on pandas 3, None on 2: both must be skipped
    assert logic.run_summary([], mixed)["models_ok"] == 2 and logic.run_summary([], mixed)["models_total"] == 3
