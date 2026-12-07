"""Regression tests for the eval-module fixes of the public-release bug-fix job."""
import numpy as np
import pandas as pd
import pytest

from grnbench.eval.comparison import compare_units, directed_bonferroni_interval
from grnbench.eval.degree import degree_baselines
from grnbench.eval.gold import load_gold
from grnbench.eval.metrics import evaluate_ranking, top_k_overlap


def _universe():
    genes = [f"G{i}" for i in range(20)]
    tfs = genes[:3]
    return pd.DataFrame([(s, t) for s in tfs for t in genes if s != t], columns=["source", "target"])


# 1. top_k_overlap with an explicit universe: unpredicted pairs are missing, not a bottom tie in the top-k
def test_top_k_overlap_ignores_unpredicted_pairs_of_the_universe():
    U = _universe()
    a = U.iloc[:3].assign(weight=[3.0, 2.0, 1.0])
    b = U.iloc[10:13].assign(weight=[3.0, 2.0, 1.0])
    out = top_k_overlap({"a": a, "b": b}, k=5, universe=U)
    assert out["jaccard"]["a"]["b"] == 0.0
    assert out["top_k_sizes"] == {"a": 3, "b": 3}


def test_top_k_overlap_shared_predictions_still_overlap_with_universe():
    U = _universe()
    a = U.iloc[:3].assign(weight=[3.0, 2.0, 1.0])
    b = U.iloc[:3].assign(weight=[1.0, 2.0, 3.0])
    out = top_k_overlap({"a": a, "b": b}, k=5, universe=U)
    assert out["jaccard"]["a"]["b"] == 1.0
    assert out["top_k_sizes"] == {"a": 3, "b": 3}


def test_top_k_overlap_empty_union_is_nan():
    U = _universe()
    empty = pd.DataFrame({"source": [], "target": [], "weight": []})
    out = top_k_overlap({"a": empty, "b": empty}, k=5, universe=U)
    assert np.isnan(out["jaccard"]["a"]["b"])
    assert out["top_k_sizes"] == {"a": 0, "b": 0}


# 2. zero-variance guard is relative, not exact
def _scores(offset=0.05, n=6, seed=0):
    b = np.random.default_rng(seed).uniform(0.3, 0.9, n)
    return pd.DataFrame({"A": b + offset, "B": b}, index=[f"u{i}" for i in range(n)])


def test_constant_offset_is_zero_variance_unresolved():
    pair = compare_units(_scores(0.05))["pairs"][0]
    assert pair["status"] == "zero_variance_unresolved"
    assert pair["simultaneous_ci"] == [None, None]
    assert pair["p_a_gt_b"] == 1.0


def test_one_ulp_noise_is_zero_variance_unresolved():
    s = _scores(0.0)
    s.loc["u0", "A"] = np.nextafter(s.loc["u0", "A"], 1.0)
    s.loc["u3", "B"] = np.nextafter(s.loc["u3", "B"], 1.0)
    assert np.ptp((s.A - s.B).to_numpy()) > 0          # genuinely not exactly constant
    assert compare_units(s)["pairs"][0]["status"] == "zero_variance_unresolved"


def test_small_but_varying_difference_is_still_estimated():
    s = _scores(0.0)
    s["A"] = s["B"] + 1e-6 * np.array([1.0, 2.0, 0.5, 1.5, 3.0, 0.2])
    pair = compare_units(s)["pairs"][0]
    assert pair["status"] == "estimated"
    assert pair["simultaneous_ci"][0] is not None


def test_directed_interval_abstains_on_noise_level_spread():
    d = 0.05 + np.array([0.0, 1e-17, -1e-17, 0.0, 1e-17])
    assert directed_bonferroni_interval(d, 2) == [None, None]
    assert directed_bonferroni_interval(d, 2, scale=0.9) == [None, None]
    varying = 1e-6 * np.array([1.0, 2.0, 0.5, 1.5, 3.0])
    assert directed_bonferroni_interval(varying, 2)[0] is not None


# 3. permutation p-value tolerates float noise
def test_null_p_value_counts_draws_equal_up_to_float_noise(monkeypatch):
    from grnbench.eval import nulls
    U = _universe()
    gold = {("G0", "G5"), ("G1", "G6"), ("G2", "G7")}
    edges = U.assign(weight=np.arange(len(U), dtype=float))
    observed = evaluate_ranking(edges, gold, with_curve=False, universe=U)["auprc"]
    monkeypatch.setattr(nulls, "metric_from_labels", lambda *a, **k: observed * (1 - 1e-15))
    res = nulls.null_metrics(edges, gold, n_nulls=9, mode="random", universe=U)
    assert res["p_value"] == 1.0


# 4. degree baselines: case-only duplicate reference pairs count once
def test_degree_baselines_count_case_duplicates_once():
    U = _universe()
    ref = [("g0", "g5"), ("G0", "G5"), ("G0", "G6")]
    tf = degree_baselines(U, ref)["tf_degree"].set_index(["source", "target"]).weight
    tg = degree_baselines(U, ref)["target_degree"].set_index(["source", "target"]).weight
    assert tf[("G0", "G9")] == 2
    assert tg[("G1", "G5")] == 1


# 5-7. gold file reading
def _write(tmp_path, name, text):
    p = tmp_path / name
    p.write_text(text)
    return p


def test_gold_separator_comes_from_the_suffix_not_from_the_name(tmp_path):
    p = _write(tmp_path, "net_tsv_export.csv", "regulator,target\nA,B\n")
    assert load_gold(str(p)).pairs == {("A", "B")}


def test_gold_real_tsv_suffix_still_tab_separated(tmp_path):
    p = _write(tmp_path, "net.tsv", "regulator\ttarget\nA\tB\n")
    assert load_gold(str(p)).pairs == {("A", "B")}


def test_gold_two_columns_for_one_role_are_refused(tmp_path):
    p = _write(tmp_path, "net.csv", "regulator,tf,target\nA,C,B\n")
    with pytest.raises(ValueError, match="regulator.*tf|tf.*regulator"):
        load_gold(str(p))


def test_gold_gene_named_na_or_none_is_kept(tmp_path):
    p = _write(tmp_path, "net.csv", "regulator,target\nNA,B\nA,None\n")
    assert load_gold(str(p)).pairs == {("NA", "B"), ("A", "None")}


# 8. no tied block is reported when there is no cut
def test_tie_block_at_k_is_zero_without_gold():
    U = _universe()
    edges = U.assign(weight=1.0)
    out = evaluate_ranking(edges, set(), with_curve=False, universe=U)
    assert out["tie_block_at_k"] == 0
    assert all(np.isnan(v) for v in out["epr_range"])


def test_gold_empty_gene_cell_is_still_refused(tmp_path):
    p = _write(tmp_path, "net.csv", "regulator,target\nA,\nB,C\n")
    with pytest.raises(ValueError, match="empty gene identifier"):
        load_gold(str(p))
