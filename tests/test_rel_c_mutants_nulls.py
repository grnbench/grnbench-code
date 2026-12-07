"""Mutation-killing tests for eval/nulls.py (lane C, release 0.8.0), and the reason a null run gave up (C3)."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from grnbench.eval.nulls import degree_preserving_nulls, null_metrics


def _grid(n_sources: int, n_targets: int, weight):
    rows = [(f"S{i}", f"T{j}", float(weight(i, j))) for i in range(n_sources) for j in range(n_targets)]
    return pd.DataFrame(rows, columns=["source", "target", "weight"])


def _perfect_ranking():
    """20 sources x 10 targets; the 10 gold pairs carry the 10 highest weights."""
    edges = _grid(20, 10, lambda i, j: 1 + (i * 10 + j) * 1e-3)
    gold = {(f"S{i}", "T0") for i in range(10)}
    edges.loc[edges.set_index(["source", "target"]).index.isin(gold), "weight"] += 100.0
    return edges, gold


def test_p_value_is_the_add_one_estimate_never_zero():
    """N01: p = (hits + 1) / (n + 1); a perfect ranking that no draw matches gets 1 / 21, not 0."""
    edges, gold = _perfect_ranking()
    res = null_metrics(edges, gold, n_nulls=20, mode="random", seed=7, metric="auprc")
    assert res["observed"] == pytest.approx(1.0)
    assert res["n_nulls_used"] == 20
    assert res["p_value"] == pytest.approx(1 / 21)
    assert res["n_unchanged_draws"] == 0


def test_a_draw_that_ties_the_observed_value_counts_as_as_extreme():
    """N02: p counts null values >= observed. Every edge tied: every draw equals the observed value, p = 1."""
    edges = _grid(3, 4, lambda i, j: 1.0)
    gold = {("S0", "T0"), ("S1", "T2"), ("S2", "T3")}
    res = null_metrics(edges, gold, n_nulls=10, mode="random", seed=1, metric="auprc")
    assert res["p_value"] == pytest.approx(1.0)
    res = null_metrics(edges, gold, n_nulls=10, mode="regulator", seed=1, metric="auroc")
    assert res["p_value"] == pytest.approx(1.0)


def test_regulator_null_really_permutes_within_each_source():
    """N05: with y_perm[idx] = y[idx] nothing moved: 30 of 30 draws unchanged and p = 1."""
    edges = _grid(3, 8, lambda i, j: 10 - j + 0.1 * i)
    gold = {(f"S{i}", f"T{j}") for i in range(3) for j in range(2)}       # the two top targets of every source
    res = null_metrics(edges, gold, n_nulls=30, mode="regulator", seed=3, metric="auprc")
    assert res["observed"] == pytest.approx(1.0)
    assert res["n_unchanged_draws"] == 0
    assert res["null_mean"] < 0.9 * res["observed"]
    assert res["null_std"] > 0
    assert res["p_value"] == pytest.approx(1 / 31)


def test_random_null_moves_labels_and_has_spread():
    edges = _grid(4, 6, lambda i, j: 1 + i * 6 + j)
    gold = {("S3", "T5"), ("S2", "T4"), ("S1", "T1")}
    res = null_metrics(edges, gold, n_nulls=40, mode="random", seed=5, metric="auprc")
    assert res["null_std"] > 0
    assert res["n_unchanged_draws"] == 0


def test_k_of_the_null_draws_is_the_number_of_gold_hits_for_epr():
    """N07: the null cut-off is k = number of gold positives, the observed one; k = number of edges gives 1.0 always."""
    edges = _grid(4, 5, lambda i, j: 1 + i * 5 + j)
    gold = {("S0", "T0"), ("S3", "T4"), ("S2", "T2"), ("S1", "T3")}
    res = null_metrics(edges, gold, n_nulls=40, mode="random", seed=11, metric="epr")
    assert res["null_std"] > 0.5
    explicit = null_metrics(edges, gold, n_nulls=40, mode="random", seed=11, metric="epr", top_k=4)
    assert explicit["null_mean"] == pytest.approx(res["null_mean"])
    assert explicit["observed"] == pytest.approx(res["observed"])


def test_unchanged_draws_are_counted():
    """N08: when every candidate is a positive no permutation can change the labels."""
    edges = _grid(2, 3, lambda i, j: 1 + i * 3 + j)
    gold = {(f"S{i}", f"T{j}") for i in range(2) for j in range(3)}
    for mode in ("random", "regulator"):
        res = null_metrics(edges, gold, n_nulls=6, mode=mode, seed=2, metric="auprc")
        assert res["n_unchanged_draws"] == 6, mode


def test_unknown_null_mode_is_refused():
    edges = _grid(2, 3, lambda i, j: 1 + i * 3 + j)
    with pytest.raises(ValueError, match="unknown null mode 'sideways'"):
        null_metrics(edges, {("S0", "T0")}, n_nulls=3, mode="sideways")


def _dense_graph():
    """Complete 5 x 5 TF x gene graph minus a few edges: swaps exist but most proposals collide."""
    drop = {("S0", "T0"), ("S1", "T1"), ("S2", "T2"), ("S3", "T3"), ("S4", "T4"), ("S0", "T1")}
    rows = [(f"S{i}", f"T{j}", 1.0 + 0.01 * (5 * i + j)) for i in range(5) for j in range(5)
            if (f"S{i}", f"T{j}") not in drop]
    return pd.DataFrame(rows, columns=["source", "target", "weight"])


def test_degree_rewiring_on_a_dense_graph_stays_a_simple_graph_with_the_same_degrees():
    """N06: a swap that would create an edge that already exists must be rejected, else the graph gets duplicates."""
    edges = _dense_graph()
    samples = degree_preserving_nulls(edges, 12, seed=3)
    for sample in samples:
        assert not sample.duplicated(["source", "target"]).any()
        assert sorted(sample.source.value_counts().items()) == sorted(edges.source.value_counts().items())
        assert sorted(sample.target.value_counts().items()) == sorted(edges.target.value_counts().items())
        assert not (sample.source == sample.target).any()


def _complete_graph():
    return _grid(3, 3, lambda i, j: 1 + i * 3 + j)


def test_complete_graph_degree_null_says_why_no_draw_was_possible():
    """C3 and the degenerate-draw skip: the swallowed message is kept; no value changes."""
    edges = _complete_graph()
    gold = {("S0", "T0"), ("S1", "T1")}
    res = null_metrics(edges, gold, n_nulls=4, mode="degree", seed=1, metric="auprc")
    assert res["n_nulls_used"] == 0
    assert res["n_nulls_degenerate"] == 4
    assert np.isnan(res["p_value"])
    assert res["inference_available"] is False
    assert "no admissible simple-edge swap" in res["degenerate_reason"]


def test_degenerate_reason_is_none_when_no_draw_failed():
    edges, gold = _perfect_ranking()
    res = null_metrics(edges, gold, n_nulls=3, mode="random", seed=1, metric="auprc")
    assert res["degenerate_reason"] is None
    assert res["n_nulls_degenerate"] == 0


def test_degree_null_with_some_good_draws_keeps_its_numbers():
    """The reason is only added; used/degenerate counts and the p-value rules are untouched."""
    edges = _dense_graph()
    gold = {("S0", "T2"), ("S1", "T3"), ("S4", "T0")}
    res = null_metrics(edges, gold, n_nulls=5, mode="degree", seed=4, metric="auprc")
    assert res["n_nulls_used"] + res["n_nulls_degenerate"] == 5
    assert np.isnan(res["p_value"])            # degree rewiring never yields inference
    if res["n_nulls_degenerate"] == 0:
        assert res["degenerate_reason"] is None
