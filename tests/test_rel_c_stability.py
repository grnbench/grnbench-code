"""Stability reports how large the top set really was when ties exceed k (lane C, item C4)."""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest

import grnbench.eval.stability as stability


def _cells(n=8):
    return ad.AnnData(X=np.ones((n, 3), dtype=np.float32))


def _install(monkeypatch, weights):
    """run_method replaced by a fixed edge list: 5 regulators x 2 targets with the given weights."""
    rows = [(f"TF{i}", f"G{j}") for i in range(5) for j in range(2)]
    edges = pd.DataFrame(rows, columns=["source", "target"]).assign(weight=np.asarray(weights, dtype=float))
    monkeypatch.setattr(stability, "run_method", lambda *a, **k: (edges.copy(), {}))


def test_a_sparse_method_whose_tie_block_swallows_the_list_is_flagged(monkeypatch):
    _install(monkeypatch, [5, 4] + [0] * 8)                  # two scored edges, eight tied at zero
    res = stability.subsample_stability(_cells(), "sparse", top_k=3, n_subsamples=3)
    assert res["top_set_sizes"] == [10, 10, 10]               # the cut at 3 falls inside the zero block: all ten
    assert res["tie_block_exceeds_k"] is True
    assert res["jaccard_mean"] == 1.0                         # the arithmetic is unchanged, and now it can be read
    assert res["top_k"] == 3


def test_distinct_scores_give_a_top_set_of_exactly_k_and_no_flag(monkeypatch):
    _install(monkeypatch, [10, 9, 8, 7, 6, 5, 4, 3, 2, 1])
    res = stability.subsample_stability(_cells(), "dense", top_k=4, n_subsamples=3)
    assert res["top_set_sizes"] == [4, 4, 4]
    assert res["tie_block_exceeds_k"] is False
    assert res["jaccard_mean"] == 1.0


def test_a_tie_that_ends_exactly_at_k_is_not_flagged(monkeypatch):
    _install(monkeypatch, [5, 5, 5, 1, 1, 1, 1, 1, 1, 1])
    res = stability.subsample_stability(_cells(), "ties", top_k=3, n_subsamples=2)
    assert res["top_set_sizes"] == [3, 3] and res["tie_block_exceeds_k"] is False


def test_a_k_larger_than_the_list_is_not_a_tie_problem(monkeypatch):
    _install(monkeypatch, [10, 9, 8, 7, 6, 5, 4, 3, 2, 1])
    res = stability.subsample_stability(_cells(), "short", top_k=50, n_subsamples=2)
    assert res["top_set_sizes"] == [10, 10] and res["tie_block_exceeds_k"] is False
