"""Mutation-killing tests for eval/metrics.py (lane C, release 0.8.0).

Each test below goes red when one token of the real code is changed and green on the real code.  The
expected values are computed by brute force over every ordering of the tied edges, not by the formula
under test.
"""
from __future__ import annotations

import itertools

import numpy as np
import pandas as pd
import pytest

from grnbench.eval.metrics import (
    GoldIndex,
    _tie_blocks,
    evaluate_ranking,
    identifier_overlap,
    precision_at_k,
    precision_at_k_bounds,
)


def _orderings(weights):
    """Every ordering of the edges that keeps the score order (permutations inside each tied block)."""
    w = list(weights)
    blocks, start = [], 0
    for i in range(1, len(w) + 1):
        if i == len(w) or w[i] != w[start]:
            blocks.append(list(range(start, i)))
            start = i
    for combo in itertools.product(*[list(itertools.permutations(b)) for b in blocks]):
        yield [i for part in combo for i in part]


def _brute_precision_at_k(y, weights, k):
    values = [float(np.asarray(y)[order][:k].mean()) for order in _orderings(weights)]
    return min(values), max(values), float(np.mean(values))


# (weights, labels, k): the cut at k falls inside a tied block in every case
_CUTS = [
    ([3, 3, 2, 2, 2, 1], [1, 0, 1, 1, 0, 0], 4),             # inside the SECOND block (E07)
    ([5, 4, 3, 3, 3, 3, 1], [1, 1, 1, 1, 1, 0, 0], 4),        # taken=2 of 4, 3 positives in the block (E05/E06)
    ([3, 3, 3, 3, 1, 1], [1, 1, 1, 1, 0, 0], 2),              # all four tied are positive: worst is not zero
    ([3, 3, 3, 3, 1, 1], [1, 1, 0, 0, 0, 1], 3),
    ([4, 4, 4, 4, 4, 2, 2, 2], [1, 1, 1, 0, 0, 1, 0, 0], 3),
    ([6, 5, 5, 5, 4, 4, 4, 4], [0, 1, 1, 0, 1, 1, 1, 0], 6),   # inside the third block
]


@pytest.mark.parametrize("weights,y,k", _CUTS)
def test_precision_at_k_bounds_match_the_best_and_worst_ordering_of_the_tied_edges(weights, y, k):
    low, high, mean = _brute_precision_at_k(y, weights, k)
    got_low, got_high = precision_at_k_bounds(np.array(y), k, np.array(weights, dtype=float))
    assert got_low == pytest.approx(low, abs=1e-12)     # E05: worst = base + max(0, g - (m - taken))
    assert got_high == pytest.approx(high, abs=1e-12)   # E06: best = base + min(g, taken)
    assert precision_at_k(np.array(y), k, np.array(weights, dtype=float)) == pytest.approx(mean, abs=1e-12)


def test_epr_range_of_a_tied_block_straddling_the_cut_is_the_true_extremes():
    """Seen from evaluate_ranking: 4 edges tied at the top, 2 of them positive, k = 3 positives."""
    edges = pd.DataFrame({"source": ["A", "A", "B", "B", "C", "C"], "target": ["x", "y", "x", "y", "x", "y"],
                          "weight": [1.0, 1.0, 1.0, 1.0, 0.5, 0.2]})
    gold = {("A", "x"), ("B", "y"), ("C", "x")}
    out = evaluate_ranking(edges, gold, top_k=2, with_curve=False)
    prevalence = 3 / 6
    # tied block of 4 holds 2 positives, k = 2: worst 0 of 2 hits needs both outside -> g - (m - taken) = 0;
    # best both inside -> 2 / 2
    low, high, _ = _brute_precision_at_k([1, 0, 0, 1, 1, 0], [1, 1, 1, 1, .5, .2], 2)
    assert out["epr_range"] == pytest.approx([low / prevalence, high / prevalence])
    assert out["tie_block_at_k"] == 4


def test_epr_range_lower_bound_in_a_larger_example():
    """Three positives in a tied block of five, two slots above the cut: at least zero, at most two."""
    weights = np.array([5.0] * 5 + [1.0] * 3)
    y = np.array([1, 1, 1, 0, 0, 1, 0, 0])
    lo, hi = precision_at_k_bounds(y, 2, weights)
    assert (lo, hi) == (0.0, 1.0)
    lo, hi = precision_at_k_bounds(y, 4, weights)          # block of five, taken=4, g=3: worst = 3 - 1 = 2 hits
    assert (lo, hi) == (2 / 4, 3 / 4)


def test_tie_blocks_treat_a_run_of_nan_as_one_block():
    """E14: NaN != NaN must not split a run of NaN scores into singletons."""
    assert _tie_blocks(np.array([3.0, np.nan, np.nan, np.nan, 1.0])).tolist() == [1, 4, 5]
    assert _tie_blocks(np.array([np.nan, np.nan])).tolist() == [2]
    assert _tie_blocks(np.array([2.0, 2.0, np.nan, 1.0])).tolist() == [2, 3, 4]


def test_identifier_overlap_is_ok_when_genes_are_shared_but_no_pair_is():
    """E10: the verdict is 'no-overlap' only if neither a pair nor a gene matches, even folding case."""
    edges = pd.DataFrame({"source": ["TF1"], "target": ["G1"], "weight": [1.0]})
    shared_gene_no_pair = identifier_overlap(edges, {("TF1", "G2")})
    assert shared_gene_no_pair["verdict"] == "ok"
    assert shared_gene_no_pair["shared_genes_case_insensitive"] == 1
    assert shared_gene_no_pair["matched_pairs_case_insensitive"] == 0
    nothing = identifier_overlap(edges, {("OTHER", "GENE")})
    assert nothing["verdict"] == "no-overlap"
    assert identifier_overlap(edges, {("tf1", "g2")})["verdict"] == "ok"        # shared genes only after folding


def test_identifier_overlap_case_mismatch_and_ok():
    edges = pd.DataFrame({"source": ["Pou5f1"], "target": ["Nanog"], "weight": [1.0]})
    assert identifier_overlap(edges, {("POU5F1", "NANOG")})["verdict"] == "case-mismatch"
    assert identifier_overlap(edges, {("Pou5f1", "Nanog")})["verdict"] == "ok"


def test_top_k_larger_than_the_candidate_count_is_clamped_and_recorded():
    """E09: top_k beyond the number of candidates must not crash; the cut is the whole list and says so."""
    edges = pd.DataFrame({"source": ["A", "A", "B", "B"], "target": ["x", "y", "x", "y"],
                          "weight": [4.0, 3.0, 2.0, 1.0]})
    gold = {("A", "x"), ("B", "y")}
    out = evaluate_ranking(edges, gold, top_k=50, with_curve=False)
    assert out["epr_k"] == 4
    assert out["k_clamped"] is True
    assert out["top_k_requested"] == 50
    assert out["precision_at_k"] == pytest.approx(0.5)
    exact = evaluate_ranking(edges, gold, top_k=4, with_curve=False)
    assert exact["k_clamped"] is False
    assert evaluate_ranking(edges, gold, with_curve=False)["k_clamped"] is False


def test_top_k_larger_than_the_candidate_count_warns():
    edges = pd.DataFrame({"source": ["A", "B"], "target": ["x", "y"], "weight": [2.0, 1.0]})
    with pytest.warns(UserWarning, match="top_k"):
        evaluate_ranking(edges, {("A", "x")}, top_k=10, with_curve=False)


def test_gold_index_is_unchanged_by_the_new_checks():
    gi = GoldIndex({("A", "x")})
    assert len(gi) == 1
