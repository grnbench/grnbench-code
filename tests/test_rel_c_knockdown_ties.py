"""The leave-one-out propensity must keep exact ties exact (lane C, item C4).

Dividing every row by the number of genes before summing, then subtracting the unit's own row, broke ties that are
exact in arithmetic with rounding noise of about 1e-16; the tie-aware expected AP then read a strict order inside what
is one tied block, and for the response propensity the noise followed the unit's own responder labels.  The oracle
below computes the same quantity with exact fractions.
"""
from __future__ import annotations

from fractions import Fraction

import numpy as np
import pytest

from grnbench.eval.knockdown import propensity, response_propensity
from grnbench.eval.metrics import expected_average_precision


def _exact_ranks(row):
    row = list(row)
    return [Fraction(2 * sum(y < x for y in row) + sum(y == x for y in row) + 1, 2) for x in row]


def _exact_propensity(matrix, units, sources):
    n, width = matrix.shape
    ranks = [_exact_ranks(matrix[i]) for i in range(n)]
    total = [sum(ranks[i][g] for i in range(n)) for g in range(width)]
    out = []
    for u in units:
        j = sources.index(u) if u in sources else None
        out.append([total[g] / (n * width) if j is None else (total[g] - ranks[j][g]) / ((n - 1) * width)
                    for g in range(width)])
    return out


def _same_order_and_ties(floats, exact):
    for a in range(len(floats)):
        for b in range(a + 1, len(floats)):
            if (floats[a] == floats[b]) != (exact[a] == exact[b]):
                return False
            if exact[a] != exact[b] and (floats[a] < floats[b]) != (exact[a] < exact[b]):
                return False
    return True


# small responder-like matrices (units x genes) on which the old arithmetic split exact ties
_TOYS = [
    [[0, 1, 1, 1, 0, 0], [0, 0, 0, 0, 0, 1], [0, 1, 0, 1, 0, 0], [1, 0, 1, 1, 0, 0]],
    [[0, 0, 1, 0, 0, 0], [0, 0, 0, 1, 0, 0], [0, 0, 0, 0, 1, 0], [1, 1, 0, 1, 0, 0]],
    [[1, 1, 0, 0, 1, 0], [0, 1, 0, 1, 0, 0], [0, 0, 0, 0, 1, 0], [0, 1, 1, 0, 1, 0]],
]


@pytest.mark.parametrize("toy", range(len(_TOYS)))
def test_exact_ties_stay_exact_on_responder_matrices(toy):
    matrix = np.array(_TOYS[toy], dtype=float)
    units = [f"T{i}" for i in range(len(matrix))]
    got = propensity(matrix, units, units)
    exact = _exact_propensity(matrix, units, units)
    for k in range(len(units)):
        assert _same_order_and_ties(list(got[k]), exact[k]), (toy, k)


@pytest.mark.parametrize("seed", range(40))
def test_propensity_has_the_tie_and_order_structure_of_the_exact_value(seed):
    rng = np.random.default_rng(seed)
    n, width = int(rng.integers(3, 6)), int(rng.integers(5, 9))
    matrix = rng.integers(0, 3, size=(n, width)).astype(float)
    sources = [f"T{i}" for i in range(n)]
    units = sources[:2] + ["Q"]                      # Q is not a source: the plain mean over every row
    got = propensity(matrix, sources, units)
    exact = _exact_propensity(matrix, units, sources)
    for k in range(len(units)):
        assert _same_order_and_ties(list(got[k]), exact[k]), (seed, k)


def test_a_matrix_with_the_missing_edge_tie_keeps_it():
    """-inf (a missing edge) shares the bottom rank, as before."""
    matrix = np.array([[3.0, -np.inf, -np.inf, 1.0], [-np.inf, 2.0, -np.inf, 5.0], [1.0, 1.0, -np.inf, -np.inf]])
    got = propensity(matrix, ["A", "B", "C"], ["A", "B", "C", "D"])
    assert got.shape == (4, 4)
    assert (got > 0).all() and (got <= 1).all()
    assert got[3, 2] == got[3].min()                 # the gene missing in every row ranks lowest for the plain mean


@pytest.mark.parametrize("toy", range(len(_TOYS)))
def test_expected_ap_of_the_response_propensity_reads_the_exact_tie_blocks(toy):
    """The end point itself: expected AP equals the one computed on the exact dense ranks."""
    resp = np.array(_TOYS[toy], dtype=bool)
    units = [f"T{i}" for i in range(len(resp))]
    got = response_propensity(resp, units)
    exact = _exact_propensity(resp.astype(float), units, units)
    for i in range(len(units)):
        y = resp[i].astype(float)
        if not y.any():
            continue
        dense = {value: rank for rank, value in enumerate(sorted(set(exact[i])))}
        scores_exact = np.array([float(dense[v]) for v in exact[i]])
        order = np.argsort(-scores_exact, kind="stable")
        want = expected_average_precision(scores_exact[order], y[order])
        order_got = np.argsort(-got[i], kind="stable")
        have = expected_average_precision(got[i][order_got], y[order_got])
        assert have == pytest.approx(want, abs=1e-12), (toy, i)


def test_the_arguments_are_still_checked():
    with pytest.raises(ValueError, match="at least two sources"):
        propensity(np.ones((1, 3)), ["A"], ["A"])
    with pytest.raises(ValueError, match="one row per source"):
        propensity(np.ones((3, 3)), ["A", "B"], ["A"])
