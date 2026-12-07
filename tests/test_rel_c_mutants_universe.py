"""Mutation-killing tests for eval/universe.py (lane C, release 0.8.0): every guard and both one-token mutants."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from grnbench.eval.universe import (
    align_ranking,
    canonical_pairs,
    load_universe,
    top_pairs,
    validate_edges,
)


def _edges(rows):
    return pd.DataFrame(rows, columns=["source", "target", "weight"])


def test_predictions_outside_the_universe_are_refused_not_dropped():
    """U04: a prediction the universe does not list must stop the run, never vanish."""
    universe = pd.DataFrame({"source": ["A", "A", "B"], "target": ["x", "y", "x"]})
    edges = _edges([("A", "x", 3.0), ("Z", "q", 2.0)])
    with pytest.raises(ValueError, match="outside the explicit universe"):
        align_ranking(edges, universe)
    # inside the universe: every candidate stays, missing predictions tie at the bottom
    ok = align_ranking(_edges([("A", "x", 3.0)]), universe)
    assert len(ok) == 3
    assert ok.attrs["evaluation_support"]["missing_predictions"] == 2


def test_empty_universe_is_refused():
    with pytest.raises(ValueError, match="empty candidate universe"):
        align_ranking(_edges([("A", "x", 1.0)]), pd.DataFrame({"source": [], "target": []}))


def test_top_pairs_returns_exactly_k_pairs_when_scores_are_distinct():
    """U05: the k-th pair is the cut; k-1 pairs would silently drop the k-th edge."""
    edges = _edges([("A", "x", 5.0), ("A", "y", 4.0), ("B", "x", 3.0), ("B", "y", 2.0), ("C", "x", 1.0)])
    assert top_pairs(edges, 3) == {("A", "X"), ("A", "Y"), ("B", "X")}
    assert top_pairs(edges, 1) == {("A", "X")}
    assert len(top_pairs(edges, 5)) == 5
    assert len(top_pairs(edges, 50)) == 5          # k beyond the list: everything


def test_top_pairs_keeps_the_whole_boundary_tie_block():
    edges = _edges([("A", "x", 5.0), ("A", "y", 3.0), ("B", "x", 3.0), ("B", "y", 3.0), ("C", "x", 1.0)])
    assert len(top_pairs(edges, 2)) == 4


@pytest.mark.parametrize("k", [0, -3, True, 2.5])
def test_top_pairs_refuses_a_bad_k(k):
    edges = _edges([("A", "x", 5.0), ("A", "y", 4.0)])
    with pytest.raises(ValueError, match="top_k must be a positive integer"):
        top_pairs(edges, k)


def test_missing_gene_identifier_names_the_row():
    frame = pd.DataFrame({"source": ["A", np.nan, "C"], "target": ["x", "y", None]})
    with pytest.raises(ValueError) as caught:
        canonical_pairs(frame, name="universe")
    message = str(caught.value)
    assert message.startswith("universe: missing gene identifier")
    assert "row 2" in message                      # the first offending row, counting the first data row as 1
    assert "'y'" in message


def test_gene_named_na_that_pandas_reads_as_missing_is_explained(tmp_path):
    path = tmp_path / "universe.tsv"
    path.write_text("source\ttarget\nTF1\tG1\nNA\tG2\n", encoding="utf-8")
    with pytest.raises(ValueError) as caught:
        load_universe(path)
    message = str(caught.value)
    assert "row 2" in message
    assert "NA" in message and "missing" in message


def test_empty_gene_identifier_names_the_row():
    frame = pd.DataFrame({"source": ["A", "B", "  "], "target": ["x", "y", "z"]})
    with pytest.raises(ValueError) as caught:
        canonical_pairs(frame, name="edges")
    message = str(caught.value)
    assert message.startswith("edges: empty gene identifier")
    assert "row 3" in message
    other = pd.DataFrame({"source": ["A"], "target": [""]})
    with pytest.raises(ValueError, match="empty gene identifier"):
        canonical_pairs(other)


def test_canonical_pairs_other_guards_keep_their_messages():
    with pytest.raises(ValueError, match="case collision"):
        canonical_pairs(pd.DataFrame({"source": ["a", "A"], "target": ["x", "y"]}))
    with pytest.raises(ValueError, match="duplicate canonical pairs"):
        canonical_pairs(pd.DataFrame({"source": ["a", "A"], "target": ["x", "x"]}), case_sensitive=True) \
            if False else canonical_pairs([("a", "x"), ("a", "x")])
    with pytest.raises(ValueError, match="self-loops"):
        canonical_pairs([("a", "a")])
    assert len(canonical_pairs([("a", "a")], allow_self_loops=True)) == 1


def test_validate_edges_needs_the_three_columns():
    with pytest.raises(ValueError, match="edge list requires source, target, weight"):
        validate_edges(pd.DataFrame({"source": ["A"], "target": ["x"]}))
    with pytest.raises(ValueError, match="empty edge list"):
        validate_edges(_edges([]))
    assert validate_edges(_edges([]), allow_empty=True).empty


def test_validate_edges_refuses_complex_non_numeric_and_non_finite_weights():
    base = {"source": ["A", "B"], "target": ["x", "y"]}
    with pytest.raises(ValueError, match="finite real numeric"):
        validate_edges(pd.DataFrame({**base, "weight": [1 + 2j, 3 + 0j]}))
    with pytest.raises(ValueError, match="finite numeric"):
        validate_edges(pd.DataFrame({**base, "weight": ["high", "low"]}))
    with pytest.raises(ValueError, match="finite numeric"):
        validate_edges(pd.DataFrame({**base, "weight": [1.0, np.inf]}))
    with pytest.raises(ValueError, match="finite numeric"):
        validate_edges(pd.DataFrame({**base, "weight": [1.0, np.nan]}))
    good = validate_edges(pd.DataFrame({**base, "weight": ["1.5", "2"]}))
    assert good.weight.tolist() == [1.5, 2.0]
