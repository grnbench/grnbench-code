"""Tests that fail when a one-token mutation is made in code no test noticed before (release lane B, B9).

Each test names the mutation it kills. They were written after independent checkers changed one token in the
code below and the whole suite stayed green: the direction sign of ``pearson_signed``, the MI bin cap, the
biweight cut-off of ``bicor``, the ARPACK branch of ``pcnet``, the guards of ``tigress`` and ``bbsr``,
``nomenclature_for`` and the arboreto guard.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from grnbench.infer import classical, regression
from grnbench.infer.association import _bicor_block, bicor
from grnbench.infer.base import MethodError
from grnbench.infer.classical import _equal_frequency_bins, _mi_matrix, pearson_signed


# --------------------------------------------------------------------------- #
# pearson_signed: the direction column is the sign of the correlation
# --------------------------------------------------------------------------- #

def test_pearson_direction_is_the_sign_of_the_correlation():
    """Mutation: ``np.sign(block)`` -> ``-np.sign(block)`` in ``pearson_signed``."""
    rng = np.random.default_rng(0)
    x = rng.normal(size=200)
    expr = pd.DataFrame({"A": x, "B": x + rng.normal(scale=0.3, size=200), "C": -x + rng.normal(scale=0.3, size=200),
                         "D": rng.normal(size=200)})
    edges = pearson_signed(expr, tf_names=["A"]).set_index(["source", "target"])
    corr = np.corrcoef(expr.to_numpy(), rowvar=False)
    for j, gene in enumerate(expr.columns):
        assert edges.loc[("A", gene), "direction"] == int(np.sign(corr[0, j])), gene
        assert edges.loc[("A", gene), "weight"] == pytest.approx(abs(corr[0, j]), abs=1e-12)
    assert edges.loc[("A", "B"), "direction"] == 1 and edges.loc[("A", "C"), "direction"] == -1


# --------------------------------------------------------------------------- #
# mutual information: every bin is used
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("n_bins", [3, 4, 8])
def test_equal_frequency_bins_fill_every_bin(n_bins):
    """Mutation: the cap ``n_bins - 1`` on the bin code became ``n_bins - 2`` (the top two bins merged)."""
    n = 8 * 12
    X = np.random.default_rng(1).normal(size=(n, 3))
    codes = _equal_frequency_bins(X, n_bins)
    for j in range(X.shape[1]):
        counts = np.bincount(codes[:, j], minlength=n_bins)
        assert counts.max() - counts.min() <= 1 and len(counts) == n_bins, counts


def test_a_gene_shares_all_its_entropy_with_itself():
    n_bins = 4
    X = np.random.default_rng(2).normal(size=(40, 2))
    mi = _mi_matrix(X, np.array([0, 1]), n_bins)
    assert mi[0, 0] == pytest.approx(np.log(n_bins), abs=1e-6)         # H(x) of 4 equal bins
    assert mi[1, 1] == pytest.approx(np.log(n_bins), abs=1e-6)


# --------------------------------------------------------------------------- #
# bicor: weights vanish beyond |u| = 1
# --------------------------------------------------------------------------- #

def _bicor_reference(x, y, c=9.0):
    """Langfelder & Horvath 2012: weights (1 - u^2)^2 for |u| < 1, 0 beyond."""
    def scaled(v):
        med = np.median(v)
        u = (v - med) / (c * np.median(np.abs(v - med)))
        return (v - med) * np.where(np.abs(u) < 1, (1 - u ** 2) ** 2, 0.0)
    a, b = scaled(x), scaled(y)
    return float(a @ b / np.sqrt((a @ a) * (b @ b)))


def test_bicor_gives_a_cell_beyond_nine_mads_no_weight():
    """Mutation: the cut-off ``np.abs(u) < 1.0`` became ``< 2.0`` (a cell 9 to 18 MADs out kept a weight)."""
    rng = np.random.default_rng(4)
    x = rng.normal(size=120)
    y = 0.8 * x + rng.normal(scale=0.5, size=120)
    mad_x = np.median(np.abs(x - np.median(x)))
    x[0], y[0] = np.median(x) + 12.0 * mad_x, np.median(y) - 12.0 * np.median(np.abs(y - np.median(y)))   # u = 1.33 in x
    expected = _bicor_reference(x, y)
    got = _bicor_block(np.column_stack([x, y]), np.array([0]))[0, 1]
    assert got == pytest.approx(expected, abs=1e-12)
    out = bicor(pd.DataFrame({"A": x, "B": y}), tf_names=["A"]).set_index(["source", "target"])
    assert out.loc[("A", "B"), "weight"] == pytest.approx(abs(expected), abs=1e-12)
    assert out.loc[("A", "B"), "direction"] == int(np.sign(expected))


# --------------------------------------------------------------------------- #
# pcnet: the ARPACK branch (more than 400 other genes) and its dense fall-back
# --------------------------------------------------------------------------- #

def _pcnet_expr(n_genes=410, n_cells=150, seed=5):
    rng = np.random.default_rng(seed)
    base = rng.normal(size=(n_cells, n_genes))
    base[:, 1] += 1.6 * base[:, 0]
    base[:, 2] -= 1.2 * base[:, 0] + 0.5 * base[:, 1]
    base[:, 7] += 0.9 * base[:, 3]
    return pd.DataFrame(base, columns=[f"G{i}" for i in range(n_genes)])


def _pcnet_dense_beta(expr: pd.DataFrame, target: int, n_comp: int = 3) -> np.ndarray:
    """beta of ``target`` on the top ``n_comp`` principal components of the other genes (full eigendecomposition)."""
    X = expr.to_numpy()
    z = (X - X.mean(axis=0)) / X.std(axis=0)
    corr = z.T @ z / len(X)
    others = np.array([i for i in range(X.shape[1]) if i != target])
    values, vectors = np.linalg.eigh(corr[np.ix_(others, others)])
    values, vectors = values[-n_comp:], vectors[:, -n_comp:]
    beta = vectors @ ((vectors.T @ corr[others, target]) / values)
    full = np.zeros(X.shape[1])
    full[others] = beta
    return full


TARGETS = [0, 1, 7, 200, 409]


def _check_pcnet_against_dense(out: pd.DataFrame, expr: pd.DataFrame, regulators: list[str]):
    table = out.set_index(["source", "target"])
    for t in TARGETS:
        beta = _pcnet_dense_beta(expr, t)
        for reg in regulators:
            i = list(expr.columns).index(reg)
            if i == t:
                continue
            row = table.loc[(reg, expr.columns[t])]
            assert row["weight"] == pytest.approx(abs(beta[i]), rel=1e-6, abs=1e-9), (reg, t)
            assert row["direction"] == int(np.sign(beta[i])), (reg, t)


def test_pcnet_with_many_genes_matches_the_dense_eigendecomposition():
    """Mutations in the ARPACK branch: ``which="LA"``, the starting vector, the slicing of the pairs."""
    expr = _pcnet_expr()
    regulators = ["G0", "G1", "G3"]
    out = regression.pcnet(expr, tf_names=regulators)
    _check_pcnet_against_dense(out, expr, regulators)


def test_pcnet_falls_back_to_the_dense_solution_when_arpack_does_not_converge(monkeypatch):
    """Mutation: the fall-back keeps the smallest pairs (``[:n_comp]``) instead of the largest (``[-n_comp:]``)."""
    import scipy.sparse.linalg as spla

    def no_convergence(*args, **kwargs):
        raise spla.ArpackNoConvergence("did not converge", np.array([]), np.zeros((0, 0)))

    monkeypatch.setattr(spla, "eigsh", no_convergence)
    expr = _pcnet_expr()
    regulators = ["G0", "G1", "G3"]
    out = regression.pcnet(expr, tf_names=regulators)
    _check_pcnet_against_dense(out, expr, regulators)


# --------------------------------------------------------------------------- #
# tigress and bbsr: the guards that never ran
# --------------------------------------------------------------------------- #

def _planted(n=160, seed=6):
    rng = np.random.default_rng(seed)
    a, b = rng.normal(size=n), rng.normal(size=n)
    return pd.DataFrame({"R1": a, "R2": b, "T1": 1.4 * a + rng.normal(scale=0.5, size=n),
                         "T2": -1.1 * b + rng.normal(scale=0.5, size=n), "N1": rng.normal(size=n),
                         "N2": rng.normal(size=n), "FLAT": np.full(n, 3.0)})


def _weights(frame: pd.DataFrame) -> pd.Series:
    return frame.set_index(["source", "target"])["weight"]


def test_tigress_ranks_the_planted_regulator_first_and_repeats_with_its_seed():
    pytest.importorskip("sklearn")
    expr = _planted()
    one = regression.tigress(expr, tf_names=["R1", "R2"], n_resamples=15, seed=3)
    again = regression.tigress(expr, tf_names=["R1", "R2"], n_resamples=15, seed=3)
    pd.testing.assert_frame_equal(one, again)
    w = _weights(one)
    assert w[("R1", "T1")] > w[("R2", "T1")] and w[("R2", "T2")] > w[("R1", "T2")]
    assert w[("R1", "T1")] > 0.5 and w[("R2", "T1")] < w[("R1", "T1")]
    assert (w[[("R1", "FLAT"), ("R2", "FLAT")]] == 0).all()                    # a gene that never changes has no regulator


def test_tigress_with_one_regulator_that_is_also_a_target_does_not_stop():
    """Mutation: ``if idx.size == 0: continue`` removed (LARS on an empty regulator set raises)."""
    pytest.importorskip("sklearn")
    out = regression.tigress(_planted(), tf_names=["R1"], n_resamples=4, seed=1)
    w = _weights(out)
    assert w[("R1", "T1")] > 0 and ("R1", "R1") in w.index and w[("R1", "R1")] == 0


def test_tigress_says_so_when_scikit_learn_is_missing(monkeypatch):
    """Mutation: the guard ``SKLEARN_UNAVAILABLE is not None`` inverted."""
    monkeypatch.setattr(regression, "SKLEARN_UNAVAILABLE", "scikit-learn not installed - pip install 'grnbench[infer]'")
    with pytest.raises(MethodError, match="unavailable: scikit-learn not installed"):
        regression.tigress(_planted(), tf_names=["R1"], n_resamples=2)


def test_bbsr_picks_the_planted_regulator_and_leaves_the_rest_at_zero():
    expr = _planted()
    out = regression.bbsr(expr, tf_names=["R1", "R2", "N1", "N2"], n_preselect=4)
    w = _weights(out)
    assert w[("R1", "T1")] > 0.5 and w[("R2", "T2")] > 0.5
    assert w[("R2", "T1")] == 0 and w[("R1", "T2")] == 0
    assert (w[[("R1", "FLAT"), ("R2", "FLAT"), ("N1", "FLAT"), ("N2", "FLAT")]] == 0).all()


def test_bbsr_with_a_single_regulator_that_is_its_own_target_gets_no_self_edge():
    """Mutation: ``if top.size == 0: continue`` removed, or the ``varying`` guard dropped."""
    expr = _planted()
    out = regression.bbsr(expr, tf_names=["R1"], n_preselect=3)
    w = _weights(out)
    assert w[("R1", "T1")] > 0.5 and w[("R1", "R1")] == 0
    flat = regression.bbsr(expr, tf_names=["FLAT"], n_preselect=3)          # the only regulator never changes
    assert (flat["weight"] == 0).all()


# --------------------------------------------------------------------------- #
# the unavailable messages
# --------------------------------------------------------------------------- #

def test_nomenclature_for_turns_a_snapshot_error_into_a_method_error(monkeypatch):
    """Mutation: the ``except nm.NomenclatureError`` clause names another exception."""
    from grnbench import nomenclature as nm
    from grnbench.infer import cistarget

    def broken(species):
        raise nm.NomenclatureError("the snapshot folder has no manifest")

    monkeypatch.setattr(nm, "get", broken)
    with pytest.raises(MethodError, match="nomenclature snapshot: the snapshot folder has no manifest"):
        cistarget.nomenclature_for("human")
    monkeypatch.setattr(nm, "get", lambda species: None)
    assert cistarget.nomenclature_for("human") is None


def test_the_arboreto_loader_names_why_it_is_unavailable(monkeypatch):
    """Mutation: the message of ``_load`` loses the reason."""
    from grnbench.infer import tree_methods
    monkeypatch.setattr(tree_methods, "ARBORETO_UNAVAILABLE", "arboreto not installed - pip install 'grnbench[infer]'")
    with pytest.raises(MethodError, match="unavailable: arboreto not installed - pip install"):
        tree_methods._load()


def test_the_classical_module_exposes_what_these_tests_rely_on():
    assert callable(classical._mi_matrix) and callable(classical._equal_frequency_bins)
