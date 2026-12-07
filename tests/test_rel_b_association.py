"""Constant genes in the association methods (release lane B, B6)."""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import pytest

from grnbench.infer.association import wgcna_tom
from grnbench.infer.classical import pearson_signed
from grnbench.infer.correlation import spearman_signed_abs


def _frame(constants: dict[str, float], n: int = 120, seed: int = 3) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    base = rng.normal(size=(n, 24))
    base[:, 5] += 1.5 * base[:, 0]
    base[:, 9] -= 1.2 * base[:, 1]
    cols = {f"G{i}": base[:, i] for i in range(base.shape[1])}
    cols.update({name: np.full(n, value) for name, value in constants.items()})
    return pd.DataFrame(cols)


TFS = ["G0", "G1", "G2"]


@pytest.mark.parametrize("constants", [{"C1": 0.1, "C2": 0.05}, {"C1": 1.5, "C2": 0.75}, {"C1": 0.1, "C2": 0.0},
                                       {"C1": 3.3, "C2": 7.7, "C3": 1e-3}])
def test_constant_genes_do_not_move_the_soft_power(constants):
    """A gene that never changes is dropped before the scale-free fit, whatever value it is constant at.

    ``norm > 0`` held for 0.1 (its centred column is rounding noise, about 1e-16), so such genes entered
    the fit and moved the chosen power (14 instead of 18 on this matrix).
    """
    with_constants = wgcna_tom(_frame(constants), tf_names=TFS)
    without = wgcna_tom(_frame({}), tf_names=TFS)
    assert with_constants.attrs["power"] == without.attrs["power"]
    assert with_constants.attrs["signed_scale_free_r2"] == pytest.approx(without.attrs["signed_scale_free_r2"], abs=1e-4)


def test_constant_genes_carry_no_edge_and_leave_the_other_edges_alone():
    plain = wgcna_tom(_frame({}), tf_names=TFS)
    mixed = wgcna_tom(_frame({"C1": 0.1, "C2": 0.05}), tf_names=TFS)
    constant_rows = mixed[mixed["target"].isin(["C1", "C2"])]
    assert (constant_rows["weight"] == 0).all()
    a = plain.set_index(["source", "target"])["weight"]
    b = mixed[~mixed["target"].isin(["C1", "C2"])].set_index(["source", "target"])["weight"]
    assert np.allclose(a.loc[b.index], b, rtol=0, atol=1e-12)


def test_exactly_zero_genes_give_the_same_result_as_before():
    """The change is a tolerance on near-constant genes: an all-zero gene was dropped already."""
    zeros = wgcna_tom(_frame({"C1": 0.0, "C2": 0.0}), tf_names=TFS)
    assert zeros.attrs["power"] == wgcna_tom(_frame({}), tf_names=TFS).attrs["power"]
    assert (zeros[zeros["target"].isin(["C1", "C2"])]["weight"] == 0).all()


@pytest.mark.parametrize("method", [pearson_signed, spearman_signed_abs])
@pytest.mark.parametrize("value", [0.0, 0.1, 5.0])
def test_a_zero_variance_gene_leaks_no_numpy_warning_and_no_nan(method, value):
    expr = _frame({"C1": value})
    with warnings.catch_warnings():
        warnings.simplefilter("error")                   # RuntimeWarning (and anything else) would raise
        edges = method(expr, tf_names=TFS)
    assert np.isfinite(edges["weight"]).all()
    assert (edges[edges["target"] == "C1"]["weight"] == 0).all()
    assert (edges[edges["target"] == "C1"]["direction"] == 0).all()
