"""Classical methods: lasso path on every supported scikit-learn, zero-variance genes, MI bins (release lane B).

B2   ``lasso_path(alphas=20)`` only works on scikit-learn 1.9 (an integer ``alphas``); the default lasso
     now passes an explicit decreasing grid that gives the same numbers on 1.9 and runs on 1.3 to 1.8.
B6   a zero-variance gene must not leak numpy RuntimeWarnings from the correlation methods.
B9   mutants of the MI bin cap and of the pearson direction column.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import pytest

from grnbench.infer import classical
from grnbench.infer.classical import _fit_lasso, _lasso_alpha_grid, pearson_signed

sklearn = pytest.importorskip("sklearn")
from sklearn.linear_model import lasso_path  # noqa: E402


def _centred(n=60, p=7, seed=0):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(n, p))
    y = 1.5 * X[:, 0] - 0.8 * X[:, 2] + rng.normal(scale=0.4, size=n)
    return X - X.mean(axis=0), y - y.mean()


# --------------------------------------------------------------------------- #
# B2
# --------------------------------------------------------------------------- #



def test_the_default_lasso_runs_where_an_integer_alphas_is_refused(monkeypatch):
    """Emulate scikit-learn 1.3 to 1.8: ``alphas`` must be array-like."""
    real = lasso_path

    def old_api(X, y, **kwargs):
        if isinstance(kwargs.get("alphas"), (int, np.integer)):
            raise TypeError("alphas must be array-like, got an int (scikit-learn < 1.9)")
        return real(X, y, **kwargs)

    monkeypatch.setattr("sklearn.linear_model.lasso_path", old_api)
    X, y = _centred(seed=3)
    coefs = _fit_lasso(X, y)
    assert coefs.shape == (X.shape[1],) and np.isfinite(coefs).all()




