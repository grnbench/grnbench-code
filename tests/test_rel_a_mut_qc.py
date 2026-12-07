"""Boundary tests for grnbench.qc: each value sits exactly on a threshold so a one-token change (> to >=,
< to <=, a changed default) turns a test red. Each test names the mutant it was written for."""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from grnbench.hygiene import doublet_heuristic_fraction
from grnbench.qc import Thresholds, run_qc


def _gate(report, name):
    return next(g for g in report.gates if g.name == name)


def _mito_adata(mito: float, n_cells: int = 20) -> ad.AnnData:
    """Every cell has 100 counts, `mito` of them in an MT- gene: median % mito is exactly `mito`."""
    X = np.zeros((n_cells, 8), dtype=np.float32)
    X[:, 0] = mito
    X[:, 1] = 100.0 - mito
    return ad.AnnData(X=X, var=pd.DataFrame(index=["MT-CO1"] + [f"G{i}" for i in range(1, 8)]))


@pytest.mark.parametrize("mito, status", [
    (9.5, "pass"),
    (10.0, "pass"),     # Q02: the warn bound is exclusive (value > warn_at)
    (10.5, "warn"),
    (12.0, "warn"),     # Q04: mito_warn is 10, not 15
    (25.0, "warn"),     # Q01: the fail bound is exclusive (value > fail_at)
    (25.5, "fail"),
])
def test_mito_gate_status_at_the_default_bounds(mito, status):
    gate = _gate(run_qc(_mito_adata(mito)), "mito_fraction")
    assert gate.value == pytest.approx(mito)
    assert gate.status == status, gate.detail


def test_threshold_gate_bounds_follow_the_given_thresholds():
    """Q01, Q02 with non-default bounds: a value equal to either bound stays on the milder side."""
    t = Thresholds(mito_warn=7.0, mito_fail=30.0)
    assert _gate(run_qc(_mito_adata(7.0), t), "mito_fraction").status == "pass"
    assert _gate(run_qc(_mito_adata(30.0), t), "mito_fraction").status == "warn"
    assert _gate(run_qc(_mito_adata(31.0), t), "mito_fraction").status == "fail"


def _sparse_adata(nnz_per_cell: int, n_cells: int = 20, n_genes: int = 100) -> ad.AnnData:
    X = np.zeros((n_cells, n_genes), dtype=np.float32)
    for i in range(n_cells):
        X[i, [(i + 7 * k) % n_genes for k in range(nnz_per_cell)]] = 1.0
    return ad.AnnData(X=X, var=pd.DataFrame(index=[f"G{i}" for i in range(n_genes)]))


def test_sparsity_between_warn_and_fail_is_a_warning_not_a_failure():
    """Q12: sparsity_fail is 0.995; a matrix that is 97% zeros warns, it does not fail."""
    rep = run_qc(_sparse_adata(3))
    gate = _gate(rep, "sparsity")
    assert gate.value == pytest.approx(0.97)
    assert gate.status == "warn", gate.detail
    assert _gate(run_qc(_sparse_adata(6)), "sparsity").status == "pass"      # 94% zeros: below the warn bound
    assert _gate(run_qc(_sparse_adata(1)), "sparsity").status == "warn"     # 99% zeros: still under 0.995
    assert _gate(run_qc(_sparse_adata(1, n_genes=300)), "sparsity").status == "fail"   # 99.67% zeros
    assert Thresholds().sparsity_fail == 0.995


def test_a_cell_with_exactly_min_genes_is_not_below_the_minimum():
    """Q06: `n_genes_cell < min_genes_per_cell`; cells with 2, 3, 3, 4 genes and a minimum of 3 give 1 of 4."""
    X = np.zeros((4, 10), dtype=np.float32)
    for i, n in enumerate([2, 3, 3, 4]):
        X[i, :n] = 1.0
    a = ad.AnnData(X=X, var=pd.DataFrame(index=[f"G{i}" for i in range(10)]))
    rep = run_qc(a, Thresholds(min_genes_per_cell=3))
    assert rep.metrics["frac_cells_below_min_genes"] == pytest.approx(0.25)


@pytest.mark.parametrize("n_cells, status", [(99, "warn"), (100, "pass"), (101, "pass")])
def test_small_dataset_gate_at_100_cells(n_cells, status):
    """Q11: `n_obs < min_cells_warn` (100): exactly 100 cells is not a small dataset."""
    rng = np.random.default_rng(0)
    X = rng.poisson(2.0, size=(n_cells, 30)).astype(np.float32)
    a = ad.AnnData(X=X, var=pd.DataFrame(index=[f"G{i}" for i in range(30)]))
    gate = _gate(run_qc(a), "small_dataset")
    assert gate.status == status and gate.value == n_cells


def _labelled(sizes: dict[str, int]) -> tuple[ad.AnnData, str]:
    n = sum(sizes.values())
    rng = np.random.default_rng(1)
    X = rng.poisson(3.0, size=(n, 8)).astype(np.float32) + 1.0
    a = ad.AnnData(X=X, var=pd.DataFrame(index=[f"G{i}" for i in range(8)]))
    a.obs["cell_type"] = [k for k, v in sizes.items() for _ in range(v)]
    return a, "cell_type"


def test_imbalance_ratio_exactly_50_is_not_flagged():
    """Q09: `ratio > imbalance_ratio_warn` (50): 1500 against 30 cells is a ratio of exactly 50 and passes."""
    a, key = _labelled({"big": 1500, "small": 30})
    gate = _gate(run_qc(a, label_key=key), "class_imbalance")
    assert gate.value == 50.0
    assert gate.status == "pass", gate.detail
    b, key = _labelled({"big": 1501, "small": 30})
    over = _gate(run_qc(b, label_key=key), "class_imbalance")
    assert over.status == "warn" and "max/min ratio" in over.detail


def test_imbalance_smallest_class_of_exactly_30_cells_is_not_flagged():
    """Q10: `smallest < min_class_cells_warn` (30): classes of 60 and 30 cells pass, 60 and 29 warn."""
    a, key = _labelled({"big": 60, "small": 30})
    gate = _gate(run_qc(a, label_key=key), "class_imbalance")
    assert gate.status == "pass", gate.detail
    b, key = _labelled({"big": 60, "small": 29})
    under = _gate(run_qc(b, label_key=key), "class_imbalance")
    assert under.status == "warn" and "smallest class has 29 cells" in under.detail


def test_zero_count_cell_fraction_exactly_at_the_fail_bound_is_a_warning():
    """Q08: `zero_frac > zero_cells_fail` (0.05): one empty cell in 20 is exactly 0.05, so warn, not fail."""
    X = np.ones((20, 6), dtype=np.float32)
    X[0, :] = 0.0
    a = ad.AnnData(X=X, var=pd.DataFrame(index=[f"G{i}" for i in range(6)]))
    gate = _gate(run_qc(a), "zero_count_cells")
    assert gate.value == 1
    assert gate.status == "warn", gate.detail
    X2 = np.ones((20, 6), dtype=np.float32)
    X2[:2, :] = 0.0                                     # 2 of 20 = 0.10 > 0.05
    b = ad.AnnData(X=X2, var=pd.DataFrame(index=[f"G{i}" for i in range(6)]))
    assert _gate(run_qc(b), "zero_count_cells").status == "fail"


def test_doublet_heuristic_fraction_equal_to_the_warn_bound_is_not_flagged():
    """Q14: `dbl_pct > doublet_pct_warn`: with the bound set to the measured percentage the gate passes."""
    rng = np.random.default_rng(3)
    X = rng.poisson(2.0, size=(60, 40)).astype(np.float32)
    X[0, :] = 40.0                                       # one cell extreme in genes and counts
    a = ad.AnnData(X=X, var=pd.DataFrame(index=[f"G{i}" for i in range(40)]))
    frac, flagged = doublet_heuristic_fraction(a)
    assert flagged.sum() >= 1
    pct = frac * 100.0
    assert pct > 0
    at = _gate(run_qc(a.copy(), Thresholds(doublet_pct_warn=pct)), "doublet_heuristic")
    assert at.status == "pass", at.detail
    below = _gate(run_qc(a.copy(), Thresholds(doublet_pct_warn=pct - 0.01)), "doublet_heuristic")
    assert below.status == "warn"
