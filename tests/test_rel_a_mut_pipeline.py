"""Boundary tests for grnbench.pipeline.run_prep: every cell and gene filter is run with a value exactly on its bound.

The mutant each test was written for is named in its docstring (a one-token change such as < to <= turns it red)."""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from grnbench.pipeline import run_prep
from grnbench.profile import MIN_CELLS_PER_CONTEXT
from grnbench.qc import Thresholds


def _matrix(genes_per_cell, n_genes: int = 40, seed: int = 0) -> np.ndarray:
    """Counts in which cell i detects exactly genes_per_cell[i] genes (consecutive, shifted per cell)."""
    rng = np.random.default_rng(seed)
    X = np.zeros((len(genes_per_cell), n_genes), dtype=np.float32)
    for i, k in enumerate(genes_per_cell):
        X[i, [(i * 7 + j) % n_genes for j in range(k)]] = rng.integers(1, 5, size=k)
    return X


def _write(tmp_path, X, obs: dict | None = None, name: str = "in.h5ad"):
    frame = pd.DataFrame(obs or {}, index=[f"c{i}" for i in range(X.shape[0])])
    a = ad.AnnData(X=sp.csr_matrix(X), obs=frame, var=pd.DataFrame(index=[f"G{i}" for i in range(X.shape[1])]))
    path = tmp_path / name
    a.write_h5ad(path)
    return path


def _prep(tmp_path, X, obs: dict | None = None, out: str = "run", **kwargs):
    """run_prep with explicit thresholds (the defaults need 200 genes per cell); QC failures never stop a toy."""
    t = kwargs.pop("thresholds", Thresholds(min_genes_per_cell=5, min_cells_per_gene=1))
    res = run_prep(_write(tmp_path, X, obs, name=f"{out}.h5ad"), tmp_path / out, strategy="cpm_log1p", force=True,
                   thresholds=t, **kwargs)
    return res, {s["step"]: s for s in res.manifest["steps"]}


# ---------------------------------------------------------------------------------------------------- cell filters #

def test_a_cell_with_exactly_min_genes_detected_genes_is_kept(tmp_path):
    """PL01: `_n_genes < min_genes_per_cell`: 9 genes is removed, exactly 10 is kept."""
    X = _matrix([9, 10] + [20] * 28)
    res, steps = _prep(tmp_path, X, thresholds=Thresholds(min_genes_per_cell=10, min_cells_per_gene=1))
    cells = steps["filter_cells"]
    assert cells["n_cells_removed"] == 1 and cells["n_cells_after"] == 29
    assert "removed 1 cells: 1 with < 10 genes" in cells["detail"]
    kept = ad.read_h5ad(res.processed_path).obs_names
    assert "c0" not in kept and "c1" in kept


def test_a_cell_with_exactly_max_genes_detected_genes_is_kept(tmp_path):
    """PL02: `_n_genes > max_genes_per_cell` (all three upper bounds share the line): 15 genes stays, 16 goes."""
    X = _matrix([15, 16] + [10] * 28)
    res, steps = _prep(tmp_path, X, thresholds=Thresholds(min_genes_per_cell=5, min_cells_per_gene=1,
                                                         max_genes_per_cell=15))
    cells = steps["filter_cells"]
    assert cells["n_cells_removed"] == 1
    assert "1 above 15 genes" in cells["detail"]
    kept = ad.read_h5ad(res.processed_path).obs_names
    assert "c0" in kept and "c1" not in kept


def test_per_batch_bounds_keep_cells_exactly_on_the_bounds(tmp_path):
    """PL03: batch b1 allows 10..20 detected genes: 10 and 20 are kept, 9 and 21 are removed; b2 has no bounds."""
    genes = [9, 10, 20, 21, 15, 15, 15, 15, 15, 15] + [15] * 19 + [25]
    obs = {"batch": ["b1"] * 10 + ["b2"] * 20}
    bounds = {"b1": {"min_genes_per_cell": 10, "max_genes_per_cell": 20}}
    res, steps = _prep(tmp_path, _matrix(genes), obs, batch_key="batch", per_batch_bounds=bounds)
    cells = steps["filter_cells"]
    assert cells["n_cells_removed"] == 2
    assert "2 outside the per-batch bounds ('batch')" in cells["detail"]
    kept = set(ad.read_h5ad(res.processed_path).obs_names)
    assert {"c1", "c2", "c29"} <= kept and not ({"c0", "c3"} & kept)      # c29: 25 genes in b2, no bound there


# ---------------------------------------------------------------------------------------------------- gene filters #

def _gene_edges(n_cells: int, edge_cells: dict[int, list[int]], n_genes: int = 20) -> np.ndarray:
    """Every cell detects genes 2.. ; gene g in `edge_cells` is detected only in the listed cells."""
    X = _matrix([n_genes - 2] * n_cells, n_genes=n_genes - 2, seed=1)
    X = np.hstack([np.zeros((n_cells, 2), dtype=np.float32), X])
    for g, cells in edge_cells.items():
        X[cells, g] = 2.0
    return X


def test_a_gene_detected_in_exactly_min_cells_per_gene_cells_is_kept(tmp_path):
    """PL04: `nnz >= min_cells_per_gene`: G0 in exactly 3 cells is kept, G1 in 2 cells is removed."""
    X = _gene_edges(40, {0: [0, 1, 2], 1: [0, 1]})
    res, steps = _prep(tmp_path, X, thresholds=Thresholds(min_genes_per_cell=1, min_cells_per_gene=3))
    genes = steps["filter_genes"]
    assert genes["n_genes_after"] == 19 and "removed 1 genes detected in < 3 cells" in genes["detail"]
    names = set(ad.read_h5ad(res.processed_path).var_names)
    assert "G0" in names and "G1" not in names


def _two_types(n_a: int, n_b: int, edge_in_a: dict[int, list[int]]) -> tuple[np.ndarray, dict]:
    """Cell type A first, then B; genes in `edge_in_a` are detected in the listed A cells and in every B cell."""
    X = _gene_edges(n_a + n_b, {})
    for g, cells in edge_in_a.items():
        X[:, g] = 0.0
        X[cells + list(range(n_a, n_a + n_b)), g] = 2.0
    return X, {"ct": ["A"] * n_a + ["B"] * n_b}


def test_in_context_gene_filter_keeps_a_gene_detected_in_exactly_min_cells_of_the_context(tmp_path):
    """PL06 (L622): inside the context, `nnz >= min_cells_per_gene`: G0 in exactly 3 cells stays, G1 in 2 goes."""
    X, obs = _two_types(40, 40, {0: [0, 1, 2], 1: [0, 1]})
    res, steps = _prep(tmp_path, X, obs, subset_key="ct", subset_value="A",
                       thresholds=Thresholds(min_genes_per_cell=1, min_cells_per_gene=3))
    assert steps["filter_genes"]["n_genes_after"] == 20                 # both genes are common in the whole dataset
    ctx = steps["filter_genes_in_context"]
    assert ctx["n_genes_after"] == 19 and "removed 1 genes detected in < 3 cells of this context" in ctx["detail"]
    out = ad.read_h5ad(res.processed_path)
    assert out.n_obs == 40 and "G0" in out.var_names and "G1" not in out.var_names


def _context_warnings(res) -> list[str]:
    return [w for w in res.manifest["warnings"] if "the minimum the planner uses for a per-cell-type context" in w]


def test_a_context_of_exactly_the_minimum_cell_count_gets_no_warning(tmp_path):
    """PL06 (L615): `adata.n_obs < MIN_CELLS_PER_CONTEXT`: 200 cells after QC is enough, 199 is warned about."""
    n = MIN_CELLS_PER_CONTEXT
    obs = lambda a, b: {"ct": ["A"] * a + ["B"] * b}                      # noqa: E731
    at, _ = _prep(tmp_path, _matrix([15] * (n + 30), n_genes=25), obs(n, 30), out="at", subset_key="ct",
                  subset_value="A")
    assert _context_warnings(at) == []
    under, _ = _prep(tmp_path, _matrix([15] * (n + 29), n_genes=25), obs(n - 1, 30), out="under", subset_key="ct",
                     subset_value="A")
    warned = _context_warnings(under)
    assert len(warned) == 1 and f"has {n - 1:,} cells after cell QC" in warned[0]


# ----------------------------------------------------------------------------------------------------- subsample #

def test_subsampling_to_the_number_of_cells_is_not_a_subsample(tmp_path):
    """PL07: `int(subsample_cells) < adata.n_obs`: asking for as many cells as remain adds no step; one fewer does."""
    X = _matrix([15] * 30)
    same, steps = _prep(tmp_path, X, out="same", subsample_cells=30)
    assert "subsample_cells" not in steps
    assert ad.read_h5ad(same.processed_path).n_obs == 30
    fewer, steps = _prep(tmp_path, X, out="fewer", subsample_cells=29)
    assert steps["subsample_cells"]["n_cells_after"] == 29
    assert ad.read_h5ad(fewer.processed_path).n_obs == 29
