"""Boundary tests for grnbench.features.select_features: the all-genes shortcut, the HVG count, the TF-union count.

The mutant each test was written for is named in its docstring."""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd

from grnbench.features import select_features

N_GENES = 60


def _counts(n_cells: int = 300, seed: int = 0) -> ad.AnnData:
    """Raw counts whose genes differ in mean and in spread, so HVG selection has something to rank."""
    rng = np.random.default_rng(seed)
    mean = np.exp(rng.normal(1.0, 1.0, N_GENES))
    shape = rng.uniform(0.5, 20.0, N_GENES)                 # small shape: over-dispersed gene
    rate = rng.gamma(shape, mean / shape, size=(n_cells, N_GENES))
    X = rng.poisson(rate).astype(np.float32)
    return ad.AnnData(X=X, var=pd.DataFrame(index=[f"GENE{i}" for i in range(N_GENES)]))


def test_asking_for_as_many_hvgs_as_there_are_genes_keeps_every_gene():
    """FE01: `n_hvg >= adata.n_vars`: n_hvg equal to the gene count takes the keep-everything path and says so."""
    a = _counts()
    out, rep = select_features(a, n_hvg=N_GENES, tf_list=["GENE3"])
    assert out.n_vars == N_GENES and list(out.var_names) == list(a.var_names)
    assert rep["n_hvg_selected"] == N_GENES and rep["n_features_kept"] == N_GENES
    assert rep["tfs_matched"] == 1 and rep["tfs_added_by_union"] == 0
    assert "kept all 60 genes" in rep["note"]
    below, rep_below = select_features(a, n_hvg=N_GENES - 1)
    assert below.n_vars == N_GENES - 1 and "note" not in rep_below


def test_the_hvg_count_is_exactly_the_number_requested():
    """FE04: `n_top_genes=n_top`: asking for 10 HVGs selects 10, not 9."""
    out, rep = select_features(_counts(), n_hvg=10)
    assert rep["n_hvg_requested"] == 10 and rep["n_hvg_selected"] == 10
    assert out.n_vars == 10 and rep["n_features_kept"] == 10 and rep["tfs_added_by_union"] == 0


def test_only_tfs_outside_the_hvg_set_count_as_added_by_the_union():
    """FE03: tfs_added_by_union is `tf_mask & ~hvg_mask`: a TF that is already a top HVG is matched, not added."""
    a = _counts()
    plain, plain_rep = select_features(a, n_hvg=10)
    hvgs = list(plain.var_names)
    outside = [g for g in a.var_names if g not in hvgs]
    tfs = [hvgs[0], outside[0]]
    out, rep = select_features(a, n_hvg=10, tf_list=tfs)
    assert rep["tfs_requested"] == 2 and rep["tfs_matched"] == 2
    assert rep["n_hvg_selected"] == plain_rep["n_hvg_selected"] == 10
    assert rep["tfs_added_by_union"] == 1
    assert rep["n_features_kept"] == out.n_vars == 11
    assert set(out.var_names) == set(hvgs) | {outside[0]}
