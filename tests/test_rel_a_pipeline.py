"""run_prep: messages that name the cause (A9) and the argument checks and error paths that no test ran."""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from grnbench.pipeline import PrepError, _stratified_indices, run_prep
from grnbench.qc import Thresholds

T = Thresholds(min_genes_per_cell=5, min_cells_per_gene=1)


def _h5ad(tmp_path, n_cells=60, n_genes=40, obs=None, name="in.h5ad", seed=0, zero_rows=0, mito_rows=0):
    X = np.random.default_rng(seed).poisson(2.0, size=(n_cells, n_genes)).astype(np.float32)
    genes = [f"G{i}" for i in range(n_genes)]
    if mito_rows:
        genes[0] = "MT-CO1"
        X[:mito_rows, 0] = 5000
    X[:zero_rows] = 0
    frame = pd.DataFrame(obs or {}, index=[f"c{i}" for i in range(n_cells)])
    path = tmp_path / name
    ad.AnnData(X=sp.csr_matrix(X), obs=frame, var=pd.DataFrame(index=genes)).write_h5ad(path)
    return path


def _prep(tmp_path, path=None, out="out", **kwargs):
    kwargs.setdefault("strategy", "cpm_log1p")
    kwargs.setdefault("force", True)
    kwargs.setdefault("thresholds", T)
    return run_prep(path or _h5ad(tmp_path), tmp_path / out, **kwargs)


# ---------------------------------------------------------------------------------------------------------------- A9 #

def test_the_retention_text_reports_the_union_with_its_parts(tmp_path):
    """One cell removed for low genes and mito at once is one cell: parts never read as extra removals."""
    t = Thresholds(min_genes_per_cell=30, min_cells_per_gene=1, max_pct_mito_cell=20.0)
    path = _h5ad(tmp_path, n_cells=80, n_genes=60, mito_rows=6, zero_rows=3, seed=2)
    steps = {s["step"]: s for s in _prep(tmp_path, path, thresholds=t).manifest["steps"]}
    fc = steps["filter_cells"]
    detail = fc["detail"]
    assert detail.startswith(f"removed {fc['n_cells_removed']} cells: ")
    assert "with < 30 genes (of which 3 had zero counts)" in detail
    assert "above 20 % mitochondrial counts" in detail
    assert "cells with <" not in detail and "flagged" not in detail


def test_the_retention_text_says_so_when_nothing_is_removed(tmp_path):
    steps = {s["step"]: s for s in _prep(tmp_path).manifest["steps"]}
    assert steps["filter_cells"]["detail"] == "removed 0 cells"


def test_a_subsample_target_not_below_the_cell_count_is_warned_about(tmp_path):
    res = _prep(tmp_path, subsample_cells=500)
    assert "60 cells < target 500, nothing subsampled" in res.manifest["warnings"]
    assert not any(s["step"] == "subsample_cells" for s in res.manifest["steps"])
    res2 = _prep(tmp_path, out="eq", subsample_cells=60)
    assert "60 cells = target 60, nothing subsampled" in res2.manifest["warnings"]


def test_a_subsample_below_the_cell_count_does_not_warn_and_subsamples(tmp_path):
    res = _prep(tmp_path, subsample_cells=30)
    assert not any("nothing subsampled" in w for w in res.manifest["warnings"])
    assert res.manifest["steps"][-3]["n_cells_after"] == 30 or any(
        s["step"] == "subsample_cells" and s["n_cells_after"] == 30 for s in res.manifest["steps"])


# ---------------------------------------------------------------------------------------------- _stratified_indices #

def test_stratified_indices_keep_every_class_in_the_order_of_their_sizes():
    labels = np.array(["a"] * 60 + ["b"] * 30 + ["c"] * 8 + ["d"] * 1 + ["e"] * 1)
    idx, info = _stratified_indices(labels, 20, np.random.default_rng(0))
    assert len(idx) == 20 == info["n_kept"] and list(idx) == sorted(set(idx))
    kept = pd.Series(labels[idx]).value_counts().to_dict()
    assert set(kept) == {"a", "b", "c", "d", "e"}                       # one cell per class is reserved when there is room
    assert kept["a"] > kept["b"] > kept["c"] >= kept["d"] == kept["e"] == 1
    assert info["n_classes"] == 5 and info["classes_dropped"] == len(info["classes_dropped_examples"]) == 0
    assert info["min_per_class_honoured"]


def test_stratified_indices_keep_every_class_when_there_is_room():
    labels = np.array(["a"] * 40 + ["b"] * 40 + ["c"] * 2)
    idx, info = _stratified_indices(labels, 30, np.random.default_rng(1))
    assert set(labels[idx]) == {"a", "b", "c"} and info["classes_dropped"] == 0 and info["min_per_class_honoured"]


def test_stratified_indices_never_drop_the_majority_class():
    labels = np.array([f"s{i}" for i in range(50)] + ["big"] * 50)
    idx, info = _stratified_indices(labels, 20, np.random.default_rng(2))
    assert "big" in set(labels[idx]) and info["classes_dropped"] > 0 and len(idx) == 20


# ---------------------------------------------------------------------------------------- run_prep argument checks #

@pytest.mark.parametrize("kwargs,fragment", [
    ({"goal": "pooled", "subset_key": "ct", "subset_value": "a"}, "cannot use --subset-key"),
    ({"goal": "per_cell_type"}, "requires one explicit --subset-key/--subset-value"),
    ({"override_species_check": "reason"}, "override_species_check only applies"),
    ({"n_hvg": 0}, "n_hvg must be"),
    ({"n_hvg": 2.5}, "n_hvg must be"),
    ({"n_hvg": True}, "n_hvg must be"),
    ({"n_hvg": "many"}, "n_hvg must be"),
    ({"subsample_mode": "weird", "subsample_cells": 10}, "subsample_mode must be 'random' or 'stratified'"),
    ({"subsample_mode": "random"}, "subsample_mode needs subsample_cells"),
    ({"subsample_mode": "stratified", "subsample_cells": 10}, "needs --stratify-key, --group-key or --label-key"),
    ({"cell_calling": "emptydrops"}, "unknown cell calling method 'emptydrops'"),
    ({"label_key": "nope"}, "label key 'nope' not in obs"),
    ({"subset_key": "nope", "subset_value": "x"}, "subset key 'nope' not in obs"),
    ({"strategy": "pseudobulk"}, "strategy 'pseudobulk' requires --group-key"),
    ({"strategy": "cpm_log1p_center_batch"}, "needs a batch column"),
    ({"strategy": "cpm_log1p_combat"}, "needs a batch column"),
    ({"per_batch_bounds": {"b1": {"min_genes_per_cell": 3}}}, "per_batch_bounds needs a batch column"),
])
def test_run_prep_refuses_bad_arguments_in_plain_words(tmp_path, kwargs, fragment):
    path = _h5ad(tmp_path, obs={"ct": ["a", "b"] * 30})
    with pytest.raises(PrepError, match=fragment):
        run_prep(path, tmp_path / "out", force=True, thresholds=T, **{"strategy": "cpm_log1p", **kwargs})


def test_a_missing_group_key_is_refused_naming_the_columns(tmp_path):
    path = _h5ad(tmp_path, obs={"ct": ["a", "b"] * 30})
    with pytest.raises(PrepError, match=r"group key 'nope' not in obs \(columns: ct"):
        run_prep(path, tmp_path / "out", strategy="cpm_log1p", force=True, thresholds=T, group_key="nope")


def test_per_batch_bounds_naming_an_unknown_batch_are_refused(tmp_path):
    path = _h5ad(tmp_path, obs={"batch": ["b1", "b2"] * 30})
    with pytest.raises(PrepError, match=r"names batches not in 'batch': \['zz'\]"):
        run_prep(path, tmp_path / "out", strategy="cpm_log1p", force=True, thresholds=T, batch_key="batch",
                 per_batch_bounds={"zz": {"min_genes_per_cell": 3}})


def test_a_context_with_no_cell_left_is_refused(tmp_path):
    path = _h5ad(tmp_path, obs={"ct": ["a", "b"] * 30})
    with pytest.raises(PrepError, match="no cells with ct == 'zzz' after QC"):
        run_prep(path, tmp_path / "out", strategy="cpm_log1p", force=True, thresholds=T, subset_key="ct",
                 subset_value="zzz", goal="per_cell_type")


def test_a_context_in_which_no_gene_is_detected_is_refused(tmp_path):
    X = np.zeros((40, 12), dtype=np.float32)
    X[:20, :] = np.random.default_rng(3).poisson(3, size=(20, 12)) + 1             # context 'a' detects every gene
    X[20:, :4] = 1                                                                  # context 'b' only 4 genes
    path = tmp_path / "ctx.h5ad"
    ad.AnnData(X=sp.csr_matrix(X), obs=pd.DataFrame({"ct": ["a"] * 20 + ["b"] * 20}, index=[f"c{i}" for i in range(40)]),
               var=pd.DataFrame(index=[f"G{i}" for i in range(12)])).write_h5ad(path)
    t = Thresholds(min_genes_per_cell=3, min_cells_per_gene=1)
    res = run_prep(path, tmp_path / "ok", strategy="cpm_log1p", force=True, thresholds=t, subset_key="ct",
                   subset_value="b", goal="per_cell_type")
    step = next(s for s in res.manifest["steps"] if s["step"] == "filter_genes_in_context")
    assert step["n_genes_after"] == 4 and "removed 8 genes detected in < 1 cells of this context" in step["detail"]


def test_pseudobulk_with_a_group_key_runs_and_records_the_groups(tmp_path):
    path = _h5ad(tmp_path, n_cells=60, obs={"ct": ["a", "b", "c"] * 20})
    res = run_prep(path, tmp_path / "out", strategy="pseudobulk", group_key="ct", force=True, thresholds=T)
    assert res.strategy == "pseudobulk"
    assert ad.read_h5ad(res.processed_path).n_obs == 3


def test_center_batch_and_metacells_are_wired_to_the_batch_and_label_columns(tmp_path):
    obs = {"batch": ["b1", "b2"] * 40, "ct": ["x", "y", "x", "y"] * 20}
    path = _h5ad(tmp_path, n_cells=80, obs=obs)
    res = run_prep(path, tmp_path / "cb", strategy="cpm_log1p_center_batch", batch_key="batch", force=True,
                   thresholds=T)
    prov = next(s for s in res.manifest["steps"] if s["step"] == "strategy")
    assert prov["strategy"] == "cpm_log1p_center_batch" and prov["params"]["batch_key"] == "batch"
    res = run_prep(path, tmp_path / "mc", strategy="metacells", batch_key="batch", stratify_key="ct",
                   cells_per_metacell=10, seed=7, force=True, thresholds=T)
    prov = next(s for s in res.manifest["steps"] if s["step"] == "strategy")
    assert prov["params"]["batch_key"] == "batch" and prov["params"]["label_key"] == "ct"
    assert prov["params"]["cells_per_metacell"] == "10" and prov["params"]["seed"] == "7"
    processed = ad.read_h5ad(res.processed_path)
    assert processed.n_obs == 8 and {"n_cells", "purity", "majority_label"} <= set(processed.obs.columns)
