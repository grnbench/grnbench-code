"""Regression tests for ingest / QC / prep edge cases found by an independent reviewer.

Each test reproduces one defect on a tiny input (public-release prep): stored sparse zeros counted
as detections, ribosomal-gene matching by prefix, gene names read as missing values, tables whose
header has no corner cell, aggregation that dropped obsm/obsp, h5ad files with no X, plain-text
10x v3 folders, and run_prep edge cases (every cell filtered, unlabelled groups, wrong delimiter,
all-missing labels, empty TF list, stratified subsampling).
"""
from __future__ import annotations

import gzip

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.io
import scipy.sparse as sp

from grnbench.ingest import IngestError, load_any
from grnbench.pipeline import PrepError, _nnz_per_gene, _stratified_indices, run_prep
from grnbench.qc import Thresholds, run_qc
from grnbench.tfs import TFListError


def _prep(src, out, **kw):
    """run_prep with a gene floor that fits the 60-120 gene toy matrices (the default of 200 does not)."""
    kw.setdefault("thresholds", Thresholds(min_genes_per_cell=20))
    return run_prep(src, out, **kw)


def _poisson_adata(n_cells=300, n_genes=120, seed=0):
    rng = np.random.default_rng(seed)
    X = rng.poisson(3.0, size=(n_cells, n_genes)).astype(np.float32)
    return ad.AnnData(X=sp.csr_matrix(X),
                      obs=pd.DataFrame(index=[f"c{i}" for i in range(n_cells)]),
                      var=pd.DataFrame(index=[f"G{i}" for i in range(n_genes)]))


def _csr_with_explicit_zeros(n_cells=10, n_genes=5, nonzero=((0, 0, 7.0),)):
    """A CSR matrix that stores EVERY entry; only ``nonzero`` entries are not zero."""
    data = np.zeros(n_cells * n_genes, dtype=np.float32)
    for r, c, v in nonzero:
        data[r * n_genes + c] = v
    indices = np.tile(np.arange(n_genes), n_cells)
    indptr = np.arange(0, n_cells * n_genes + 1, n_genes)
    X = sp.csr_matrix((data, indices, indptr), shape=(n_cells, n_genes))
    assert X.nnz == n_cells * n_genes
    return X


# --------------------------------------------------------------------------- #
# 1. stored sparse zeros are not detections
# --------------------------------------------------------------------------- #

def test_qc_ignores_stored_sparse_zeros_like_dense():
    sparse_X = _csr_with_explicit_zeros()
    def adata(X):
        return ad.AnnData(X=X, obs=pd.DataFrame(index=[f"c{i}" for i in range(10)]),
                          var=pd.DataFrame(index=[f"G{i}" for i in range(5)]))
    m_sparse = run_qc(adata(sparse_X)).metrics
    m_dense = run_qc(adata(sparse_X.toarray())).metrics
    assert m_dense["sparsity"] == pytest.approx(0.98)
    assert m_sparse["sparsity"] == pytest.approx(0.98)
    assert m_sparse["median_genes_per_cell"] == m_dense["median_genes_per_cell"] == 0
    assert m_sparse["frac_genes_below_min_cells"] == m_dense["frac_genes_below_min_cells"]
    assert m_sparse["frac_cells_below_min_genes"] == m_dense["frac_cells_below_min_genes"]


def test_qc_does_not_mutate_the_matrix_it_reads():
    X = _csr_with_explicit_zeros()
    a = ad.AnnData(X=X, obs=pd.DataFrame(index=[f"c{i}" for i in range(10)]),
                   var=pd.DataFrame(index=[f"G{i}" for i in range(5)]))
    run_qc(a)
    assert a.X.nnz == 50


def test_min_cells_per_gene_ignores_stored_zeros():
    X = _csr_with_explicit_zeros(n_cells=10, n_genes=5, nonzero=((0, 0, 3.0),))
    assert _nnz_per_gene(X).tolist() == [1, 0, 0, 0, 0]
    assert _nnz_per_gene(X.toarray()).tolist() == [1, 0, 0, 0, 0]
    assert X.nnz == 50                                # the caller's matrix is untouched


def test_profile_nonzero_values_ignores_stored_zeros():
    from grnbench.profile import _nonzero_values
    X = _csr_with_explicit_zeros(nonzero=((0, 0, 3.0), (1, 1, 5.0)))
    assert sorted(_nonzero_values(X).tolist()) == [3.0, 5.0]


# --------------------------------------------------------------------------- #
# 2. ribosomal genes are not every symbol that starts with RPS / RPL
# --------------------------------------------------------------------------- #

def test_ribosomal_mask_names():
    from grnbench.ingest import ribo_gene_mask
    names = ["RPS6", "RPL10A", "RPS4X", "RPS4Y1", "RPLP0", "RPLP1", "RPLP2", "RPSA", "Rps27a", "Rpl13",
             "RPS6KA1", "RPS6KB1", "RPL22L1", "RPSAP58", "RPL3L", "ACTB", "MT-CO1"]
    got = dict(zip(names, ribo_gene_mask(names)))
    for ribo in names[:10]:
        assert got[ribo], ribo
    for other in names[10:]:
        assert not got[other], other


def test_qc_counts_only_real_ribosomal_genes():
    names = ["RPS6", "RPL10", "RPS6KA1", "RPL22L1", "ACTB", "GAPDH"]
    X = np.ones((20, len(names)), dtype=np.float32)
    a = ad.AnnData(X=X, obs=pd.DataFrame(index=[f"c{i}" for i in range(20)]),
                   var=pd.DataFrame(index=names))
    rep = run_qc(a)
    assert rep.metrics["n_ribo_genes"] == 2
    assert rep.metrics["median_pct_ribo"] == pytest.approx(100 * 2 / 6)


def test_exclude_qc_genes_keeps_kinases_named_rps(tmp_path):
    a = _poisson_adata(n_genes=60)
    a.var_names = ["RPS6", "RPL10", "MT-CO1", "RPS6KA1", "RPL22L1"] + [f"G{i}" for i in range(55)]
    src = tmp_path / "in.h5ad"
    a.write_h5ad(src)
    res = _prep(src, tmp_path / "out", exclude_qc_genes=True, force=True)
    final = ad.read_h5ad(res.processed_path)
    assert {"RPS6KA1", "RPL22L1"} <= set(final.var_names)
    assert not ({"RPS6", "RPL10", "MT-CO1"} & set(final.var_names))


# --------------------------------------------------------------------------- #
# 3 / 4 / 10. text tables
# --------------------------------------------------------------------------- #

def _write(path, text):
    path.write_text(text, encoding="utf-8")
    return path


def test_gene_names_na_and_null_survive_table_read(tmp_path):
    # cells x genes: the gene names sit in the header; genes x cells: in the first column
    rng = np.random.default_rng(0)
    vals = rng.integers(1, 9, size=(4, 6))
    genes = ["NA", "null", "G3", "G4", "G5", "G6"]
    df = pd.DataFrame(vals, index=[f"c{i}" for i in range(4)], columns=genes)
    p = tmp_path / "t.csv"
    df.to_csv(p)
    a, _ = load_any(p, orientation="cells_x_genes")
    assert list(a.var_names) == genes
    # genes in the index
    p2 = tmp_path / "t2.csv"
    df.T.to_csv(p2)
    a2, _ = load_any(p2, orientation="genes_x_cells")
    assert list(a2.var_names) == genes
    assert a2.shape == (4, 6)


def test_non_numeric_data_cell_is_still_refused(tmp_path):
    p = _write(tmp_path / "t.csv", "cell,G1,G2\nc1,1,NA\nc2,3,4\n")
    with pytest.raises(IngestError, match="not fully numeric"):
        load_any(p, orientation="cells_x_genes")


def test_header_without_corner_cell_aggregates_duplicate_genes(tmp_path):
    # R write.table(row.names=TRUE): the header has one field fewer than the rows
    p = _write(tmp_path / "t.tsv",
               "G1\tG2\tG2\tG3\nc1\t1\t2\t3\t4\nc2\t5\t6\t7\t8\nc3\t1\t1\t1\t1\n")
    a, rep = load_any(p, orientation="cells_x_genes")
    assert list(a.var_names) == ["G1", "G2", "G3"]
    assert rep.n_duplicates_merged == 1
    assert a.X.toarray()[:, 1].tolist() == [5.0, 13.0, 2.0] if sp.issparse(a.X) else \
        np.asarray(a.X)[:, 1].tolist() == [5.0, 13.0, 2.0]


@pytest.mark.parametrize("name, sep", [("t.txt", " "), ("t.csv", "\t"), ("t.tsv", ",")])
def test_wrong_delimiter_gets_a_delimiter_message(tmp_path, name, sep):
    lines = [sep.join(["cell", "G1", "G2", "G3"]),
             sep.join(["c1", "1", "2", "3"]), sep.join(["c2", "4", "5", "6"])]
    p = _write(tmp_path / name, "\n".join(lines) + "\n")
    with pytest.raises(IngestError, match="delimiter") as ei:
        load_any(p, orientation="cells_x_genes")
    assert "empty matrix" not in str(ei.value)


# --------------------------------------------------------------------------- #
# 5. duplicate aggregation keeps obsm / obsp
# --------------------------------------------------------------------------- #

def test_duplicate_gene_aggregation_keeps_obsm_and_obsp(tmp_path):
    rng = np.random.default_rng(1)
    X = rng.poisson(3.0, size=(30, 6)).astype(np.float32)
    a = ad.AnnData(X=sp.csr_matrix(X), obs=pd.DataFrame(index=[f"c{i}" for i in range(30)]),
                   var=pd.DataFrame(index=["A", "B", "B", "C", "D", "E"]))
    a.obsm["X_umap"] = rng.normal(size=(30, 2))
    a.obsp["connectivities"] = sp.csr_matrix(np.eye(30, dtype=np.float32))
    a.uns["keep_me"] = "yes"
    p = tmp_path / "dup.h5ad"
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a.write_h5ad(p)
    out, rep = load_any(p)
    assert rep.n_duplicates_merged == 1
    assert out.n_vars == 5
    assert "X_umap" in out.obsm and out.obsm["X_umap"].shape == (30, 2)
    assert "connectivities" in out.obsp and out.obsp["connectivities"].shape == (30, 30)
    assert out.uns["keep_me"] == "yes"


# --------------------------------------------------------------------------- #
# 6. h5ad with no X
# --------------------------------------------------------------------------- #

def _no_x_h5ad(path, layer):
    a = ad.AnnData(obs=pd.DataFrame(index=[f"c{i}" for i in range(20)]),
                   var=pd.DataFrame(index=[f"G{i}" for i in range(8)]),
                   layers={"counts": layer} if layer is not None else {})
    a.write_h5ad(path)
    return path


def test_h5ad_without_x_uses_the_counts_layer(tmp_path):
    rng = np.random.default_rng(2)
    layer = sp.csr_matrix(rng.poisson(3.0, size=(20, 8)).astype(np.float32))
    p = _no_x_h5ad(tmp_path / "nox.h5ad", layer)
    a, rep = load_any(p)
    assert a.shape == (20, 8)
    assert rep.counts_source == "layers['counts']"
    assert (a.X != layer).nnz == 0
    assert (a.layers["counts"] != layer).nnz == 0


def test_h5ad_without_x_and_without_counts_is_refused_clearly(tmp_path):
    p = _no_x_h5ad(tmp_path / "nox2.h5ad", None)
    with pytest.raises(IngestError, match="no X"):
        load_any(p)


def test_h5ad_without_x_and_bad_counts_layer_is_refused_clearly(tmp_path):
    rng = np.random.default_rng(2)
    layer = sp.csr_matrix(rng.random(size=(20, 8)).astype(np.float32))      # not integers
    p = _no_x_h5ad(tmp_path / "nox3.h5ad", layer)
    with pytest.raises(IngestError):
        load_any(p)


# --------------------------------------------------------------------------- #
# 7. 10x folders: plain v3, plain v2, gz v3, v2 with a gzipped genes file
# --------------------------------------------------------------------------- #

def _write_10x(folder, *, v3=True, gz_matrix=False, gz_features=False, gz_barcodes=False):
    folder.mkdir()
    rng = np.random.default_rng(3)
    n_genes, n_cells = 12, 9
    M = sp.coo_matrix(rng.poisson(2.0, size=(n_genes, n_cells)).astype(np.int64))
    mtx = folder / "m.mtx"
    scipy.io.mmwrite(str(mtx), M)
    names = [f"G{i}" for i in range(n_genes)]
    feat = "".join(f"ENSG{i:011d}\t{n}\tGene Expression\n" for i, n in enumerate(names)) if v3 \
        else "".join(f"ENSG{i:011d}\t{n}\n" for i, n in enumerate(names))
    bar = "".join(f"AAACCCAAGAAACAC{i}-1\n" for i in range(n_cells))
    def put(name, payload, gz):
        if gz:
            with gzip.open(folder / (name + ".gz"), "wb") as fh:
                fh.write(payload if isinstance(payload, bytes) else payload.encode())
        else:
            (folder / name).write_bytes(payload if isinstance(payload, bytes) else payload.encode())
    put("matrix.mtx", mtx.read_bytes(), gz_matrix)
    mtx.unlink()
    put("features.tsv" if v3 else "genes.tsv", feat, gz_features)
    put("barcodes.tsv", bar, gz_barcodes)
    return folder, M.toarray(), names


@pytest.mark.parametrize("case", [
    dict(v3=True),                                                      # all plain
    dict(v3=True, gz_matrix=True, gz_features=True, gz_barcodes=True),  # all gzipped (scanpy's own case)
    dict(v3=True, gz_matrix=True),                                      # mixed
    dict(v3=False),                                                     # v2, plain
    dict(v3=False, gz_features=True),                                   # v2 with genes.tsv.gz
])
def test_10x_folder_variants_load(tmp_path, case):
    folder, dense, names = _write_10x(tmp_path / "tenx", **case)
    a, rep = load_any(folder)
    assert a.shape == (9, 12)
    assert list(a.var_names) == names
    got = a.X.toarray() if sp.issparse(a.X) else np.asarray(a.X)
    np.testing.assert_array_equal(got, dense.T)
    assert rep.fmt == "10x_mtx"


def test_folder_that_is_not_10x_is_still_refused(tmp_path):
    d = tmp_path / "nothing"
    d.mkdir()
    (d / "readme.txt").write_text("hello")
    with pytest.raises(IngestError, match="10x MTX folder"):
        load_any(d)


def _write_citeseq_10x(folder, *, gz):
    """12 genes plus 2 antibody rows, as Cell Ranger writes a CITE-seq run (plain or all gzipped)."""
    folder.mkdir()
    rng = np.random.default_rng(5)
    kinds = ["Gene Expression"] * 12 + ["Antibody Capture"] * 2
    names = [f"G{i}" for i in range(12)] + ["CD3_TotalSeqB", "CD19_TotalSeqB"]
    M = sp.coo_matrix(rng.poisson(2.0, size=(14, 9)).astype(np.int64))
    tmp = folder / "tmp.mtx"
    scipy.io.mmwrite(str(tmp), M)
    payloads = {
        "matrix.mtx": tmp.read_bytes(),
        "features.tsv": "".join(f"ID{i}\t{n}\t{k}\n" for i, (n, k) in enumerate(zip(names, kinds))).encode(),
        "barcodes.tsv": "".join(f"AAACCCAAGAAACAC{i}-1\n" for i in range(9)).encode(),
    }
    tmp.unlink()
    for name, payload in payloads.items():
        if gz:
            with gzip.open(folder / (name + ".gz"), "wb") as fh:
                fh.write(payload)
        else:
            (folder / name).write_bytes(payload)
    return M.toarray()


def test_10x_citeseq_folder_gives_the_same_genes_plain_or_gzipped(tmp_path):
    dense = _write_citeseq_10x(tmp_path / "plain", gz=False)
    _write_citeseq_10x(tmp_path / "gz", gz=True)
    plain, _ = load_any(tmp_path / "plain")
    zipped, _ = load_any(tmp_path / "gz")
    assert list(plain.var_names) == list(zipped.var_names) == [f"G{i}" for i in range(12)]
    got = plain.X.toarray() if sp.issparse(plain.X) else np.asarray(plain.X)
    np.testing.assert_array_equal(got, dense[:12].T)


# --------------------------------------------------------------------------- #
# 8 / 9 / 11 / 12. run_prep edge cases
# --------------------------------------------------------------------------- #

def test_every_cell_filtered_gives_a_prep_error(tmp_path):
    rng = np.random.default_rng(4)
    X = (rng.random(size=(60, 40)) < 0.2).astype(np.float32) * rng.integers(1, 4, size=(60, 40))
    a = ad.AnnData(X=sp.csr_matrix(X.astype(np.float32)),
                   obs=pd.DataFrame(index=[f"c{i}" for i in range(60)]),
                   var=pd.DataFrame(index=[f"G{i}" for i in range(40)]))
    src = tmp_path / "in.h5ad"
    a.write_h5ad(src)          # about 8 genes per cell, far below the default 200
    with pytest.raises(PrepError, match="every cell was removed by the cell filters"):
        _prep(src, tmp_path / "out", force=True, thresholds=Thresholds())


def test_group_key_with_every_label_missing_gives_a_prep_error(tmp_path):
    a = _poisson_adata()
    a.obs["donor"] = ["unknown"] * a.n_obs
    src = tmp_path / "in.h5ad"
    a.write_h5ad(src)
    with pytest.raises(PrepError, match="donor"):
        _prep(src, tmp_path / "out", group_key="donor")


def test_run_qc_on_zero_cells_is_a_clear_error_not_zero_division():
    a = ad.AnnData(X=np.zeros((0, 5), dtype=np.float32), var=pd.DataFrame(index=[f"G{i}" for i in range(5)]))
    with pytest.raises(ValueError, match="no cells"):
        run_qc(a)


def test_label_key_with_every_label_missing_still_completes(tmp_path):
    a = _poisson_adata()
    a.obs["ct"] = ["unknown"] * a.n_obs
    src = tmp_path / "in.h5ad"
    a.write_h5ad(src)
    res = _prep(src, tmp_path / "out", label_key="ct", force=True)
    assert res.processed_path.exists()
    assert any("no usable 'ct' label" in w for w in res.manifest["warnings"])


def test_empty_tf_list_is_refused_before_anything_is_written(tmp_path):
    src = tmp_path / "in.h5ad"
    _poisson_adata().write_h5ad(src)
    out = tmp_path / "out"
    with pytest.raises(TFListError, match="empty TF list"):
        _prep(src, out, tf_list=[])
    assert not out.exists() or not any(out.iterdir())
    with pytest.raises(TFListError, match="empty TF list"):
        _prep(src, out, tf_list=["", "  "])
    assert not out.exists() or not any(out.iterdir())


# --------------------------------------------------------------------------- #
# 13 / 14. stratified subsampling
# --------------------------------------------------------------------------- #

def test_stratified_subsample_keeps_a_cell_of_every_class_when_room():
    labels = np.array(["A"] * 1000 + ["B"] * 1000 + ["C"] * 5 + ["D"])
    idx, info = _stratified_indices(labels, 10, np.random.default_rng(0))
    assert len(idx) == 10
    assert set(labels[idx]) == {"A", "B", "C", "D"}
    assert info["classes_dropped"] == 0 and info["min_per_class_honoured"]


def test_stratified_subsample_unchanged_when_every_class_already_gets_a_cell():
    labels = np.array(["A"] * 600 + ["B"] * 400)
    idx, info = _stratified_indices(labels, 100, np.random.default_rng(0))
    assert (labels[idx] == "A").sum() == 60 and (labels[idx] == "B").sum() == 40
    assert info["policy"] == "largest-remainder proportional allocation"


def test_stratified_subsample_smaller_than_class_count_drops_and_says_so():
    labels = np.array([f"k{i}" for i in range(10)] * 5)
    idx, info = _stratified_indices(labels, 4, np.random.default_rng(0))
    assert len(idx) == 4 and info["classes_dropped"] == 6


def test_subsample_warning_is_true(tmp_path):
    a = _poisson_adata(n_cells=300)
    a.obs["ct"] = ["A"] * 150 + ["B"] * 100 + ["C"] * 49 + ["D"]
    src = tmp_path / "in.h5ad"
    a.write_h5ad(src)
    res = _prep(src, tmp_path / "out1", subsample_cells=10, subsample_mode="stratified",
                   stratify_key="ct", force=True)
    assert res.manifest["warnings"] is not None
    assert not any("cells to keep are fewer than" in w for w in res.manifest["warnings"])
    final = ad.read_h5ad(res.processed_path)
    assert final.n_obs == 10
    # now a subsample that really is smaller than the number of classes
    a.obs["ct"] = [f"k{i % 30}" for i in range(300)]
    src2 = tmp_path / "in2.h5ad"
    a.write_h5ad(src2)
    res2 = _prep(src2, tmp_path / "out2", subsample_cells=10, subsample_mode="stratified",
                    stratify_key="ct", force=True)
    msgs = [w for w in res2.manifest["warnings"] if "cells to keep are fewer than" in w]
    assert msgs and "the 10 cells to keep are fewer than the 30 classes" in msgs[0]


def test_mistyped_stratify_key_is_reported_not_silent(tmp_path):
    a = _poisson_adata()
    a.obs["cell_type"] = ["A", "B"] * (a.n_obs // 2)
    src = tmp_path / "in.h5ad"
    a.write_h5ad(src)
    res = _prep(src, tmp_path / "out", subsample_cells=50, stratify_key="cell_typ", force=True)
    msgs = [w for w in res.manifest["warnings"] if "cell_typ" in w]
    assert msgs and "not a column of obs" in msgs[0] and "cell_type" in msgs[0]   # the real columns are listed
    # an explicit stratified request still refuses it, before anything is written
    with pytest.raises(PrepError, match="is not in obs"):
        _prep(src, tmp_path / "out2", subsample_cells=50, subsample_mode="stratified", stratify_key="cell_typ")
    assert not (tmp_path / "out2" / "manifest.json").exists()


def test_stratify_key_in_obs_still_subsamples(tmp_path):
    a = _poisson_adata()
    a.obs["cell_type"] = ["A", "B"] * (a.n_obs // 2)
    src = tmp_path / "in.h5ad"
    a.write_h5ad(src)
    res = _prep(src, tmp_path / "out", subsample_cells=50, stratify_key="cell_type", force=True)
    assert ad.read_h5ad(res.processed_path).n_obs == 50
