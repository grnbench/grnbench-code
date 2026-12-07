"""pandas 3 / anndata 0.13 compatibility of the preprocessing code (A1, A2).

On pandas 3 ``Series.astype(str)`` keeps NaN as NaN (pandas 2 turns it into the text 'nan'), so every place that grouped
cells by a label that can be missing needed one rule: ``hygiene.label_strings``. These tests run on both stacks (lock:
pandas 2.3 / anndata 0.12; unpinned: pandas 3 / anndata 0.13); the nullable-string write test is red on the lock stack."""
from __future__ import annotations

import warnings

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from grnbench import context, hygiene, strategies
from grnbench.ingest import _clean_gene_names, IngestReport
from grnbench.pipeline import run_prep
from grnbench.qc import Thresholds


def _counts(n_cells: int, n_genes: int = 30, seed: int = 0) -> np.ndarray:
    rng = np.random.default_rng(seed)
    return rng.poisson(2.0, size=(n_cells, n_genes)).astype(np.float32)


# ------------------------------------------------------------------------------------------------------------- A1 #

def test_label_strings_reads_a_missing_label_as_nan_text_whatever_the_dtype():
    for series in (pd.Series(["a", np.nan, "b"]), pd.Series(["a", None, "b"], dtype=object),
                   pd.Series(pd.Categorical(["a", np.nan, "b"])), pd.Series(["a", pd.NA, "b"], dtype="string")):
        assert hygiene.label_strings(series).tolist() == ["a", "nan", "b"]
    assert hygiene.label_strings(pd.Series([1.0, 2.0])).tolist() == ["1.0", "2.0"]


def test_normalize_labels_with_nan_and_a_missing_token_does_not_raise():
    """hygiene.py: `sorted(set(raw[is_missing].astype(str).str.lower()))` raised TypeError on pandas 3."""
    series = pd.Series(["B", np.nan, "Unknown", "NA", "B", None])
    cleaned, report = hygiene.normalize_labels(series)
    assert report["n_missing"] == 4
    assert report["missing_tokens_seen"] == ["na", "nan", "unknown"]
    assert cleaned.notna().sum() == 2


def test_an_all_nan_obs_organism_column_reads_as_a_placeholder():
    """context.py: `column.astype(str).value_counts().index[0]` raised IndexError on an all-NaN column (pandas 3)."""
    for values in ([np.nan] * 6, [None] * 6):
        obs = pd.DataFrame({"organism": pd.Series(values, dtype=object)})
        reading = context._obs_reading(obs, "organism")
        assert reading[0] == "placeholder"


def test_an_all_nan_obs_tissue_column_is_skipped_by_the_context_reader():
    adata = ad.AnnData(X=sp.csr_matrix(_counts(6)), obs=pd.DataFrame({"tissue": pd.Series([None] * 6, dtype=object)},
                                                                       index=[f"c{i}" for i in range(6)]),
                       var=pd.DataFrame(index=[f"G{i}" for i in range(30)]))
    ctx = context.build_context(adata=adata, discover=False)
    assert ctx is not None


def _with_nan_batch(n_per: int = 25, n_nan: int = 10, seed: int = 0):
    batch = ["a"] * n_per + ["b"] * n_per + [np.nan] * n_nan
    n = len(batch)
    obs = pd.DataFrame({"batch": pd.Series(batch, dtype=object).to_numpy(), "ct": ["x", "y"] * (n // 2)},
                       index=[f"c{i}" for i in range(n)])
    X = sp.csr_matrix(_counts(n, seed=seed))
    adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=[f"G{i}" for i in range(X.shape[1])]))
    adata.layers["counts"] = adata.X.copy()
    return adata


def _as_text(adata: ad.AnnData) -> ad.AnnData:
    """The same data with the missing batch label spelt out as 'nan' (what pandas 2 made of it)."""
    copy = adata.copy()
    copy.obs["batch"] = copy.obs["batch"].astype(object).where(copy.obs["batch"].notna(), "nan")
    return copy


def test_metacells_keep_every_cell_when_a_batch_label_is_missing():
    """strategies.metacells: with NaN kept as NaN no row matched the batch 'nan': `codes` stayed uninitialised."""
    adata = _with_nan_batch()
    meta = strategies.metacells(adata, cells_per_metacell=10, batch_key="batch", label_key="ct", n_pcs=5, seed=1)
    assert int(meta.obs["n_cells"].sum()) == adata.n_obs
    assert float(meta.layers["counts"].sum()) == float(adata.layers["counts"].sum())
    assert "nan" in set(meta.obs["batch"])


def test_center_batch_centres_a_missing_batch_label_as_one_batch_called_nan():
    adata = _with_nan_batch()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        got = strategies.cpm_log1p_center_batch(adata, batch_key="batch")
    assert any("no label in 'batch'" in str(w.message) for w in caught)
    want = strategies.cpm_log1p_center_batch(_as_text(adata), batch_key="batch")
    np.testing.assert_allclose(np.asarray(got.X), np.asarray(want.X), atol=1e-6)


def test_pseudobulk_keeps_a_missing_group_label_as_the_group_nan():
    adata = _with_nan_batch()
    got = strategies.pseudobulk(adata, "batch", normalize=False)
    assert sorted(got.obs_names) == ["a", "b", "nan"]
    assert int(got.obs["n_cells"].sum()) == adata.n_obs


def test_gene_symbols_next_to_ensembl_ids_survive_a_missing_symbol():
    """ingest._symbol_is_usable received a float NaN (pandas 3) and raised AttributeError on `.casefold()`."""
    n = 40
    ids = [f"ENSG{i:011d}" for i in range(n)]
    symbols = pd.Series([f"GENE{i}" for i in range(n)], dtype=object)
    symbols[3] = np.nan
    symbols[7] = None
    adata = ad.AnnData(X=sp.csr_matrix(_counts(12, n)), obs=pd.DataFrame(index=[f"c{i}" for i in range(12)]),
                       var=pd.DataFrame({"feature_name": symbols.to_numpy()}, index=ids))
    out = _clean_gene_names(adata, IngestReport(path="x", fmt="h5ad"))
    names = list(out.var_names)
    assert names[0] == "GENE0" and names[3] == ids[3] and names[7] == ids[7]


# ------------------------------------------------------------------------------------------------------------- A2 #

def _write_with_nullable_strings(path, n_cells: int = 40, n_genes: int = 60):
    """A counts.h5ad whose obs/var carry nullable-string columns and indexes, as a pandas 3 stack writes them."""
    obs = pd.DataFrame({"cell_type": pd.array(["a", "b"] * (n_cells // 2), dtype="string")},
                       index=pd.Index([f"c{i}" for i in range(n_cells)], dtype="string"))
    var = pd.DataFrame({"symbol": pd.array([f"G{i}" for i in range(n_genes)], dtype="string")},
                       index=pd.Index([f"G{i}" for i in range(n_genes)], dtype="string"))
    adata = ad.AnnData(X=sp.csr_matrix(_counts(n_cells, n_genes, seed=3)), obs=obs, var=var)
    settings = getattr(ad, "settings", None)
    if settings is not None and hasattr(settings, "allow_write_nullable_strings"):
        with settings.override(allow_write_nullable_strings=True):
            adata.write_h5ad(path)
    else:
        adata.write_h5ad(path)


def test_plain_strings_for_write_makes_nullable_strings_writable(tmp_path):
    obs = pd.DataFrame({"cell_type": pd.array(["a", "b", "a"], dtype="string"),
                        "cat": pd.Categorical(pd.array(["u", "v", "u"], dtype="string"))},
                       index=pd.Index(["c1", "c2", "c3"], dtype="string"))
    var = pd.DataFrame({"symbol": pd.array(["x", "y"], dtype="string")}, index=pd.Index(["g1", "g2"], dtype="string"))
    adata = ad.AnnData(X=sp.csr_matrix(np.ones((3, 2), dtype=np.float32)), obs=obs, var=var)
    hygiene.plain_strings_for_write(adata)
    assert not any(isinstance(d, pd.StringDtype) for d in adata.obs.dtypes)
    assert not isinstance(adata.var["symbol"].dtype, pd.StringDtype)
    assert not isinstance(adata.obs.index.dtype, pd.StringDtype) and not isinstance(adata.var.index.dtype, pd.StringDtype)
    adata.write_h5ad(tmp_path / "plain.h5ad")
    back = ad.read_h5ad(tmp_path / "plain.h5ad")
    assert list(back.obs["cell_type"]) == ["a", "b", "a"] and list(back.obs_names) == ["c1", "c2", "c3"]
    assert list(back.obs["cat"]) == ["u", "v", "u"]


def test_prep_writes_processed_h5ad_from_a_table_with_nullable_strings(tmp_path):
    """The whole run: a counts.h5ad carrying nullable strings must prep and the output must read back."""
    src = tmp_path / "counts.h5ad"
    _write_with_nullable_strings(src)
    res = run_prep(src, tmp_path / "out", strategy="cpm_log1p", force=True,
                   thresholds=Thresholds(min_genes_per_cell=5, min_cells_per_gene=1))
    back = ad.read_h5ad(res.processed_path)
    assert back.n_obs == 40 and back.n_vars == 60
    assert list(back.obs["cell_type"].astype(str)[:2]) == ["a", "b"]


def test_prep_is_unchanged_for_plain_string_tables(tmp_path):
    n = 40
    adata = ad.AnnData(X=sp.csr_matrix(_counts(n, 60, seed=4)),
                       obs=pd.DataFrame({"cell_type": ["a", "b"] * (n // 2)}, index=[f"c{i}" for i in range(n)]),
                       var=pd.DataFrame(index=[f"G{i}" for i in range(60)]))
    adata.write_h5ad(tmp_path / "plain_in.h5ad")
    res = run_prep(tmp_path / "plain_in.h5ad", tmp_path / "out", strategy="cpm_log1p", force=True,
                   thresholds=Thresholds(min_genes_per_cell=5, min_cells_per_gene=1))
    assert ad.read_h5ad(res.processed_path).n_obs == n
