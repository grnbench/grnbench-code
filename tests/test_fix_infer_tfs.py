"""Bug-fix tests for src/grnbench/infer/ and src/grnbench/tfs.py (public-release prep)."""
from __future__ import annotations

import warnings

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from grnbench.infer import classical
from grnbench.infer.base import MethodError, run_method
from grnbench.tfs import TFListError, load_tf_list, resolve_tf_names


def _sim(n=300, seed=0) -> pd.DataFrame:
    """R1, R2 drive T1; R3 weakly drives T2; the rest is noise. Log-scale-like, positive."""
    rng = np.random.default_rng(seed)
    r1, r2, r3, r4 = (rng.normal(size=n) for _ in range(4))
    t1 = 1.0 * r1 + 0.5 * r2 + 0.3 * rng.normal(size=n)
    t2 = 0.4 * r3 + 0.9 * rng.normal(size=n)
    expr = pd.DataFrame({"R1": r1, "R2": r2, "R3": r3, "R4": r4, "T1": t1, "T2": t2})
    return expr + 10.0


def _edge_map(df: pd.DataFrame) -> dict:
    return {(s, t): w for s, t, w in zip(df["source"], df["target"], df["weight"])}


def _scaled(expr: pd.DataFrame, col: str, f: float) -> pd.DataFrame:
    out = expr.copy()
    out[col] = out[col] * f
    return out


# --- 1. lasso is invariant to gene units ------------------------------------- #

@pytest.mark.parametrize("alpha", [None, 0.05])
@pytest.mark.parametrize("col", ["R1", "T1"])
@pytest.mark.parametrize("factor", [10.0, 0.1])
def test_lasso_weights_do_not_depend_on_gene_units(alpha, col, factor):
    expr = _sim()
    tfs = ["R1", "R2", "R3", "R4", "T1"]
    base = _edge_map(classical.lasso(expr, tfs, alpha=alpha))
    resc = _edge_map(classical.lasso(_scaled(expr, col, factor), tfs, alpha=alpha))
    assert base.keys() == resc.keys()
    keys = sorted(base)
    np.testing.assert_allclose([resc[k] for k in keys], [base[k] for k in keys], atol=1e-4)


def test_lasso_ranking_is_unchanged_by_rescaling_a_gene():
    expr = _sim()
    tfs = ["R1", "R2", "R3", "R4"]
    base = classical.lasso(expr, tfs)
    resc = classical.lasso(_scaled(expr, "R1", 0.1), tfs)
    order = lambda d: list(d.sort_values(["weight", "source", "target"], ascending=[False, True, True])
                           .head(5)[["source", "target"]].itertuples(index=False, name=None))
    assert order(base) == order(resc)
    # the strongest single edge into T1 is R1 (coefficient 1.0), whatever the unit of R1
    t1 = resc[resc.target == "T1"].set_index("source")["weight"]
    assert t1.idxmax() == "R1"


def test_community_ranking_is_unchanged_by_rescaling_a_gene():
    expr = _sim()
    members = ("spearman_signed", "ppcor", "lasso")

    def run(e):
        ada = ad.AnnData(X=e.to_numpy(dtype=float),
                         var=pd.DataFrame(index=list(e.columns)),
                         obs=pd.DataFrame(index=[f"c{i}" for i in range(len(e))]))
        edges, _ = run_method("community", ada, tf_list=["R1", "R2", "R3", "R4"],
                              assume_normalized=True, members=",".join(members))
        return _edge_map(edges)

    base, resc = run(expr), run(_scaled(expr, "T1", 20.0))
    keys = sorted(base)
    np.testing.assert_allclose([resc[k] for k in keys], [base[k] for k in keys], atol=1e-6)


# --- 2. ppcor is invariant to gene units ------------------------------------- #

def test_ppcor_weights_do_not_depend_on_gene_units():
    pytest.importorskip("sklearn")
    expr = _sim()
    tfs = ["R1", "R2", "R3", "R4"]
    base = classical.ppcor(expr, tfs)
    resc = classical.ppcor(_scaled(expr, "R2", 20.0), tfs)
    pd.testing.assert_frame_equal(base[["source", "target"]], resc[["source", "target"]])
    np.testing.assert_allclose(resc["weight"], base["weight"], atol=1e-6)
    np.testing.assert_array_equal(resc["direction"], base["direction"])


# --- 3 / 4. load_tf_list ------------------------------------------------------ #

@pytest.mark.parametrize("sfx,sep", [(".csv", ","), (".tsv", "\t")])
def test_headerless_single_column_list_keeps_the_first_tf(tmp_path, sfx, sep):
    p = tmp_path / f"tfs{sfx}"
    p.write_text("TP53\nMYC\nSTAT3\n", encoding="utf-8")
    assert load_tf_list(p) == ["TP53", "MYC", "STAT3"]


@pytest.mark.parametrize("header", ["TF", "tf", "tfs", "Gene", "symbol", "Regulators", "gene_symbol"])
def test_single_column_list_with_a_header_still_drops_the_header(tmp_path, header):
    p = tmp_path / "tfs.csv"
    p.write_text(f"{header}\nTP53\nMYC\n", encoding="utf-8")
    assert load_tf_list(p) == ["TP53", "MYC"]


def test_multi_column_list_still_uses_the_named_column(tmp_path):
    p = tmp_path / "tfs.csv"
    p.write_text("family,TF\nA,TP53\nB,MYC\n", encoding="utf-8")
    assert load_tf_list(p) == ["TP53", "MYC"]


def test_blank_cell_in_a_csv_tf_list_is_not_the_tf_NAN(tmp_path):
    p = tmp_path / "tfs.csv"
    p.write_text("TF,family\nTP53,a\n,b\nMYC,c\n", encoding="utf-8")
    assert load_tf_list(p) == ["TP53", "MYC"]
    q = tmp_path / "tfs.tsv"
    q.write_text("TF\tfamily\nTP53\ta\n\tb\nMYC\tc\n", encoding="utf-8")
    assert load_tf_list(q) == ["TP53", "MYC"]


# --- 5. run_method accepts any iterable tf_list ------------------------------- #

def _adata(genes=("G1", "G2", "G3"), n=40, seed=1):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(n, len(genes))) + 5.0
    return ad.AnnData(X=X, var=pd.DataFrame(index=list(genes)),
                      obs=pd.DataFrame(index=[f"c{i}" for i in range(n)]))


@pytest.mark.parametrize("make", [
    lambda: np.array(["G1", "G2"]),
    lambda: pd.Index(["G1", "G2"]),
    lambda: pd.Series(["G1", "G2"]),
    lambda: {"G1", "G2"},
    lambda: ("G1", "G2"),
    lambda: ["G1", "G2"],
])
def test_run_method_accepts_any_iterable_tf_list(make):
    edges, prov = run_method("pearson_signed", _adata(), tf_list=make(), assume_normalized=True)
    assert set(edges["source"]) == {"G1", "G2"}
    assert prov["regulators"] == "tf_list"


def test_run_method_rejects_a_bare_string_tf_list():
    with pytest.raises(MethodError, match="tf_list"):
        run_method("pearson_signed", _adata(), tf_list="G1", assume_normalized=True)


# --- 6. lasso_path gets an explicit grid equal to sklearn's own --------------- #

def test_lasso_alpha_grid_equals_what_sklearn_builds_for_20_alphas():
    pytest.importorskip("sklearn")
    from sklearn.linear_model import lasso_path

    rng = np.random.default_rng(3)
    X = rng.normal(size=(120, 7))
    y = X[:, 0] - 0.5 * X[:, 3] + 0.2 * rng.normal(size=120)
    Xc, yc = X - X.mean(0), y - y.mean()
    grid = classical._lasso_alpha_grid(Xc, yc, 20)
    sk_alphas, _, _ = lasso_path(Xc, yc, alphas=20)
    np.testing.assert_allclose(grid, sk_alphas, rtol=1e-12)
    assert len(grid) == 20 and grid[0] > grid[-1]


# --- 7. duplicate gene names -------------------------------------------------- #

def test_exact_duplicate_gene_names_get_a_clear_error():
    with pytest.raises(TFListError, match=r"duplicate gene names.*var_names_make_unique"):
        resolve_tf_names(["G1", "G2", "G2", "G3"], ["G1"])
    with pytest.raises(TFListError, match="duplicate gene names"):
        resolve_tf_names(["G1", "G2", "G2"], None)


def test_case_collisions_keep_their_own_message():
    with pytest.raises(TFListError, match="case-insensitive"):
        resolve_tf_names(["G1", "g1", "G2"], None)


def test_duplicate_gene_names_from_run_method_are_a_method_error_too():
    ada = _adata(genes=("G1", "G2", "G2"))
    with pytest.raises(MethodError, match="duplicate gene names"):
        run_method("pearson_signed", ada, assume_normalized=True)
    with pytest.raises(TFListError, match="duplicate gene names"):
        run_method("pearson_signed", ada, assume_normalized=True)


# --- 8. single-gene matrix ---------------------------------------------------- #

def test_correlation_methods_survive_a_single_gene_matrix():
    from grnbench.infer.correlation import spearman_signed_abs

    expr = pd.DataFrame({"G1": np.arange(10.0)})
    for fn in (spearman_signed_abs, classical.pearson_signed):
        out = fn(expr, None)
        assert list(out.columns)[:3] == ["source", "target", "weight"]
    ada = _adata(genes=("G1",))
    for name in ("spearman_signed", "pearson_signed"):
        edges, _ = run_method(name, ada, assume_normalized=True)
        assert len(edges) == 0     # the only pair is a self-loop


# --- 9. cisTarget species guess ----------------------------------------------- #

def test_cistarget_guess_species_reads_mouse_ensembl_ids():
    from grnbench.infer.cistarget import guess_species

    assert guess_species([f"ENSMUSG{i:011d}" for i in range(20)]) == "mouse"
    assert guess_species([f"ENSG{i:011d}" for i in range(20)]) == "human"
    assert guess_species(["Trp53", "Myc", "Stat3"]) == "mouse"
    assert guess_species(["TP53", "MYC", "STAT3"]) == "human"


# --- 10. regdiffusion regulator resolution (no torch needed) ------------------ #

def test_regdiffusion_regulator_step_names_constant_tfs():
    from grnbench.infer.regdiffusion_adapter import _non_constant_regulators

    expr = pd.DataFrame({"A": [1.0, 2.0, 3.0], "B": [5.0, 5.0, 5.0], "C": [3.0, 1.0, 2.0]})
    with pytest.warns(UserWarning, match=r"constant.*B"):
        kept, regs = _non_constant_regulators(expr, ["A", "B"])
    assert list(kept.columns) == ["A", "C"] and regs == ["A"]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        kept, regs = _non_constant_regulators(expr, None)
    assert list(kept.columns) == ["A", "C"] and regs == ["A", "C"]
    with pytest.raises(TFListError, match="constant"):
        _non_constant_regulators(expr, ["B"])
