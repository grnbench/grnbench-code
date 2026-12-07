"""Boundary tests for grnbench.strategies: pseudobulk group sizes, ComBat batch size, metacell count, centering.

Each test sits exactly on a bound so a one-token change turns it red. The mutant is named in the docstring."""
from __future__ import annotations

import warnings

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from grnbench.strategies import StrategyError, apply_strategy


def _counts(sizes: dict[str, int], key: str = "grp", n_genes: int = 40, seed: int = 0) -> ad.AnnData:
    """A tiny raw-count dataset whose obs[key] has the given group sizes (in the given order)."""
    rng = np.random.default_rng(seed)
    labels = np.repeat(list(sizes), list(sizes.values()))
    X = rng.poisson(3.0, size=(len(labels), n_genes)).astype(np.float32) + 1.0
    a = ad.AnnData(X=X, var=pd.DataFrame(index=[f"G{i}" for i in range(n_genes)]))
    a.obs[key] = labels
    a.layers["counts"] = X.copy()
    return a


def _recorded(func, *args, **kwargs):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = func(*args, **kwargs)
    return result, [str(w.message) for w in caught]


# ----------------------------------------------------------------------------------------------------- pseudobulk #

def test_pseudobulk_keeps_a_group_of_exactly_min_group_cells():
    """T02: `n_cells >= min_group_cells` keeps the group of exactly N cells; only the smaller group is dropped."""
    a = _counts({"big": 12, "edge": 5, "small": 4})
    out, messages = _recorded(lambda: apply_strategy("pseudobulk", a, group_key="grp", min_group_cells=5)[0])
    assert sorted(out.obs_names) == ["big", "edge"]
    assert dict(zip(out.obs["grp"], out.obs["n_cells"])) == {"big": 12, "edge": 5}
    dropping = [m for m in messages if "dropping" in m]
    assert len(dropping) == 1 and "dropping 1 pseudobulk group(s) below 5 cells: ['small']" in dropping[0]


def test_pseudobulk_without_min_group_cells_keeps_everything_and_warns_below_10_cells():
    """T03: `n_cells < 10` is the warning bound: a group of exactly 10 cells is not tiny, one of 9 is."""
    a = _counts({"ten": 10, "nine": 9, "many": 25})
    out, messages = _recorded(lambda: apply_strategy("pseudobulk", a, group_key="grp")[0])
    assert out.n_obs == 3
    tiny = [m for m in messages if "< 10 cells" in m]
    assert len(tiny) == 1
    assert tiny[0].startswith("1 pseudobulk group(s) have < 10 cells")
    assert "['nine']" in tiny[0] and "ten" not in tiny[0]


def test_pseudobulk_with_all_groups_at_least_10_cells_does_not_warn():
    a = _counts({"ten": 10, "eleven": 11})
    _, messages = _recorded(lambda: apply_strategy("pseudobulk", a, group_key="grp"))
    assert not [m for m in messages if "pseudobulk group" in m]


# --------------------------------------------------------------------------------------------------------- ComBat #

def test_combat_keeps_a_batch_of_exactly_two_cells():
    """T05: ComBat needs batches of >= 2 cells (`sizes < 2` is the drop rule): a batch of 2 is kept, no cell dropped."""
    a = _counts({"x": 40, "y": 40, "z": 2}, key="b")
    out, messages = _recorded(lambda: apply_strategy("cpm_log1p_combat", a, batch_key="b")[0])
    assert out.n_obs == 82 and set(out.obs["b"]) == {"x", "y", "z"}
    assert not [m for m in messages if "ComBat: dropped" in m]
    assert np.isfinite(np.asarray(out.X)).all()


def test_combat_drops_a_batch_of_one_cell_but_not_a_batch_of_two():
    a = _counts({"x": 40, "y": 40, "z": 2, "w": 1}, key="b")
    out, messages = _recorded(lambda: apply_strategy("cpm_log1p_combat", a, batch_key="b")[0])
    assert out.n_obs == 82 and set(out.obs["b"]) == {"x", "y", "z"}
    dropped = [m for m in messages if "ComBat: dropped" in m]
    assert len(dropped) == 1 and "dropped 1 cell(s) from 1 batch(es)" in dropped[0] and "['w']" in dropped[0]


# --------------------------------------------------------------------------------------------------- centering #

def test_centering_refuses_a_single_batch_with_many_cells():
    """T07: one batch label on every cell is refused (`len(set(batches)) < 2`); without the check it ran silently."""
    a = _counts({"only": 30}, key="b")
    with pytest.raises(StrategyError, match=r"centering needs >= 2 batches; 'b' has 1"):
        apply_strategy("cpm_log1p_center_batch", a, batch_key="b")


def test_centering_two_batches_equalizes_their_gene_means():
    a = _counts({"x": 30, "y": 30}, key="b")
    out, _ = apply_strategy("cpm_log1p_center_batch", a, batch_key="b")
    X = np.asarray(out.X)
    mx, my = X[(a.obs["b"] == "x").to_numpy()].mean(axis=0), X[(a.obs["b"] == "y").to_numpy()].mean(axis=0)
    assert np.allclose(mx, my, atol=1e-4)


# -------------------------------------------------------------------------------------------------- metacells #

def test_metacells_count_is_the_rounded_group_size_over_cells_per_metacell():
    """T06: k = max(1, int(round(n / cells_per_metacell))): 110 / 40 = 2.75 gives 3 metacells (truncating gives 2)."""
    a = _counts({"all": 110}, n_genes=60)
    meta, _ = _recorded(lambda: apply_strategy("metacells", a, cells_per_metacell=40)[0])
    assert meta.n_obs == 3
    assert int(meta.obs["n_cells"].sum()) == 110


def test_metacells_per_batch_count_follows_the_same_rounding():
    """T06 per batch: 70 / 40 = 1.75 gives 2 metacells; 30 / 40 = 0.75 gives 1 (never fewer than one per batch)."""
    a = _counts({"p": 70, "q": 30}, key="b", n_genes=60)
    meta, _ = _recorded(lambda: apply_strategy("metacells", a, cells_per_metacell=40, batch_key="b")[0])
    per_batch = meta.obs.groupby("batch").size().to_dict()
    assert per_batch == {"p": 2, "q": 1}
    assert int(meta.obs["n_cells"].sum()) == 100
