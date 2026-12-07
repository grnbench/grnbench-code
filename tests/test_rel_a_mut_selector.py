"""Boundary tests for the selector's size rules (hvg, subsample) with profiles exactly on each threshold.

The existing tests only compare `select` with `select_hvg` (the same rule on both sides) and the planner's count with
the selector's choice, so a moved threshold passes them; these tests pin the absolute choice and scores at the bounds.
The mutant each test was written for is named in its docstring."""
from __future__ import annotations

import pytest

from grnbench.profile import Profile
from grnbench.selector import select, select_hvg


def _profile(**kw) -> Profile:
    base = dict(n_cells=3000, n_genes=15000, sparsity=0.9, median_genes_per_cell=1500,
                median_counts_per_cell=4000, library_cv=0.5, median_pct_mito=3.0, n_mito_genes=13,
                frac_ones_among_nonzero=0.5, max_count=500, data_technology_hint="umi",
                raw_droplets_suspected=False, organism="human", technology="umi",
                platform="10x Chromium", time_course=False, id_verdict="symbols")
    base.update(kw)
    return Profile(**base)


def _scores(result) -> dict[str, float]:
    return {o.option: o.score for o in result.options}


def test_fewer_than_1500_genes_keep_every_gene_but_1500_do_not():
    """R03: `p.n_genes < 1500`."""
    below = select_hvg(10_000, 1499)
    assert below.chosen == "all_genes" and _scores(below)["all_genes"] == 3.0
    at = select_hvg(10_000, 1500)
    assert at.chosen == "tf_plus_1000" and _scores(at)["all_genes"] == 0.0
    assert select(_profile(n_cells=10_000, n_genes=1500)).results["hvg"].chosen == "tf_plus_1000"
    assert select(_profile(n_cells=10_000, n_genes=1499)).results["hvg"].chosen == "all_genes"


def test_fewer_than_500_cells_take_the_smaller_target_space_but_500_do_not():
    """R04: `p.n_cells < 500`."""
    below = select_hvg(499, 5000)
    assert below.chosen == "tf_plus_500" and _scores(below)["tf_plus_500"] == 2.0
    at = select_hvg(500, 5000)
    assert at.chosen == "tf_plus_1000" and _scores(at)["tf_plus_500"] == 0.0
    assert select(_profile(n_cells=500, n_genes=5000)).results["hvg"].chosen == "tf_plus_1000"
    assert select(_profile(n_cells=499, n_genes=5000)).results["hvg"].chosen == "tf_plus_500"


def test_2000_cells_are_enough_for_the_broader_target_space():
    """R05: `p.n_cells >= 2000` adds 1.5 to tf_plus_2000; 1999 cells do not."""
    at = select_hvg(2000, 5000)
    assert _scores(at)["tf_plus_2000"] == 1.5
    assert any(r["text"] == "enough cells for a broader target space"
               for o in at.options if o.option == "tf_plus_2000" for r in o.reasons)
    below = select_hvg(1999, 5000)
    assert _scores(below)["tf_plus_2000"] == 0.0
    assert not any(o.reasons for o in below.options if o.option == "tf_plus_2000")
    assert at.chosen == below.chosen == "tf_plus_1000"                  # the choice itself does not move


def test_exactly_20000_cells_are_not_subsampled():
    """R07: `p.n_cells > 20_000`: 20,000 cells need no subsampling, 20,001 do (by cell type when there is a key)."""
    at = select(_profile(n_cells=20_000)).results["subsample"]
    default_bonus = 0.5                                                 # "none" is the knowledge-base default
    assert at.chosen == "none" and _scores(at)["none"] == 3.0 + default_bonus
    assert _scores(at)["random"] == 0.0 and _scores(at)["stratified"] == 0.0
    over = select(_profile(n_cells=20_001)).results["subsample"]
    assert _scores(over)["none"] == default_bonus and _scores(over)["random"] == 2.0
    assert _scores(over)["stratified"] == 0.0 and over.chosen == "random"
    typed = select(_profile(n_cells=20_001, cell_type_key="cell_type", n_cell_types=5)).results["subsample"]
    assert _scores(typed)["stratified"] == 3.0 and _scores(typed)["random"] == 0.0
    assert _scores(typed)["none"] == default_bonus and typed.chosen == "stratified"
