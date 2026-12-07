"""Mutation-killing tests for eval/comparison.py, significance.py, power.py, stability.py, calibration.py
(lane C, release 0.8.0)."""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from grnbench.calibration import binomial_bounds
from grnbench.eval.comparison import compare_units, directed_bonferroni_interval, scores_from_long
from grnbench.eval.metrics import GoldIndex, evaluate_ranking
from grnbench.eval.power import min_detectable_dz, n_for_power, paired_t_power
from grnbench.eval.significance import _MethodState, gold_thinning_sensitivity
from grnbench.eval.stability import subsample_stability
from grnbench.eval.universe import align_rankings


# ----------------------------------------------------------------------------------------- comparison.py
def _two_methods(diffs):
    base = np.array([0.31, 1.7, -0.4, 0.9, 2.2, 1.05][: len(diffs)])
    return pd.DataFrame({"a": base + np.asarray(diffs), "b": base})


def test_alpha_equal_to_the_adjusted_p_declares_no_winner():
    """C08: a winner needs adjusted p < alpha, strictly."""
    frame = _two_methods([0.9, 0.2, 0.5, 1.3, 0.4, 0.6])
    first = compare_units(frame, alpha=0.05)["pairs"][0]
    pa = first["p_a_gt_b_adjusted"]
    assert 0 < pa < 0.05
    assert compare_units(frame, alpha=pa)["pairs"][0]["winner"] is None
    assert compare_units(frame, alpha=np.nextafter(pa, 1.0))["pairs"][0]["winner"] == "a"
    assert first["winner"] == "a"


def test_a_gap_that_is_exactly_constant_has_no_interval_in_both_functions():
    """C13: a constant difference gives [None, None]; rounding noise in the standard error must not make an interval."""
    d = np.full(3, 0.1)
    assert d.std(ddof=1) > 0                               # the noise that the ptp test exists for
    assert directed_bonferroni_interval(d, 2) == [None, None]
    frame = pd.DataFrame({"a": [1.5, 2.5, 3.5], "b": [1.0, 2.0, 3.0]})      # exactly 0.5 apart
    pair = compare_units(frame)["pairs"][0]
    assert pair["status"] == "zero_variance_unresolved" and pair["winner"] is None
    assert pair["simultaneous_ci"] == [None, None]


def test_an_alpha_too_small_for_a_finite_interval_is_refused():
    """C14: alpha = 1e-20 makes the t quantile infinite; the interval [-inf, inf] must not be reported."""
    frame = pd.DataFrame({"a": [1.0, 2.0, 4.0], "b": [0.5, 2.5, 3.0], "c": [0.0, 1.0, 1.0]})
    with pytest.raises(ValueError, match="alpha is too small"):
        compare_units(frame, alpha=1e-20)


@pytest.mark.parametrize("alpha", [0.0, 1.0, -0.1, float("nan"), float("inf")])
def test_compare_units_refuses_a_bad_alpha(alpha):
    with pytest.raises(ValueError, match="alpha must be between zero and one"):
        compare_units(_two_methods([1, 2, 3]), alpha=alpha)


@pytest.mark.parametrize("margin", [-0.1, float("nan"), float("inf")])
def test_compare_units_refuses_a_bad_margin(margin):
    with pytest.raises(ValueError, match="margin must be finite and nonnegative"):
        compare_units(_two_methods([1, 2, 3]), margin=margin)


def test_compare_units_refuses_method_names_that_collide_or_are_blank():
    base = np.array([[1.0, 2.0], [2.0, 1.5], [3.0, 2.5]])
    with pytest.raises(ValueError, match="method names must be nonempty and distinct"):
        compare_units(pd.DataFrame(base, columns=[1, "1"]))
    with pytest.raises(ValueError, match="method names must be nonempty and distinct"):
        compare_units(pd.DataFrame(base, columns=["a", "  "]))


@pytest.mark.filterwarnings("ignore::RuntimeWarning")
def test_compare_units_refuses_overflowing_differences_and_moments():
    huge = pd.DataFrame({"a": [1e308, 1e308, 1e308], "b": [-1e308, -1e308, -1e308]})
    with pytest.raises(ValueError, match="differences overflow"):
        compare_units(huge)
    large = pd.DataFrame({"a": [1.7e308, 1.7e308, 1.7e308], "b": [0.0, 0.0, 0.0]})
    with pytest.raises(ValueError, match="moments overflow"):
        compare_units(large)


def test_scores_from_long_refuses_missing_columns_and_missing_identifiers():
    with pytest.raises(ValueError, match="unit, method, score columns"):
        scores_from_long(pd.DataFrame({"unit": ["u"], "method": ["m"]}))
    with pytest.raises(ValueError, match="cannot be missing"):
        scores_from_long(pd.DataFrame({"unit": ["u1", None], "method": ["m", "m"], "score": [1.0, 2.0]}))
    with pytest.raises(ValueError, match="cannot be missing"):
        scores_from_long(pd.DataFrame({"unit": ["u1", "u2"], "method": ["m", np.nan], "score": [1.0, 2.0]}))
    ok = scores_from_long(pd.DataFrame({"unit": ["u1", "u1", "u2", "u2"], "method": ["a", "b", "a", "b"],
                                        "score": [1.0, 2.0, 3.0, 4.0]}))
    assert ok.shape == (2, 2)


# ----------------------------------------------------------------------------------------- significance.py
def _edge_sets(seed=0, n_sources=5, n_targets=6):
    rng = np.random.default_rng(seed)
    rows = [(f"S{i}", f"T{j}") for i in range(n_sources) for j in range(n_targets)]
    frame = pd.DataFrame(rows, columns=["source", "target"])
    sets = {}
    for name in ("alpha", "beta"):
        sets[name] = frame.assign(weight=rng.integers(0, 4, size=len(frame)).astype(float))   # ties on purpose
    return sets


def _gold(n_gold, seed=1):
    rng = np.random.default_rng(seed)
    chosen = rng.choice(30, size=n_gold, replace=False)
    return {(f"S{i // 6}", f"T{i % 6}") for i in chosen}


def _oracle(edge_sets, gold, metric, n_draws, frac, top_k, seed):
    """Independent re-implementation: thin the gold, score every method with the public evaluate_ranking."""
    gi = GoldIndex.coerce(gold)
    aligned = align_rankings(edge_sets, None, case_sensitive=gi.case_sensitive)
    first = next(iter(aligned.values()))
    gold_pairs = sorted(gi.lookup & set(zip(first.source, first.target)))
    n_gold = len(gold_pairs)
    k = n_gold if top_k is None else min(int(top_k), len(first))
    m = max(1, int(round(frac * n_gold)))
    rng = np.random.default_rng(seed)

    def score(thin):
        return {n: evaluate_ranking(e, GoldIndex(thin), top_k=k, with_curve=False)[metric]
                for n, e in aligned.items()}

    draws = []
    for _ in range(n_draws):
        keep = rng.choice(n_gold, size=m, replace=False)
        draws.append(score({gold_pairs[i] for i in keep}))
    return draws, score(set(gold_pairs)), m, n_gold


@pytest.mark.parametrize("metric", ["epr", "auprc", "auprc_ratio", "precision_at_k", "auroc"])
def test_gold_thinning_matches_an_independent_reimplementation_for_every_metric(metric):
    """S03, S04 and the auprc/auroc branches: quantiles, means, fractions and observed values agree."""
    sets, gold = _edge_sets(), _gold(8)
    res = gold_thinning_sensitivity(sets, gold, metric=metric, n_draws=60, frac=0.5, top_k=7, seed=11)
    draws, observed, m, n_gold = _oracle(sets, gold, metric, 60, 0.5, 7, 11)
    assert res["n_gold_retained"] == m == 4 and res["n_gold_reachable"] == n_gold == 8
    diff = np.array([d["alpha"] - d["beta"] for d in draws])
    diff = diff[np.isfinite(diff)]
    pair = res["pairs"]["alpha|beta"]
    assert pair["n_valid_draws"] == diff.size
    assert pair["fraction_a_gt_b"] == pytest.approx(float(np.mean(diff > 0)), abs=1e-12)
    assert pair["diff_mean"] == pytest.approx(float(diff.mean()), abs=1e-12)
    assert pair["diff_quantiles"] == pytest.approx(np.quantile(diff, [0.025, 0.975]).tolist(), abs=1e-12)
    assert pair["observed_difference"] == pytest.approx(observed["alpha"] - observed["beta"], abs=1e-12)
    assert res["observed"] == pytest.approx(observed)


def test_gold_thinning_rounds_the_retained_count_to_nearest():
    """S01: 7 reachable pairs, frac 0.5 -> 3.5 -> 4 retained (int() would keep 3)."""
    res = gold_thinning_sensitivity(_edge_sets(), _gold(7), metric="auprc", n_draws=5, frac=0.5, top_k=5, seed=1)
    assert res["n_gold_reachable"] == 7 and res["n_gold_retained"] == 4
    assert "4/7" in res["resample"]


def test_method_state_without_a_kept_positive_has_no_score():
    """The score of a draw that kept no positive is undefined, for every metric."""
    edges = _edge_sets()["alpha"]
    state = _MethodState(edges, {("S0", "T0"): 0, ("S1", "T1"): 1})
    for metric in ("epr", "auprc", "auprc_ratio", "precision_at_k", "auroc"):
        assert np.isnan(state.score(np.zeros(2, dtype=np.int8), 2, metric))


# ----------------------------------------------------------------------------------------- power.py
def test_n_for_power_returns_n_when_the_power_is_exactly_reached():
    """P03: reaching the target power exactly is enough."""
    p8 = paired_t_power(0.8, 8, 0.05)
    assert n_for_power(0.8, 0.05, p8) == 8
    assert n_for_power(0.8, 0.05, float(np.nextafter(p8, 1.0))) == 9


def test_min_detectable_dz_refuses_fewer_than_three_units():
    """compare_units needs three units; the effect two units could detect is not one anyone can use."""
    for n in (2, 1, 0, -4):
        with pytest.raises(ValueError, match="at least 3|>= 3"):
            min_detectable_dz(n, 0.05, 0.8)
    assert min_detectable_dz(3, 0.05, 0.8) > 0


def test_binomial_bounds_refuses_booleans():
    with pytest.raises(ValueError, match="integers"):
        binomial_bounds(True, 10)
    with pytest.raises(ValueError, match="integers"):
        binomial_bounds(3, True)
    assert binomial_bounds(np.int64(3), 10)["events"] == 3


# ----------------------------------------------------------------------------------------- stability.py
def _adata(n_cells=6):
    return ad.AnnData(X=np.ones((n_cells, 3), dtype=np.float32))


@pytest.mark.parametrize("frac", [0.0, -0.5, 1.5, float("nan"), float("inf")])
def test_stability_refuses_a_bad_fraction(frac):
    with pytest.raises(ValueError, match="frac must be in"):
        subsample_stability(_adata(), "grnboost", frac=frac)


@pytest.mark.parametrize("n_subsamples", [1, 0, 2.5, -3])
def test_stability_refuses_fewer_than_two_or_fractional_subsamples(n_subsamples):
    with pytest.raises(ValueError, match="n_subsamples must be an integer >= 2"):
        subsample_stability(_adata(), "grnboost", n_subsamples=n_subsamples)


@pytest.mark.parametrize("top_k", [0, -5, 2.5])
def test_stability_refuses_a_bad_top_k(top_k):
    with pytest.raises(ValueError, match="top_k must be a positive integer"):
        subsample_stability(_adata(), "grnboost", top_k=top_k)


def test_stability_refuses_a_single_cell():
    with pytest.raises(ValueError, match="at least two cells"):
        subsample_stability(_adata(1), "grnboost")
