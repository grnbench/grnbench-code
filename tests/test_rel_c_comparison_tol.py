"""A constant gap seen through rounding noise is zero variance, not a certain winner (lane C, item C5)."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from grnbench.eval.comparison import compare_units, directed_bonferroni_interval

_BASE = np.array([0.3, 1.7, -0.4])


def test_the_noisy_constant_gap_is_the_case_the_bug_report_describes():
    """Precondition: the gap is not exactly constant (it varies by rounding) yet carries no spread worth the name."""
    gap = (_BASE + 0.1) - _BASE
    assert 0 < np.ptp(gap) < 1e-15


def test_a_constant_gap_with_rounding_noise_reads_like_an_exactly_constant_one():
    noisy = compare_units(pd.DataFrame({"a": _BASE + 0.1, "b": _BASE}))["pairs"][0]
    exact = compare_units(pd.DataFrame({"a": [1.5, 2.5, 3.5], "b": [1.0, 2.0, 3.0]}))["pairs"][0]
    for pair in (noisy, exact):
        assert pair["status"] == "zero_variance_unresolved"
        assert pair["winner"] is None
        assert pair["simultaneous_ci"] == [None, None]
        assert pair["p_a_gt_b"] == 1.0 and pair["p_b_gt_a"] == 1.0


def test_the_noisy_constant_gap_has_no_interval_in_directed_bonferroni_either():
    gap = (_BASE + 0.1) - _BASE
    assert directed_bonferroni_interval(gap, 2) == [None, None]
    assert directed_bonferroni_interval(np.full(3, 0.1), 2) == [None, None]


def test_a_large_constant_gap_is_judged_on_its_relative_size():
    base = np.array([1.0e6 + 0.3, 2.0e6 + 1.7, -0.4e6])
    pair = compare_units(pd.DataFrame({"a": base + 5.0e5, "b": base}))["pairs"][0]
    assert pair["status"] == "zero_variance_unresolved"


def test_scores_on_a_tiny_scale_keep_their_spread():
    """The tolerance is relative: a gap of 5e-13 with noise of 1e-14 is estimated, not called constant."""
    rng = np.random.default_rng(5)
    base = rng.normal(size=10) * 1e-13
    pair = compare_units(pd.DataFrame({"a": base + 5e-13 + rng.normal(size=10) * 1e-14, "b": base}))["pairs"][0]
    assert pair["status"] == "estimated" and pair["winner"] == "a"


@pytest.mark.parametrize("spread", [1e-9, 1e-6, 1e-3])
def test_a_gap_with_real_spread_is_still_estimated(spread):
    gap = np.array([0.1, 0.1 + spread, 0.1 + 2 * spread, 0.1 + 0.5 * spread])
    base = np.array([0.3, 1.7, -0.4, 0.9])
    pair = compare_units(pd.DataFrame({"a": base + gap, "b": base}))["pairs"][0]
    assert pair["status"] == "estimated"
    assert pair["simultaneous_ci"][0] is not None
    assert directed_bonferroni_interval(gap, 2)[0] is not None


def test_two_identical_columns_are_unresolved_as_before():
    pair = compare_units(pd.DataFrame({"a": _BASE, "b": _BASE}))["pairs"][0]
    assert pair["status"] == "zero_variance_unresolved" and pair["difference"] == 0.0


def test_ordinary_scores_keep_the_textbook_paired_t_p_values():
    """Unchanged for any realistic spread: the raw one-sided p-values are scipy's paired t."""
    from scipy.stats import ttest_rel

    rng = np.random.default_rng(3)
    frame = pd.DataFrame(rng.normal(size=(8, 3)) + [0.0, 0.4, 1.0], columns=["x", "y", "z"])
    for pair in compare_units(frame)["pairs"]:
        assert pair["status"] == "estimated"
        expected = ttest_rel(frame[pair["a"]], frame[pair["b"]], alternative="greater").pvalue
        assert pair["p_a_gt_b"] == pytest.approx(expected, rel=1e-9)


def test_identical_methods_with_rounding_jitter_are_unresolved():
    """Two columns equal up to rounding give differences around zero: spread is judged against the scores' size."""
    rng = np.random.default_rng(9)
    base = rng.normal(size=6)
    pair = compare_units(pd.DataFrame({"a": base + np.spacing(base), "b": base}))["pairs"][0]   # one ulp apart
    assert 0 < abs(pair["difference"]) < 1e-15
    assert pair["status"] == "zero_variance_unresolved" and pair["winner"] is None
