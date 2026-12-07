"""EXP-20261120-GB-1 harness: the exact expected random AP and the V4 guard (lane C, release 0.8.0, item C6)."""
from __future__ import annotations

import importlib.util
import itertools
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "benchmarks" / "tool_validation.py"


def _load():
    spec = importlib.util.spec_from_file_location("tool_validation_rel_c", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


tv = _load()


def _brute_force_expected_ap(n: int, k: int) -> Fraction:
    """Mean over every placement of k true items among n ranks of (1/k) * sum_j j / position_j, exactly."""
    total = Fraction(0)
    count = 0
    for positions in itertools.combinations(range(1, n + 1), k):
        total += sum(Fraction(j, p) for j, p in enumerate(positions, start=1)) / k
        count += 1
    return total / count


@pytest.mark.parametrize("n,k", [(6, 3), (7, 1), (8, 8), (9, 2), (10, 4), (12, 5)])
def test_expected_random_ap_is_the_exact_mean_over_every_placement(n, k):
    assert tv.expected_random_ap(n, k) == pytest.approx(float(_brute_force_expected_ap(n, k)), rel=1e-12, abs=0)


@pytest.mark.parametrize("n,k", [(20000, 1), (20001, 1), (42, 8), (300000, 5000), (100000, 100), (1000, 10)])
def test_expected_random_ap_has_no_sampling_error_at_any_size(n, k):
    """The Monte Carlo estimate of the registered run was off by up to +45% at one true pair among 20,000."""
    harmonic = float(np.sum(1.0 / np.arange(1, n + 1)))
    closed = (harmonic + ((k - 1) / (n - 1)) * (n - harmonic)) / n
    assert tv.expected_random_ap(n, k) == pytest.approx(closed, rel=1e-12, abs=0)
    assert tv.expected_random_ap(n, k) == tv.expected_random_ap(n, k)            # no randomness at all


def test_expected_random_ap_for_one_true_pair_is_the_harmonic_number_over_n():
    n = 20000
    assert tv.expected_random_ap(n, 1) == pytest.approx(float(np.sum(1.0 / np.arange(1, n + 1))) / n, rel=1e-12)


@pytest.mark.parametrize("n,k", [(10, 0), (10, 11), (0, 0), (5, -1)])
def test_expected_random_ap_is_nan_without_a_valid_count(n, k):
    assert np.isnan(tv.expected_random_ap(n, k))


# ---------------------------------------------------------------------------------------------- V4 guard
COLS = ["task", "family", "network", "replicate", "size", "n_genes", "method", "status", "error", "seconds", "n_edges",
        "all_auprc", "all_auprc_ratio", "all_epr", "all_auroc", "all_prevalence", "all_n", "all_k", "tf_auprc_ratio",
        "shuf_auprc", "shuf_auprc_ratio", "shuf_auroc", "shuf_n", "shuf_k", "deterministic", "seed_differs",
        "order_invariant", "order_auprc_diff"]


def _beeline_rows(methods, li=3.0, ll=6.0, tf=1.2):
    recs = []
    for net, value in (("dyn-LI", li), ("dyn-LL", ll), ("dyn-TF", tf)):
        for method in methods:
            for size in (2000, 5000):
                rec = {c: None for c in COLS}
                rec.update({"task": f"{net}-{method}-{size}", "family": "beeline_synthetic", "network": net,
                            "size": size, "n_genes": 7, "method": method, "status": "ok", "all_auprc_ratio": value,
                            "all_auprc": 0.1, "all_auroc": 0.6, "all_n": 1000, "all_k": 10,
                            "shuf_auprc": 0.01, "shuf_auroc": 0.5, "shuf_n": 1000, "shuf_k": 10})
                recs.append(rec)
    return pd.DataFrame(recs)


def _v4(df, methods):
    return {c["id"]: c for c in tv.criteria(df, list(methods))}["V4"]


def test_v4_judges_the_full_registered_method_set():
    full = _v4(_beeline_rows(tv.V4_METHODS), tv.V4_METHODS)
    assert full["passed"] is True and "NOT EVALUABLE" not in full["detail"]
    assert _v4(_beeline_rows(tv.V4_METHODS, li=1.5), tv.V4_METHODS)["passed"] is False


@pytest.mark.parametrize("present", [1, 3, 6])
def test_v4_is_not_evaluable_when_a_registered_method_is_missing(present):
    """The thresholds (5 of 7 and 2 of 7) were lowered to the number of methods present: one method passed V4."""
    methods = tv.V4_METHODS[:present]
    crit = _v4(_beeline_rows(methods), tv.V4_METHODS)
    assert crit["passed"] is None
    assert "NOT EVALUABLE" in crit["detail"] and "methods missing" in crit["detail"]
    for name in tv.V4_METHODS[present:]:
        assert name in crit["detail"]


def test_v4_with_a_missing_method_still_names_what_it_measured():
    crit = _v4(_beeline_rows(tv.V4_METHODS[:6]), tv.V4_METHODS)
    assert "dyn-LI" in crit["detail"] and "genie3" in crit["detail"]


def test_v4_keeps_the_registered_thresholds():
    """5 of 7 methods above 2.0 on LI, as registered: 4 of 7 fails."""
    def build(n_high):
        recs = []
        for i, method in enumerate(tv.V4_METHODS):
            li = 3.0 if i < n_high else 1.0
            recs.append(_beeline_rows([method], li=li).query("network == 'dyn-LI'"))
            recs.append(_beeline_rows([method]).query("network != 'dyn-LI'"))
        return pd.concat(recs, ignore_index=True)
    assert _v4(build(5), tv.V4_METHODS)["passed"] is True
    assert _v4(build(4), tv.V4_METHODS)["passed"] is False
