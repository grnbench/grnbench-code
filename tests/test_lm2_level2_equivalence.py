"""The D-026 Level 2 check used for the second-person reproduction of EXP-20260925-LM-2."""
import importlib.util
import json
import shutil
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("lm2_level2", ROOT / "benchmarks" / "lm2_level2_equivalence.py")
lm2 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lm2)

COMMITTED = ROOT / "benchmarks" / "results" / "EXP-20260925-LM-2"
RERUN_GB = ROOT / "benchmarks" / "results" / "EXP-20260925-LM-2-repro-GB"

REPORT = """### AUPRC ratio

#### Declared comparisons, AUPRC ratio, auto pipeline (paired t, Holm over 4 directed hypotheses)

| A | B | n | mean A-B | 95% interval | p(A>B) Holm | p(B>A) Holm | supported |
|---|---|---|---|---|---|---|---|
| pearson_motif | pearson_signed | {n} | {mean} | [+0.138, +0.227] | 1.36e-07 | 1 | {supported} |
"""


def _make(folder: Path, effects, supported="pearson_motif", shift=0.0, mean="+0.182"):
    (folder / "rows").mkdir(parents=True)
    for i, e in enumerate(effects):
        row = {"task": f"t{i}", "m_pearson_signed_auto_auprc_ratio": 1.3,
               "m_pearson_motif_auto_auprc_ratio": 1.3 + e + shift,
               "auto_candidate": "baseline", "auto_doublets": "scrublet"}
        (folder / "rows" / f"t{i}.json").write_text(json.dumps(row), encoding="utf-8")
    (folder / "REPORT_REAL.md").write_text(REPORT.format(n=len(effects), supported=supported, mean=mean),
                                                encoding="utf-8")
    return folder


@pytest.fixture
def effects():
    return list(np.random.default_rng(0).normal(0.18, 0.1, 20))


def test_a_run_against_itself_meets_level_2(tmp_path, effects):
    a = _make(tmp_path / "a", effects)
    r = lm2.check(a, a)
    assert r["level2"] and r["tasks_same"] and r["comparisons_same"]
    assert r["equivalence"]["mean_diff"] == 0 and r["equivalence"]["equivalent"]


def test_a_shift_beyond_delta_is_not_equivalent(tmp_path, effects):
    a = _make(tmp_path / "a", effects)
    b = _make(tmp_path / "b", effects, shift=0.05)
    r = lm2.check(a, b)
    assert not r["equivalence"]["equivalent"] and not r["level2"]


def test_a_flipped_holm_decision_fails_even_with_equal_values(tmp_path, effects):
    a = _make(tmp_path / "a", effects)
    b = _make(tmp_path / "b", effects, supported="none")
    r = lm2.check(a, b)
    assert r["equivalence"]["equivalent"] and not r["comparisons_same"] and not r["level2"]
    assert r["comparisons_differing"]


def test_an_unresolved_comparison_whose_mean_changes_sign_is_not_level_2(tmp_path):
    """LD's counterexample: same tasks and n, mean +0.005 vs -0.005, both unresolved, difference
    within delta. The Holm decision is unchanged but the direction is not (D-026)."""
    effects = [0.005] * 10 + [0.0051] * 10
    a = _make(tmp_path / "a", effects, supported="unresolved", mean="+0.005")
    b = _make(tmp_path / "b", effects, supported="unresolved", mean="-0.005")
    r = lm2.check(a, b)
    assert r["equivalence"]["equivalent"] and not r["comparisons_same"] and not r["level2"]
    assert any("negative" in k or "positive" in k for k in r["comparisons_differing"])


def test_a_sign_that_cannot_be_read_is_never_the_same_even_in_both_reports(tmp_path):
    """LM's review of PR 226: nan on both sides must not count as equal."""
    effects = [0.005] * 10 + [0.0051] * 10
    a = _make(tmp_path / "a", effects, supported="unresolved", mean="nan")
    b = _make(tmp_path / "b", effects, supported="unresolved", mean="nan")
    r = lm2.check(a, b)
    assert not r["comparisons_same"] and not r["level2"]
    assert any("could not be read" in k for k in r["comparisons_differing"])


def test_the_number_of_declared_rows_can_be_pinned(tmp_path):
    """LM's review of PR 226: the check must not pass because both reports hold one row only."""
    effects = [0.005] * 10 + [0.0051] * 10
    a = _make(tmp_path / "a", effects, supported="unresolved", mean="+0.005")
    b = _make(tmp_path / "b", effects, supported="unresolved", mean="+0.005")
    assert lm2.check(a, b)["level2"]                      # unpinned: one row is enough
    assert lm2.check(a, b, expected_rows=1)["level2"]
    r = lm2.check(a, b, expected_rows=8)
    assert not r["comparisons_same"] and not r["level2"]
    assert any("expected 8 declared rows" in k for k in r["comparisons_differing"])


def test_a_mean_that_prints_as_zero_is_one_class_whatever_its_hidden_sign(tmp_path):
    """The sign is read from the printed value: +0.000 and -0.000 are both zero (documented rule)."""
    effects = [0.005] * 10 + [0.0051] * 10
    a = _make(tmp_path / "a", effects, supported="unresolved", mean="+0.000")
    b = _make(tmp_path / "b", effects, supported="unresolved", mean="-0.000")
    assert lm2.check(a, b)["comparisons_same"]


def test_the_sign_rule_has_an_explicit_zero_class():
    assert lm2._sign("+0.005") == "positive" and lm2._sign("-0.005") == "negative"
    assert lm2._sign("+0.000") == "zero" and lm2._sign("-0.000") == "zero"
    assert lm2._sign("nan") == "unreadable" and lm2._sign("n/a") == "unreadable"


def test_the_same_sign_and_decision_is_still_level_2(tmp_path):
    effects = [0.005] * 10 + [0.0051] * 10
    a = _make(tmp_path / "a", effects, supported="unresolved", mean="+0.005")
    b = _make(tmp_path / "b", effects, supported="unresolved", mean="+0.006")
    assert lm2.check(a, b)["level2"]


def test_a_different_task_set_is_not_judged(tmp_path, effects):
    a = _make(tmp_path / "a", effects)
    b = _make(tmp_path / "b", effects[:-1])
    r = lm2.check(a, b)
    assert not r["tasks_same"] and r["equivalence"] is None and not r["level2"]


def test_tost_margin_is_the_one_given():
    narrow = lm2.tost_equivalence([0.011, 0.012, 0.009, 0.013, 0.010], delta=0.005)
    wide = lm2.tost_equivalence([0.011, 0.012, 0.009, 0.013, 0.010], delta=0.02)
    assert not narrow["equivalent"] and wide["equivalent"]


@pytest.mark.skipif(not RERUN_GB.is_dir(), reason="committed rerun folder missing")
def test_the_2026_10_08_rerun_is_close_enough_but_not_judged_again():
    """Information only: D-026 does not judge #82 again; the numbers show how close it was."""
    r = lm2.check(COMMITTED, RERUN_GB)
    assert r["tasks_same"] and r["tasks_committed"] == 20
    assert abs(r["equivalence"]["mean_diff"]) < 0.005
    assert r["planner_choices_flipped"]
