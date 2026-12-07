"""The D-026 Level 2 check for the second-person reproduction of EXP-20261003-LM-1 (C7).

Synthetic folders hold what the real ones hold: ``rows/*.json`` with a ``candidates`` list, a
``CONFIRM.json`` written by ``candidate_study.confirm`` over those rows, and ``CODE_COMMIT``.
"""
import importlib.util
import json
import shutil
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("c7_level2", ROOT / "benchmarks" / "c7_level2_equivalence.py")
c7 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c7)
cs = c7.cs

COMMITTED = ROOT / "benchmarks" / "results" / "EXP-20261003-LM-1"
CONDITIONS = ("clean", "doublets_20", "damaged_15")
N = 20


def _candidate(name, source, stability, sel, ev):
    return {"name": name, "source": source, "choices": dict(cs.BASELINE), "alias_of": None,
            "edge_stability": stability, "depth_leakage": 0.1, "batch_leakage": float("nan"),
            "sel_mean": sel, "eval_mean": ev}


def _row(i, cond, e_base, e_rec, e_var):
    """The reference-free rule picks `recommended`; the gene-set-preserving rule picks `variant`."""
    cands = [_candidate("baseline", "baseline", 0.10, 1.0, e_base),
             _candidate("recommended", "engine", 0.50, 1.1, e_rec),     # best stability - leakage in the engine pool
             _candidate("variant", "variant", 0.05, 1.5, e_var)]        # best selection half, not an engine source
    return {"task": f"ds{i:02d}__{cond}", "dataset": f"ds{i:02d}", "condition": cond, "error": None,
            "candidates": cands, "engine_auto": "recommended", "engine_auto_noref": "recommended"}


def _make(folder: Path, base, rec, var, code="a1532ba", n=N):
    """base, rec, var: per-dataset eval_mean arrays (shifted by 0.01 per condition index)."""
    (folder / "rows").mkdir(parents=True)
    rows = []
    for k, cond in enumerate(CONDITIONS):
        for i in range(n):
            rows.append(_row(i, cond, base[i] + 0.01 * k, rec[i] + 0.01 * k, var[i] + 0.01 * k))
    for r in rows:
        (folder / "rows" / f"{r['task']}.json").write_text(json.dumps(r), encoding="utf-8")
    allrecs = {cond: cs.confirm(rows, cond)[0] for cond in CONDITIONS}
    (folder / "CONFIRM.json").write_text(json.dumps(allrecs, indent=1, default=float), encoding="utf-8")
    (folder / "CODE_COMMIT").write_text(code + "\n", encoding="utf-8")
    return folder


@pytest.fixture
def values():
    rng = np.random.default_rng(0)
    base = rng.normal(1.35, 0.1, N)
    return {"base": base, "rec": base - rng.normal(0.09, 0.05, N), "var": base + rng.normal(0.02, 0.03, N)}


def _folder(path, v, **kw):
    return _make(path, kw.pop("base", v["base"]), kw.pop("rec", v["rec"]), kw.pop("var", v["var"]), **kw)


def _edit_confirm(folder, fn):
    p = folder / "CONFIRM.json"
    data = json.loads(p.read_text(encoding="utf-8"))
    fn(data)
    p.write_text(json.dumps(data), encoding="utf-8")


def test_the_synthetic_run_has_the_two_registered_effects(values, tmp_path):
    r = c7.check(_folder(tmp_path / "a", values), _folder(tmp_path / "b", values))
    assert r["comparisons_checked"] == 6
    m = r["mean_effects"]
    assert m["baseline - noref_shipped | eval_mean | clean"]["committed_mean_effect"] > 0.03
    assert m["ref_geneset_preserving - baseline | eval_mean | clean"]["committed_mean_effect"] > 0.0


def test_an_identical_rerun_in_another_folder_meets_level_2(values, tmp_path):
    r = c7.check(_folder(tmp_path / "a", values), _folder(tmp_path / "b", values))
    assert r["level2"] and r["tasks_same"] and r["comparisons_same"] and not r["non_vacuity_problems"]
    assert all(e["equivalent"] and e["mean_diff"] == 0 for e in r["equivalence"].values())


def test_a_run_against_itself_is_vacuous_and_not_level_2(values, tmp_path):
    a = _folder(tmp_path / "a", values)
    r = c7.check(a, a)
    assert not r["level2"] and any("is the committed folder" in p for p in r["non_vacuity_problems"])


def test_a_shift_beyond_delta_in_one_primary_is_not_equivalent(values, tmp_path):
    a = _folder(tmp_path / "a", values)
    b = _folder(tmp_path / "b", values, var=values["var"] + 0.05)       # moves ref_geneset_preserving - baseline
    r = c7.check(a, b)
    eqs = r["equivalence"]
    assert eqs["ref_geneset_preserving - baseline | eval_mean | clean"]["equivalent"] is False
    assert eqs["baseline - noref_shipped | eval_mean | clean"]["equivalent"] is True
    assert not r["level2"]


def test_both_primaries_must_be_equivalent(values, tmp_path):
    a = _folder(tmp_path / "a", values)
    b = _folder(tmp_path / "b", values, rec=values["rec"] - 0.05)       # moves baseline - noref_shipped
    r = c7.check(a, b)
    assert r["equivalence"]["baseline - noref_shipped | eval_mean | clean"]["equivalent"] is False
    assert not r["level2"]


def test_a_flipped_holm_decision_fails_even_with_equal_values(values, tmp_path):
    a = _folder(tmp_path / "a", values)
    b = _folder(tmp_path / "b", values)
    _edit_confirm(b, lambda d: d["doublets_20"][0].update(supported="unresolved"))
    r = c7.check(a, b)
    assert not r["comparisons_same"] and not r["level2"] and r["comparisons_differing"]


def test_an_unresolved_comparison_whose_mean_changes_sign_is_not_level_2(values, tmp_path):
    a, b = _folder(tmp_path / "a", values), _folder(tmp_path / "b", values)
    for folder, diff in ((a, 0.005), (b, -0.005)):
        _edit_confirm(folder, lambda d, diff=diff: d["damaged_15"][1].update(supported="unresolved", diff=diff))
    r = c7.check(a, b)
    assert not r["comparisons_same"] and not r["level2"]
    assert any("positive" in k and "negative" in k for k in r["comparisons_differing"])


def test_a_mean_that_prints_as_zero_is_one_class(values, tmp_path):
    a, b = _folder(tmp_path / "a", values), _folder(tmp_path / "b", values)
    for folder, diff in ((a, 0.0004), (b, -0.0004)):
        _edit_confirm(folder, lambda d, diff=diff: d["damaged_15"][1].update(supported="unresolved", diff=diff))
    assert c7.check(a, b)["comparisons_same"]
    assert c7._sign(0.0004) == c7._sign(-0.0004) == "zero"
    assert c7._sign(0.005) == "positive" and c7._sign(-0.005) == "negative"


def test_a_sign_that_cannot_be_read_is_never_the_same_even_in_both_folders(values, tmp_path):
    a, b = _folder(tmp_path / "a", values), _folder(tmp_path / "b", values)
    for folder in (a, b):
        _edit_confirm(folder, lambda d: d["doublets_20"][1].update(diff=None))
    r = c7.check(a, b)
    assert not r["comparisons_same"] and not r["level2"]
    assert any("could not be read" in k for k in r["comparisons_differing"])
    assert c7._sign(float("nan")) == "unreadable" and c7._sign("n/a") == "unreadable"


def test_the_number_of_declared_rows_is_pinned(values, tmp_path):
    a, b = _folder(tmp_path / "a", values), _folder(tmp_path / "b", values)
    for folder in (a, b):
        _edit_confirm(folder, lambda d: d.pop("damaged_15"))
    r = c7.check(a, b)
    assert not r["comparisons_same"] and not r["level2"]
    assert any("expected 6 declared rows" in k for k in r["comparisons_differing"])
    assert c7.check(a, b, expected_rows=4)["comparisons_same"]


def test_a_different_exclusion_count_is_a_difference(values, tmp_path):
    a, b = _folder(tmp_path / "a", values), _folder(tmp_path / "b", values)
    _edit_confirm(b, lambda d: d["clean"][0].update(excluded=1))
    assert not c7.check(a, b)["comparisons_same"]


def test_a_different_task_set_is_not_judged(values, tmp_path):
    a, b = _folder(tmp_path / "a", values), _folder(tmp_path / "b", values)
    next((b / "rows").glob("*.json")).unlink()
    r = c7.check(a, b)
    assert not r["tasks_same"] and r["equivalence"] is None and not r["level2"]


def test_a_task_whose_error_changed_is_a_different_task_set(values, tmp_path):
    a, b = _folder(tmp_path / "a", values), _folder(tmp_path / "b", values)
    path = next((b / "rows").glob("*clean.json"))
    row = json.loads(path.read_text(encoding="utf-8"))
    row["error"] = "boom"
    path.write_text(json.dumps(row), encoding="utf-8")
    assert not c7.check(a, b)["tasks_same"]


def test_a_different_code_commit_is_a_problem(values, tmp_path):
    a = _folder(tmp_path / "a", values)
    b = _folder(tmp_path / "b", values, code="deadbeef")
    r = c7.check(a, b)
    assert not r["level2"] and any("CODE_COMMIT differs" in p for p in r["non_vacuity_problems"])


def test_a_missing_code_commit_is_a_problem(values, tmp_path):
    a, b = _folder(tmp_path / "a", values), _folder(tmp_path / "b", values)
    (b / "CODE_COMMIT").unlink()
    r = c7.check(a, b)
    assert not r["level2"] and any("CODE_COMMIT file is missing" in p for p in r["non_vacuity_problems"])


def test_a_stale_confirm_json_cannot_pass(values, tmp_path):
    """CONFIRM.json says one mean, the rows give another: the summary file is not the rows' summary."""
    a, b = _folder(tmp_path / "a", values), _folder(tmp_path / "b", values)
    _edit_confirm(b, lambda d: d["clean"][0].update(diff=d["clean"][0]["diff"] + 0.001))
    r = c7.check(a, b)
    assert not r["level2"] and any("CONFIRM.json says" in p for p in r["non_vacuity_problems"])


def test_the_expected_n_is_pinned(values, tmp_path):
    small = {k: v[:19] for k, v in values.items()}
    a = _make(tmp_path / "a", small["base"], small["rec"], small["var"], n=19)
    b = _make(tmp_path / "b", small["base"], small["rec"], small["var"], n=19)
    r = c7.check(a, b)
    assert not r["level2"] and any("expected n = 20" in p for p in r["non_vacuity_problems"])
    assert c7.check(a, b, expected_n=19)["level2"]


def test_effects_that_are_all_zero_make_the_check_vacuous(values, tmp_path):
    flat = values["base"]
    a = _make(tmp_path / "a", flat, flat, flat)
    b = _make(tmp_path / "b", flat, flat, flat)
    r = c7.check(a, b)
    assert not r["level2"] and any("effect is zero" in p for p in r["non_vacuity_problems"])


def test_tost_margin_is_the_one_given():
    narrow = c7.tost_equivalence([0.011, 0.012, 0.009, 0.013, 0.010], delta=0.005)
    wide = c7.tost_equivalence([0.011, 0.012, 0.009, 0.013, 0.010], delta=0.02)
    assert not narrow["equivalent"] and wide["equivalent"]


def test_planner_flips_are_listed_and_do_not_decide_by_themselves(values, tmp_path):
    """The reference-free pick changes for one dataset: it is listed (the values decide, not the pick)."""
    a = _folder(tmp_path / "a", values)
    b = _folder(tmp_path / "b", values)
    path = b / "rows" / "ds00__clean.json"
    row = json.loads(path.read_text(encoding="utf-8"))
    row["candidates"][0]["edge_stability"] = 0.9           # baseline now wins the reference-free rule
    path.write_text(json.dumps(row), encoding="utf-8")
    r = c7.check(a, b)
    assert "ds00__clean" in r["planner_choices_flipped"]
    assert any("noref_shipped" in f for f in r["planner_choices_flipped"]["ds00__clean"])


@pytest.mark.skipif(not (COMMITTED / "CONFIRM.json").is_file(), reason="committed result folder missing")
def test_the_committed_result_agrees_with_its_own_rows_and_meets_level_2_against_a_copy(tmp_path):
    """The recomputation from the rows reproduces the committed CONFIRM.json (guards the arm code)."""
    copy = tmp_path / "copy"
    shutil.copytree(COMMITTED, copy)
    r = c7.check(COMMITTED, copy)
    assert r["tasks_committed"] == 60 and r["comparisons_checked"] == 6
    assert r["non_vacuity_problems"] == [] and r["level2"]
