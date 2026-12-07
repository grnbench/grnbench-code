"""Fail-closed checks for the C8 D-026 Level 2 verdict."""
import importlib.util
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("c8_level2", ROOT / "benchmarks" / "c8_level2_equivalence.py")
c8 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c8)


def _report(n=10, mean="+0.100", supported="pearson_motif", rows=4):
    blocks = []
    for index in range(rows):
        blocks.append(f"""#### Declared comparisons, metric {index}, auto pipeline

| A | B | n | mean A-B | 95% interval | p(A>B) Holm | p(B>A) Holm | supported |
|---|---|---|---|---|---|---|---|
| pearson_motif | pearson_signed | {n} | {mean} | [+0.01, +0.20] | 0.01 | 1 | {supported} |
""")
    return "\n".join(blocks)


def _make(folder: Path, task_ids, shift=0.0, report=None, omit=()):
    (folder / "rows").mkdir(parents=True)
    for i, task in enumerate(task_ids):
        if task in omit:
            continue
        row = {"task": task, "status": "completed", "m_pearson_signed_auto_epr": 1.0,
               "m_pearson_motif_auto_epr": 1.1 + i / 1000 + shift}
        (folder / "rows" / f"{task}.json").write_text(json.dumps(row), encoding="utf-8")
    (folder / "REPORT_REAL.md").write_text(report or _report(n=len(task_ids) - len(omit)), encoding="utf-8")
    tasks = {"task_count": len(task_ids), "tasks": [{"id": task} for task in task_ids]}
    task_path = folder / "real_tasks.json"
    task_path.write_text(json.dumps(tasks), encoding="utf-8")
    return folder, task_path


def test_self_comparison_meets_level2(tmp_path):
    folder, tasks = _make(tmp_path / "a", [f"t{i}" for i in range(10)])
    result = c8.check(folder, folder, tasks, tasks)
    assert result["level2"] and result["comparisons_same"] and result["equivalence"]["equivalent"]


def test_shift_beyond_margin_fails(tmp_path):
    ids = [f"t{i}" for i in range(10)]
    a, ta = _make(tmp_path / "a", ids)
    b, tb = _make(tmp_path / "b", ids, shift=0.05)
    result = c8.check(a, b, ta, tb)
    assert not result["equivalence"]["equivalent"] and not result["level2"]


def test_changed_holm_decision_fails_with_equal_values(tmp_path):
    ids = [f"t{i}" for i in range(10)]
    a, ta = _make(tmp_path / "a", ids)
    b, tb = _make(tmp_path / "b", ids, report=_report(supported="unresolved"))
    result = c8.check(a, b, ta, tb)
    assert result["equivalence"]["equivalent"] and not result["comparisons_same"]


def test_registered_task_mismatch_fails_closed(tmp_path):
    a, ta = _make(tmp_path / "a", ["t0", "t1"])
    b, tb = _make(tmp_path / "b", ["t0", "t2"])
    result = c8.check(a, b, ta, tb)
    assert not result["planned_tasks_same"] and result["equivalence"] is None and not result["level2"]


def test_scored_task_and_unscored_identity_must_match(tmp_path):
    ids = [f"t{i}" for i in range(10)]
    a, ta = _make(tmp_path / "a", ids, omit={"t9"}, report=_report(n=9))
    b, tb = _make(tmp_path / "b", ids, omit={"t8"}, report=_report(n=9))
    result = c8.check(a, b, ta, tb)
    assert result["planned_tasks_same"] and not result["scored_tasks_same"]
    assert result["equivalence"] is None and not result["level2"]


def test_same_permanent_failure_identity_can_pass(tmp_path):
    ids = [f"t{i}" for i in range(10)]
    a, ta = _make(tmp_path / "a", ids, omit={"t9"}, report=_report(n=9))
    b, tb = _make(tmp_path / "b", ids, omit={"t9"}, report=_report(n=9))
    result = c8.check(a, b, ta, tb)
    assert result["unscored_committed"] == result["unscored_rerun"] == ["t9"]
    assert result["level2"]


def test_all_four_declared_rows_are_required(tmp_path):
    ids = [f"t{i}" for i in range(10)]
    a, ta = _make(tmp_path / "a", ids, report=_report(rows=3))
    b, tb = _make(tmp_path / "b", ids, report=_report(rows=3))
    result = c8.check(a, b, ta, tb)
    assert not result["comparisons_same"] and not result["level2"]
    assert any("expected 4" in line for line in result["comparisons_differing"])


def test_unreadable_mean_sign_fails(tmp_path):
    ids = [f"t{i}" for i in range(10)]
    a, ta = _make(tmp_path / "a", ids, report=_report(mean="nan"))
    b, tb = _make(tmp_path / "b", ids, report=_report(mean="nan"))
    result = c8.check(a, b, ta, tb)
    assert not result["comparisons_same"] and not result["level2"]


def test_tost_uses_requested_margin():
    differences = np.array([0.009, 0.010, 0.011, 0.012, 0.013])
    assert not c8.tost_equivalence(differences, 0.005)["equivalent"]
    assert c8.tost_equivalence(differences, 0.02)["equivalent"]
