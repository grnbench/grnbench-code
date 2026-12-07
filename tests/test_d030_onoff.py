"""d030_onoff.py: a row left by other code is not reused."""
from __future__ import annotations

import json
import sys
from argparse import Namespace
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks"))
import d030_onoff as d  # noqa: E402


def test_run_reuses_a_row_only_from_the_same_clean_commit(tmp_path, monkeypatch):
    rows = tmp_path / "out" / "rows"
    rows.mkdir(parents=True)
    tasks = ["same", "older", "unrecorded"]
    for task, commit in (("same", "c1"), ("older", "c0"), ("unrecorded", None)):
        row = {"task": task, "m": "old"} | ({"code_commit": commit} if commit else {})
        (rows / f"off__{task}.json").write_text(json.dumps(row), encoding="utf-8")
    monkeypatch.setattr(d, "tasks_of", lambda committed, species: tasks)
    monkeypatch.setattr(d, "run_task", lambda task, arm, run, species: {"task": task, "m": "new"})
    args = Namespace(arm="off", out=str(tmp_path / "out"), committed="x", run="x", species="human", limit=0)

    monkeypatch.setattr(d.ms, "code_commit", lambda: "c1")
    d.cmd_run(args)
    got = {t: json.loads((rows / f"off__{t}.json").read_text(encoding="utf-8")) for t in tasks}
    assert {t: r["m"] for t, r in got.items()} == {"same": "old", "older": "new", "unrecorded": "new"}
    assert {r["code_commit"] for r in got.values()} == {"c1"}

    monkeypatch.setattr(d.ms, "code_commit", lambda: "c1-dirty")   # uncommitted code: nothing is reused
    d.cmd_run(args)
    assert {json.loads((rows / f"off__{t}.json").read_text(encoding="utf-8"))["code_commit"] for t in tasks} == {"c1-dirty"}
