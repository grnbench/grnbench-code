"""benchmarks/task_accounting.py: every listed task is completed, a permanent error or missing, once."""
import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("task_accounting", ROOT / "benchmarks" / "task_accounting.py")
acc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(acc)


def _setup(tmp_path, rows):
    tasks = [{"id": f"cxg__a__{d}__{c}", "dataset": f"cxg__a__{d}", "condition": c}
             for d in ("d1", "d2", "d3") for c in ("clean", "damaged_15")]
    (tmp_path / "tasks.json").write_text(json.dumps(tasks), encoding="utf-8")
    (tmp_path / "run" / "rows").mkdir(parents=True)
    for task, error in rows:
        (tmp_path / "run" / "rows" / f"{task}.json").write_text(
            json.dumps({"task": task, "error": error}), encoding="utf-8")
    return tmp_path / "tasks.json", tmp_path / "run"


def test_each_task_is_in_exactly_one_of_completed_errors_missing(tmp_path):
    tasks, run = _setup(tmp_path, [("cxg__a__d1__clean", None),
                                   ("cxg__a__d2__clean", "ZeroDivisionError: division by zero\n  trace"),
                                   ("cxg__a__d3__clean", "")])
    r = acc.account(tasks, run)
    assert (r["tasks"], r["completed"], r["errors"], r["missing"]) == (6, 2, 1, 3)
    assert r["completed"] + r["errors"] + r["missing"] == r["tasks"] and r["consistent"]
    assert r["error_classes"] == {"ZeroDivisionError": 1}
    assert r["by_condition"]["clean"] == {"tasks": 3, "completed": 2, "errors": 1, "missing": 0}
    assert r["by_condition"]["damaged_15"] == {"tasks": 3, "completed": 0, "errors": 0, "missing": 3}


def test_errors_are_listed_with_the_missing_never_hidden(tmp_path):
    tasks, run = _setup(tmp_path, [("cxg__a__d1__clean", "ValueError: bad")])
    out = tmp_path / "out"
    assert acc.main([str(tasks), str(run), "--out", str(out)]) == 0
    lines = (out / "MISSING.tsv").read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t")[:4] == ["task", "dataset", "condition", "status"]
    statuses = [line.split("\t")[3] for line in lines[1:]]
    assert statuses.count("error") == 1 and statuses.count("missing") == 5
    assert json.loads((out / "ACCOUNTING.json").read_text(encoding="utf-8"))["errors"] == 1


def test_a_row_outside_the_list_makes_the_accounting_inconsistent(tmp_path):
    tasks, run = _setup(tmp_path, [("cxg__a__d1__clean", None), ("cxg__a__zz__clean", None)])
    r = acc.account(tasks, run)
    assert r["unlisted"] == ["cxg__a__zz__clean"] and not r["consistent"]
    assert acc.main([str(tasks), str(run)]) == 1


def test_file_sizes_come_from_the_datasets_table(tmp_path):
    tasks, run = _setup(tmp_path, [])
    tsv = tmp_path / "datasets.tsv"
    tsv.write_text("folder\tfilesize\na/b/d1\t100\n", encoding="utf-8")
    assert acc.dataset_sizes(tsv) == {"cxg__a__b__d1": 100}
