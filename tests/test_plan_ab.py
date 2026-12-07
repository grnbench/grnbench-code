"""benchmarks/plan_ab.py: plan A/B of two code trees on datasets in the cellxgene layout.

One module fixture runs the child processes once (each child is a fresh interpreter, a few seconds
to import): two tags on the same tree, one tag on a copy of the tree with one constant changed,
then ``execute`` on the forced difference. The other tests read those rows or hand-made rows.
"""
from __future__ import annotations

import json
import os
import re
import shutil
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SRC = REPO / "src"
sys.path.insert(0, str(REPO / "benchmarks"))
import plan_ab  # noqa: E402

GOOD = "10x-3-v3__homo-sapiens__bone-marrow__aaaa0001"
BROKEN = "10x-3-v3__homo-sapiens__blood__bbbb0002"


def _write_dataset(folder: Path, seed: int):
    from grnbench.simulate import Scenario, readme_text, simulate

    scn = Scenario("small", n_cells=400, n_genes=300, n_tfs=12, targets_per_tf=6, n_cell_types=2).with_seed(seed)
    adata, _, gold = simulate(scn)
    folder.mkdir(parents=True)
    adata.write_h5ad(folder / "data.h5ad")
    (folder / "README.md").write_text(readme_text(scn, adata.n_obs), encoding="utf-8")
    (folder / "truth.json").write_text(json.dumps({"organism": "human", "technology": "umi"}), encoding="utf-8")
    return gold


@pytest.fixture(scope="module")
def ab(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("plan_ab")
    data, refs, out = tmp / "data", tmp / "refs", tmp / "out"
    gold = _write_dataset(data / "cellxgene" / "10x-3-v3" / "homo-sapiens" / "bone-marrow__aaaa0001", seed=1)
    broken = data / "cellxgene" / "10x-3-v3" / "homo-sapiens" / "blood__bbbb0002"
    broken.mkdir(parents=True)
    (broken / "data.h5ad").write_bytes(b"")                      # unreadable: an error row, not a crash
    (broken / "truth.json").write_text(json.dumps({"organism": "human"}), encoding="utf-8")
    (data / "cellxgene" / "stray").mkdir()
    (data / "cellxgene" / "stray" / "data.h5ad").write_bytes(b"")  # no truth.json: skipped, and said so
    refs.mkdir()
    gold[["source", "target"]].to_csv(refs / "collectri_human.tsv", sep="\t", index=False)
    # The "new" tree: a copy of src/ with a stricter lower cell bound (a forced plan and matrix change).
    mod = tmp / "srcmod"
    shutil.copytree(SRC / "grnbench", mod / "grnbench", ignore=shutil.ignore_patterns("__pycache__"))
    ap = mod / "grnbench" / "autoprep.py"
    text = ap.read_text(encoding="utf-8")
    assert "LOWER_NMADS = 3.0" in text
    ap.write_text(text.replace("LOWER_NMADS = 3.0", "LOWER_NMADS = 1.0"), encoding="utf-8")
    root = f"r={data}:{refs}"
    plan_ab.main(["run", "--src", str(SRC), "--tag", "main", "--src", str(SRC), "--tag", "same",
                  "--root", root, "--out", str(out), "--workers", "4"])
    plan_ab.main(["run", "--src", str(mod), "--tag", "new", "--root", root, "--out", str(out), "--workers", "2"])
    mtimes = {p: p.stat().st_mtime_ns for p in (out / "rows").rglob("*.json")}
    plan_ab.main(["run", "--src", str(SRC), "--tag", "main", "--src", str(SRC), "--tag", "same",
                  "--root", root, "--out", str(out), "--workers", "4"])          # resumes: nothing to run
    plan_ab.main(["execute", "--src-main", str(SRC), "--src-new", str(mod), "--root", root, "--out", str(out),
                  "--workers", "2"])
    return {"out": out, "data": data, "mod": mod, "mtimes": mtimes, "root": root}


def _row(out: Path, tag: str, name: str, stage: str = "rows") -> dict:
    return json.loads((out / stage / tag / f"r__{name}.json").read_text(encoding="utf-8"))


def test_same_tree_twice_gives_identical_plans_and_compare_reports_no_difference(ab):
    out = ab["out"]
    a, b = _row(out, "main", GOOD), _row(out, "same", GOOD)
    assert a["status"] == b["status"] == "ok"
    assert a["plans"] == b["plans"] and a["facts"] == b["facts"]
    assert set(a["plans"]) == {"tfs", "notfs"} and a["n_tfs"] > 0 and a["reference_pairs"] > 0
    assert a["plans"]["tfs"]["decisions"]["min_genes_per_cell"]["reason"]
    assert a["seconds"]["total"] > 0 and a["n_cells"] > 0 and a["nnz"] > 0
    assert a["grnbench_file"] == plan_ab.portable(SRC / "grnbench" / "__init__.py")
    res = plan_ab.compare(out, "main", "same")
    o = res["overall"]
    assert o["datasets"] == 2 and o["ran_on_both"] == 2
    assert o["identical"] == 1 and o.get("differ", 0) == 0 and o["crashed_either"] == 1
    assert (out / "COMPARE.md").read_text(encoding="utf-8").startswith("# Plan A/B: `main` vs `same`")
    listing = json.loads((out / "datasets.json").read_text(encoding="utf-8"))
    assert [s["reason"] for s in listing["skipped"]] == ["no truth.json"]


def test_rows_are_resumed_not_rerun(ab):
    now = {p: p.stat().st_mtime_ns for p in (ab["out"] / "rows").rglob("*.json")}
    assert now == ab["mtimes"] and len(now) == 6


def test_an_unreadable_dataset_is_an_error_row(ab):
    for tag in ("main", "same", "new"):
        row = _row(ab["out"], tag, BROKEN)
        assert row["status"] == "error" and row["error_type"] and row["traceback_tail"]
        assert row["file_bytes"] == 0


def test_the_new_tree_is_imported_from_its_own_copy(ab):
    row = _row(ab["out"], "new", GOOD)
    assert row["grnbench_file"] == plan_ab.portable(ab["mod"] / "grnbench" / "__init__.py")


def test_execute_runs_only_the_differing_dataset_records_hashes_and_deletes_processed_files(ab):
    out = ab["out"]
    assert not (out / "exec" / "main" / f"r__{BROKEN}.json").exists()
    rows = {t: _row(out, t, GOOD, "exec") for t in ("main", "new")}
    for row in rows.values():
        assert row["status"] == "ok" and row["replan_matches_row"] is True and row["contexts"]
        for c in row["contexts"]:
            assert c["status"] == "ok" and len(c["x_sha256"]) == 64 and len(c["var_sha256"]) == 64
            assert c["n_obs"] > 0 and c["steps"]
    assert not (out / "tmp").exists()
    assert not [p for p in out.rglob("*.h5ad")]
    res = plan_ab.compare(out, "main", "new")
    o = res["overall"]
    assert o["differ"] == 1 and o["differ_executable"] == 1 and o["executed_both"] == 1
    entry = next(e for e in res["datasets"] if e["dataset"] == GOOD)
    diffs = {d["field"]: d for d in entry["variants"]["tfs"]["diffs"]}
    assert diffs["decisions.min_genes_per_cell.value"]["class"] == "UNEXPLAINED"   # a change none of #161-#163 make
    assert o["unexplained"] == 1
    main_n = rows["main"]["contexts"][0]["n_obs"]
    new_n = rows["new"]["contexts"][0]["n_obs"]
    assert (main_n != new_n) == bool(entry["execute"].get("contexts"))


def test_scheduler_never_runs_two_big_files_at_once_and_keeps_the_size_budget(tmp_path, monkeypatch):
    running, peaks = [], {"big": 0, "mb": 0.0, "n": 0}

    class FakeProc:
        def __init__(self, argv, **kwargs):
            self.spec = json.loads(argv[argv.index("--spec") + 1])
            self.polls = 0
            running.append(self)
            big = sum(p.spec["mb"] > 1000 for p in running)
            peaks.update(big=max(peaks["big"], big), n=max(peaks["n"], len(running)),
                         mb=max(peaks["mb"], sum(p.spec["mb"] for p in running) if len(running) > 1 else 0))

        def poll(self):
            self.polls += 1
            if self.polls < 3:
                return None
            if self in running:
                running.remove(self)
                plan_ab.atomic_json(Path(self.spec["row_path"]), {"status": "ok"})
            return 0

    monkeypatch.setattr(plan_ab.subprocess, "Popen", FakeProc)
    monkeypatch.setattr(plan_ab.time, "sleep", lambda s: None)
    tasks = [{"stage": "run", "spec": {"tag": "t", "root": "r", "dataset": f"d{i}", "folder": f"d{i}", "path": "x",
                                       "bytes": int(mb * 1e6), "mb": mb, "src": str(SRC),
                                       "row_path": str(tmp_path / "rows" / f"d{i}.json")}}
             for i, mb in enumerate([1800.0, 1500.0, 1200.0, 400.0, 300.0, 200.0, 10.0, 10.0])]
    counts = plan_ab.schedule(tasks, workers=4, timeout=0, big_mb=1000, out=tmp_path, max_running_mb=2500)
    assert counts == {"ok": 8}
    assert peaks["big"] == 1 and peaks["n"] >= 2 and peaks["mb"] <= 2500


def test_a_child_that_dies_or_overruns_gets_an_error_row_that_compare_lists(tmp_path, monkeypatch):
    class Child:              # 'dies' exits 1 without writing its row (an OOM kill); 'slow' never ends
        def __init__(self, argv, **kwargs):
            self.spec = json.loads(argv[argv.index("--spec") + 1])
            self.killed = False

        def poll(self):
            return None if self.spec["dataset"] == "slow" else 1

        def kill(self):
            self.killed = True

        def wait(self):
            return -9

    monkeypatch.setattr(plan_ab.subprocess, "Popen", Child)
    monkeypatch.setattr(plan_ab.time, "sleep", lambda s: None)

    def task(name, tag):
        return {"stage": "run", "spec": {"tag": tag, "root": "r", "dataset": name, "folder": name, "path": "x",
                                         "bytes": 1, "mb": 0.0, "src": str(SRC),
                                         "row_path": str(tmp_path / "rows" / tag / f"r__{name}.json")}}

    counts = plan_ab.schedule([task("dies", "main"), task("dies", "new"), task("slow", "main")], workers=3,
                              timeout=0.05, big_mb=1000, out=tmp_path)
    assert counts == {"error": 3}
    assert _row(tmp_path, "main", "dies")["error_type"] == "ChildCrashed"
    assert _row(tmp_path, "main", "slow")["error_type"] == "Timeout"
    res = plan_ab.compare(tmp_path)
    states = {e["dataset"]: e["state"] for e in res["datasets"]}
    assert states == {"dies": "crashed", "slow": "missing"}
    assert "ChildCrashed" in (tmp_path / "COMPARE.md").read_text(encoding="utf-8")


def test_the_listing_keeps_datasets_an_unreadable_root_hides_on_a_resubmit(tmp_path):
    a = {"key": "r__a", "root": "r", "dataset": "a", "path": "/x/a", "refs": None}
    b = {"key": "r__b", "root": "r", "dataset": "b", "path": "/x/b", "refs": None}
    plan_ab.write_listing(tmp_path / "datasets.json", [a, b], [])
    plan_ab.write_listing(tmp_path / "datasets.json", [b], [])
    listed = {d["key"]: d for d in json.loads((tmp_path / "datasets.json").read_text())["datasets"]}
    assert listed["r__a"]["missing_now"] is True and "missing_now" not in listed["r__b"]


def test_sbatch_runs_both_trees_then_execute_then_compare_and_records_both_commits(tmp_path):
    import subprocess

    bash = shutil.which("bash") or "C:/Program Files/Git/bin/bash.exe"
    if not Path(bash).exists():
        pytest.skip("Bash unavailable")
    log = tmp_path / "calls.log"
    conda = tmp_path / "conda.sh"
    conda.write_text("conda() { return 0; }\n"
                     f'python() {{ echo "python $* PYTHONPATH=${{PYTHONPATH:-}}" >> "{log.as_posix()}"; return 0; }}\n',
                     encoding="utf-8")
    main_dir, new_dir, out = tmp_path / "main", tmp_path / "new", tmp_path / "out"
    for d, sha in ((main_dir, "aaa1111"), (new_dir, "bbb2222")):
        (d / "src" / "grnbench").mkdir(parents=True)
        (d / "GIT_COMMIT").write_text(sha + "\n")
    (main_dir / "benchmarks").mkdir()
    (main_dir / "benchmarks" / "plan_ab.py").write_text("")
    env = {**os.environ, "CONDA_SH": conda.as_posix(), "MAIN_DIR": main_dir.as_posix(), "NEW_DIR": new_dir.as_posix(),
           "OUT": out.as_posix(), "ROOTS": "a=/d1:/r1+b=/d2:/r2", "WORKERS": "3", "MAX_RUNNING_MB": "3000",
           "PYTHONPATH": "/somewhere/else/src"}
    r = subprocess.run([bash, str(REPO / "hpc" / "plan_ab.sbatch")], env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    calls = log.read_text().splitlines()
    steps = [c.split()[2] for c in calls if "plan_ab.py" in c]
    assert steps == ["list", "run", "execute", "compare"]
    run = next(c for c in calls if " run " in c)
    assert f"--src {main_dir.as_posix()}/src --tag main --src {new_dir.as_posix()}/src --tag new" in run
    assert "--root a=/d1:/r1 --root b=/d2:/r2" in run and "--workers 3" in run and "--max-running-mb 3000" in run
    ex = next(c for c in calls if " execute " in c)
    assert f"--src-main {main_dir.as_posix()}/src --src-new {new_dir.as_posix()}/src" in ex
    assert "--workers 3" in ex and "--max-running-mb 3000" in ex and "--max " not in ex   # defaults: run's limits
    assert all(c.endswith("PYTHONPATH=") for c in calls)          # the parent never sees another tree
    assert (out / "CODE_COMMIT_main").read_text().strip() == "aaa1111"
    assert (out / "CODE_COMMIT_new").read_text().strip() == "bbb2222"
    assert b"\r\n" not in (REPO / "hpc" / "plan_ab.sbatch").read_bytes()
    log.unlink()                                                  # EXEC_MAX set: execute gets --max, nothing else does
    r = subprocess.run([bash, str(REPO / "hpc" / "plan_ab.sbatch")], env={**env, "EXEC_MAX": "5"}, capture_output=True,
                       text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    calls = log.read_text().splitlines()
    assert [c.split()[2] for c in calls if "--max 5" in c] == ["execute"]
    assert next(c for c in calls if " execute " in c).split("--max 5")[1].strip().startswith("PYTHONPATH=")


def test_sbatch_never_expands_an_array_without_the_bash_3_guard():
    """Bash before 4.4 (macOS ships 3.2) calls an empty array unbound under ``set -u`` and stops, so every array
    expansion in the job script is written ``${NAME[@]+"${NAME[@]}"}``. Bash 5 cannot show the error (no
    BASH_COMPAT level restores it), so this reads the script."""
    lines = (REPO / "hpc" / "plan_ab.sbatch").read_text(encoding="utf-8").splitlines()
    code = "\n".join(line for line in lines if not line.lstrip().startswith("#"))
    guarded = re.compile(r'\$\{(\w+)\[@\]\+"\$\{\1\[@\]\}"\}')
    bare = re.findall(r"\$\{!?\w+\[[@*]\][^}]*\}", guarded.sub("", code))
    assert bare == [], f"array expansions without the Bash 3 guard: {bare}"
    assert guarded.search(code)                                   # the script does expand arrays


def test_parse_root_handles_drive_letters_posix_paths_and_no_refs():
    assert plan_ab.parse_root(r"a=C:\d\x:C:\r\y")[1:] == (Path(r"C:\d\x"), Path(r"C:\r\y"))
    assert plan_ab.parse_root("b=/home/u/d:/home/u/r")[1:] == (Path("/home/u/d"), Path("/home/u/r"))
    assert plan_ab.parse_root("c=/data")[2] is None
    with pytest.raises(Exception):
        plan_ab.parse_root("no-equals-sign")


def test_rows_never_carry_the_home_folder():
    home = str(Path.home())
    assert plan_ab.portable(Path.home() / "x" / "data.h5ad") == "~/x/data.h5ad"
    assert home not in json.dumps(plan_ab.jsonable({"e": f"failed on {home}{os.sep}y", home: 1}))


def _plan(decisions: dict, contexts=None, warnings=(), choices=None) -> dict:
    return {"choices": choices or {"regulators": "dorothea", "context_scope": "per_cell_type"},
            "decisions": {k: {"value": v, "reason": r, "source": "data"} for k, (v, r) in decisions.items()},
            "contexts": contexts or [{"name": "all_cells", "subset_key": None, "subset_value": None}],
            "warnings": list(warnings), "blocked": []}


def _fake_row(tag, plan, facts, name="ds"):
    return {"schema": plan_ab.SCHEMA, "stage": "run", "tag": tag, "root": "lm2repro", "dataset": name,
            "status": "ok", "plans": {"tfs": plan, "notfs": plan}, "facts": facts, "file_mb": 1.0,
            "seconds": {"total": 1.0}, "peak_mb": 10.0}


def test_compare_attributes_each_change_to_the_pr_that_explains_it(tmp_path):
    base = {"force": (False, "no QC gate fails"), "tf_source": ("dorothea:human", "[regulators = dorothea] x"),
            "context_scope": ("per_cell_type", "[context_scope = per_cell_type] y"),
            "max_pct_mito_cell": (None, "no mitochondrial genes in the matrix: filter off")}
    ctx_main = [{"name": "ct=A", "subset_key": "ct", "subset_value": "A"},
                {"name": "ct=unknown", "subset_key": "ct", "subset_value": "unknown"}]
    ctx_new = ctx_main[:1]
    main = _plan({**base, "mito_warn": (35.0, "tissue 'adrenal gland' is naturally rich in mitochondrial RNA")},
                 contexts=ctx_main)
    new = _plan({**base, "force": (False, "gates failing: mito_fraction (median 30%)"),
                 "tf_source": ("none", "[regulators = all_genes] no TF list, and the organism field 'x' cannot "
                                       "be verified: no species-specific curated list"),
                 "max_pct_mito_cell": (None, "no mitochondrial genes in the matrix: filter off; 100% of the gene "
                                             "identifiers are Ensembl IDs and mitochondrial genes are found only "
                                             "by symbol (MT- prefix)")},
                contexts=ctx_new, warnings=["QC gate 'mito_fraction' fails: median 30%", "a brand-new warning"],
                choices={"regulators": "all_genes", "context_scope": "per_cell_type"})
    facts_main = {"organism": "human", "missing_label_values": None, "n_cell_types": 2}
    facts_new = {"organism": "human", "organism_unverified": "the organism field 'x' cannot be verified",
                 "missing_label_values": {"unknown": 300}, "n_cell_types": 1}
    for tag, plan, facts in (("main", main, facts_main), ("new", new, facts_new)):
        (tmp_path / "rows" / tag).mkdir(parents=True)
        (tmp_path / "rows" / tag / "lm2repro__ds.json").write_text(json.dumps(_fake_row(tag, plan, facts)))
    res = plan_ab.compare(tmp_path)
    entry = res["datasets"][0]
    got = {d["field"]: d["class"] for d in entry["variants"]["tfs"]["diffs"]}
    assert got["decisions.mito_warn.presence"] == "#161"
    assert got["decisions.force.reason"] == "#161"
    assert got["decisions.tf_source.value"] == "D-036" and got["choices.regulators"] == "D-036"
    assert got["contexts"] == "D-034"
    assert got["decisions.max_pct_mito_cell.reason"] == "#162"
    added = [d for d in entry["variants"]["tfs"]["diffs"] if d["field"] == "warnings.added"]
    assert {d["new"]: d["class"] for d in added} == {"QC gate 'mito_fraction' fails: median 30%": "#161",
                                                     "a brand-new warning": "UNEXPLAINED"}
    facts = {d["field"]: d["class"] for d in entry["facts"]}
    assert facts == {"facts.organism_unverified": "D-036", "facts.n_cell_types": "D-034"}
    assert res["registered"]["lm2repro"]["changed"] == ["ds"]
    md = (tmp_path / "COMPARE.md").read_text(encoding="utf-8")
    assert "C4 (EXP-20260925-LM-2) (`lm2repro`): 1 changed: `ds` (differ_executable; #161; #162; D-034; D-036; " \
           "UNEXPLAINED)" in md


# ---- classifier extended after EXP-20261025-GB-1 ran (its record, deviation 2026-10-25)
TYPES = ("{} cell types have >= 200 cells; the 4 largest are inferred separately (pick others in the interface or "
         "with --subset-key/--subset-value)")
META = ("metacells: the smallest context has {} cells -> ~{} metacells of 20; fewer than ~100 samples makes gene-gene "
        "statistics unstable (Bilous et al. 2024). Use single cells, pooled context or smaller metacells.")
COUNTS = {"A": 900, "B": 800, "unknown": 700, "C": 600, "D": 500, "E": 400}


def _ctx(*values):
    return [{"name": f"ct={v}", "subset_key": "ct", "subset_value": v} for v in values]


def _write_pair(out: Path, name: str, main: dict, new: dict, stage: str = "rows"):
    for tag, row in (("main", main), ("new", new)):
        if row is None:
            continue
        (out / stage / tag).mkdir(parents=True, exist_ok=True)
        (out / stage / tag / f"lm2repro__{name}.json").write_text(json.dumps(row), encoding="utf-8")


def _types_facts(enough: int, missing):
    return {"organism": "human", "cell_type_key": "ct", "n_cell_types_with_enough_cells": enough,
            "type_counts": dict(COUNTS), "missing_label_values": missing}


def test_d034_knock_on_warnings_are_attributed_by_a_check_on_the_rows_not_by_a_pattern(tmp_path):
    scope = {"context_scope": ("per_cell_type", "[context_scope = per_cell_type] y")}
    cases = {   # name: (main contexts, new contexts, main warnings, new warnings, main/new counts, missing labels)
        "both": (_ctx("A", "B", "unknown", "C"), _ctx("A", "B", "C", "D"),
                 [TYPES.format(6), META.format(600, 30)], [TYPES.format(5), META.format(500, 25)], (6, 5),
                 {"unknown": 700}),
        "removed_only": (_ctx("A", "B", "C", "D"), _ctx("A", "B", "C", "D"), [TYPES.format(5)], [], (5, 4),
                         {"unknown": 700}),
        "wrong_number": (_ctx("A"), _ctx("A"), [TYPES.format(7)], [TYPES.format(5)], (6, 5), {"unknown": 700}),
        "too_small_to_count": (_ctx("A"), _ctx("A"), [TYPES.format(6)], [TYPES.format(5)], (6, 5), {"unknown": 150}),
        "real_type_removed": (_ctx("A", "B", "C"), _ctx("A", "C", "D"), [META.format(600, 30)],
                              [META.format(500, 25)], (6, 6), {"unknown": 700}),
        "no_missing_labels": (_ctx("A"), _ctx("A"), [TYPES.format(6)], [TYPES.format(5)], (6, 5), {}),
    }
    for name, (cm, cn, wm, wn, (km, kn), missing) in cases.items():
        _write_pair(tmp_path, name,
                    _fake_row("main", _plan(scope, contexts=cm, warnings=wm), _types_facts(km, None), name),
                    _fake_row("new", _plan(scope, contexts=cn, warnings=wn), _types_facts(kn, missing), name))
    res = plan_ab.compare(tmp_path)
    got = {e["dataset"]: {(d["field"], (d["main"] or d["new"])[:12]): d["class"]
                          for d in e["variants"]["tfs"]["diffs"] if d["field"].startswith("warnings.")}
           for e in res["datasets"]}
    assert set(got["both"].values()) == {"D-034 knock-on"} and len(got["both"]) == 4
    assert got["removed_only"] == {("warnings.removed", "5 cell types"): "D-034 knock-on"}
    assert got["wrong_number"][("warnings.removed", "7 cell types")] == "UNEXPLAINED"
    assert got["wrong_number"][("warnings.added", "5 cell types")] == "D-034 knock-on"
    assert set(got["too_small_to_count"].values()) == {"UNEXPLAINED"}      # 150 < 200: the count cannot drop
    assert set(got["real_type_removed"].values()) == {"UNEXPLAINED"}       # 'B' is a cell type, not a missing label
    assert set(got["no_missing_labels"].values()) == {"UNEXPLAINED"}
    assert res["by_class"]["D-034 knock-on"]["datasets"] == ["lm2repro__both", "lm2repro__removed_only",
                                                             "lm2repro__wrong_number"]
    md = (tmp_path / "COMPARE.md").read_text(encoding="utf-8")
    assert "| D-034 knock-on | 3 |" in md and "`both` (differ_executable; D-034; D-034 knock-on)" in md
    for name in ("COMPARE.md", "compare.json"):       # LF on every OS, as the cluster writes them
        assert b"\r\n" not in (tmp_path / name).read_bytes()
        assert not (tmp_path / name).read_bytes().endswith(b"\n\n"), name     # no blank line at the end


def test_d036_fires_only_on_a_changed_organism_choice_or_warning_and_vote_text_is_its_own_class(tmp_path):
    def facts(organism, votes, sources, conflict=None):
        return {"organism": organism, "organism_votes": votes, "organism_sources": sources,
                "organism_conflict": conflict, "missing_label_values": None}

    src_main = [{"source": "metadata:uns", "value": "human", "weight": 3}]
    src_new = [{"source": "metadata:uns['organism']", "value": "human", "weight": 12}]
    tf = {"tf_source": ("dorothea:human", "[regulators = dorothea] organism human: curated TFs")}
    disagree = "Sources disagree on organism: {{'human': {}, 'mouse': 2}} - using 'human'."
    other = ("Organism is macaca mulatta: no curated TF list or reference network for this species ships with "
             "grnbench - provide a TF list (human orthologs are an approximation, regulatory edges are not always "
             "conserved).")
    plan_human = _plan(tf)
    cases = {
        "votes_only": (plan_human, plan_human, facts("human", {"human": 11}, src_main),
                       facts("human", {"human": 17}, src_new)),
        "species": (plan_human,
                    _plan({"tf_source": ("file", "[regulators = user_file] knowledge-base default")}, warnings=[other],
                          choices={"regulators": "user_file", "context_scope": "per_cell_type"}),
                    facts("human", {"human": 1}, src_main), facts("macaca mulatta", {"macaca mulatta": 12}, src_new)),
        "warning_only": (_plan(tf, warnings=[disagree.format(11)]), _plan(tf, warnings=[disagree.format(17)]),
                         facts("human", {"human": 11, "mouse": 2}, src_main, {"human": 11, "mouse": 2}),
                         facts("human", {"human": 17, "mouse": 2}, src_new, {"human": 17, "mouse": 2})),
        "conflict_alone": (plan_human, plan_human, facts("human", {"human": 11}, src_main, {"human": 11, "mouse": 2}),
                           facts("human", {"human": 17}, src_new, {"human": 17, "mouse": 2})),
    }
    for name, (pm, pn, fm, fn) in cases.items():
        _write_pair(tmp_path, name, _fake_row("main", pm, fm, name), _fake_row("new", pn, fn, name))
    res = plan_ab.compare(tmp_path)
    by = {e["dataset"]: e for e in res["datasets"]}
    trig = {k: e["variants"]["tfs"]["triggers"]["D-036"] for k, e in by.items()}
    assert trig == {"votes_only": False, "species": True, "warning_only": True, "conflict_alone": False}
    assert by["votes_only"]["state"] == "identical"
    assert {d["field"]: d["class"] for d in by["votes_only"]["facts"]} == {
        "facts.organism_sources": "D-036 vote text", "facts.organism_votes": "D-036 vote text"}
    species = {d["field"]: d["class"] for d in by["species"]["variants"]["tfs"]["diffs"]}
    assert species["choices.regulators"] == species["decisions.tf_source.value"] == "D-036"
    assert species["warnings.added"] == "D-036"
    assert {d["field"]: d["class"] for d in by["species"]["facts"]} == {
        "facts.organism": "D-036", "facts.organism_sources": "D-036", "facts.organism_votes": "D-036"}
    assert {d["class"] for d in by["warning_only"]["variants"]["tfs"]["diffs"]} == {"D-036"}
    assert {d["field"]: d["class"] for d in by["warning_only"]["facts"]}["facts.organism_conflict"] == "D-036"
    assert {d["field"]: d["class"] for d in by["conflict_alone"]["facts"]}["facts.organism_conflict"] == "UNEXPLAINED"
    assert res["by_class"]["D-036"]["datasets"] == ["lm2repro__species", "lm2repro__warning_only"]
    assert res["by_class"]["D-036 vote text"]["datasets"] == ["lm2repro__conflict_alone", "lm2repro__votes_only"]
    assert res["overall"]["unexplained"] == 1
    assert "| D-036 vote text | 2 |" in (tmp_path / "COMPARE.md").read_text(encoding="utf-8")


def _exec_ctx(name, warnings=(), x="a" * 64):
    return {"context": name, "status": "ok", "error": None, "seed": 42, "n_obs": 300, "n_vars": 100,
            "x_format": "csr", "x_dtype": "float32", "x_nnz": 1000, "x_sha256": x, "var_sha256": "v" * 64,
            "obs_sha256": "o" * 64, "steps": ["qc", "hvg"], "manifest_warnings": list(warnings)}


def _exec_row(tag, name, contexts=None, error=None, frame="line 71, in _stratified_indices"):
    row = {"schema": plan_ab.SCHEMA, "stage": "execute", "tag": tag, "root": "lm2repro", "dataset": name,
           "status": "error" if error else "ok", "replan_matches_row": True, "seed": 42,
           "seconds": {"total": 1.0}, "peak_mb": 10.0}
    if error:
        row.update(error_type=error[0], error=error[1], traceback_tail=[
            "Traceback (most recent call last):", f'  File "~/t/src/grnbench/pipeline.py", {frame}',
            "    quota = counts * (n_keep / len(labels))", f"{error[0]}: {error[1]}"])
    else:
        row["contexts"] = contexts
    return row


ENSEMBL = ("7% of the gene identifiers are Ensembl IDs and mitochondrial genes are found only by symbol (MT- "
           "prefix): none was found, so the per-cell mito filter removes no cell and the dataset mito gate "
           "always passes")


def _two_plans():     # the trees differ by one #162 reason note, so the dataset is listed with its execute rows
    return (_plan({"force": (False, "no QC gate fails")}),
            _plan({"force": (False, "no QC gate fails; " + ENSEMBL)}))


def test_execute_compares_run_time_warnings_and_attributes_the_162_ones(tmp_path):
    pm, pn = _two_plans()
    _write_pair(tmp_path, "ds", _fake_row("main", pm, {"organism": "human"}),
                _fake_row("new", pn, {"organism": "human"}))
    both = "a run-time warning both trees write"
    ensembl = ENSEMBL
    small = ("context ct == 'B' has 195 cells after cell QC and doublet removal (202 before), fewer than 200 cells, "
             "the minimum the planner uses for a per-cell-type context")
    _write_pair(tmp_path, "ds", _exec_row("main", "ds", [_exec_ctx("ct=A"), _exec_ctx("ct=B", [both])]),
                _exec_row("new", "ds", [_exec_ctx("ct=A", [ensembl]), _exec_ctx("ct=B", [both, small, "brand-new"])]),
                stage="exec")
    res = plan_ab.compare(tmp_path)
    ex = res["datasets"][0]["execute"]
    assert ex["contexts"] == []                                   # the matrices are the same
    assert [(w["context"], w["field"], w["class"]) for w in ex["manifest_warnings"]] == [
        ("ct=A", "warnings.added", "#162"), ("ct=B", "warnings.added", "UNEXPLAINED"),
        ("ct=B", "warnings.added", "#162")]
    o = res["overall"]
    assert o["matrices_differ"] == 0 and o["unexplained"] == 1   # an unexplained run-time warning is counted
    # the evidence for "identical" stays in compare.json: both trees' values for every shared context
    assert o["shared_contexts"] == 2 and o["shared_identical"] == 2
    sh = ex["shared"]
    assert sh["compared"] == 2 and sh["identical"] == 2 and [c["context"] for c in sh["contexts"]] == ["ct=A", "ct=B"]
    for c in sh["contexts"]:
        assert c["identical"] is True and c["main"] == c["new"]
        assert c["main"]["x_sha256"] == "a" * 64 and c["main"]["n_obs"] == 300 and c["main"]["status"] == "ok"
    md = (tmp_path / "COMPARE.md").read_text(encoding="utf-8")
    assert "- execute: every context identical" in md
    assert "- execute: 2 contexts in both trees compared, 2 identical" in md
    assert "  - `ct=A`: identical, 300 x 100, X aaaaaaaaaaaa, var_names vvvvvvvvvvvv, obs_names oooooooooooo" in md
    assert "run-time warnings that differ in shared contexts" in md and "brand-new [UNEXPLAINED]" in md
    assert md.endswith("\n") and not md.endswith("\n\n")         # no blank line at the end (git diff --check)


def _failed_ctx(name, error):
    return {"context": name, "status": "error", "error": error, "seed": 42}


def test_shared_contexts_whose_matrices_differ_are_counted_with_both_hashes(tmp_path):
    pm, pn = _two_plans()
    _write_pair(tmp_path, "ds", _fake_row("main", pm, {"organism": "human"}), _fake_row("new", pn, {"organism": "human"}))
    gone = "PrepError: every gene was filtered out of ct == 'D'"
    _write_pair(tmp_path, "ds", _exec_row("main", "ds", [_exec_ctx("ct=A"), _exec_ctx("ct=B"), _exec_ctx("ct=C"),
                                                         _failed_ctx("ct=D", gone), _failed_ctx("ct=E", gone)]),
                _exec_row("new", "ds", [_exec_ctx("ct=A"), _exec_ctx("ct=B", x="b" * 64), _failed_ctx("ct=D", gone),
                                        _failed_ctx("ct=E", gone + " (11 cells)")]), stage="exec")
    res = plan_ab.compare(tmp_path)
    ex = res["datasets"][0]["execute"]
    sh = ex["shared"]
    assert (sh["compared"], sh["identical"], sh["failed_both"]) == (4, 1, 1)   # A identical, D failed alike
    by = {c["context"]: c for c in sh["contexts"]}
    assert by["ct=B"]["identical"] is False and (by["ct=B"]["main"]["x_sha256"], by["ct=B"]["new"]["x_sha256"]) == (
        "a" * 64, "b" * 64)
    assert by["ct=D"]["identical"] is False and by["ct=D"]["failed_both"] is True and by["ct=D"]["main"]["error"] == gone
    assert by["ct=E"]["failed_both"] is False                     # both failed, but not alike: a difference
    assert {c["context"]: c["what"] for c in ex["contexts"]} == {"ct=B": "x_sha256", "ct=C": "only in main",
                                                                  "ct=E": "error"}
    o = res["overall"]
    assert (o["shared_contexts"], o["shared_identical"], o["shared_failed_both"], o["matrices_differ"]) == (4, 1, 1, 1)
    md = (tmp_path / "COMPARE.md").read_text(encoding="utf-8")
    assert "- execute: 4 contexts in both trees compared, 1 identical, 1 failed on both trees with the same error" in md
    assert "  - `ct=B`: differ in x_sha256 (main X aaaaaaaaaaaa, new X bbbbbbbbbbbb)" in md
    assert f"  - `ct=D`: failed on both trees with the same error: {gone}" in md
    assert "| matrices_differ | shared_contexts | shared_identical | shared_failed_both |" in md
    assert md.split("| **overall** |")[1].split("\n")[0].endswith("| 1 | 4 | 1 | 1 |")


def test_an_execute_error_on_one_tree_is_reported_with_what_the_other_tree_ran(tmp_path):
    pm, pn = _two_plans()
    for name in ("err", "half"):
        _write_pair(tmp_path, name, _fake_row("main", pm, {"organism": "human"}, name),
                    _fake_row("new", pn, {"organism": "human"}, name))
    _write_pair(tmp_path, "err", _exec_row("main", "err", error=("ZeroDivisionError", "division by zero")),
                _exec_row("new", "err", [_exec_ctx("ct=A"), _exec_ctx("ct=B")]), stage="exec")
    _write_pair(tmp_path, "half", _exec_row("main", "half", [_exec_ctx("ct=A")]), None, stage="exec")
    res = plan_ab.compare(tmp_path)
    # the plans differ by a #162 note only: nothing in the rows explains why one tree failed or has no row
    assert res["overall"]["unexplained"] == 2
    by = {e["dataset"]: e["execute"] for e in res["datasets"]}
    assert by["err"]["errors"]["main"]["type"] == "ZeroDivisionError"
    assert by["err"]["errors"]["main"]["where"].endswith("line 71, in _stratified_indices")
    assert by["err"]["ran"] == {"new": {"status": "ok", "contexts": ["ct=A", "ct=B"], "contexts_ok": 2}}
    assert by["half"]["missing"] == ["new"] and by["half"]["ran"]["main"]["contexts"] == ["ct=A"]
    assert by["err"]["status_diff"]["class"] == "UNEXPLAINED" and by["err"]["status_diff"]["failed"] == "main"
    assert by["err"]["status_diff"]["checks"]["d034_trigger"] is False
    assert by["half"]["status_diff"] == {"class": "UNEXPLAINED", "missing": ["new"],
                                         "why": "no execute row on new"}
    assert res["overall"]["execute_errors"] == 1 and res["overall"]["matrices_differ"] == 0
    md = (tmp_path / "COMPARE.md").read_text(encoding="utf-8")
    assert ("- execute: main failed: ZeroDivisionError: division by zero (File \"~/t/src/grnbench/pipeline.py\", "
            "line 71, in _stratified_indices); new ran: ok, contexts `ct=A`, `ct=B` (2 of 2 ok); the cleaned "
            "matrices are not compared [UNEXPLAINED]") in md
    assert ("- execute: new has no execute row; main ran: ok, contexts `ct=A` (1 of 1 ok); the cleaned matrices "
            "are not compared [UNEXPLAINED]") in md
    assert md.count("every context identical") == 0


def test_a_one_tree_execute_error_is_d034_only_when_the_rows_prove_the_empty_stratified_pool(tmp_path):
    """#169 on main: a context whose labels are all missing values, subsampled stratified by that column, has an
    empty pool and divides by zero in ``_stratified_indices``. D-034 removes such contexts. The status difference
    is D-034 only when every link of that chain is in the rows; break one and it is UNEXPLAINED."""
    counts = {"A": 900, "B": 800, "unknown": 5000}
    zero = ("ZeroDivisionError", "division by zero")

    def facts(missing=True):
        return {"organism": "human", "cell_type_key": "ct", "type_counts": dict(counts),
                "missing_label_values": {"unknown": 5000} if missing else {}}

    def plan(contexts, n=1000, mode="stratified", key="ct"):
        return _plan({"subsample_cells": (n, "[subsample = stratified] keep every cell type's share"),
                      "subsample_mode": (mode, "x"), "stratify_key": (key, "cell-type column 'ct'")},
                     contexts=contexts)

    ok_new = [_exec_ctx("ct=A"), _exec_ctx("ct=B")]
    pooled = {"name": "all_cells", "subset_key": None, "subset_value": None}   # its pool is not provably non-empty
    cases = {   # name: (main plan, new plan, main facts, main exec row, new exec row)
        "empty_pool": (plan(_ctx("unknown", "A", "B")), plan(_ctx("A", "B")), facts(),
                       _exec_row("main", "x", error=zero), _exec_row("new", "x", ok_new)),
        "new_failed": (plan(_ctx("unknown", "A", "B")), plan(_ctx("A", "B")), facts(),
                       _exec_row("main", "x", [_exec_ctx("ct=unknown"), *ok_new]), _exec_row("new", "x", error=zero)),
        "real_type_removed": (plan(_ctx("C", "A", "B")), plan(_ctx("A", "B")), facts(),
                              _exec_row("main", "x", error=zero), _exec_row("new", "x", ok_new)),
        "main_keeps_the_label": (plan(_ctx("unknown", "A", "B")), plan(_ctx("A", "B")), facts(missing=False),
                                 _exec_row("main", "x", error=zero), _exec_row("new", "x", ok_new)),
        "below_subsample": (plan(_ctx("unknown", "A", "B"), n=6000), plan(_ctx("A", "B"), n=6000), facts(),
                            _exec_row("main", "x", error=zero), _exec_row("new", "x", ok_new)),
        "random_subsample": (plan(_ctx("unknown", "A", "B"), mode="random"), plan(_ctx("A", "B"), mode="random"),
                             facts(), _exec_row("main", "x", error=zero), _exec_row("new", "x", ok_new)),
        "other_error": (plan(_ctx("unknown", "A", "B")), plan(_ctx("A", "B")), facts(),
                        _exec_row("main", "x", error=("ValueError", "bad")), _exec_row("new", "x", ok_new)),
        "other_frame": (plan(_ctx("unknown", "A", "B")), plan(_ctx("A", "B")), facts(),
                        _exec_row("main", "x", error=zero, frame="line 9, in _normalise"),
                        _exec_row("new", "x", ok_new)),
        "new_context_failed": (plan(_ctx("unknown", "A", "B")), plan(_ctx("A", "B")), facts(),
                               _exec_row("main", "x", error=zero),
                               _exec_row("new", "x", [_exec_ctx("ct=A"), _exec_ctx("ct=B") | {"status": "error"}])),
        "same_error_on_both": (plan(_ctx("unknown", "A", "B")), plan(_ctx("A", "B")), facts(),
                               _exec_row("main", "x", error=zero), _exec_row("new", "x", error=zero)),
        "pooled_context_kept": (plan(_ctx("unknown", "A") + [pooled]), plan(_ctx("A") + [pooled]), facts(),
                                _exec_row("main", "x", error=zero),
                                _exec_row("new", "x", [_exec_ctx("ct=A"), _exec_ctx("all_cells")])),
    }
    for name, (pm, pn, fm, em, en) in cases.items():
        _write_pair(tmp_path, name, _fake_row("main", pm, fm, name), _fake_row("new", pn, facts(), name))
        _write_pair(tmp_path, name, em | {"dataset": name}, en | {"dataset": name}, stage="exec")
    res = plan_ab.compare(tmp_path)
    st = {e["dataset"]: e["execute"].get("status_diff") for e in res["datasets"]}
    assert st["empty_pool"]["class"] == "D-034" and all(st["empty_pool"]["checks"].values())
    assert st["empty_pool"]["failed"] == "main" and st["empty_pool"]["removed_contexts"] == [
        {"context": "ct=unknown", "cells": 5000}]
    failed_check = {"new_failed": "failing_tree_is_main", "real_type_removed": "removed_contexts_are_missing_labels",
                    "main_keeps_the_label": "removed_contexts_are_missing_labels",
                    "below_subsample": "removed_context_above_subsample",
                    "random_subsample": "stratified_on_the_subset_column",
                    "other_error": "error_is_empty_stratified_pool", "other_frame": "error_is_empty_stratified_pool",
                    "new_context_failed": "other_tree_ran_every_context",
                    "pooled_context_kept": "shared_contexts_are_labelled_groups"}
    for name, check in failed_check.items():
        assert st[name]["class"] == "UNEXPLAINED", name
        assert st[name]["checks"][check] is False, name
    assert st["same_error_on_both"] is None              # no A/B difference in status; nothing is compared
    assert res["overall"]["unexplained"] == len(failed_check)
    assert res["overall"]["execute_errors"] == len(cases)
    md = (tmp_path / "COMPARE.md").read_text(encoding="utf-8")
    block = md.split("### `lm2repro/empty_pool`")[1].split("###")[0]
    assert "the cleaned matrices are not compared [D-034]" in block
    assert ("the contexts only main runs, `ct=unknown` (5000 cells), are missing-label groups that D-034 removes; "
            "its plan subsamples 1000 cells stratified by `ct`, so their stratified pool is empty: the "
            "ZeroDivisionError in `_stratified_indices`") in block
    block = md.split("### `lm2repro/below_subsample`")[1].split("###")[0]
    assert "[UNEXPLAINED]" in block and "failed checks: removed_context_above_subsample" in block


# ---- LD review of #170: compare never overwrites a valid result with an empty one
RESULT = REPO / "benchmarks" / "results" / "EXP-20261025-GB-1"


def _hashes(out: Path) -> dict[str, str]:
    import hashlib

    return {p.relative_to(out).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(out.rglob("*")) if p.is_file()}


def _seed_portable_result(out: Path) -> dict[str, str]:
    """A copy of the committed portable result (compare.json, COMPARE.md, the commits) without rows/ and exec/."""
    out.mkdir(parents=True, exist_ok=True)
    for name in ("compare.json", "COMPARE.md", "CODE_COMMIT_main", "CODE_COMMIT_new"):
        shutil.copyfile(RESULT / name, out / name)
    return _hashes(out)


def test_compare_without_run_rows_fails_before_writing_and_keeps_the_result(tmp_path, capsys):
    out = tmp_path / "portable"
    before = _seed_portable_result(out)
    rc = plan_ab.main(["compare", "--out", str(out)])
    err = capsys.readouterr().err
    assert rc != 0
    assert _hashes(out) == before                     # compare.json and COMPARE.md byte-identical, nothing added
    assert "no run rows" in err and "rows/main" in err and "rows/new" in err
    assert "stay on the HPC" in err and "nothing was written" in err
    with pytest.raises(plan_ab.NoComparableRows):
        plan_ab.compare(out)
    assert _hashes(out) == before


def test_compare_with_rows_for_one_tag_only_fails_before_writing(tmp_path, capsys):
    out = tmp_path / "portable"
    _write_pair(out, "ds", _fake_row("main", _plan({}), {"organism": "human"}), None)
    before = _seed_portable_result(out)
    rc = plan_ab.main(["compare", "--out", str(out)])
    err = capsys.readouterr().err
    assert rc != 0
    assert _hashes(out) == before
    assert "rows/new" in err and "found under rows/: main" in err
    # a mistyped tag is the same failure: rows exist, but not for the requested pair
    rc = plan_ab.main(["compare", "--out", str(out), "--tag-new", "same"])
    err = capsys.readouterr().err
    assert rc != 0 and "rows/same" in err
    assert _hashes(out) == before
