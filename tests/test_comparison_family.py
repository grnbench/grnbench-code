"""The Holm family is frozen when a run is planned, not read from the code at report time.

Audit 2026-09-27 section 7.13: appending one pair to ``real_bench.DECLARED_PAIRS`` and regenerating a
registered report changed its ``p_Holm``. These tests pin the fix for both runners and for
``texreport``: the plan step records the family (with a sha256) in the task manifest, the run step
pins it in RUN_CONFIG.json, and reports use the recorded family, saying so loudly when the code
declares a different one. Runs planned before the fix fall back to the code and say that once.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
import candidate_study as cs  # noqa: E402
import real_bench as rb  # noqa: E402

from grnbench import declared_pairs as dp  # noqa: E402
from grnbench import texreport  # noqa: E402
from grnbench.eval import family as fam  # noqa: E402

FALLBACK = "family not recorded at plan time; using the code's current declaration"
DIFFERS = "differs from the code's current declaration"
MATCHES = "matches the code's declaration"
APPLIED = "using the recorded pairs, metrics, arms"
ADDED = "added after the run started"


# ----------------------------------------------------------------------------- real_bench

def _real_tasks(n=6):
    return [{"id": f"cxg__d{i}", "path": f"~/data/d{i}/data.h5ad", "kind": "cellxgene",
             "truth": {"organism": "human"}} for i in range(n)]


def _real_rows(out: Path, n=6) -> None:
    rng = np.random.default_rng(0)
    rows = out / "rows"
    rows.mkdir(parents=True, exist_ok=True)
    for i in range(n):
        base, lift = 1.2 + rng.normal(0, .05), .2 + rng.normal(0, .03)
        row = {"task": f"cxg__d{i}", "scenario": "real_cellxgene", "error": None, "status": "completed",
               "truth": json.dumps({"organism": "human"}), "reference_edges": 100}
        for arm in ("auto", "baseline"):
            for metric, scale in (("auprc_ratio", 1.0), ("epr", 2.0)):
                row[f"m_pearson_signed_{arm}_{metric}"] = scale * base
                row[f"m_pearson_motif_{arm}_{metric}"] = scale * (base + lift)
                row[f"m_motif_prior_{arm}_{metric}"] = scale * (base + lift / 2 + rng.normal(0, .02))
            for m in ("pearson_signed", "pearson_motif", "motif_prior"):
                row[f"m_{m}_{arm}_seconds"] = 1.0
        (rows / f"cxg__d{i}.json").write_text(json.dumps(row), encoding="utf-8")


def _planned_real_run(tmp_path, monkeypatch) -> Path:
    """real_bench plan + run (task execution stubbed) + rows: what a registered run leaves behind."""
    out = tmp_path / "EXP-TEST"
    monkeypatch.setattr(rb, "make_tasks", lambda root: _real_tasks())
    assert rb.main(["plan", "--data-root", str(tmp_path), "--out", str(out / "real_tasks.json")]) == 0
    monkeypatch.setattr(rb, "keep_awake", lambda: None)
    monkeypatch.setattr(rb, "_run_and_save", lambda job: (job[0]["id"], "completed", "stub"))
    assert rb.main(["run", "--tasks", str(out / "real_tasks.json"), "--out", str(out),
                    "--workroot", str(tmp_path / "work")]) == 0
    _real_rows(out)
    return out


def _holm_lines(text: str) -> list[str]:
    return [l for l in text.splitlines() if "Holm over" in l or l.startswith("| pearson_motif |")]


def test_plan_records_the_declared_family_with_its_hash(tmp_path, monkeypatch):
    out = _planned_real_run(tmp_path, monkeypatch)
    manifest = json.loads((out / "real_tasks.json").read_text(encoding="utf-8"))
    family = manifest["comparison_family"]
    assert family["pairs"] == [list(p) for p in rb.DECLARED_PAIRS]
    assert family["metrics"] == ["auprc_ratio", "epr"] and family["arms"] == ["auto", "baseline"]
    assert family["correction"] == "holm" and family["family_size"] == 2 * len(rb.DECLARED_PAIRS)
    assert family["direction"] == "both_directions_one_sided"
    assert "A > B and B > A" in family["description"]["direction"]
    assert len(manifest["comparison_family_sha256"]) == 64
    # the run pins the same family in its immutable, hashed RUN_CONFIG.json
    config = json.loads((out / "RUN_CONFIG.json").read_text(encoding="utf-8"))["scientific_config"]
    assert config["comparison_family"] == family
    assert config["comparison_family_sha256"] == manifest["comparison_family_sha256"]
    # a run planned before this change resumes: its RUN_CONFIG.json payload must not move
    legacy = rb.ensure_run_config(tmp_path / "legacy", {"tasks_sha256": "abc"}, runner="real_bench",
                                  scientific_config={"models": ["clr"]})
    assert legacy["scientific_config"] == {"models": ["clr"]}


def test_a_wording_edit_keeps_the_hash_and_raises_no_warning(tmp_path, monkeypatch, capsys):
    """Descriptive text is recorded but not hashed: rewording it later must not flag older runs."""
    out = _planned_real_run(tmp_path, monkeypatch)
    before = rb.report(out)
    capsys.readouterr()
    reworded = rb.declared_family()
    reworded["description"] = {k: "reworded: " + v for k, v in reworded["description"].items()}
    assert reworded != rb.declared_family()
    assert fam.family_sha256(reworded) == fam.family_sha256(rb.declared_family())
    monkeypatch.setattr(rb, "declared_family", lambda: reworded)
    assert rb.report(out) == before
    err = capsys.readouterr().err
    assert DIFFERS not in err and FALLBACK not in err


@pytest.mark.parametrize("field, change", [
    ("name", lambda f: "real_bench.RENAMED"),
    ("pairs", lambda f: f["pairs"] + [["motif_prior", "pearson_signed"]]),
    ("pairs", lambda f: [list(reversed(p)) for p in f["pairs"]]),
    ("metrics", lambda f: f["metrics"][:1]),
    ("arms", lambda f: f["arms"][:1]),
    ("family_size", lambda f: f["family_size"] + 2),
])
def test_a_changed_pair_metric_or_arm_changes_the_hash_and_warns(tmp_path, capsys, field, change):
    """What a report applies from the record: it warns, names the field, and uses the record."""
    recorded = rb.declared_family()
    current = {**recorded, field: change(recorded)}
    assert fam.family_sha256(current) != fam.family_sha256(recorded)
    assert fam.resolve_family(recorded, current, where=tmp_path) is recorded
    err = capsys.readouterr().err
    assert err.count(DIFFERS) == 1 and f"in {field}" in err and APPLIED in err


@pytest.mark.parametrize("field, change", [
    ("direction", lambda f: "a_gt_b_only"),
    ("unit", lambda f: "context"),
    ("test", lambda f: "wilcoxon"),
    ("correction", lambda f: "bonferroni"),
    ("holm_scope", lambda f: "per_metric"),
])
def test_a_recorded_family_this_code_cannot_compute_is_refused(tmp_path, field, change):
    """Test, correction, direction, unit and Holm scope say what the code computes: a record that
    asks for something else stops the report (warning text, then no silent recomputation)."""
    recorded = rb.declared_family()
    current = {**recorded, field: change(recorded)}
    assert fam.family_sha256(current) != fam.family_sha256(recorded)
    with pytest.raises(ValueError, match=f"{DIFFERS}.* in {field}.*cannot apply the recorded family"):
        fam.resolve_family(recorded, current, where=tmp_path)


def test_a_renamed_declaration_is_reported_as_differs_not_as_unrecorded(tmp_path, monkeypatch, capsys):
    """A run folder that holds a record never prints the "not recorded" fallback."""
    out = _planned_real_run(tmp_path, monkeypatch)
    before = rb.report(out)
    capsys.readouterr()
    renamed = dict(rb.declared_family(), name="real_bench.DECLARED_PAIRS_V2")
    monkeypatch.setattr(rb, "declared_family", lambda: renamed)
    assert rb.report(out) == before
    err = capsys.readouterr().err
    assert FALLBACK not in err and err.count(DIFFERS) == 1 and "in name" in err


def test_editing_only_the_name_of_a_recorded_family_is_refused(tmp_path, monkeypatch):
    out = _planned_real_run(tmp_path, monkeypatch)
    path = out / "real_tasks.json"
    manifest = json.loads(path.read_text(encoding="utf-8"))
    manifest["comparison_family"]["name"] = "something.else"
    path.write_text(json.dumps(manifest), encoding="utf-8")
    with pytest.raises(ValueError, match="comparison family hash mismatch"):
        rb.load_task_manifest(path)


def test_reports_apply_the_recorded_metrics_and_arms(tmp_path, monkeypatch, capsys):
    """Metrics and arms come from the record too: dropping EPR or the baseline arm from the code
    after the run leaves REPORT_REAL.md and the LaTeX tables as they were."""
    out = _planned_real_run(tmp_path, monkeypatch)
    before = rb.report(out)
    texreport.build_report(str(out), exp="EXP-TEST", out=tmp_path / "a", compile_pdf=False)
    capsys.readouterr()
    monkeypatch.setattr(dp, "METRICS", ("auprc_ratio",))      # the code declares the family in grnbench.declared_pairs
    monkeypatch.setattr(dp, "MODEL_ARMS", ("auto",))
    assert rb.report(out) == before
    assert "#### Declared comparisons, EPR, baseline pipeline" in before
    texreport.build_report(str(out), exp="EXP-TEST", out=tmp_path / "b", compile_pdf=False)
    for rel in ("values.tex", "tables/comparisons_epr_baseline.tex", "tables/comparisons_auprc_ratio_auto.tex"):
        assert (tmp_path / "a" / rel).read_text(encoding="utf-8") == (tmp_path / "b" / rel).read_text(encoding="utf-8")
    err = capsys.readouterr().err
    assert err.count(DIFFERS) == 1 and "in metrics, arms" in err and APPLIED in err


def test_texreport_configuration_states_the_recorded_arms(tmp_path, monkeypatch):
    """LD review of #175: the configuration table states the arms the statistics used (the run's
    recorded family), not the arms the code declares now."""
    out = _planned_real_run(tmp_path, monkeypatch)
    texreport.build_report(str(out), exp="EXP-TEST", out=tmp_path / "a", compile_pdf=False)
    monkeypatch.setattr(texreport, "ARMS", ("auto",))
    monkeypatch.setattr(dp, "MODEL_ARMS", ("auto",))
    texreport.build_report(str(out), exp="EXP-TEST", out=tmp_path / "b", compile_pdf=False)
    for rel in ("values.tex", "tables/comparisons_auprc_ratio_baseline.tex", "tables/comparisons_epr_baseline.tex"):
        assert (tmp_path / "a" / rel).read_text(encoding="utf-8") == (tmp_path / "b" / rel).read_text(encoding="utf-8")
    config = (tmp_path / "b" / "tables" / "configuration.tex").read_text(encoding="utf-8")
    assert "arms & auto, baseline \\\\" in config


def test_a_tampered_family_is_refused(tmp_path, monkeypatch):
    out = _planned_real_run(tmp_path, monkeypatch)
    path = out / "real_tasks.json"
    manifest = json.loads(path.read_text(encoding="utf-8"))
    manifest["comparison_family"]["pairs"].append(["motif_prior", "pearson_signed"])
    path.write_text(json.dumps(manifest), encoding="utf-8")
    with pytest.raises(ValueError, match="comparison family hash mismatch"):
        rb.load_task_manifest(path)


def test_portable_manifest_keeps_the_family(tmp_path, monkeypatch):
    out = _planned_real_run(tmp_path, monkeypatch)
    payload = rb.portable_task_manifest(out / "real_tasks.json", tmp_path / "portable.json")
    _, meta = rb.load_task_manifest(tmp_path / "portable.json")
    source = json.loads((out / "real_tasks.json").read_text(encoding="utf-8"))
    assert payload["comparison_family_sha256"] == source["comparison_family_sha256"]
    assert meta["comparison_family"] == source["comparison_family"]


def test_real_bench_report_uses_the_family_frozen_at_plan_time(tmp_path, monkeypatch, capsys):
    """The audit's reproduction: one pair appended to the code after the run must not move p_Holm."""
    out = _planned_real_run(tmp_path, monkeypatch)
    before = rb.report(out)
    assert "Holm over 4 directed hypotheses" in before
    assert capsys.readouterr().err.count(MATCHES) == 1     # a recorded run says it is recorded
    monkeypatch.setattr(dp, "DECLARED_PAIRS", dp.DECLARED_PAIRS + [("motif_prior", "pearson_signed")])
    after = rb.report(out)
    assert after == before
    assert _holm_lines(after) == _holm_lines(before)
    err = capsys.readouterr().err
    assert err.count(DIFFERS) == 1 and "in pairs, family_size" in err and APPLIED in err


def test_texreport_uses_the_family_frozen_at_plan_time(tmp_path, monkeypatch, capsys):
    out = _planned_real_run(tmp_path, monkeypatch)
    texreport.build_report(str(out), exp="EXP-TEST", out=tmp_path / "a", compile_pdf=False)
    monkeypatch.setattr(dp, "DECLARED_PAIRS", dp.DECLARED_PAIRS + [("motif_prior", "pearson_signed")])
    texreport.build_report(str(out), exp="EXP-TEST", out=tmp_path / "b", compile_pdf=False)
    for rel in ("values.tex", "tables/comparisons_auprc_ratio_auto.tex", "tables/comparisons_epr_baseline.tex"):
        assert (tmp_path / "a" / rel).read_text(encoding="utf-8") == (tmp_path / "b" / rel).read_text(encoding="utf-8")
    family = texreport.macro_name("family", "auprc_ratio", "auto")
    assert "\\newcommand{\\" + family + "}{4}" in (tmp_path / "b" / "values.tex").read_text(encoding="utf-8")
    assert capsys.readouterr().err.count(DIFFERS) == 1


def test_run_config_and_manifest_that_disagree_stop_the_report(tmp_path, monkeypatch):
    out = _planned_real_run(tmp_path, monkeypatch)
    path = out / "real_tasks.json"
    manifest = json.loads(path.read_text(encoding="utf-8"))
    tasks, meta = rb.load_task_manifest(path)
    family = dict(manifest["comparison_family"], pairs=[["pearson_motif", "motif_prior"]], family_size=2)
    rb.write_task_manifest(path, tasks, task_type=meta["task_type"], comparison_family=family)
    with pytest.raises(ValueError, match="recorded differently"):
        rb.report(out)


def test_unrecorded_family_falls_back_to_the_code_and_says_so_once(tmp_path, capsys):
    """Runs planned before this change (legacy task list, no RUN_CONFIG family): today's output."""
    out = tmp_path / "EXP-LEGACY"
    _real_rows(out)
    (out / "tasks.json").write_text(json.dumps(_real_tasks()), encoding="utf-8")
    text = rb.report(out)
    df = pd.DataFrame([json.loads(p.read_text(encoding="utf-8")) for p in sorted((out / "rows").glob("*.json"))])
    assert "\n".join(rb.models_section(df)) in text
    texreport.build_report(str(out), exp="EXP-LEGACY", out=tmp_path / "latex", compile_pdf=False)
    err = capsys.readouterr().err
    assert err.count(FALLBACK) == 1        # real_bench report + its LaTeX report: said once


# ----------------------------------------------------------------------------- candidate_study

def _confirm_rows(out: Path) -> None:
    base = dict(cs.BASELINE)
    rows = out / "rows"
    rows.mkdir(parents=True, exist_ok=True)
    for i in range(6):
        cands = [
            {"name": "baseline", "source": "baseline", "choices": base, "eval_mean": 1.30 + 0.01 * i,
             "sel_mean": 1.30, "edge_stability": 0.5, "depth_leakage": 0.1, "batch_leakage": 0.0},
            {"name": "batch=center_per_batch", "source": "engine", "choices": {**base, "batch": "center_per_batch"},
             "eval_mean": 1.10 + 0.02 * (i % 3), "sel_mean": 1.10, "edge_stability": 0.9,
             "depth_leakage": 0.0, "batch_leakage": 0.0},
            {"name": "base+batch=combat", "source": "variant", "choices": {**base, "batch": "combat"},
             "eval_mean": 1.35 + 0.03 * (i % 2), "sel_mean": 1.4, "edge_stability": 0.1,
             "depth_leakage": 0.5, "batch_leakage": 0.0},
        ]
        row = {"task": f"d{i}__clean", "dataset": f"d{i}", "condition": "clean", "seed": 0, "error": None,
               "candidates": cands}
        (rows / f"d{i}__clean.json").write_text(json.dumps(row), encoding="utf-8")


def _cs_tasks():
    return [{"id": f"d{i}__clean", "dataset": f"d{i}", "condition": "clean", "path": f"~/d{i}.h5ad",
             "truth": {"organism": "human"}, "seed": 0} for i in range(6)]


def test_candidate_study_plan_records_the_confirm_family_and_run_reads_it(tmp_path, monkeypatch):
    out = tmp_path / "EXP-CS"
    monkeypatch.setattr(cs, "make_tasks", lambda root, conds, n: _cs_tasks())
    assert cs.main(["plan", "--data-root", str(tmp_path), "--out", str(out / "tasks.json")]) == 0
    tasks, meta = rb.load_task_manifest(out / "tasks.json")
    assert tasks == _cs_tasks()
    family = meta["comparison_family"]
    assert family["pairs"] == [list(p) for p in cs.CONFIRM_FAMILY]
    assert family["arms"] == ["baseline", "noref_shipped", "ref_geneset_preserving"]   # used by the pairs
    assert family["metrics"] == ["eval_mean"]
    assert family["correction"] == "holm" and family["family_size"] == 2 * len(cs.CONFIRM_FAMILY)
    seen = []
    monkeypatch.setattr(cs, "keep_awake", lambda: None)
    monkeypatch.setattr(cs, "_run_and_save", lambda job: seen.append(job[0]) or (job[0]["id"], "stub"))
    assert cs.main(["run", "--tasks", str(out / "tasks.json"), "--out", str(out),
                    "--workroot", str(tmp_path / "work")]) == 0
    assert seen == _cs_tasks()
    config = json.loads((out / "RUN_CONFIG.json").read_text(encoding="utf-8"))
    assert config["runner"] == "candidate_study"
    assert config["scientific_config"]["comparison_family"] == family


def test_confirm_reads_the_family_from_run_config_when_tasks_json_is_not_committed(tmp_path, monkeypatch,
                                                                                   capsys):
    """-repro folders commit RUN_CONFIG.json (hashes only) but not tasks.json (data paths)."""
    out = tmp_path / "EXP-CS-repro"
    monkeypatch.setattr(cs, "make_tasks", lambda root, conds, n: _cs_tasks())
    manifest = tmp_path / "elsewhere" / "tasks.json"
    assert cs.main(["plan", "--data-root", str(tmp_path), "--out", str(manifest)]) == 0
    monkeypatch.setattr(cs, "keep_awake", lambda: None)
    monkeypatch.setattr(cs, "_run_and_save", lambda job: (job[0]["id"], "stub"))
    assert cs.main(["run", "--tasks", str(manifest), "--out", str(out), "--workroot", str(tmp_path / "w")]) == 0
    _confirm_rows(out)
    expected = cs.confirm_report(out)
    monkeypatch.setattr(cs, "CONFIRM_FAMILY", cs.CONFIRM_FAMILY + [("noref_shipped", "ref_geneset_preserving")])
    assert cs.confirm_report(out) == expected
    err = capsys.readouterr().err
    assert err.count(DIFFERS) == 1 and FALLBACK not in err


def test_confirm_uses_the_family_frozen_at_plan_time(tmp_path, monkeypatch, capsys):
    out = _planned_cs_run(tmp_path, monkeypatch)
    cs.confirm_report(out)
    before = (out / "CONFIRM.json").read_text(encoding="utf-8")
    capsys.readouterr()
    monkeypatch.setattr(cs, "CONFIRM_FAMILY", cs.CONFIRM_FAMILY + [("noref_shipped", "ref_geneset_preserving")])
    cs.confirm_report(out)
    assert (out / "CONFIRM.json").read_text(encoding="utf-8") == before
    assert len(json.loads(before)["clean"]) == 2
    assert capsys.readouterr().err.count(DIFFERS) == 1


def _planned_cs_run(tmp_path, monkeypatch) -> Path:
    """candidate_study plan + run (task execution stubbed) + rows: what a registered run leaves behind."""
    out = tmp_path / "EXP-CS"
    monkeypatch.setattr(cs, "make_tasks", lambda root, conds, n: _cs_tasks())
    assert cs.main(["plan", "--data-root", str(tmp_path), "--out", str(out / "tasks.json")]) == 0
    monkeypatch.setattr(cs, "keep_awake", lambda: None)
    monkeypatch.setattr(cs, "_run_and_save", lambda job: (job[0]["id"], "stub"))
    assert cs.main(["run", "--tasks", str(out / "tasks.json"), "--out", str(out),
                    "--workroot", str(tmp_path / "work")]) == 0
    _confirm_rows(out)
    return out


def test_an_arm_defined_later_but_outside_the_pairs_changes_nothing(tmp_path, monkeypatch, capsys):
    """The record holds the arms its pairs use, not every rule the code defines."""
    out = _planned_cs_run(tmp_path, monkeypatch)
    before = cs.confirm_report(out)
    sha = fam.family_sha256(cs.confirm_family())
    assert MATCHES in capsys.readouterr().err
    monkeypatch.setattr(cs, "CONFIRM_ARMS", {**cs.CONFIRM_ARMS, "unrelated_rule": lambda r: "baseline"})
    assert fam.family_sha256(cs.confirm_family()) == sha
    assert cs.confirm_report(out) == before
    err = capsys.readouterr().err
    assert DIFFERS not in err and FALLBACK not in err


def test_confirm_refuses_a_recorded_endpoint_it_does_not_compute(tmp_path, monkeypatch):
    """confirm's endpoint is computed by the code, not taken from the record: when the recorded
    endpoint and the code's differ, the report is refused, not recomputed on the code's endpoint."""
    out = _planned_cs_run(tmp_path, monkeypatch)
    other = dict(cs.confirm_family(), metrics=["pair_eval_mean"])
    monkeypatch.setattr(cs, "confirm_family", lambda: other)
    with pytest.raises(ValueError, match=f"{DIFFERS}.* in metrics.*cannot apply the recorded family"):
        cs.confirm_report(out)


def test_confirm_without_a_recorded_family_matches_the_code_and_says_so(tmp_path, capsys):
    out = tmp_path / "EXP-CS-LEGACY"          # e.g. a -repro folder: no tasks.json committed
    _confirm_rows(out)
    body = cs.confirm_report(out)
    rows = [json.loads(p.read_text(encoding="utf-8")) for p in sorted((out / "rows").glob("*.json"))]
    _, table = cs.confirm(rows, "clean")
    assert table in body
    assert capsys.readouterr().err.count(FALLBACK) == 1


# ------------------------------------------------- B1 (LM's review of #175): only the pinned family counts

def test_confirm_refuses_a_family_written_into_a_legacy_manifest_after_the_run(tmp_path, capsys):
    """C7's folder has a plain-list tasks.json and no RUN_CONFIG.json. Rewriting the manifest with a
    family later must not turn that family into one "recorded at plan time" (it moved C7's p-value)."""
    out = tmp_path / "EXP-CS-LEGACY"
    _confirm_rows(out)
    (out / "tasks.json").write_text(json.dumps(_cs_tasks()), encoding="utf-8")
    committed = cs.confirm_report(out)                      # the documented fallback: the code's family
    assert capsys.readouterr().err.count(FALLBACK) == 1
    one_pair = dict(cs.confirm_family(), pairs=[list(cs.CONFIRM_FAMILY[0])],
                    arms=list(cs.CONFIRM_FAMILY[0]), family_size=2)
    rb.write_task_manifest(out / "tasks.json", _cs_tasks(), task_type="candidate_study",
                           comparison_family=one_pair)
    with pytest.raises(ValueError, match=ADDED) as refused:
        cs.confirm_report(out)
    assert "tasks.json" in str(refused.value) and "RUN_CONFIG.json" in str(refused.value)
    assert (out / "CONFIRM.md").read_text(encoding="utf-8") == committed        # nothing was rewritten


def _real_run_pinned_without_a_family(tmp_path):
    """EXP-20261022-GB-1's shape: planned and pinned before families were recorded."""
    out = tmp_path / "EXP-PINNED-WITHOUT"
    out.mkdir()
    tasks = _real_tasks()
    meta = rb.write_task_manifest(out / "real_tasks.json", tasks, task_type="real")
    rb.ensure_run_config(out, meta, runner="real_bench", scientific_config={"models": ["pearson_signed"]})
    config = json.loads((out / "RUN_CONFIG.json").read_text(encoding="utf-8"))["scientific_config"]
    assert "comparison_family" not in config
    _real_rows(out)
    return out, tasks


def test_reports_refuse_a_family_added_to_a_run_pinned_without_one(tmp_path, capsys):
    out, tasks = _real_run_pinned_without_a_family(tmp_path)
    committed = rb.report(out)                              # the documented fallback
    assert capsys.readouterr().err.count(FALLBACK) == 1
    one_pair = dict(rb.declared_family(), pairs=[list(rb.DECLARED_PAIRS[0])], family_size=2)
    rb.write_task_manifest(out / "real_tasks.json", tasks, task_type="real", comparison_family=one_pair)
    with pytest.raises(ValueError, match=ADDED) as refused:
        rb.report(out)
    assert "real_tasks.json" in str(refused.value) and "RUN_CONFIG.json" in str(refused.value)
    with pytest.raises(ValueError, match=ADDED):
        texreport.build_report(str(out), exp="EXP-TEST", out=tmp_path / "latex", compile_pdf=False)
    assert "Holm over 4 directed hypotheses" in committed and "Holm over 2" not in committed


def test_a_family_in_an_external_tasks_manifest_is_not_a_way_round(tmp_path):
    """Not even the code's own family: it would be announced as recorded at plan time, which is false."""
    out, tasks = _real_run_pinned_without_a_family(tmp_path)
    external = tmp_path / "elsewhere" / "tasks.json"
    external.parent.mkdir()
    rb.write_task_manifest(external, tasks, task_type="real", comparison_family=rb.declared_family())
    with pytest.raises(ValueError, match=ADDED):
        rb.report(out, external)


def test_an_external_manifest_that_matches_the_pinned_family_is_accepted(tmp_path, monkeypatch, capsys):
    out = _planned_real_run(tmp_path, monkeypatch)
    external = tmp_path / "elsewhere" / "tasks.json"
    external.parent.mkdir()
    external.write_text((out / "real_tasks.json").read_text(encoding="utf-8"), encoding="utf-8")
    assert rb.report(out, external) == rb.report(out)
    err = capsys.readouterr().err
    assert ADDED not in err and FALLBACK not in err and MATCHES in err


# ------------------------- N1 (LM's re-review of #175): no family pinned after scoring, no unhashed pin

SCORED = "scored rows are already"
CONFIG_HASH = "config_sha256"


def test_run_does_not_pin_a_family_on_a_candidate_study_folder_already_scored(tmp_path, monkeypatch, capsys):
    """A scored legacy folder has no RUN_CONFIG.json. Dropping a pair from the code's family, re-planning
    and running into that folder skipped every row, pinned the new family and let the report print
    "recorded at plan time" for a family chosen after scoring."""
    out = tmp_path / "EXP-CS-LEGACY"
    _confirm_rows(out)
    committed = cs.confirm_report(out)                      # the documented fallback: the code's family
    assert capsys.readouterr().err.count(FALLBACK) == 1
    declared = list(cs.CONFIRM_FAMILY)
    monkeypatch.setattr(cs, "CONFIRM_FAMILY", declared[:1])
    monkeypatch.setattr(cs, "make_tasks", lambda root, conds, n: _cs_tasks())
    replanned = tmp_path / "elsewhere" / "tasks.json"
    assert cs.main(["plan", "--data-root", str(tmp_path), "--out", str(replanned)]) == 0
    monkeypatch.setattr(cs, "keep_awake", lambda: None)
    monkeypatch.setattr(cs, "_run_and_save", lambda job: (job[0]["id"], "skipped"))
    with pytest.raises(ValueError, match=SCORED) as refused:
        cs.main(["run", "--tasks", str(replanned), "--out", str(out), "--workroot", str(tmp_path / "w")])
    assert "RUN_CONFIG.json" in str(refused.value) and not (out / "RUN_CONFIG.json").exists()
    monkeypatch.setattr(cs, "CONFIRM_FAMILY", declared)
    assert cs.confirm_report(out) == committed
    assert MATCHES not in capsys.readouterr().err           # never "recorded at plan time"


def test_run_does_not_pin_a_family_on_a_real_bench_folder_already_scored(tmp_path, monkeypatch):
    """The same gap through real_bench (EXP-20260925-LM-2 has rows and no RUN_CONFIG.json)."""
    out = tmp_path / "EXP-REAL-LEGACY"
    _real_rows(out)
    monkeypatch.setattr(rb, "make_tasks", lambda root: _real_tasks())
    replanned = tmp_path / "elsewhere" / "real_tasks.json"
    assert rb.main(["plan", "--data-root", str(tmp_path), "--out", str(replanned)]) == 0
    monkeypatch.setattr(rb, "keep_awake", lambda: None)
    monkeypatch.setattr(rb, "_run_and_save", lambda job: (job[0]["id"], "skipped", "stub"))
    with pytest.raises(ValueError, match=SCORED):
        rb.main(["run", "--tasks", str(replanned), "--out", str(out), "--workroot", str(tmp_path / "w")])
    assert not (out / "RUN_CONFIG.json").exists()


def test_a_plan_without_a_family_still_resumes_a_scored_folder(tmp_path):
    """Legacy plans carry no family, so their resume is unaffected (and pins none)."""
    out = tmp_path / "EXP-REAL-LEGACY"
    _real_rows(out)
    meta = rb.write_task_manifest(tmp_path / "real_tasks.json", _real_tasks(), task_type="real")
    payload = rb.ensure_run_config(out, meta, runner="real_bench",
                                   scientific_config={"models": ["pearson_signed"]})
    assert "comparison_family" not in payload["scientific_config"] and (out / "RUN_CONFIG.json").is_file()


def _hand_written_run_config(out: Path, family: dict, **extra) -> None:
    """A RUN_CONFIG.json typed by hand: the family and its own sha256 agree, nothing hashes the file."""
    config = {"schema_version": 1, "runner": "candidate_study", "tasks_sha256": "0" * 64,
              "scientific_config": {"comparison_family": family,
                                    "comparison_family_sha256": fam.family_sha256(family)}, **extra}
    (out / "RUN_CONFIG.json").write_text(json.dumps(config), encoding="utf-8")


def test_a_hand_written_run_config_is_not_a_pinned_family(tmp_path):
    out = tmp_path / "EXP-CS-LEGACY"
    _confirm_rows(out)
    one_pair = dict(cs.confirm_family(), pairs=[list(cs.CONFIRM_FAMILY[0])],
                    arms=list(cs.CONFIRM_FAMILY[0]), family_size=2)
    for extra in ({}, {"config_sha256": "f" * 64}):         # no file hash, or one that is not the file's
        _hand_written_run_config(out, one_pair, **extra)
        with pytest.raises(ValueError, match=CONFIG_HASH) as refused:
            cs.confirm_report(out)
        assert "RUN_CONFIG.json" in str(refused.value)
        with pytest.raises(ValueError, match=CONFIG_HASH):
            fam.recorded_family(out)
    assert not (out / "CONFIRM.md").exists()                # nothing was written from it


def test_texreport_refuses_a_hand_written_run_config(tmp_path):
    out = tmp_path / "EXP-REAL-LEGACY"
    _real_rows(out)
    one_pair = dict(rb.declared_family(), pairs=[list(rb.DECLARED_PAIRS[0])], family_size=2)
    _hand_written_run_config(out, one_pair, runner="real_bench")
    with pytest.raises(ValueError, match=CONFIG_HASH):
        texreport.build_report(str(out), exp="EXP-TEST", out=tmp_path / "latex", compile_pdf=False)


def test_an_edited_run_config_is_refused_even_when_the_family_hash_was_recomputed(tmp_path, monkeypatch):
    out = _planned_cs_run(tmp_path, monkeypatch)
    path = out / "RUN_CONFIG.json"
    config = json.loads(path.read_text(encoding="utf-8"))
    pinned = config["scientific_config"]
    pinned["comparison_family"] = dict(pinned["comparison_family"], pairs=pinned["comparison_family"]["pairs"][:1],
                                       family_size=2)
    pinned["comparison_family_sha256"] = fam.family_sha256(pinned["comparison_family"])
    path.write_text(json.dumps(config), encoding="utf-8")   # config_sha256 left as `run` wrote it
    with pytest.raises(ValueError, match=CONFIG_HASH):
        cs.confirm_report(out)


# ----------------------------------------------------------------------------- paper tables and gates (#180)
# A run planned with a family that is not today's default: the callers outside `report` must test
# the recorded pairs, as `real_bench report` does, not the code's current declaration.

ONE_PAIR = [("pearson_motif", "pearson_signed")]


def _run_planned_with_one_pair(tmp_path, monkeypatch) -> Path:
    with monkeypatch.context() as planned:
        planned.setattr(dp, "DECLARED_PAIRS", ONE_PAIR)
        out = _planned_real_run(tmp_path, planned)
    assert len(dp.DECLARED_PAIRS) > 1       # the default is back: the record differs from it
    return out


def test_paper_tables_test_the_pairs_recorded_for_the_run(tmp_path, monkeypatch):
    import importlib.util
    root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location("make_figures_180", root / "paper" / "make_figures.py")
    mf = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mf)
    out = _run_planned_with_one_pair(tmp_path, monkeypatch)
    monkeypatch.setattr(mf, "RESULTS", out.parent)
    monkeypatch.setattr(mf, "MOTIF_RUNS", [("C4", out.name)])
    rows = mf.all_comparisons_rows()
    assert {(r[3], r[-1]) for r in rows} == {("pearson_motif - pearson_signed", 2)}


def test_epr_power_gate_reprints_the_recorded_family(tmp_path, monkeypatch):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
    import epr_power
    out = _run_planned_with_one_pair(tmp_path, monkeypatch)
    df = texreport.load_rows(out)
    family = texreport.recorded_run_family(out)
    assert any("Holm over 2 directed" in l for l in epr_power.registered_epr_lines(df, family))
    assert any("Holm over 4 directed" in l for l in epr_power.registered_epr_lines(df))   # no record: today's code


def test_motif_sensitivity_gate2_matches_a_report_written_with_the_recorded_family(tmp_path, monkeypatch):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
    import motif_sensitivity as ms
    out = _run_planned_with_one_pair(tmp_path, monkeypatch)
    (out / "REPORT_REAL.md").write_text(rb.report(out), encoding="utf-8")
    committed = [json.loads(p.read_text(encoding="utf-8")) for p in sorted((out / "rows").glob("*.json"))]
    recompute = ["pearson_signed", "pearson_motif"]
    rows = [{"task": r["task"], "recompute": recompute,
             "registered": {k: v for k, v in r.items() if k.startswith(tuple(f"m_{m}_" for m in recompute))}}
            for r in committed]
    checks, _, _ = ms.gate2(rows, out)
    assert checks and all(c["equal"] for c in checks)
