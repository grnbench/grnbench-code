"""Interface regressions found by driving the whole tool as a newcomer (issue #70): each test failed on the
interface before its fix. Pages are rendered with Streamlit's AppTest (no browser); the logic is called directly."""
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from grnbench.autoprep import execute_plan
from grnbench.demo import write_demo
from grnbench.ui import logic

ROOT = Path(__file__).resolve().parents[1]
APP = ROOT / "src" / "grnbench" / "ui" / "app.py"


def _at(timeout=180):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest
    return AppTest.from_file(str(APP), default_timeout=timeout)


@pytest.fixture(scope="module")
def demo(tmp_path_factory):
    d = tmp_path_factory.mktemp("uireg")
    paths = write_demo(d / "demo", n_cells=900, n_genes=700, n_tfs=12, targets_per_tf=10)
    tfs = paths["tfs"].read_text().split()
    res = logic.analyze(paths["counts"], tf_list=tfs, choices={"context_scope": "pooled"})
    return d, paths, tfs, res


@pytest.fixture(scope="module")
def demo_1200(tmp_path_factory):
    """The demo at the size of the PR #120 review: enough cells for the engine to call doublets, the engine's own plan."""
    d = tmp_path_factory.mktemp("uireg_apply")
    paths = write_demo(d / "demo", n_cells=1200, n_genes=900, n_tfs=15, targets_per_tf=10)
    tfs = paths["tfs"].read_text().split()
    return d, paths, tfs, logic.analyze(paths["counts"], tf_list=tfs)


@pytest.fixture(scope="module")
def demo_zero_cells(tmp_path_factory):
    """The demo plus 150 cells with no counts at all: the zero_count_cells QC gate fails (issue #338)."""
    import anndata as ad
    import scipy.sparse as sp
    d = tmp_path_factory.mktemp("uireg_zero")
    paths = write_demo(d / "demo", n_cells=900, n_genes=700, n_tfs=12, targets_per_tf=10)
    data = ad.read_h5ad(paths["counts"])
    zeros = ad.AnnData(sp.csr_matrix((150, data.n_vars), dtype=data.X.dtype), var=data.var.copy(),
                       obs=pd.DataFrame(index=[f"zero{i}" for i in range(150)]))
    paths = {**paths, "counts": d / "zeros.h5ad"}
    ad.concat([data, zeros], join="outer").write_h5ad(paths["counts"])
    tfs = paths["tfs"].read_text().split()
    return d, paths, tfs, logic.analyze(paths["counts"], tf_list=tfs, choices={"context_scope": "pooled"})


def _with_state(demo, **extra):
    d, paths, tfs, res = demo
    at = _at()
    for k, v in dict(workdir=d, data_path=str(paths["counts"]), tfs=tfs, reference=None, diag=res["diag"],
                     plan=res["plan"].__class__.from_dict(res["plan"].to_dict()), **extra).items():
        at.session_state[k] = v
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    return at


def _goto(at, step):
    at.session_state["step"] = step
    at.run()
    assert not at.exception, (step, [e.value for e in at.exception])


# --------------------------------------------------------------------------- #
# the dataset choosers
# --------------------------------------------------------------------------- #

def test_step1_file_path_source_analyses_the_dataset(demo, monkeypatch):
    """The path box of step 1 shared its key with the session value of the same name, so Analyse always crashed."""
    _, paths, _, _ = demo
    at = _at()
    at.run()
    _goto(at, "1 · Data")
    next(r for r in at.radio if r.label == "Dataset").set_value("File or folder path").run()
    next(t for t in at.text_input if t.label.startswith("Path to")).set_value(str(paths["counts"])).run()
    next(b for b in at.button if b.label == "Analyse dataset").click().run()
    assert not at.exception, [e.value for e in at.exception]
    assert any("Analysis done" in s.value for s in at.success)
    assert at.session_state["plan"] is not None and at.session_state["data_path"] == str(paths["counts"])


def test_a_table_whose_layout_cannot_be_guessed_can_be_read_by_naming_the_layout(tmp_path):
    """The engine refuses to guess whether rows are cells or genes; the interface had no way to say."""
    rng = np.random.default_rng(0)
    genes = [f"G{i:03d}" for i in range(300)]
    cells = [f"c{i:03d}" for i in range(200)]
    path = tmp_path / "counts_small.csv"
    pd.DataFrame(rng.poisson(2.0, size=(300, 200)), index=genes, columns=cells).to_csv(path)
    with pytest.raises(Exception, match="orientation"):
        logic.analyze(path)
    res = logic.analyze(path, orientation="genes_x_cells")
    assert res["plan"].value("orientation") == "genes_x_cells"
    at = _at()
    at.run()
    next(r for r in at.radio if r.label == "Dataset").set_value("File or folder path").run()
    at.text_input(key="quick_pathbox").set_value(str(path)).run()
    assert any(s.label == "CSV / TSV layout" for s in at.selectbox), "the layout is a visible control for a table"
    at.text_input(key="quick_pathbox").set_value(str(tmp_path / "counts.h5ad")).run()
    assert not any(s.label == "CSV / TSV layout" for s in at.selectbox), "and only for a table"


# --------------------------------------------------------------------------- #
# a run that did nothing must not look finished
# --------------------------------------------------------------------------- #

def test_quick_run_refuses_when_no_context_could_be_cleaned(tmp_path, demo_zero_cells):
    paths = write_demo(tmp_path / "demo", n_cells=900, n_genes=700, n_tfs=12, targets_per_tf=10)
    with pytest.raises(RuntimeError, match="Nothing was run") as refused:
        logic.quick_run(paths["counts"], tmp_path / "runs", ["pearson_signed"], tf_list=["NOTAGENE1", "NOTAGENE2"])
    assert refused.value.commands == [] and "--force" not in str(refused.value), "not a QC gate: no way past one"
    # a failed QC gate (issue 338): never forced here, but the message says the two ways past it
    _, zero_paths, tfs, _ = demo_zero_cells
    with pytest.raises(logic.CleaningRefused, match="5 · Clean, tick") as refused:
        logic.quick_run(zero_paths["counts"], tmp_path / "runs", ["pearson_signed"], tf_list=tfs)
    argv, = refused.value.commands
    assert argv[:2] == ["grnbench", "prep"] and argv[-1] == "--force"


def test_quick_run_executes_and_reuses_the_curated_regulator_choice(demo, monkeypatch):
    d, paths, tfs, _ = demo
    curated = [tfs[0].lower(), tfs[1]]
    seen_sources = []

    def fake_resolve(source, file_path=None):
        seen_sources.append(source)
        assert file_path is None
        return curated

    monkeypatch.setattr("grnbench.autoprep.resolve_tf_list", fake_resolve)
    out = logic.quick_run(paths["counts"], d / "quick_curated", ["pearson_signed"])

    assert seen_sources == ["dorothea:human"]
    assert out["tf_list"] == curated
    edges = pd.read_csv(out["runs"].iloc[0]["edges"], sep="\t")
    assert set(edges["source"].str.casefold()) <= {name.casefold() for name in curated}


def test_quick_run_reuses_the_screening_winners_regulator_snapshot(demo, monkeypatch):
    from grnbench.autoprep import execute_plan
    from grnbench.ui.logic import baseline_plan

    d, paths, tfs, _ = demo
    curated = [tfs[0].lower(), tfs[1]]
    fetches = []

    def fake_resolve(source, file_path=None):
        fetches.append(source)
        assert file_path is None
        return curated

    def fake_screen(diag, input_path, out_dir, **_kwargs):
        plan = baseline_plan(diag)
        records = execute_plan(plan, input_path, Path(out_dir) / "winner")
        return {"best": "winner", "plans": {"winner": plan}, "records": {"winner": records},
                "reference": {"selection": None, "evaluation": None}}

    monkeypatch.setattr("grnbench.autoprep.resolve_tf_list", fake_resolve)
    monkeypatch.setattr("grnbench.screen.screen_candidates", fake_screen)
    out = logic.quick_run(paths["counts"], d / "quick_screened", ["pearson_signed"], screen=True)

    assert fetches == ["dorothea:human"], "the winning plan must not re-fetch before inference"
    assert out["tf_list"] == curated
    assert out["tf_provenance"]["source"] == "dorothea"
    assert out["tf_provenance"]["organism"] == "human"
    final_provenance = json.loads((Path(out["records"][0]["out_dir"]).parent / "regulators.json").read_text())
    assert final_provenance == out["tf_provenance"]
    assert all("clean" in Path(rec["out_dir"]).parts for rec in out["records"])
    assert all(rec["seed"] == 42 for rec in out["records"])


def test_step5_reuses_an_adopted_screening_snapshot_without_refetching(demo, monkeypatch):
    from grnbench.autoprep import resolved_tf_snapshot

    d, paths, tfs, _ = demo
    curated = [tfs[0].lower(), tfs[1]]
    analysed = logic.analyze(paths["counts"])
    plan = analysed["plan"]
    monkeypatch.setattr("grnbench.autoprep.resolve_tf_list", lambda *_args, **_kwargs: curated)
    screened = execute_plan(plan, paths["counts"], d / "adopted-screening")
    names, provenance = resolved_tf_snapshot(screened)

    def must_not_fetch(*_args, **_kwargs):
        raise AssertionError("Run cleaning must reuse the adopted candidate's frozen regulator snapshot")

    monkeypatch.setattr("grnbench.autoprep.resolve_tf_list", must_not_fetch)
    at = _with_state(demo, user_choices={})
    at.session_state["workdir"] = str(d / "adopted-clean")
    at.session_state["tfs"] = None
    at.session_state["diag"] = analysed["diag"]
    at.session_state["plan"] = plan
    at.session_state["selected_tf_snapshot"] = {"names": names, "provenance": provenance}
    _goto(at, "5 · Clean")
    next(b for b in at.button if b.label == "Run cleaning").click().run()

    assert not at.exception and not at.error, [e.value for e in at.error]
    assert at.session_state["resolved_tf_provenance"]["source"] == "dorothea"
    assert at.session_state["resolved_tf_provenance"]["organism"] == "human"


def test_step5_goes_past_a_failed_qc_gate_only_when_ticked_and_records_it(demo_zero_cells):
    """Issue 338: the command line had --force, the interface had no way past a failed gate. The refusal names the
    gates and the plan's reason; the box (off by default) sets the plan's force decision; the run is recorded."""
    from grnbench.report import forced_gates

    at = _with_state(demo_zero_cells, user_choices={})
    _goto(at, "5 · Clean")
    assert not [c for c in at.checkbox if c.key == "force_gates"], "no box before a refusal"

    def run_cleaning():
        next(b for b in at.button if b.label == "Run cleaning").click().run()
        assert not at.exception, [e.value for e in at.exception]
        rec, = at.session_state["records"]
        return rec

    assert "QC gate failure" in run_cleaning()["error"]
    shown = " ".join(e.value for e in (*at.markdown, *at.caption)).replace("\\", "")
    assert "zero_count_cells" in shown and "150 cells with zero total counts" in shown, "the gate and its detail"
    assert "Default refuses" in shown, "the plan's reason for refusing"
    box = at.checkbox(key="force_gates")
    assert box.value is False, "off by default"
    box.check().run()
    assert at.session_state["plan"].value("force") is True

    rec = run_cleaning()
    assert rec["error"] is None and rec["processed"]
    manifest = json.loads(Path(rec["manifest"]).read_text(encoding="utf-8"))
    assert manifest["forced_past_gates"] is True
    assert [g["name"] for g in forced_gates(manifest)] == ["zero_count_cells"]
    assert any("--force" in c.value for c in at.code), "the exact commands"
    assert any("zero_count_cells" in w.value.replace("\\", "") for w in at.warning), "the cleaning summary says so"


def test_step6_offers_nothing_to_run_after_a_refused_cleaning(demo):
    """Issue 338: after a refused cleaning, Run models gave an empty table without a word and Continue led on."""
    at = _with_state(demo, records=[{"context": "all_cells", "processed": None, "out_dir": "x", "seed": 42, "cli": [],
                                     "error": "PrepError: QC gate failure(s) - zero_count_cells: 150 cells"}])
    _goto(at, "6 · Models")
    assert next(b for b in at.button if b.label == "Run models").disabled
    assert at.button(key="foot-next").disabled
    assert any("no cleaned data" in w.value and "5 · Clean" in w.value for w in at.warning)


def test_run_models_with_nothing_to_run_keeps_its_columns(tmp_path):
    runs = logic.run_models([{"context": "all_cells", "processed": None, "error": "x", "out_dir": str(tmp_path)}],
                            ["pearson_signed"], tmp_path / "models")
    assert list(runs.columns) == logic.RUN_COLUMNS and runs.empty


def test_the_sidebar_ticks_only_what_produced_something(demo):
    at = _with_state(demo, records=[{"context": "all_cells", "processed": None, "error": "boom"}],
                     runs=pd.DataFrame(columns=logic.RUN_COLUMNS))
    _goto(at, "Explore data")
    done = {b.label.split("  ")[0] for b in at.sidebar.button if b.key.startswith("nav-done-")}
    assert "1 · Data" in done, "the dataset was analysed"
    assert not done & {"5 · Clean", "6 · Models", "7 · Benchmark"}, done


# --------------------------------------------------------------------------- #
# bad uploads and bad references say what is wrong
# --------------------------------------------------------------------------- #

def test_a_corrupt_tf_list_is_one_red_line_not_a_traceback(demo):
    _, paths, _, _ = demo
    at = _at()
    at.run()
    next(r for r in at.radio if r.label == "Dataset").set_value("File or folder path").run()
    next(t for t in at.text_input if t.label.startswith("Path to")).set_value(str(paths["counts"])).run()
    at.file_uploader(key="quick_tf").set_value(("corrupt.csv", b"\xc3\x28\xff\xfe\x00\x81", "text/csv")).run()
    next(b for b in at.button if b.label == "Run").click().run()
    assert not at.exception, [e.value for e in at.exception]
    assert any("Could not read corrupt.csv" in e.value for e in at.error), [e.value for e in at.error]


def test_a_reference_that_shares_nothing_with_the_data_is_explained(demo):
    d, paths, tfs, _ = demo
    runs_dir = d / "ui13"
    recs = execute_plan(demo[3]["plan"], paths["counts"], runs_dir / "clean", tf_list=tfs)
    runs = logic.run_models(recs, ["pearson_signed"], runs_dir / "models", tf_list=tfs)
    gold = logic.read_pairs(paths["gold"])
    assert logic.benchmark(runs, gold, tf_list=tfs)["reference edges in universe"].gt(0).all()
    with pytest.raises(ValueError, match="no reference edge"):
        logic.benchmark(runs, {("NOPE1", "NOPE2")}, tf_list=tfs)
    out = logic.quick_run(paths["counts"], runs_dir / "q_nomatch", ["pearson_signed"], tf_list=tfs,
                          reference={("NOPE1", "NOPE2")})
    assert out["bench"] is None and out["reference_warning"]
    assert out["runs"]["error"].isna().all() and out["runs"]["n_edges"].gt(0).all(), "the models' results are kept"
    out = logic.quick_run(paths["counts"], runs_dir / "q_empty", ["pearson_signed"], tf_list=tfs, reference=set())
    assert out["bench"] is None and "no edges" in out["reference_warning"]
    pairs, label, warn = logic.reference_for_scoring(None, gold, set(), "header_only.tsv")
    assert pairs is None and "no edges" in warn and "header_only.tsv" in warn, "an empty upload is not swapped"


# --------------------------------------------------------------------------- #
# step 3: what is pending is what is on the page
# --------------------------------------------------------------------------- #

def _apply_labels(at):
    return [b.label for b in at.button if b.label.startswith("Apply")]


def test_leaving_step3_does_not_leave_a_hidden_pending_change(demo):
    at = _with_state(demo, user_choices={})
    _goto(at, "3 · Pipeline")
    assert _apply_labels(at) == []
    at.selectbox(key="pick_normalization").set_value("pearson_residuals").run()
    assert _apply_labels(at) == ["Apply 1 change(s) and rebuild the plan"]
    _goto(at, "4 · Compare pipelines")
    _goto(at, "3 · Pipeline")
    shown = at.selectbox(key="pick_normalization").value
    assert shown == "pearson_residuals" or _apply_labels(at) == [], (shown, _apply_labels(at))


def test_picking_the_original_option_again_withdraws_the_change(demo):
    at = _with_state(demo, user_choices={})
    _goto(at, "3 · Pipeline")
    at.selectbox(key="pick_normalization").set_value("pearson_residuals").run()
    at.selectbox(key="pick_normalization").set_value("cpm_log1p").run()
    assert _apply_labels(at) == []


def _pending_warnings(at):
    return [w.value for w in at.warning if "not applied yet" in w.value]


def test_a_pending_choice_is_announced_on_the_page_until_it_is_applied_or_withdrawn(demo):
    """Found by the outside-user test of 2026-11-21: a different option in step 3 stays pending until 'Apply', and a
    user who pressed Continue instead lost it silently and cleaned with the old strategy. Nothing on the page said so."""
    at = _with_state(demo, user_choices={})
    _goto(at, "3 · Pipeline")
    assert _pending_warnings(at) == []
    at.selectbox(key="pick_normalization").set_value("pearson_residuals").run()
    said = _pending_warnings(at)
    assert len(said) == 1 and "1 choice changed" in said[0], said
    assert "Apply 1 change(s) and rebuild the plan" in said[0] and "dropped" in said[0], said
    assert any("not applied yet" in c.value.lower() for c in at.caption), "the changed decision says it too"
    assert any("Continuing now drops the 1 changed choice" in c.value for c in at.caption), \
        "and so does the line above the Continue buttons, where the change used to be lost without a word"
    at.selectbox(key="pick_batch").set_value("center_per_batch").run()
    assert "2 choices changed" in _pending_warnings(at)[0]
    assert any("Continuing now drops the 2 changed choices" in c.value for c in at.caption)
    at.selectbox(key="pick_batch").set_value(at.selectbox(key="pick_batch").options[0]).run()
    at.selectbox(key="pick_normalization").set_value("cpm_log1p").run()
    assert _pending_warnings(at) == [], "withdrawing the changes withdraws the warning"
    at.selectbox(key="pick_normalization").set_value("pearson_residuals").run()
    [b for b in at.button if b.label.startswith("Apply")][0].click().run()
    assert _pending_warnings(at) == [], "nothing is pending after Apply"
    assert not any("Continuing now drops" in c.value for c in at.caption)


def test_a_second_apply_keeps_the_first_and_an_adopted_pipeline(demo):
    from grnbench.autoprep import plan_preprocessing
    at = _with_state(demo, user_choices={})
    _goto(at, "3 · Pipeline")
    at.selectbox(key="pick_normalization").set_value("pearson_residuals").run()
    [b for b in at.button if b.label.startswith("Apply")][0].click().run()
    assert _apply_labels(at) == [], "nothing stays pending after Apply"
    at.selectbox(key="pick_batch").set_value("center_per_batch").run()
    [b for b in at.button if b.label.startswith("Apply")][0].click().run()
    ch = at.session_state["plan"].choices
    assert ch["batch"] == "center_per_batch" and ch["normalization"] == "pearson_residuals"
    adopted = plan_preprocessing(demo[3]["diag"], tf_list=demo[2], choices={"batch": "center_per_batch"})
    at = _with_state(demo, user_choices={})
    at.session_state["plan"] = adopted               # what step 4 does with "Use this pipeline"
    _goto(at, "3 · Pipeline")
    at.selectbox(key="pick_normalization").set_value("pearson_residuals").run()
    [b for b in at.button if b.label.startswith("Apply")][0].click().run()
    ch = at.session_state["plan"].choices
    assert ch["normalization"] == "pearson_residuals" and ch["batch"] == "center_per_batch"


def test_step3_waits_to_show_commands_until_each_context_has_really_run(demo):
    """Before cleaning, a command can omit the not-yet-materialised regulator snapshot."""
    from grnbench.autoprep import plan_preprocessing
    _, _, tfs, res = demo
    at = _with_state(demo, user_choices={})
    plan = plan_preprocessing(res["diag"], tf_list=tfs, choices={"context_scope": "per_cell_type"})
    at.session_state["plan"] = plan
    _goto(at, "3 · Pipeline")
    cmds = [c.value for c in at.code if c.value.startswith("grnbench prep")]
    assert cmds == [] and len(plan.contexts) >= 2
    assert any("after Run cleaning" in box.value for box in at.info)


def test_step4_says_when_the_plan_was_edited_in_step3(demo):
    at = _with_state(demo, user_choices={})
    _goto(at, "3 · Pipeline")
    at.selectbox(key="pick_normalization").set_value("pearson_residuals").run()
    [b for b in at.button if b.label.startswith("Apply")][0].click().run()
    _goto(at, "4 · Compare pipelines")
    text = " ".join(w.value for w in at.warning)
    assert "pearson_residuals" in text and "recommendation" in text and "replaces" in text, text
    d, paths, tfs, _ = demo        # the shared plan overrides the scope; the engine's own recommendation does not
    at = _with_state(demo, user_choices={})
    at.session_state["plan"] = logic.analyze(paths["counts"], tf_list=tfs)["plan"]
    _goto(at, "4 · Compare pipelines")
    assert not [w for w in at.warning if "recommendation" in w.value], "quiet when the plan is the recommendation"


def test_a_threshold_typed_in_step3_keeps_what_the_engine_chose_and_why(demo):
    """Typing a threshold replaced its reason, so the MAD numbers the engine derived from the data were lost (#113)."""
    at = _with_state(demo, user_choices={})
    _goto(at, "3 · Pipeline")
    engine = at.session_state["plan"].decisions["max_pct_mito_cell"]
    auto_value, auto_reason = engine.value, engine.reason
    assert "MADs" in auto_reason and auto_value != 12.5
    at.number_input(key="num_max_pct_mito_cell").set_value(12.5).run()
    assert not at.exception, [e.value for e in at.exception]
    dec = at.session_state["plan"].decisions["max_pct_mito_cell"]
    assert dec.value == 12.5 and (dec.auto_value, dec.auto_reason) == (auto_value, auto_reason)
    shown = [c.value for c in at.caption if c.value.startswith("auto: ")]
    assert shown == [f"auto: {logic._plain_value(auto_value)} ({auto_reason}) → you: 12.5"], \
        [c.value for c in at.caption]


def test_zero_withdraws_a_threshold_the_engine_left_off(demo):
    """0 was kept as a bound of 0 once a number had been typed, so a threshold the engine left off could not be
    switched off again (and a 0 bound removes every cell) (#113)."""
    at = _with_state(demo, user_choices={})
    _goto(at, "3 · Pipeline")
    engine = at.session_state["plan"].decisions["subsample_cells"]
    reason, source = engine.reason, engine.source
    assert engine.value is None
    at.number_input(key="num_subsample_cells").set_value(500).run()
    dec = at.session_state["plan"].decisions["subsample_cells"]
    assert dec.value == 500 and (dec.auto_value, dec.auto_reason) == (None, reason)
    at.run()
    assert at.number_input(key="num_subsample_cells").help == "0 = off"      # still offered after a number
    at.number_input(key="num_subsample_cells").set_value(0).run()
    assert not at.exception, [e.value for e in at.exception]
    dec = at.session_state["plan"].decisions["subsample_cells"]
    assert (dec.value, dec.reason, dec.source, dec.auto_reason) == (None, reason, source, None)
    assert logic.decision_caption(dec) in [c.value for c in at.caption]


def _apply_in_step3(demo, typed=None, pending=None, **picks):
    """Type ``typed`` values in step 3's boxes, pick options in its decision editor and press Apply; ``pending``
    values are typed in the boxes and sent with the Apply click (no Enter before it). Also returns the plan these
    choices build directly and the engine's own plan (no choices), to compare with."""
    from grnbench.autoprep import plan_preprocessing
    _, _, tfs, res = demo
    at = _with_state(demo, user_choices={})
    _goto(at, "3 · Pipeline")
    for k, v in (typed or {}).items():
        at.number_input(key=f"num_{k}").set_value(v).run()
        assert not at.exception, [e.value for e in at.exception]
    shown = at.session_state["plan"]
    assert all(shown.choices[k] != v for k, v in picks.items()), "each pick is a change"
    for k, v in picks.items():
        at.selectbox(key=f"pick_{k}").set_value(v)
    at.run()
    assert _apply_labels(at) == [f"Apply {len(picks)} change(s) and rebuild the plan"]
    for k, v in (pending or {}).items():
        at.number_input(key=f"num_{k}").set_value(v)
    next(b for b in at.button if b.label.startswith("Apply")).click().run()
    assert not at.exception, [e.value for e in at.exception]
    direct = plan_preprocessing(res["diag"], tf_list=tfs, choices={**shown.choices, **picks})
    own = plan_preprocessing(res["diag"], tf_list=tfs)
    return at, at.session_state["plan"], direct, own


def _assert_box_shows(at, key, value):
    """The box holds ``value`` on the server, and the server sends it to the browser: a browser keeps what a box
    showed unless the server sets it (``set_value``), and sends that back on the next click anywhere."""
    box = at.number_input(key=f"num_{key}")
    assert box.value == value, (key, box.value, value)
    assert box.proto.set_value and box.proto.value == value, (key, box.proto.set_value, box.proto.value, value)


def test_apply_in_step3_keeps_the_thresholds_the_new_choice_sets(demo_1200):
    """Apply rebuilt the plan, then each number box wrote the value it still held (the engine's) back with plan.set,
    which took it for the engine's value set again: plan.json said the MAD bounds came from the data while
    `choices` said fixed, and the boxes showed the MAD bounds (PR #120 review)."""
    at, plan, direct, own = _apply_in_step3(demo_1200, cell_qc_thresholds="fixed", doublets="none")
    captions = [c.value for c in at.caption]
    for key, fixed in (("min_genes_per_cell", 200), ("max_pct_mito_cell", 20.0)):
        dec, auto = plan.decisions[key], own.decisions[key]
        assert auto.value != fixed and "MAD" in auto.reason
        assert (dec.value, dec.source) == (fixed, "user"), (key, dec.value, dec.reason, dec.source)
        assert (dec.auto_value, dec.auto_reason, dec.auto_source) == (auto.value, auto.reason, auto.source)
        _assert_box_shows(at, key, fixed)
        caption = logic.decision_caption(dec, plan)
        assert caption.startswith(f"auto: {logic._plain_value(auto.value)} (") and caption.endswith(
            f"→ you: {logic._plain_value(fixed)} (chosen: fixed)") and caption in captions, (caption, captions)
    assert plan.to_dict() == direct.to_dict(), "the plan after Apply is the one these choices build"
    at.number_input(key="num_min_genes_per_cell").set_value(150).run()       # typing after Apply still works
    assert not at.exception, [e.value for e in at.exception]
    dec, auto = at.session_state["plan"].decisions["min_genes_per_cell"], own.decisions["min_genes_per_cell"]
    assert (dec.value, dec.source, dec.auto_value, dec.auto_reason) == (150, "user", auto.value, auto.reason)


def test_apply_in_step3_keeps_the_subsample_size_the_new_choice_sets(demo_1200):
    """The same with subsample = stratified where the engine subsamples nothing: the box still held 0 (off), so the
    stratified size was dropped and the decision went back to the engine's (PR #120 review)."""
    at, plan, direct, own = _apply_in_step3(demo_1200, subsample="stratified")
    dec, auto = plan.decisions["subsample_cells"], own.decisions["subsample_cells"]
    assert auto.value is None and direct.value("subsample_cells") is not None
    assert (dec.value, dec.source) == (direct.value("subsample_cells"), "user"), (dec.value, dec.reason, dec.source)
    assert (dec.auto_value, dec.auto_reason, dec.auto_source) == (None, auto.reason, auto.source)
    _assert_box_shows(at, "subsample_cells", dec.value)
    assert plan.to_dict() == direct.to_dict(), "the plan after Apply is the one this choice builds"


def test_a_value_typed_before_apply_stays_typed(demo_1200):
    """What was typed in a box before Apply is still the plan's value after it (the boxes used to write it back):
    giving the boxes the new plan's values must not drop it."""
    typed = "set by the user in the interface"
    at, plan, direct, own = _apply_in_step3(demo_1200, typed={"min_genes_per_cell": 150},
                                            normalization="pearson_residuals")
    dec, auto = plan.decisions["min_genes_per_cell"], own.decisions["min_genes_per_cell"]
    assert (dec.value, dec.reason, dec.source) == (150, typed, "user"), (dec.value, dec.reason, dec.source)
    assert (dec.auto_value, dec.auto_reason, dec.auto_source) == (auto.value, auto.reason, auto.source)
    _assert_box_shows(at, "min_genes_per_cell", 150)
    assert plan.choices["normalization"] == "pearson_residuals"
    direct.set("min_genes_per_cell", 150, typed)
    assert plan.to_dict() == direct.to_dict(), "the plan these choices build, with the typed value"


def test_a_value_sent_with_the_apply_click_stays_typed(demo_1200):
    """A number typed in a box and sent with the Apply click is not in the plan yet when Apply runs (the boxes are
    drawn below the button), so giving the boxes the new plan's values dropped it (PR #120 review, round 2). The
    other boxes are sent too, with the plan's own values (0 = off): they must change nothing."""
    typed = "set by the user in the interface"
    at, plan, direct, own = _apply_in_step3(demo_1200, pending={"min_genes_per_cell": 150},
                                            normalization="pearson_residuals")
    dec, auto = plan.decisions["min_genes_per_cell"], own.decisions["min_genes_per_cell"]
    assert (dec.value, dec.reason, dec.source) == (150, typed, "user"), (dec.value, dec.reason, dec.source)
    assert (dec.auto_value, dec.auto_reason, dec.auto_source) == (auto.value, auto.reason, auto.source)
    _assert_box_shows(at, "min_genes_per_cell", 150)
    assert plan.choices["normalization"] == "pearson_residuals"
    direct.set("min_genes_per_cell", 150, typed)
    assert plan.to_dict() == direct.to_dict(), "the plan these choices build, with the typed value"


# --------------------------------------------------------------------------- #
# the model picker and the pages around it
# --------------------------------------------------------------------------- #

def test_typed_inputs_survive_a_visit_to_another_page():
    at = _at(60)
    at.run()
    at.radio(key="quick_source").set_value("File or folder path").run()
    at.text_input(key="quick_pathbox").set_value("some/data.h5ad").run()
    at.radio(key="quick_preset").set_value("Fast, including extras").run()
    for other in ("1 · Data", "2 · Profile"):          # 2 · Profile ends with st.stop() (no data yet)
        _goto(at, other)
        _goto(at, "Quick run")
        assert at.radio(key="quick_source").value == "File or folder path"
        assert at.text_input(key="quick_pathbox").value == "some/data.h5ad"
        assert at.radio(key="quick_preset").value == "Fast, including extras"


def _register_ridge(at):
    src = ROOT / "examples" / "plugins" / "ridge_model.py"
    next(w for w in at.file_uploader if w.label == "Model file").set_value((src.name, src.read_bytes(), "text/x-python"))
    next(w for w in at.text_input if w.label == "Class or function name").set_value("RidgeGRN")
    at.run()
    next(b for b in at.button if b.label == "Register").click().run()
    assert not at.exception and not at.error


def test_registering_a_model_confirms_it_and_none_selects_nothing(demo):
    d, paths, tfs, res = demo
    recs = execute_plan(res["plan"], paths["counts"], d / "ui18" / "clean", tf_list=tfs)
    at = _with_state(demo, records=recs, user_choices={})
    _goto(at, "6 · Models")
    _register_ridge(at)
    assert any("Registered: ridge" in s.value for s in at.success), "the confirmation must stay on screen"
    next(r for r in at.radio if r.label == "Start from").set_value("None").run()
    captions = [c.value for c in at.caption if "selected" in c.value]
    assert captions and captions[0].startswith("0 models selected"), captions
    assert next(b for b in at.button if b.label == "Run models").disabled


# --------------------------------------------------------------------------- #
# the output folder and the Stop button
# --------------------------------------------------------------------------- #

def test_output_folder_is_checked_once_with_a_clear_message(tmp_path):
    assert logic.output_folder(tmp_path / "new" / "deep").is_dir()
    with pytest.raises(ValueError, match="empty"):
        logic.output_folder("   ")
    blocker = tmp_path / "a_file"
    blocker.write_text("x")
    with pytest.raises(ValueError, match="Cannot write"):
        logic.output_folder(blocker / "inside")


def test_stop_kills_the_model_process(demo, tmp_path):
    """Streamlit's Stop only raises at the next st.* call; the polling progress call is that call, and the
    model runs in a child process that is killed when it raises, so nothing keeps computing invisibly."""
    import multiprocessing

    d, paths, tfs, res = demo
    slow = tmp_path / "slow_model.py"
    slow.write_text("import time\nimport pandas as pd\n\n\ndef infer(adata, tf_list=None, **params):\n"
                    "    time.sleep(600)\n    return pd.DataFrame(columns=['source', 'target', 'weight'])\n")
    logic.register_user_model(slow, "infer")
    recs = execute_plan(res["plan"], paths["counts"], d / "stop" / "clean", tf_list=tfs)

    class Stopped(BaseException):          # what Streamlit raises inside the script thread
        pass

    seen = []
    stopped_at = []

    def progress(frac, msg):
        seen.append(msg)
        if "infer on" in msg:
            stopped_at.append(time.time())
            raise Stopped()

    with pytest.raises(Stopped):
        logic.run_models(recs, ["infer"], d / "stop" / "models", tf_list=tfs, progress=progress)
    # timed from Stop, not from the call: starting the spawned child (a new Python importing grnbench) took
    # 2 minutes on a loaded Windows machine, while waiting for the model would take its full 600 s sleep
    assert time.time() - stopped_at[0] < 60, "the call returned as soon as Stop was raised"
    assert multiprocessing.active_children() == [], "the child process is gone"
    assert any("infer on" in m for m in seen)


def test_step4_refuses_no_op_and_repeated_alternatives(demo):
    at = _with_state(demo, user_choices={})
    _goto(at, "4 · Compare pipelines")
    add = next(b for b in at.button if b.label == "Add")
    add.click().run()            # the preselected decision/option pair is the recommended choice itself
    assert any("nothing to compare" in w.value for w in at.warning), [w.value for w in at.warning]
    assert "extra_candidates" not in at.session_state or not at.session_state["extra_candidates"]
    next(s for s in at.selectbox if s.label == "Decision").set_value("normalization").run()
    next(s for s in at.selectbox if s.label == "Option").set_value("pearson_residuals").run()
    next(b for b in at.button if b.label == "Add").click().run()
    assert [c["name"] for c in at.session_state["extra_candidates"]] == ["normalization=pearson_residuals"]
    next(b for b in at.button if b.label == "Add").click().run()
    assert any("already in the comparison" in w.value for w in at.warning)
    assert len(at.session_state["extra_candidates"]) == 1
    assert any("fixed scientific goal" in m.value for m in at.markdown), "the preview says candidates share one goal"


def _screen_without_a_winner(plan):
    rows = pd.DataFrame({
        "candidate": ["recommended", "baseline"],
        "context": ["cell_type=beta", "cell_type=beta"],
        "error": [
            "screening failed: no context-specific reference for 'cell_type=beta'; available contexts: alpha",
            "screening failed: no context-specific reference for 'cell_type=beta'; available contexts: alpha",
        ],
    })
    return {
        "best": None,
        "rule": "highest mean score",
        "rows": rows,
        "ranking": pd.DataFrame({"score": [-np.inf, -np.inf]}, index=["recommended", "baseline"]),
        "pros_cons": {},
        "plans": {"recommended": plan, "baseline": plan},
        "records": {},
    }


def test_step4_failed_comparison_is_an_error_not_an_adoptable_result(demo):
    at = _with_state(demo, screen=_screen_without_a_winner(demo[3]["plan"]))
    _goto(at, "4 · Compare pipelines")

    assert any("no context-specific reference" in error.value for error in at.error)
    assert not any("Best:" in success.value for success in at.success)
    assert not any(button.label == "Use this pipeline" for button in at.button)


def test_step4_refusal_clears_the_previous_result_and_is_caught(demo, monkeypatch):
    stale = _screen_without_a_winner(demo[3]["plan"])
    stale["best"] = "recommended"
    at = _with_state(demo, screen=stale)

    def refuse(*_args, **_kwargs):
        raise ValueError("conflicting context-specific references")

    monkeypatch.setattr("grnbench.screen.screen_candidates", refuse)
    _goto(at, "4 · Compare pipelines")
    next(button for button in at.button if button.label == "Run and compare").click().run()

    assert not at.exception
    assert any("conflicting context-specific references" in error.value for error in at.error)
    assert "screen" not in at.session_state
    assert not any("Best:" in success.value for success in at.success)


def test_per_cell_type_goal_clears_disabled_pooled_dorothea(demo):
    _, paths, _, _ = demo
    at = _at()
    at.run()
    _goto(at, "1 · Data")
    next(radio for radio in at.radio if radio.label == "Dataset").set_value("File or folder path").run()
    next(box for box in at.text_input if box.label.startswith("Path to")).set_value(str(paths["counts"])).run()
    dorothea = at.checkbox(key="data_dorothea")
    assert not dorothea.disabled
    dorothea.set_value(True).run()

    at.radio(key="data_goal").set_value("per_cell_type").run()

    dorothea = at.checkbox(key="data_dorothea")
    assert dorothea.disabled and dorothea.value is False


# --------------------------------------------------------------------------- #
# a screening winner that scored on fewer cell types than the rest
# --------------------------------------------------------------------------- #

def _screen_that_dropped_cell_types(res):
    """A screening result in which context_scope=selected_type won on alpha alone (the demo's three cell types)."""
    plan_cls = res["plan"].__class__

    def plan_with(*names):
        plan = plan_cls.from_dict(res["plan"].to_dict())
        plan.contexts = [{"name": n} for n in names]
        return plan
    cts = [f"cell_type={c}" for c in ("alpha", "beta", "gamma")]
    best = "context_scope=selected_type"
    rows = pd.DataFrame({"candidate": ["recommended"] * 3 + [best], "context": cts + cts[:1],
                         "n_cells": [300, 200, 100, 300], "reference_auprc_ratio": [6.0, 5.0, 4.0, 6.0]})
    ranking = pd.DataFrame({"candidate": [best, "recommended"], "score": [6.0, 5.0]})
    return dict(best=best, rule="highest mean score", rows=rows, ranking=ranking, pros_cons={},
                plans={"recommended": plan_with(*cts), best: plan_with(cts[0])}), cts


def test_a_screening_winner_that_drops_cell_types_says_so(demo):
    screen, cts = _screen_that_dropped_cell_types(demo[3])
    scope = logic.screening_scope(screen)
    assert scope["kept"] == cts[:1] and scope["left_out"] == cts[1:]
    pooled = {**screen, "best": "baseline", "plans": {**screen["plans"], "baseline": screen["plans"]["recommended"].__class__
                                                      .from_dict(demo[3]["plan"].to_dict())}}
    pooled["plans"]["baseline"].contexts = [{"name": "all_cells"}]
    assert logic.screening_scope(pooled)["left_out"] == [], "a pooled baseline does not narrow anything"
    assert logic.screening_scope(None)["left_out"] == [] and logic.screening_scope({})["kept"] == []
    at = _with_state(demo, screen=screen)
    _goto(at, "4 · Compare pipelines")
    text = " ".join(w.value for w in at.warning)
    text = text.replace("\\", "")               # labels from data are Markdown-escaped; the page shows them plain
    assert "keeps only cell_type=alpha" in text and "cell_type=beta" in text and "cell_type=gamma" in text, text


# --------------------------------------------------------------------------- #
# a second dataset in the same session
# --------------------------------------------------------------------------- #

def _metric(at, label):
    return next(m.value for m in at.metric if m.label == label)


def _caches(at):
    return {k: v for k, v in at.session_state.items() if k.startswith("_") and k.endswith("_cache")}


def test_a_second_dataset_never_shows_what_was_cached_for_the_first(demo, tmp_path):
    """B1 (PR #71 review): the explorer's caches outlived the dataset they were drawn from, so a second dataset
    analysed in the same session could be shown with the first one's cells, map and annotations. Look at one
    dataset, analyse another in the same session: the explorer shows the second and keeps nothing of the first."""
    d, _, _, res = demo
    other = write_demo(tmp_path / "other", n_cells=500, n_genes=400, n_tfs=8, targets_per_tf=8)
    at = _with_state(demo, base=str(tmp_path / "runs"))
    _goto(at, "Explore data")
    first = res["diag"].adata
    assert (_metric(at, "Cells"), _metric(at, "Genes")) == (f"{first.n_obs:,}", f"{first.n_vars:,}")
    assert {"_stage_cache", "_embed_cache", "_summary_cache"} <= set(_caches(at)), "the first dataset was drawn"
    _goto(at, "1 · Data")
    next(r for r in at.radio if r.label == "Dataset").set_value("File or folder path").run()
    next(t for t in at.text_input if t.label.startswith("Path to")).set_value(str(other["counts"])).run()
    next(b for b in at.button if b.label == "Analyse dataset").click().run()
    assert not at.exception and not at.error, [e.value for e in [*at.exception, *at.error]]
    second = at.session_state["diag"].adata
    assert second.shape != first.shape and str(at.session_state["workdir"]) != str(d)
    _goto(at, "Explore data")
    assert not at.error, [e.value for e in at.error]
    assert (_metric(at, "Cells"), _metric(at, "Genes")) == (f"{second.n_obs:,}", f"{second.n_vars:,}")
    maps = list(at.session_state["_embed_cache"].values())
    assert maps and all(f.attrs["n_cells_total"] == second.n_obs for f in maps)
    summaries = list(at.session_state["_summary_cache"].values())
    assert summaries and all(len(s) == second.n_vars for s in summaries)
    stale = [(name, key) for name, cache in _caches(at).items() for key in cache
             if isinstance(key, tuple) and key[0] == str(d)]
    assert stale == [], "nothing cached for the first dataset is kept"


# --------------------------------------------------------------------------- #
# a second run in the same run folder
# --------------------------------------------------------------------------- #

def test_a_second_run_gets_its_own_folder_instead_of_the_engine_refusing_to_write(tmp_path):
    """After a quick run, 'Run cleaning' in step 5 failed with 'Output directory must be empty' (the files of the
    first run were in the way). The interface never deletes: it writes the next run beside the first."""
    first = logic.fresh_folder(tmp_path / "clean")
    assert first == tmp_path / "clean"
    first.mkdir()
    assert logic.fresh_folder(tmp_path / "clean") == tmp_path / "clean"      # an empty folder is still free
    (first / "all_cells").mkdir()
    (first / "all_cells" / "processed.h5ad").write_bytes(b"x")
    second = logic.fresh_folder(tmp_path / "clean")
    assert second == tmp_path / "clean-2"
    second.mkdir()
    (second / "f").write_bytes(b"y")
    assert logic.fresh_folder(tmp_path / "clean") == tmp_path / "clean-3"
    assert (first / "all_cells" / "processed.h5ad").read_bytes() == b"x", "nothing of the first run was touched"


def test_step5_exact_commands_paste_back_to_the_recorded_argv(demo):
    """They quoted only arguments with a space: a label such as 'T|reg' made the pasted command a pipe."""
    import shlex
    d, _, _, _ = demo
    at = _with_state(demo)
    at.session_state["workdir"] = str(d / "exact")
    _goto(at, "5 · Clean")
    next(b for b in at.button if b.label == "Run cleaning").click().run()
    assert not at.exception and not at.error, [e.value for e in at.error]
    cmds = [c.value for c in at.code if c.value.startswith("grnbench prep")]
    assert [shlex.split(c) for c in cmds] == [r["cli"] for r in at.session_state["records"]] != []


def test_terminal_commands_wait_for_materialised_regulators_and_use_the_cleaning_seed(demo, monkeypatch):
    """A pre-run command could omit a curated TF snapshot; the exact post-run command has its real seed and list."""
    import grnbench.autoprep
    monkeypatch.setattr(grnbench.autoprep, "DEFAULT_SEED", 7)
    at = _with_state(demo)
    at.session_state["workdir"] = str(demo[0] / "one-seed")
    _goto(at, "3 · Pipeline")
    shown = [c.value for c in at.code if c.value.startswith("grnbench prep")]
    assert shown == []
    assert any("after Run cleaning" in box.value for box in at.info)
    _goto(at, "5 · Clean")
    next(b for b in at.button if b.label == "Run cleaning").click().run()
    assert not at.exception and not at.error, [e.value for e in at.error]
    records = at.session_state["records"]
    assert [r["seed"] for r in records] == [7] * len(records)
    _goto(at, "3 · Pipeline")
    shown = [c.value for c in at.code if c.value.startswith("grnbench prep")]
    assert len(shown) == len(records) and all(c.endswith(("--seed 7", "--seed '7'")) for c in shown), shown


def test_quick_run_cleans_with_the_interface_seed(demo, tmp_path, monkeypatch):
    import grnbench.autoprep
    seen = []

    def fake_execute_plan(plan, data_path, out_dir, *, tf_list=None, tf_provenance=None, seed=None, force=False):
        seen.append(seed)
        return [{"context": "all_cells", "processed": None, "error": "stub"}]

    monkeypatch.setattr(grnbench.autoprep, "DEFAULT_SEED", 7)
    monkeypatch.setattr(grnbench.autoprep, "execute_plan", fake_execute_plan)
    _, paths, tfs, _ = demo
    with pytest.raises(RuntimeError, match="Nothing was run"):
        logic.quick_run(paths["counts"], tmp_path / "runs", ["pearson_signed"], tf_list=tfs)
    assert seen == [7]


def test_cleaning_again_after_a_quick_run_works(demo):
    d, paths, tfs, res = demo
    at = _with_state(demo)
    at.session_state["workdir"] = str(d / "again")
    _goto(at, "5 · Clean")
    next(b for b in at.button if b.label == "Run cleaning").click().run()
    assert not at.exception and not at.error, [e.value for e in at.error]
    again = next(b for b in at.button if b.label == "Run cleaning")
    again.click().run()
    assert not at.exception and not at.error, [e.value for e in at.error]
    assert (d / "again" / "clean").is_dir() and (d / "again" / "clean-2").is_dir()
