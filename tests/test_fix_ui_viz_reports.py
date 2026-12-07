"""Bugs found by an independent review of the interface, figures and reports before the public release.

Each test failed on the code before its fix (lane F of the pre-release bug-fix job)."""
import json
import re
from pathlib import Path
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from grnbench import texreport, viz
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
    d = tmp_path_factory.mktemp("fixuivr")
    paths = write_demo(d / "demo", n_cells=900, n_genes=700, n_tfs=12, targets_per_tf=10)
    tfs = paths["tfs"].read_text().split()
    res = logic.analyze(paths["counts"], tf_list=tfs, choices={"context_scope": "pooled"})
    return d, paths, tfs, res


def _with_state(demo, **extra):
    d, paths, tfs, res = demo
    at = _at()
    state = dict(workdir=d, data_path=str(paths["counts"]), tfs=tfs, reference=None, diag=res["diag"],
                 plan=res["plan"].__class__.from_dict(res["plan"].to_dict()))
    state.update(extra)
    for k, v in state.items():
        at.session_state[k] = v
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    return at


def _goto(at, step):
    at.session_state["step"] = step
    at.run()
    assert not at.exception, (step, [e.value for e in at.exception])


# --------------------------------------------------------------------------- #
# 1. an edited adopted pipeline keeps the held-out reference
# --------------------------------------------------------------------------- #

def _reference_line(at):
    return next(m.value for m in at.markdown if m.value.startswith("**Reference:**"))


def test_editing_an_adopted_pipeline_keeps_the_held_out_reference_split(demo):
    """Pipeline edits dropped the screening with its split, so the label said 'full reference (the pipeline was not
    chosen on it)' about a pipeline that WAS chosen on the selection half."""
    d, paths, tfs, res = demo
    plan = res["plan"]
    records = execute_plan(plan, paths["counts"], d / "adopt-screening", tf_list=tfs)
    selection = {(f"TF{i}", f"G{j}") for i in range(12) for j in range(20)}
    evaluation = {(f"TF{i}", f"H{j}") for i in range(12) for j in range(17)}
    full = selection | evaluation | {("X", "Y")}
    screen = {"best": "recommended", "rule": "highest mean score", "rows": pd.DataFrame(
        {"candidate": ["recommended"], "context": ["all_cells"]}), "ranking": pd.DataFrame(
        {"score": [1.0]}, index=["recommended"]), "pros_cons": {}, "plans": {"recommended": plan},
        "records": {"recommended": records}, "reference": {"selection": selection, "evaluation": evaluation}}
    at = _with_state(demo, screen=screen, reference=full, user_choices={})
    _goto(at, "4 · Compare pipelines")
    next(b for b in at.button if b.label == "Use this pipeline").click().run()
    assert not at.exception, [e.value for e in at.exception]
    _goto(at, "3 · Pipeline")
    at.number_input(key="num_max_pct_mito_cell").set_value(12.5).run()
    assert at.session_state["plan"].decisions["max_pct_mito_cell"].value == 12.5
    at.session_state["records"] = records             # the edit rightly cleared the cleaning and what came after
    at.session_state["runs"] = pd.DataFrame(columns=logic.RUN_COLUMNS)
    _goto(at, "7 · Benchmark")
    line = _reference_line(at)
    assert "evaluation half" in line and f"{len(evaluation):,} links" in line, line
    assert "full reference" not in line


# --------------------------------------------------------------------------- #
# 2. the record status is the record's, not the last section's
# --------------------------------------------------------------------------- #

def test_a_section_that_only_registers_a_rerun_does_not_replace_the_record_status(tmp_path):
    rec = tmp_path / "EXP-X.md"
    rec.write_text(chr(10).join([
        "# Title", "", "## 1. Registration", "- type: confirmatory", "- machine: laptop", "",
        "## 3. Results", "- status: done (2026-10-03)", "",
        "## 4. Reproduction", "- status: **reproduced-computational** (2026-10-05)", "  continued",
        "- reproduced by: an agent", "",
        "### 4c. Registered section", "- status: **registered before the run** (issue 246).",
        "  more text of the registration", "- machine: another machine", ""]), encoding="utf-8")
    f = texreport.record_fields(rec)
    assert f["status"] == "**reproduced-computational** (2026-10-05) continued", f
    assert f["reproduced by"] == "an agent"
    only = tmp_path / "EXP-Y.md"
    only.write_text(chr(10).join(["# T", "", "## 3. Results", "- status: done", "", "### 4c. R",
                             "- status: registered before the run", "  more", ""]), encoding="utf-8")
    assert texreport.record_fields(only)["status"] == "done"
    first = tmp_path / "EXP-Z.md"
    first.write_text(chr(10).join(["# T", "", "- status: registered", ""]), encoding="utf-8")
    assert texreport.record_fields(first)["status"] == "registered", "a record that is only registered says so"


def test_committed_records_report_their_own_status():
    lm1 = texreport.record_fields(ROOT / "experiments" / "EXP-20261003-LM-1.md")
    assert lm1["status"].startswith("done"), lm1["status"][:80]
    lm2 = texreport.record_fields(ROOT / "experiments" / "EXP-20260925-LM-2.md")
    assert lm2["status"].startswith("**reproduced-computational**"), lm2["status"][:80]
    assert lm2["reproduced by"].startswith("independent agent rerun"), lm2["reproduced by"][:80]
    signed = texreport.record_fields(ROOT / "experiments" / "EXP-20260926-LM-1.md")
    assert signed["status"].startswith("**reproduced** (2026-10-23"), "a signed reproduction still wins"


# --------------------------------------------------------------------------- #
# 3. figures read the counts layer; one failing figure does not stop the build
# --------------------------------------------------------------------------- #

def _log_normalised_adata(n_obs=120, n_vars=40, scaled=False):
    rng = np.random.default_rng(0)
    counts = rng.poisson(4.0, size=(n_obs, n_vars)).astype(np.float32)
    X = np.log1p(counts / counts.sum(1, keepdims=True) * 1e4)
    if scaled:
        X = (X - X.mean(0)) / (X.std(0) + 1e-6)
    genes = [f"G{i}" for i in range(n_vars)]
    adata = ad.AnnData(X=X.astype(np.float32), obs=pd.DataFrame(index=[f"c{i}" for i in range(n_obs)]),
                       var=pd.DataFrame(index=genes))
    adata.layers["counts"] = counts
    return adata, counts


def test_qc_frame_reads_the_counts_layer_not_the_normalised_matrix():
    adata, counts = _log_normalised_adata()
    qc = viz._qc_frame(adata)
    assert np.allclose(qc["total_counts"], counts.sum(1))
    assert (qc["n_genes"] == (counts > 0).sum(1)).all()


def test_embeddings_of_a_scaled_processed_file_use_the_counts_layer(tmp_path):
    raw, _ = _log_normalised_adata()
    processed, _ = _log_normalised_adata(scaled=True)
    path, reason = viz.embeddings(raw, processed, [], tmp_path / "e.png")
    assert reason is None and path is not None and Path(path).exists()


def test_a_scaled_matrix_without_counts_says_why_instead_of_nan(tmp_path):
    adata, _ = _log_normalised_adata(scaled=True)
    del adata.layers["counts"]
    with pytest.raises(ValueError, match="counts"):
        viz._counts(adata)


def _scores_only_run(tmp_path):
    run = tmp_path / "run"
    (run / "rows").mkdir(parents=True)
    for i, task in enumerate(["a", "b", "c"]):
        row = {"task": task, "m_pearson_signed_auto_auprc_ratio": 1.2 + 0.1 * i,
               "m_pearson_signed_motif_auto_auprc_ratio": 1.5 + 0.1 * i,
               "m_pearson_signed_baseline_auprc_ratio": 1.0, "m_pearson_signed_motif_baseline_auprc_ratio": 1.1,
               "m_pearson_signed_auto_epr": 2.0, "m_pearson_signed_motif_auto_epr": 2.3,
               "rules_choices": json.dumps({"normalization": "cpm_log1p"})}
        (run / "rows" / f"{task}.json").write_text(json.dumps(row), encoding="utf-8")
    return run


def test_build_run_lists_a_figure_that_raised_under_not_produced_and_goes_on(tmp_path, monkeypatch):
    run = _scores_only_run(tmp_path)
    real = viz.score_distributions

    def broken(rows_df, metric, arm, out_png):
        if metric == "epr":
            raise RuntimeError("boom in the figure")
        return real(rows_df, metric, arm, out_png)

    monkeypatch.setattr(viz, "score_distributions", broken)
    out = viz.build_run(run, out_dir=tmp_path / "viz")
    index = (out / "index.md").read_text(encoding="utf-8")
    assert "boom in the figure" in index.split("## Not produced")[1]
    assert (out / "scores_auprc_ratio_auto.png").exists()
    assert (out / "lift_pearson_signed_motif_vs_pearson_signed.png").exists()


# --------------------------------------------------------------------------- #
# 4. TFs without edges are not scored as zero
# --------------------------------------------------------------------------- #

def _edges(rows):
    return pd.DataFrame(rows, columns=["source", "target", "weight"])


def _capture_titles(monkeypatch):
    titles, orig = [], viz._save

    def save(fig, *a, **k):
        titles.append(fig._suptitle.get_text())
        return orig(fig, *a, **k)

    monkeypatch.setattr(viz, "_save", save)
    return titles


def test_tf_recovery_leaves_out_tfs_without_edges(tmp_path, monkeypatch):
    titles = _capture_titles(monkeypatch)
    ref = [("TF1", "A"), ("TF1", "B"), ("TF2", "C"), ("TF2", "D"), ("TF2", "E")]       # TF2 has the most targets
    edges = {"m1": _edges([("TF1", "A", 3.0), ("TF1", "Z", 1.0)]), "m2": _edges([("TF1", "B", 2.0)])}
    path, reason = viz.tf_recovery(edges, ref, 5, tmp_path / "t.png", tmp_path / "t.tsv")
    assert reason is None
    table = pd.read_csv(tmp_path / "t.tsv", sep="\t")
    assert set(table["tf"]) == {"TF1"}, "TF2 has no edge in any model: no row, no zero"
    assert "n = 1 TFs" in titles[0], titles
    assert table["hits"].dtype.kind == "i"


def test_motif_lift_leaves_out_tfs_without_edges_on_one_side(tmp_path, monkeypatch):
    titles = _capture_titles(monkeypatch)
    ref = [("TF1", "A"), ("TF1", "B"), ("TF2", "C"), ("TF2", "D")]
    base = _edges([("TF1", "A", 3.0), ("TF2", "C", 2.0), ("TF2", "D", 1.0)])
    motif = _edges([("TF1", "A", 3.0), ("TF1", "B", 2.0)])                          # no edge for TF2
    path, reason = viz.motif_lift_by_tf(base, motif, ref, tmp_path / "m.png", tmp_path / "m.tsv")
    assert reason is None
    text = (tmp_path / "m.tsv").read_text(encoding="utf-8")
    table = pd.read_csv(tmp_path / "m.tsv", sep="\t")
    assert list(table["tf"]) == ["TF1"], text
    assert ".0" not in text.replace("\t", " ").split("\n", 1)[1], text
    assert "n = 1 TFs" in titles[0], titles


# --------------------------------------------------------------------------- #
# 5. an edge from a source outside the TF list fails that model by name
# --------------------------------------------------------------------------- #

def test_check_edges_refuses_a_source_that_is_not_in_the_regulator_list():
    genes = ["A", "B", "C", "D"]
    ok = _edges([("a", "C", 1.0), ("B", "D", 0.5)])
    logic._check_edges(ok, genes, ["A", "B"])                      # case does not matter, like in benchmark()
    logic._check_edges(ok, genes)                                  # no list: every gene may regulate
    bad = _edges([("A", "C", 1.0), ("C", "D", 0.5)])
    with pytest.raises(ValueError, match="regulator"):
        logic._check_edges(bad, genes, ["A", "B"])


def test_a_model_with_an_out_of_list_source_fails_alone_and_by_name(tmp_path, monkeypatch):
    genes = [f"G{i}" for i in range(6)]
    adata = ad.AnnData(X=np.ones((5, 6), dtype=np.float32), var=pd.DataFrame(index=genes),
                       obs=pd.DataFrame(index=[f"c{i}" for i in range(5)]))
    h5 = tmp_path / "processed.h5ad"
    adata.write_h5ad(h5)
    out_dir = tmp_path / "ctx"
    out_dir.mkdir()

    def fake_run_method(method, adata, tf_list=None, assume_normalized=True):
        src = "G4" if method == "bad" else "G0"
        return _edges([(src, "G1", 1.0), (src, "G2", 0.5)]), {}

    monkeypatch.setattr("grnbench.infer.run_method", fake_run_method)
    records = [{"context": "all_cells", "processed": str(h5), "out_dir": str(out_dir)}]
    runs = logic._run_models_here(records, ["good", "bad"], tmp_path / "models", tf_list=["G0", "G1"])
    by = runs.set_index("method")
    assert pd.isna(by.loc["good", "error"]) and isinstance(by.loc["good", "edges"], str)
    assert "regulator" in by.loc["bad", "error"] and by.loc["bad", "edges"] is None


# --------------------------------------------------------------------------- #
# 6. a failed build never returns the old PDF
# --------------------------------------------------------------------------- #

def test_compile_tex_does_not_return_a_stale_pdf_when_the_build_fails(tmp_path, monkeypatch):
    main = tmp_path / "report.tex"
    main.write_text("\\documentclass{article}\\begin{document}x\\end{document}", encoding="utf-8")
    stale = tmp_path / "report.pdf"
    stale.write_bytes(b"%PDF old")
    monkeypatch.setattr(texreport.shutil, "which", lambda c: c if c == "latexmk" else None)
    monkeypatch.setattr(texreport.subprocess, "run",
                        lambda *a, **k: SimpleNamespace(stdout="! Undefined control sequence.", stderr=""))
    assert texreport.compile_tex(main) is None
    assert not stale.exists() or stale.read_bytes() != b"%PDF old"

    def good(*a, **k):
        stale.write_bytes(b"%PDF new")
        return SimpleNamespace(stdout="", stderr="")

    monkeypatch.setattr(texreport.subprocess, "run", good)
    assert texreport.compile_tex(main) == stale and stale.read_bytes() == b"%PDF new"


# --------------------------------------------------------------------------- #
# 7. every model failed
# --------------------------------------------------------------------------- #

def _all_failed_runs():
    return pd.DataFrame([{"context": "all_cells", "method": "pearson_signed", "edges": None, "error": "boom",
                          "processed": None, "n_edges": None, "seconds": 0.1}], columns=logic.RUN_COLUMNS)


def test_quick_run_says_when_no_model_produced_edges(demo, monkeypatch):
    d, paths, tfs, _ = demo
    monkeypatch.setattr(logic, "run_models", lambda *a, **k: _all_failed_runs())
    gold = logic.read_pairs(paths["gold"])
    out = logic.quick_run(paths["counts"], d / "quick_allfail", ["pearson_signed"], tf_list=tfs, reference=gold)
    assert out["bench"] is None or out["bench"].empty
    assert out["reference_warning"] and "no model" in out["reference_warning"].lower()


def test_page_7_says_when_no_model_produced_edges(demo):
    _, paths, tfs, res = demo
    at = _with_state(demo, reference=logic.read_pairs(paths["gold"]), records=[{"context": "all_cells"}],
                     runs=_all_failed_runs(), user_choices={})
    _goto(at, "7 · Benchmark")
    next(b for b in at.button if b.label == "Score models").click().run()
    assert not at.exception, [e.value for e in at.exception]
    shown = " ".join(m.value for m in list(at.warning) + list(at.info))
    assert "no model" in shown.lower(), shown


# --------------------------------------------------------------------------- #
# 8. minor
# --------------------------------------------------------------------------- #

def test_zeros_never_round_up_to_a_hundred_percent():
    assert logic.percent_text(0.9951) == "99.5%"
    assert logic.percent_text(0.9999) == "99.9%"
    assert logic.percent_text(0.5) == "50%" and logic.percent_text(1.0) == "100%"
    assert logic.percent_text(float("nan")) == "-"


def test_the_profile_card_shows_99_5_percent_zeros(demo):
    profile = dict(demo[3]["plan"].profile)
    profile["sparsity"] = 0.9951
    assert dict(logic.summarize_profile(profile))["Zeros"] == "99.5%"


def test_embedding_frame_survives_x_and_y_annotation_columns():
    rng = np.random.default_rng(1)
    adata = ad.AnnData(X=rng.poisson(3.0, size=(60, 30)).astype(np.float32),
                       obs=pd.DataFrame({"x": rng.normal(size=60), "y": rng.normal(size=60),
                                         "ct": rng.choice(["a", "b"], 60)}, index=[f"c{i}" for i in range(60)]),
                       var=pd.DataFrame(index=[f"G{i}" for i in range(30)]))
    frame = logic.embedding_frame(adata, "PCA")
    assert {"x", "y", "ct"} <= set(frame.columns) and len(frame) == 60
    assert not np.allclose(frame["x"].to_numpy(), adata.obs["x"].to_numpy()), "x is the PCA coordinate"
    assert sum("x" in c.lower() for c in frame.columns) >= 2, "the annotation named x is still there"


def test_numeric_context_ids_stay_whole_numbers_next_to_a_blank_row(tmp_path):
    path = tmp_path / "truth.csv"
    path.write_text("context,source,target\n1,TF1,A\n,TF1,B\n7,TF2,C\n", encoding="utf-8")
    assert logic.read_pairs_by_context(path) == {"1": {("TF1", "A")}, "7": {("TF2", "C")}}


def test_pr_curve_points_do_not_depend_on_the_file_order_of_tied_scores():
    labels_a = np.array([1, 0, 0, 1, 0], dtype=bool)               # the first three share one score
    labels_b = np.array([0, 0, 1, 1, 0], dtype=bool)
    weights = np.array([2.0, 2.0, 2.0, 1.0, 0.5])
    ra, pa = viz._pr_points(labels_a, weights)
    rb, pb = viz._pr_points(labels_b, weights)
    assert np.allclose(ra, rb) and np.allclose(pa, pb)
    assert pa[0] == pytest.approx(1 / 3)                            # one hit among the three tied edges


def test_a_quoted_windows_path_still_shows_the_csv_layout_choice(tmp_path):
    at = _at()
    at.run()
    next(r for r in at.radio if r.label == "Dataset").set_value("File or folder path").run()
    at.text_input(key="quick_pathbox").set_value('"C:\\no\\such\\folder\\counts.csv"').run()
    assert any(s.label == "CSV / TSV layout" for s in at.selectbox)


def test_the_dataset_name_on_results_is_the_demo_only_for_the_demo_file():
    demo_paths = {"counts": "/work/demo/counts.h5ad"}
    assert logic.dataset_label("/work/demo/counts.h5ad", demo_paths) == "the demo dataset"
    assert logic.dataset_label("/data/my_cells.h5ad", demo_paths) == "my_cells.h5ad"
    assert logic.dataset_label("/data/my_cells.h5ad", None) == "my_cells.h5ad"


# --------------------------------------------------------------------------- #
# 9. cosmetic
# --------------------------------------------------------------------------- #

def test_precision_axis_does_not_go_above_one():
    from grnbench import html_report
    svg = html_report._pr_curves_svg({"a": {"pr_curve": {"recall": [0.5, 1.0], "precision": [1.0, 0.8]}}})
    assert "1.150" not in svg and "1.000" in svg


def test_per_dataset_table_keeps_datasets_with_a_long_shared_prefix_apart(tmp_path):
    prefix = "cxg__" + "x" * 60
    df = pd.DataFrame({"task": [prefix + "_one", prefix + "_two"],
                       "m_a_auto_auprc_ratio": [1.0, 2.0], "m_a_baseline_auprc_ratio": [1.0, 1.0]})
    texreport._tables(df, tmp_path)
    lines = (tmp_path / "tables" / "per_dataset.tex").read_text(encoding="utf-8").splitlines()
    names = [l.split(" & ")[0] for l in lines if l.startswith("xxx")]
    assert len(names) == 2 and len(set(names)) == 2, names
    # #339: names in full (they wrap after '__'), never shrunk to the line width; past ten models a second table
    assert all(n.replace("\\_", "_").endswith(("_one", "_two")) for n in names), names
    wide = df.assign(**{f"m_model{i}_auto_auprc_ratio": [1.0, 2.0] for i in range(11)})
    texreport._tables(wide, tmp_path)
    table = (tmp_path / "tables" / "per_dataset.tex").read_text(encoding="utf-8")
    assert "resizebox" not in table and table.count("\\begin{tabular}") == 2
    assert sorted(re.findall(r"\\rotatebox\{90\}\{([^}]*)\}", table)) == sorted(
        ["a"] + [f"model{i}" for i in range(11)])
