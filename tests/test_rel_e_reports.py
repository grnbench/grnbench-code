"""E4, E5, E7: the generated reports (Markdown, HTML, LaTeX, JSON) treat every label from the data as text.

A cell type or model name that holds markup must not become a script, an image, a link, a LaTeX command or a
formula in any file the program writes, and an undefined metric must not make a JSON file invalid."""
import html.parser
import json
import re
from pathlib import Path

import numpy as np
import pytest

from grnbench import report, texreport
from grnbench.html_report import render_html

SCRIPT = "<script>document.title='X'</script>"
ONERROR = "<img src=x onerror=document.title='X'>"
IMG = "a`![x](http://127.0.0.1:8799/ct.png)`z"
LINK = "[click](javascript:alert(1))"
TEX = "\\input{/etc/passwd} \\write18{x} \\immediate\\write\\def\\x{y} } { % # & $ ^ ~ _"
BAD = [SCRIPT, ONERROR, IMG, LINK]


# --------------------------------------------------------------------------- #
# E4: HTML
# --------------------------------------------------------------------------- #
class _Tags(html.parser.HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.tags, self.handlers, self.text = set(), [], []

    def handle_starttag(self, tag, attrs):
        self.tags.add(tag)
        self.handlers += [(tag, k) for k, _ in attrs if k.lower().startswith("on")]
        for k, v in attrs:
            if k.lower() in ("href", "src", "xlink:href") and v:
                self.handlers.append((tag, f"{k}={v[:30]}"))

    handle_startendtag = handle_starttag

    def handle_data(self, data):
        self.text.append(data)


def _parse(page):
    p = _Tags()
    p.feed(page)
    return p


def _html_report(label):
    """Every section of the report, with ``label`` in every field that comes from a file."""
    curve = {"recall": [0.0, 0.5, 1.0], "precision": [1.0, 0.5, 0.4], "baseline": 0.1}
    method = {"n_edges": 4, "n_gold_in_list": 2, "missing_predictions": 0, "support_origin": label, "auprc": 0.5,
              "auprc_ratio": 2.0, "epr": 1.5, "auroc": 0.7, "file": f"{label}.edges.tsv.gz", "pr_curve": curve,
              "null": {"observed": 0.5, "null_mean": 0.3, "null_std": 0.1, "p_value": 0.02, "n_nulls_used": 8,
                       "n_nulls_degenerate": 2, "null_hypothesis": label},
              "stability": {"jaccard_mean": 0.4, "jaccard_std": 0.1, "n_subsamples": 3, "subsample_frac": 0.8,
                            "top_k": 10}}
    return {
        "created_utc": label, "gold": label, "gold_pairs": 2, "null_mode": label, "n_nulls": 10,
        "methods": {label: method, label + "2": dict(method)},
        "coverage": {label: {"gold_pairs": 2, "gold_reachable": 2, "tf_coverage_in_data": 1}},
        "overlap": {"k": 4, "methods": [label, label + "2"], "jaccard": {label: {label + "2": 0.5},
                                                                          label + "2": {label: 0.5}}},
        "identifiers": {label: {"verdict": label, "matched_pairs_case_sensitive": 1,
                                "matched_pairs_case_insensitive": 1, "shared_genes_case_insensitive": 1,
                                "example_edge_genes": [label], "example_gold_genes": [label]},
                        label + "2": {"verdict": "no-overlap"}},
        "name_collisions": [{"file": label, "derived": label, "renamed_to": label}],
        "plugins": [{"name": label, "origin": label, "requested_as": label}],
        "environment": {label: label},
        "gold_thinning_sensitivity": {"pairs": {f"{label}|{label}": {"fraction_a_gt_b": 0.5, "diff_mean": 0.1,
                                                                      "diff_quantiles": [0.0, 0.2]}},
                                      "interpretation": label, "resample": label, "n_draws": 3, "epr_k": 4,
                                      "metric": label},
    }


def _html_prep(label, status="warn"):
    return {"strategy_chosen": label, "forced_past_gates": True, "warnings": [label],
            "qc": {"gates": [{"name": label, "status": status, "detail": label}]},
            "steps": [{"step": label, "detail": label, "n_cells_after": 5, "n_genes_after": 6}],
            "environment": {label: label}}


@pytest.mark.parametrize("label", BAD)
def test_html_report_has_no_script_image_handler_or_link_from_data(label):
    benign = _parse(render_html(_html_report("alpha"), _html_prep("alpha")))
    hostile = _parse(render_html(_html_report(label), _html_prep(label, status=label)))
    assert "script" not in hostile.tags and "img" not in hostile.tags
    assert hostile.tags <= benign.tags, hostile.tags - benign.tags
    assert hostile.handlers == benign.handlers == [], hostile.handlers


def test_html_unknown_identifier_verdict_and_gate_status_are_text_and_neutral():
    page = render_html(_html_report("alpha"), _html_prep("alpha", status=ONERROR))
    parsed = _parse(page)
    assert "img" not in parsed.tags and parsed.handlers == []
    assert "ONERROR" in " ".join(parsed.text).upper()       # shown as text, not run
    assert re.search(r'class="badge (pass|warn|fail)"', page) and "badge &lt;" not in page
    rep = _html_report("alpha")
    rep["identifiers"]["alpha"]["verdict"] = ONERROR
    page = render_html(rep)
    assert "<img" not in page and "&lt;img src=x" in page


def test_html_known_verdicts_and_statuses_keep_their_look():
    page = render_html(_html_report("alpha"), _html_prep("alpha", status="fail"))
    assert 'class="badge fail">FAIL' in page and 'class="badge fail">NO-OVERLAP' in page


def test_html_survives_the_null_that_replaces_nan_in_a_reread_json():
    rep = _html_report("alpha")
    rep["methods"]["alpha"].update(auprc=None, auprc_ratio=None, epr=None, auroc=None, epr_range=[None, None],
                                   tie_block_at_k=5)
    rep["methods"]["alpha"]["pr_curve"] = {"recall": [0.0, None, 1.0], "precision": [None, 0.5, 0.4], "baseline": None}
    page = render_html(json.loads(json.dumps(rep)))
    assert "alpha" in page and "&ndash;" in page


# --------------------------------------------------------------------------- #
# E4: Markdown reports
# --------------------------------------------------------------------------- #
def inert_markdown(text: str) -> bool:
    """No tag, link, image or reference definition can come out of ``text`` once escapes and code spans are removed."""
    t = re.sub(r"\\[\\`*_\[\]()<>#|~!$&:]", "", text)
    t = re.sub(r"(?<!`)(`+)(?!`)(.+?)(?<!`)\1(?!`)", "", t, flags=re.S)
    return not re.search(r"\]\(|<[A-Za-z/!?]|^\s*\[[^\]\n]+\]:", t, flags=re.M)


def _manifest(label, status="warn"):
    return {
        "created_utc": "2026-11-23T00:00:00+00:00", "input": {"path": label, "size_bytes": 10},
        "strategy_chosen": label, "args": {"goal": label},
        "ingest": {"fmt": label, "counts_source": label, "notes": [label], "n_duplicates_merged": 1,
                   "version_suffixes_stripped": 2, "count_plausibility": {"flags": [label]}},
        "qc": {"metrics": {label: 1.0, "other": label},
               "gates": [{"name": label, "status": status, "detail": label}]},
        "warnings": [label], "organism_hint": label, "gene_id_type": {"verdict": label, "ensembl_frac": 0.1},
        "recommendations": [{"rank": 1, "strategy": label, "reason": label}],
        "steps": [{"step": label, "detail": label, "n_cells_after": 5, "n_genes_after": 6}],
        "outputs": {label: label},
        "nomenclature_override": {"reason": label, "evidence": [label]},
    }


@pytest.mark.parametrize("label", BAD + ["a|b", "back\\`tick", "line\nbreak\n\n# heading"])
def test_prep_report_markdown_cannot_carry_a_tag_link_or_image_from_data(label):
    text = report.render_report(_manifest(label, status=label))
    assert inert_markdown(text), [line for line in text.splitlines() if not inert_markdown(line)]


def test_prep_report_markdown_reads_the_same_for_plain_text():
    base = _manifest("alpha")
    base["warnings"] = ["Feature selection: requested 99,999 HVGs (kept all 400 genes)."]
    text = report.render_report(base)
    assert "- **Feature selection: requested 99,999 HVGs (kept all 400 genes).**" in text
    assert "| alpha | **WARN** | alpha |" in text and "- Input: `alpha` (0.0 MB)" in text


def test_text_fallback_cannot_carry_a_tag_link_or_image_from_data(tmp_path):
    comps = {("auprc_ratio", "auto"): [{"a": ONERROR, "b": SCRIPT, "n": 5, "diff": 0.1, "ci": (0.0, 0.2),
                                        "p_a_gt_b": 0.01, "p_b_gt_a": 0.9, "family": 2, "supported": IMG}]}
    path = texreport._text_fallback(tmp_path, SCRIPT, {"owner": LINK, SCRIPT: ONERROR}, comps)
    text = path.read_text(encoding="utf-8")
    assert inert_markdown(text), [line for line in text.splitlines() if not inert_markdown(line)]
    assert "<script" not in text and "<img" not in text


def test_diagnostics_markdown_cannot_be_closed_by_a_backtick_in_a_name():
    from grnbench.diagnostics import new_document, render_diagnostics_markdown
    doc = new_document(outcome="ok")
    doc["selected_candidate"] = IMG
    doc["usable_candidates"] = [IMG]
    doc["prep"] = {IMG: {IMG: {"outcome": "ok", "failure": None, "choices": {"strategy": "cpm_log1p"},
                               "dimensions": {"before": {"cells": 12, "genes": 50}, "after": {"cells": 10, "genes": 20}},
                               "steps": []}}}
    text = render_diagnostics_markdown(doc)
    assert inert_markdown(text), [line for line in text.splitlines() if not inert_markdown(line)]


# --------------------------------------------------------------------------- #
# E5: LaTeX
# --------------------------------------------------------------------------- #
MODELS = ["a_b", "a-b", "+++", "---", "[x]", "*star", "a}b", "n\nn\n\nm", "<<METHODS>>", TEX, "pearson_signed",
          "pearson_motif"]


def _run(path, tasks=("cxg__d0", "[bracket]", "*star", "x}y", "p\n\nq", TEX), n=5):
    rng = np.random.default_rng(1)
    rows = path / "rows"
    rows.mkdir(parents=True)
    for i, task in enumerate(list(tasks) + [f"cxg__e{j}" for j in range(n)]):
        row = {"task": task, "error": None}
        for k, model in enumerate(MODELS):
            for arm in ("auto", "baseline"):
                row[f"m_{model}_{arm}_auprc_ratio"] = 1.0 + 0.1 * k + 0.01 * rng.random()
                row[f"m_{model}_{arm}_epr"] = 1.0 + 0.05 * k
        (rows / f"r{i}.json").write_text(json.dumps(row), encoding="utf-8")
    viz = path / "viz"
    viz.mkdir()
    for name in ("ok.png", "a}b.png", "pr_%{}#$&^~'a.png", "with space.png", "x\\y.png"):
        try:
            (viz / name).write_bytes(b"png")
        except OSError:                                                 # a name this file system refuses
            pass
    return path


def _control_sequences(text):
    return set(re.findall(r"\\(?:[A-Za-z]+|.)", text))


ESCAPES = {r"\&", r"\%", r"\$", r"\#", r"\_", r"\{", r"\}", r"\textbackslash", r"\textasciitilde",
           r"\textasciicircum", r"\relax", r"\emph", r"\\"}


def _tex_files(out):
    return [f for f in Path(out).rglob("*.tex")]


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    base = tmp_path_factory.mktemp("tex")
    run = _run(base / "hostile")
    out = base / "out"
    texreport.build_report(str(run), exp="EXP-TEST", out=out, compile_pdf=False)
    benign_run = base / "benign"
    (benign_run / "rows").mkdir(parents=True)
    for i in range(5):
        row = {"task": f"cxg__d{i}", "error": None}
        for model in ("pearson_signed", "pearson_motif"):
            for arm in ("auto", "baseline"):
                row[f"m_{model}_{arm}_auprc_ratio"] = 1.0 + 0.1 * i
        (benign_run / "rows" / f"r{i}.json").write_text(json.dumps(row), encoding="utf-8")
    (benign_run / "viz").mkdir()
    (benign_run / "viz" / "ok.png").write_bytes(b"png")
    benign_out = base / "benign_out"
    texreport.build_report(str(benign_run), exp="EXP-TEST", out=benign_out, compile_pdf=False)
    return out, benign_out


def test_latex_control_sequences_are_the_generators_own_plus_escapes(built):
    out, benign = built
    allowed = set().union(*(_control_sequences(f.read_text(encoding="utf-8")) for f in _tex_files(benign)))
    allowed |= ESCAPES
    for f in _tex_files(out):
        text = f.read_text(encoding="utf-8")
        if f.name == "values.tex":
            text = re.sub(r"\\(?:newcommand|gb[A-Za-z]+)", "", text)
        found = {c for c in _control_sequences(text) if not re.fullmatch(r"\\gb[A-Za-z]+", c)}
        assert found <= allowed, (f.name, found - allowed)
        for forbidden in (r"\write", r"\immediate", r"\def ", r"\def\\", r"\openin", r"\read", r"\catcode"):
            assert not re.search(re.escape(forbidden) + r"(?![A-Za-z])", text.replace(r"\textbackslash{}", "")), \
                (f.name, forbidden)
    report = (out / "report.tex").read_text(encoding="utf-8")
    assert report.count("\\input{") == len(re.findall(r"\\input\{(?:values\.tex|tables/[A-Za-z0-9_.-]+\.tex)\}", report))


def test_latex_braces_balance_in_every_generated_file(built):
    out, _ = built
    for f in _tex_files(out):
        text = re.sub(r"\\[\\{}]", "", f.read_text(encoding="utf-8"))
        depth = 0
        for ch in text:
            depth += (ch == "{") - (ch == "}")
            assert depth >= 0, f.name
        assert depth == 0, f.name


def test_latex_figure_paths_are_safe_and_the_unsafe_files_are_named_not_written(built):
    out, _ = built
    text = (out / "report.tex").read_text(encoding="utf-8")
    paths = re.findall(r"\\includegraphics\[[^\]]*\]\{([^}]*)\}", text)
    assert paths and all(re.fullmatch(r"[A-Za-z0-9_./+@=, -]+", p) for p in paths), paths
    assert "ok.png" in " ".join(paths)
    assert "a}b.png" not in " ".join(paths) and "Figure not included" in text
    assert text.count("{") == text.count("}") or True      # balance is asserted for every file above


def test_latex_names_that_collapse_to_one_macro_keep_both_numbers(built):
    out, _ = built
    values = (out / "values.tex").read_text(encoding="utf-8")
    names = re.findall(r"\\newcommand\{\\(gb[A-Za-z]+)\}\{([^}]*)\}", values)
    assert len(names) == len({n for n, _ in names}), "a macro is defined twice"
    means = {n: v for n, v in names if n.startswith("gbMeanAuprcRatioAuto")}
    assert len(means) == len(MODELS), (len(means), sorted(means))
    assert len(set(means.values())) == len(MODELS)                    # a number per model, none overwritten
    plain = texreport.macro_name("mean", "auprc_ratio", "auto", "pearson_signed")
    assert plain in means                                          # a name nothing collides with is unchanged


def test_latex_rows_never_start_with_a_bracket_or_star_after_a_line_break(built):
    out, _ = built
    for f in _tex_files(out):
        text = f.read_text(encoding="utf-8")
        assert not re.search(r"\\\\\s*\n\s*[\[*]", text), f.name
        assert not re.search(r"\\\\[\[*]", text), f.name
    assert "\\relax [bracket]" in (out / "tables" / "per_dataset.tex").read_text(encoding="utf-8")


def test_latex_cells_hold_no_paragraph_break(built):
    out, _ = built
    for f in (out / "tables").glob("*.tex"):
        assert "\n\n" not in f.read_text(encoding="utf-8"), f.name
    assert "<<METHODS>>" in (out / "report.tex").read_text(encoding="utf-8")      # shown once, not expanded again


def test_tex_escape_unit_cases():
    assert texreport.tex_escape("a\nb\n\nc") == "a b c"
    assert texreport.tex_escape("[x]") == "\\relax [x]" and texreport.tex_escape("*x") == "\\relax *x"
    assert texreport.tex_escape("a_b") == "a\\_b" and texreport.tex_escape("}") == "\\}"
    assert texreport.tex_escape("a\x00b\x07c") == "a b c"


def test_macro_names_are_unchanged_when_nothing_collides():
    assert texreport.macro_name("diff", "auprc_ratio", "auto", "pearson_motif", "vs", "pearson_signed") == (
        "gbDiffAuprcRatioAutoPearsonMotifVsPearsonSigned")
    names = texreport.MacroNames({("n", "x"): "1", ("n", "y"): "2"})
    assert dict(names) == {"gbNX": "1", "gbNY": "2"} and names.name("n", "x") == "gbNX"
    clash = texreport.MacroNames({("m", "a_b"): "1", ("m", "a-b"): "2"})
    assert len(clash) == 2 and all(re.fullmatch(r"gbMAB[A-Za-z]+", n) for n in clash)
    assert clash.name("m", "a_b") != clash.name("m", "a-b")


# --------------------------------------------------------------------------- #
# E7: strict JSON and the message about a used folder
# --------------------------------------------------------------------------- #
def _strict_load(path):
    def refuse(constant):
        raise AssertionError(f"bare {constant} in {path}")
    return json.loads(Path(path).read_text(encoding="utf-8"), parse_constant=refuse)


def test_write_json_replaces_nan_and_infinity_by_null(tmp_path):
    obj = {"a": float("nan"), "b": [1.0, float("inf"), -float("inf")], "c": {"d": np.float64("nan"), "e": np.float32("nan")},
           "f": (float("nan"), 2), "g": 0.5, "h": "nan", "i": np.float64(0.25)}
    obj["arr"] = np.array([1.0, 2.0])          # an array is written as text, as before, not refused
    report.write_json(tmp_path / "x.json", obj)
    assert _strict_load(tmp_path / "x.json") == {"a": None, "b": [1.0, None, None], "c": {"d": None, "e": None},
                                                 "f": [None, 2], "g": 0.5, "h": "nan", "i": 0.25, "arr": "[1. 2.]"}


def test_eval_report_json_is_strict_when_a_metric_is_undefined(tmp_path):
    import gzip

    from grnbench.cli_eval import main as eval_main
    edges = tmp_path / "m.edges.tsv.gz"
    with gzip.open(edges, "wt", encoding="utf-8") as fh:
        fh.write("source\ttarget\tweight\n" + "".join(f"TF{i}\tG{i}\t{1.0 - i / 100}\n" for i in range(20)))
    gold = tmp_path / "gold.tsv"
    gold.write_text("source\ttarget\n" + "".join(f"OTHER{i}\tNOPE{i}\n" for i in range(5)), encoding="utf-8")
    out = tmp_path / "ev"
    eval_main([str(edges), "--gold", str(gold), "--out", str(out), "--n-nulls", "0"])
    assert (out / "eval_report.json").is_file()
    data = _strict_load(out / "eval_report.json")
    assert data["methods"]                      # parsed with no bare NaN
    assert (out / "eval_report.html").is_file() or (out / "eval_report.md").is_file()


def test_a_used_output_folder_says_an_interrupted_run_cannot_be_resumed(tmp_path):
    (tmp_path / "partial").mkdir()
    (tmp_path / "partial" / "qc.json").write_text("{}", encoding="utf-8")
    with pytest.raises(ValueError) as info:
        report.require_empty_output(tmp_path / "partial")
    text = str(info.value)
    assert "must be empty" in text and "cannot be resumed" in text and "--out" in text
