"""E3: labels that come from the data are made inert wherever the interface writes Markdown.

A cell type such as ``a`![x](http://127.0.0.1:8799/ct.png)`z`` used to end its code span and become a live image that
the browser fetched. Helpers are checked on their own; pages are rendered with Streamlit's AppTest and every Markdown
element is read back with a small CommonMark-style oracle (no Markdown parser is installed, and none is added)."""
import re
from pathlib import Path

import pandas as pd
import pytest

from grnbench.demo import write_demo
from grnbench.report import code_span, md_escape
from grnbench.ui import logic

ROOT = Path(__file__).resolve().parents[1]
APP = ROOT / "src" / "grnbench" / "ui" / "app.py"

IMG = "a`![x](http://127.0.0.1:8799/ct.png)`z"
SCRIPT = "<script>document.title='X'</script>"
LINK = "[click me](javascript:alert(1))"
ONERROR = "<img src=x onerror=alert(1)>"
DOLLAR = "$$\\href{javascript:alert(1)}{x}$$"
DIRECTIVE = ":red[loud] :material/delete: ![](http://127.0.0.1:8799/d.png)"
NEWLINE = "line one\n\n# heading\n- item\n| a | b |\n|---|---|"
TICKS = "``` ``a``` ` `` ``` x"
HOSTILE = [IMG, SCRIPT, LINK, ONERROR, DOLLAR, DIRECTIVE, NEWLINE, TICKS, "back\\slash\\", "*bold* _it_ ~~del~~",
           "http://127.0.0.1:8799/auto.png", "&lt;b&gt; &amp; &#60;i&#62;", "![", "](", "<", "`"]


def reads_as_text(markdown: str, blocks: bool = True) -> bool:
    """True when Markdown source ``markdown`` can hold no image, link, tag, heading or math from data: after the
    backslash-escaped characters and the proper code spans are taken out, nothing that opens one is left."""
    t = re.sub(r"\\[\\`*_\[\]()<>#|~!$&:]", "", str(markdown))
    t = re.sub(r"(?<!`)(`+)(?!`)(.+?)(?<!`)\1(?!`)", "", t, flags=re.S)
    inline = r"!\[|<[A-Za-z/!?]|\]\(|\$\$"
    return not re.search(inline + (r"|^#|^\s*[-*+] |^\|" if blocks else ""), t, flags=re.M)


# --------------------------------------------------------------------------- #
# the two helpers
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("label", HOSTILE)
def test_md_escape_leaves_nothing_markdown_can_read(label):
    out = md_escape(label)
    assert "\n" not in out
    assert reads_as_text(out), out
    assert reads_as_text(f"**{out}** and (see {out})")


@pytest.mark.parametrize("label", HOSTILE)
def test_code_span_cannot_be_closed_by_the_data(label):
    out = code_span(label)
    assert "\n" not in out
    assert reads_as_text(f"before {out} after {out}.")
    m = re.fullmatch(r"(`+) ?(.*?) ?\1", out, flags=re.S)
    assert m and m.group(2).strip() == " ".join(label.split()).strip()
    fence = len(m.group(1))
    assert all(len(run) != fence for run in re.findall(r"`+", m.group(2)))


def test_md_escape_keeps_readable_text_readable():
    assert md_escape("CD4 T cells") == "CD4 T cells"
    assert md_escape("alpha-beta (high)") == "alpha-beta \\(high\\)"
    assert md_escape(12) == "12" and md_escape(None) == "None"
    assert md_escape("a\n\n b\t c") == "a b c"


def test_javascript_links_stay_inert():
    assert reads_as_text(md_escape(LINK)) and reads_as_text(md_escape("javascript:alert(1)"))
    assert "](" not in re.sub(r"\\.", "", md_escape(LINK))


def test_plain_error_drops_class_names_and_the_work_folder():
    work = "C:" + chr(92) + chr(92).join(["Users", "me", "grnbench_runs"])        # a made-up work folder
    msg = logic.plain_error(ValueError(f"IngestError: cannot read {work}{chr(92)}uploads{chr(92)}x.h5ad: bad"), [work])
    assert msg == "cannot read x.h5ad: bad"
    assert logic.plain_error(RuntimeError("RuntimeError: ValueError: inner")) == "inner"
    assert logic.plain_error(KeyError()) .startswith("something went wrong")
    assert logic.plain_error(Exception("a b/c d")) == "a b/c d"


def test_a_plan_warning_keeps_its_question_and_escapes_its_data():
    raw = "ambient_rna: best option '<img src=x>' is unavailable (missing: r:celda); using 'none'."
    said = logic.plain_warning(raw, escape=True)
    assert "**" in said and reads_as_text(said)
    assert logic.plain_warning(SCRIPT, escape=True) == md_escape(SCRIPT)
    assert logic.plain_warning(raw) == logic.plain_warning(raw, escape=False)


# --------------------------------------------------------------------------- #
# the pages
# --------------------------------------------------------------------------- #
def _at(timeout=180):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest
    return AppTest.from_file(str(APP), default_timeout=timeout)


@pytest.fixture(scope="module")
def demo(tmp_path_factory):
    d = tmp_path_factory.mktemp("remd")
    paths = write_demo(d / "demo", n_cells=900, n_genes=700, n_tfs=12, targets_per_tf=10)
    tfs = paths["tfs"].read_text().split()
    res = logic.analyze(paths["counts"], tf_list=tfs, choices={"context_scope": "pooled"})
    return d, paths, tfs, res


def _page(demo, step, mutate=None, **extra):
    d, paths, tfs, res = demo
    plan = res["plan"].__class__.from_dict(res["plan"].to_dict())
    if mutate:
        mutate(plan)
    at = _at()
    state = dict(workdir=d, data_path=str(paths["counts"]), tfs=tfs, reference=None, diag=res["diag"], plan=plan,
                 step=step)
    state.update(extra)
    for k, v in state.items():
        at.session_state[k] = v
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    return at


def _markdown_sources(at):
    out = []
    for kind in ("markdown", "caption", "error", "warning", "info", "success"):
        # an element drawn with allow_html is the app's own HTML (the style sheet, the brand, the headers): no data
        out += [(kind, str(el.value)) for el in getattr(at, kind) if not getattr(el, "allow_html", False)]
    out += [("metric label", str(m.label)) for m in at.metric]
    out += [("radio option", str(o)) for r in at.radio for o in r.options]
    out += [("expander", str(e.label)) for e in list(at.expander) + list(at.status)]
    return out


def _assert_inert(at, must_show=()):
    bad = [(kind, text[:200]) for kind, text in _markdown_sources(at) if not reads_as_text(text, blocks=False)]
    assert not bad, bad
    page = " ".join(text for _, text in _markdown_sources(at))
    for needle in must_show:
        assert needle in page, needle


def test_pipeline_page_shows_hostile_cell_types_and_warnings_as_text(demo):
    def mutate(plan):
        for ctx, label in zip(plan.contexts, [IMG, SCRIPT]):
            ctx["name"] = label
        plan.warnings = [f"ambient_rna: best option '{ONERROR}' is unavailable (missing: {IMG}); using 'none'.",
                         f"Sources disagree on organism: {SCRIPT} {LINK}"]
    at = _page(demo, "3 · Pipeline", mutate)
    _assert_inert(at)
    cells = [t for k, t in _markdown_sources(at) if t.startswith("**Cellular contexts:**")]
    assert cells and "ct.png" in cells[0]       # shown, but inside a code span the data cannot close


def test_profile_page_shows_hostile_notes_as_text(demo):
    def mutate(plan):
        plan.profile["notes"] = [IMG, SCRIPT, LINK]
    at = _page(demo, "2 · Profile", mutate)
    _assert_inert(at)


def test_clean_page_shows_hostile_contexts_and_errors_as_text(demo, tmp_path):
    d = demo[0]
    records = [{"context": IMG, "error": f"{SCRIPT} {LINK}", "manifest": None, "processed": None,
                "out_dir": str(d / "clean" / "x"),
                "cli": ["grnbench", "prep", "d.h5ad", f"--subset-value={IMG}", "--out", "OUT/x"]},
               {"context": ONERROR, "error": "'" + IMG + "'", "manifest": None, "processed": None,
                "out_dir": str(d / "clean" / "y"), "cli": ["grnbench", "prep", "d.h5ad", f"--subset-value={ONERROR}"]}]
    at = _page(demo, "5 · Clean", lambda plan: plan.contexts.__setitem__(0, {**plan.contexts[0], "name": IMG}),
               records=records)
    _assert_inert(at)
    at.radio(key="cmd_shell").set_value("bash").run()
    assert not at.exception
    _assert_inert(at)


def test_models_page_shows_hostile_model_failures_as_text(demo):
    records = [{"context": IMG, "error": None, "manifest": None, "processed": "x.h5ad", "out_dir": "o", "cli": ["g"]}]
    runs = pd.DataFrame([{"context": IMG, "method": SCRIPT, "edges": None, "error": f"{LINK} {ONERROR}",
                          "processed": "x.h5ad", "n_edges": None, "seconds": 0.1}], columns=logic.RUN_COLUMNS)
    at = _page(demo, "6 · Models", None, records=records, runs=runs)
    _assert_inert(at)
    assert any("did not finish" in t for k, t in _markdown_sources(at))


def test_the_explore_data_radio_escapes_stage_names(demo):
    records = [{"context": IMG, "error": None, "manifest": None, "processed": "x.h5ad", "out_dir": "o", "cli": ["g"]}]
    d, paths, tfs, res = demo
    at = _page(demo, "Explore data", None, records=records, explore_stage="As loaded (raw counts)")
    _assert_inert(at)
    assert any(IMG.replace("`", "") not in str(o) or "\\" in str(o) for r in at.radio for o in r.options)


def test_the_run_panel_summary_escapes_the_names_it_shows_as_html():
    from grnbench.ui import style
    html = style.summary_html([("Data", SCRIPT), ("Reference", ONERROR), ("Models", IMG)])
    assert "<script" not in html and "<img" not in html and "onerror" not in re.sub(r"&[a-z]+;", "", html).split("=")[0]
    assert "&lt;script&gt;" in html
