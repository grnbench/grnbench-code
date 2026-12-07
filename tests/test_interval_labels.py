"""Issue #178 option C (D-039): every per-pair interval a report prints says it is per pair and
not adjusted for multiplicity. Numbers are untouched (the A/B regeneration in the PR shows it)."""
import json
import math
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks"))
RESULTS = ROOT / "benchmarks" / "results"
LABEL = "not adjusted for multiplicity"

pytestmark = pytest.mark.skipif(not (RESULTS / "EXP-20260925-LM-2" / "rows").exists(),
                                reason="results not checked out")


def _same(a, b) -> bool:
    """Equal, floats to 1e-12 relative: the committed CONFIRM.json was written on Windows, and on Linux
    four p-values come out 1 ulp apart (relative 1.1e-16 to 2.8e-16, measured 2/11/2026, numpy 2.4.6)."""
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(_same(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(_same(x, y) for x, y in zip(a, b))
    if isinstance(a, float) or isinstance(b, float):
        return isinstance(a, (int, float)) and isinstance(b, (int, float)) and math.isclose(a, b, rel_tol=1e-12)
    return a == b


def _interval_headers(text: str) -> list[str]:
    return [l for l in text.splitlines() if l.startswith("|") and "interval" in l]


def test_real_bench_declared_comparisons_heading_and_header():
    import real_bench
    df = pd.read_csv(RESULTS / "engine-2026-09-25-models" / "test12" / "all_rows_real.csv")
    lines = real_bench.models_section(df)
    heads = [l for l in lines if l.startswith("#### Declared comparisons")]
    assert heads and all(LABEL in h for h in heads)
    hdrs = _interval_headers("\n".join(lines))
    assert hdrs and all("per pair, " + LABEL in h for h in hdrs)


def test_unlabelled_declared_tables_equal_the_committed_report():
    """Gates (motif_sensitivity.gate2, epr_power) compare printed lines with committed reports:
    without the label, the new tables are the committed lines, numbers and family sizes included."""
    import real_bench
    run = RESULTS / "engine-2026-09-25-models" / "test12"
    df = pd.read_csv(run / "all_rows_real.csv")
    committed = (run / "REPORT_REAL.md").read_text(encoding="utf-8").splitlines()

    def declared(lines):
        out, inside = [], False
        for l in lines:
            if l.startswith("#"):
                inside = l.startswith("#### Declared comparisons")
            if inside and (l.startswith("#") or l.startswith("|")):
                out.append(l)
        return out
    new = declared(real_bench.models_section(df))
    assert new != declared(committed)                       # the label is there
    assert [real_bench.without_interval_label(l) for l in new] == declared(committed)


def test_candidate_study_confirm_header_and_intro(tmp_path):
    import shutil

    import candidate_study
    src = RESULTS / "EXP-20261003-LM-1"
    shutil.copytree(src / "rows", tmp_path / "rows")
    body = candidate_study.confirm_report(tmp_path)
    hdrs = _interval_headers(body)
    assert hdrs and all("per pair, " + LABEL in h for h in hdrs)
    assert body.split("\n\n")[1].count(LABEL) == 1  # the intro paragraph says it once
    # the numbers written to CONFIRM.json are the committed ones
    assert _same(json.loads((tmp_path / "CONFIRM.json").read_text(encoding="utf-8")),
                 json.loads((src / "CONFIRM.json").read_text(encoding="utf-8")))


def test_texreport_captions_headers_primary_and_fallback(tmp_path):
    from grnbench import texreport
    df = texreport.load_rows(RESULTS / "EXP-20260925-LM-2")
    macros, inputs, comps = texreport._tables(df, tmp_path)
    tex = [p.read_text(encoding="utf-8") for p in sorted((tmp_path / "tables").glob("comparisons_*.tex"))]
    assert tex
    for t in tex:
        cap = next(l for l in t.splitlines() if "\\caption" in l or "caption{" in l or "directed" in l)
        assert LABEL in t.split("\\begin{tabular}")[0], cap         # caption
        header = t.split("\\midrule")[0].split("\\toprule")[1]
        assert "interval\\\\(per pair)" in header                 # header row: short, stacked (LM review of #189)
        assert LABEL not in header                               # the full label lives in the caption
    para = texreport._primary_one("pearson_motif > pearson_signed | auprc_ratio | auto",
                                  {"type": "confirmatory"}, comps)
    assert LABEL in para
    fb = texreport._text_fallback(tmp_path, "EXP-X", {}, comps).read_text(encoding="utf-8")
    assert all("per pair, " + LABEL in h for h in _interval_headers(fb))


def test_compare_runs_summary_line_labels_the_interval():
    import compare_runs
    pair = pd.DataFrame({"a": [1.5, 1.42, 1.61, 1.33], "b": [1.3, 1.31, 1.4, 1.29]})
    line, ok = compare_runs._summary(pair)
    assert ok and LABEL in line and "per pair" in line
