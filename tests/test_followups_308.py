"""Review notes of issue 308: counters re-read from ``report.json`` are written as text in the HTML report, and a
one-string plugin command is split by the plugin module's own splitter."""
import numpy as np

from grnbench import html_report, plugins

HOSTILE = "<img src=x onerror=alert(1)>"


def test_null_counters_of_a_reread_report_are_escaped():
    methods = {"m": {"null": {"observed": 0.5, "n_nulls_used": HOSTILE, "n_nulls_degenerate": HOSTILE}}}
    out = html_report._nulls_section(methods)
    assert HOSTILE not in out
    assert out.count("&lt;img src=x") >= 2


def test_a_text_counter_does_not_enter_the_degenerate_total():
    methods = {"a": {"null": {"n_nulls_degenerate": 2}}, "b": {"null": {"n_nulls_degenerate": HOSTILE}}}
    out = html_report._nulls_section(methods)
    assert "2 shuffle(s)" in out


def test_numpy_and_float_counters_still_enter_the_degenerate_total():
    methods = {"a": {"null": {"n_nulls_degenerate": np.int64(2)}}, "b": {"null": {"n_nulls_degenerate": 3.0}}}
    out = html_report._nulls_section(methods)
    assert "5.0 shuffle(s)" in out


def test_the_number_of_nulls_in_the_header_is_escaped():
    out = html_report.render_html({"methods": {}, "null_mode": "random", "n_nulls": HOSTILE})
    assert HOSTILE not in out


def test_a_command_string_is_split_by_the_plugin_splitter(monkeypatch):
    seen = []
    monkeypatch.setattr(plugins, "split_command", lambda raw: seen.append(raw) or ["tool"])
    plugins.command_method_spec({"name": "split-check", "command": "tool --a", "format": "tsv"})
    assert seen == ["tool --a"]
