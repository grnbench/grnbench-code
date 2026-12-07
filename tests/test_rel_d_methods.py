"""D3: the default method set is loud about the methods it leaves out.

``--methods available`` (the default) used to drop every unavailable default method before the skip list was
built: no [SKIP] line, ``methods_skipped: {}``, while the README promises that unavailable methods are skipped
loudly.
"""
from __future__ import annotations

import json

import pytest

from grnbench import cli_infer


def _table(unavailable: dict[str, str], *, extras: dict[str, str] | None = None) -> list[dict]:
    rows = [{"name": "spearman_signed", "origin": "builtin", "available": True, "unavailable_reason": "",
             "description": "x", "default": True}]
    rows += [{"name": n, "origin": "builtin", "available": False, "unavailable_reason": why,
              "description": "x", "default": True} for n, why in unavailable.items()]
    rows += [{"name": n, "origin": "plugin", "available": False, "unavailable_reason": why,
              "description": "x", "default": False} for n, why in (extras or {}).items()]
    return rows


@pytest.fixture()
def dataset(tmp_path, synthetic_adata):
    src = tmp_path / "data.h5ad"
    synthetic_adata.write_h5ad(src)
    tfs = tmp_path / "tfs.txt"
    tfs.write_text("GENE100\nGENE200\nGENE300\n", encoding="utf-8")
    return src, tfs


def _infer(dataset, out, methods, monkeypatch, table):
    src, tfs = dataset
    monkeypatch.setattr(cli_infer, "list_methods", lambda: table)
    return cli_infer.main([str(src), "--out", str(out), "--tf-list", str(tfs), "--methods", methods])


def _skip_lines(err: str) -> list[str]:
    return [line for line in err.splitlines() if line.startswith("[SKIP]")]


def test_default_set_names_each_unavailable_default_method(tmp_path, dataset, monkeypatch, capsys):
    table = _table({"genie3": "arboreto not installed", "aracne3": "GRNBENCH_ARACNE3_BIN not set"},
                   extras={"extra_one": "needs R"})
    out = tmp_path / "out"
    assert _infer(dataset, out, "available", monkeypatch, table) == 0           # exit code unchanged
    captured = capsys.readouterr()
    lines = _skip_lines(captured.err)
    assert any(l.startswith("[SKIP] genie3:") and "arboreto not installed" in l for l in lines), lines
    assert any(l.startswith("[SKIP] aracne3:") and "GRNBENCH_ARACNE3_BIN" in l for l in lines), lines
    assert not any("extra_one" in l for l in lines), "an extra is not in the default set"
    manifest = json.loads((out / "inference_manifest.json").read_text(encoding="utf-8"))
    assert manifest["methods_skipped"] == {"genie3": "arboreto not installed", "aracne3": "GRNBENCH_ARACNE3_BIN not set"}
    assert manifest["status"] == "complete", "nobody asked for them: the run is not partial"
    assert "1 method ran, 2 unavailable (see grnbench methods)" in captured.out


def test_many_unavailable_methods_are_one_line_with_the_reasons(tmp_path, dataset, monkeypatch, capsys):
    table = _table({f"m{i}": ("arboreto not installed" if i < 3 else "needs R") for i in range(5)})
    out = tmp_path / "out"
    assert _infer(dataset, out, "available", monkeypatch, table) == 0
    captured = capsys.readouterr()
    lines = _skip_lines(captured.err)
    assert len(lines) == 1, lines
    for name in ("m0", "m1", "m2", "m3", "m4"):
        assert name in lines[0]
    assert "arboreto not installed" in lines[0] and "needs R" in lines[0]
    manifest = json.loads((out / "inference_manifest.json").read_text(encoding="utf-8"))
    assert sorted(manifest["methods_skipped"]) == ["m0", "m1", "m2", "m3", "m4"]
    assert "1 method ran, 5 unavailable (see grnbench methods)" in captured.out


def test_all_also_names_the_unavailable_extras(tmp_path, dataset, monkeypatch, capsys):
    table = _table({}, extras={"extra_one": "needs R"})
    out = tmp_path / "out"
    assert _infer(dataset, out, "all", monkeypatch, table) == 0
    assert any("extra_one" in l and "needs R" in l for l in _skip_lines(capsys.readouterr().err))


def test_nothing_unavailable_stays_quiet(tmp_path, dataset, monkeypatch, capsys):
    out = tmp_path / "out"
    assert _infer(dataset, out, "available", monkeypatch, _table({})) == 0
    captured = capsys.readouterr()
    assert _skip_lines(captured.err) == []
    assert captured.out.strip().splitlines()[-1] == "inference complete: 1 method ran"
    manifest = json.loads((out / "inference_manifest.json").read_text(encoding="utf-8"))
    assert manifest["methods_skipped"] == {}


def test_an_explicit_request_for_an_unavailable_method_is_still_partial(tmp_path, dataset, monkeypatch, capsys):
    table = _table({"genie3": "arboreto not installed"})
    out = tmp_path / "out"
    assert _infer(dataset, out, "spearman_signed,genie3", monkeypatch, table) == 0
    captured = capsys.readouterr()
    assert [l for l in _skip_lines(captured.err) if l.startswith("[SKIP] genie3:")]
    manifest = json.loads((out / "inference_manifest.json").read_text(encoding="utf-8"))
    assert manifest["status"] == "partial" and "genie3" in manifest["methods_skipped"]
