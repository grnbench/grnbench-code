"""CLI boundary fixes: clean errors instead of tracebacks, no silently ignored flags."""
from __future__ import annotations

import json
import os
import subprocess
import sys

import pytest

from grnbench.cli_calibrate import main as calibrate_main
from grnbench.cli_compare import main as compare_main
from grnbench.cli_eval import main as eval_main
from grnbench.cli_infer import main as infer_main
from grnbench.cli_main import main as grnbench_main
from grnbench.cli_nomenclature import main as nomenclature_main
from grnbench.cli_run import main as run_main
from grnbench.plugins import PluginError, register_plugins


@pytest.fixture()
def dataset(tmp_path, synthetic_adata):
    src = tmp_path / "data.h5ad"
    synthetic_adata.write_h5ad(src)
    tfs = tmp_path / "tfs.txt"
    tfs.write_text("GENE100\nGENE200\nGENE300\n", encoding="utf-8")
    return src, tfs


@pytest.fixture()
def gold_and_edges(tmp_path):
    edges = tmp_path / "m.edges.tsv"
    edges.write_text("source\ttarget\tweight\nA\tB\t3\nA\tC\t2\nB\tC\t1\n", encoding="utf-8")
    gold = tmp_path / "gold.tsv"
    gold.write_text("regulator\ttarget\nA\tB\n", encoding="utf-8")
    return edges, gold


# 1 ---------------------------------------------------------------------------
def test_run_out_is_a_file_is_a_clean_error(tmp_path, capsys):
    f = tmp_path / "afile"
    f.write_text("x", encoding="utf-8")
    assert run_main(["--data", "nope.h5ad", "--out", str(f)]) == 1
    assert "Output directory must be a folder" in capsys.readouterr().err


# 2 ---------------------------------------------------------------------------
def test_compare_empty_scores_file_exits_2(tmp_path, capsys):
    scores = tmp_path / "s.csv"
    scores.write_bytes(b"")
    rc = compare_main([str(scores), "--out", str(tmp_path / "o"), "--unit-description", "datasets",
                       "--assume-independent-units"])
    assert rc == 2
    assert "grnbench compare" in capsys.readouterr().err


# 3 ---------------------------------------------------------------------------
def _spec_case(tmp_path, kind):
    if kind == "timeout":
        p = tmp_path / "t.json"
        p.write_text(json.dumps({"name": "fx_timeout", "command": ["echo"], "timeout_s": "abc"}))
    elif kind == "command_int":
        p = tmp_path / "c.json"
        p.write_text(json.dumps({"name": "fx_cmdint", "command": 5}))
    elif kind == "env_list":
        p = tmp_path / "e.json"
        p.write_text(json.dumps({"name": "fx_envlist", "command": ["echo"], "env": ["A=1"]}))
    elif kind == "binary":
        p = tmp_path / "x.json"
        p.write_bytes(b"\xff\xfe\x00\x80\x81binary")
    elif kind == "yaml":
        p = tmp_path / "bad.yaml"
        p.write_text("name: [unclosed\n  - : :\n", encoding="utf-8")
    else:
        p = tmp_path / "adir.json"
        p.mkdir()
    return p


@pytest.mark.parametrize("kind", ["timeout", "command_int", "env_list", "binary", "yaml", "dir"])
def test_malformed_plugin_spec_is_a_plugin_error(tmp_path, capsys, kind):
    p = _spec_case(tmp_path, kind)
    with pytest.raises(PluginError) as ei:
        register_plugins([str(p)])
    assert p.name in str(ei.value)
    rc = infer_main([str(tmp_path / "d.h5ad"), "--out", str(tmp_path / "o"), "--plugin", str(p)])
    assert rc == 1
    assert "[PLUGIN ERROR]" in capsys.readouterr().err


# 4 ---------------------------------------------------------------------------
@pytest.mark.skipif(os.name != "nt", reason="backslash paths are a Windows concern")
def test_plugin_command_string_keeps_windows_backslashes(tmp_path):
    from grnbench.plugins import command_method_spec
    exe = os.path.join(os.environ.get("SystemRoot", r"C:\Windows"), "System32", "whoami.exe")
    spec = command_method_spec({"name": "fx_win", "command": exe})
    assert spec.probe()[0], spec.probe()
    quoted = command_method_spec({"name": "fx_win_q", "command": f'"{exe}" /?'})
    assert quoted.probe()[0], quoted.probe()


# 5 ---------------------------------------------------------------------------
@pytest.mark.parametrize("flag", ["--overlap-k", "--top-k"])
@pytest.mark.parametrize("value", ["0", "-3"])
def test_eval_rejects_non_positive_k_at_parse_time(gold_and_edges, tmp_path, flag, value, capsys):
    edges, gold = gold_and_edges
    with pytest.raises(SystemExit) as ei:
        eval_main([str(edges), "--gold", str(gold), "--out", str(tmp_path / "o"), flag, value])
    assert ei.value.code == 2
    assert not (tmp_path / "o").exists()


@pytest.mark.parametrize("argv, needle", [
    (["--methods", "geni3"], "geni3"),
    (["--plugin", "no_such_spec.json"], "no_such_spec.json"),
    (["--stability", "--gold", "dorotheaABC", "--stability-frac", "1.5"], "stability-frac"),
])
def test_run_validates_cheap_options_before_prep(tmp_path, capsys, argv, needle):
    out = tmp_path / "o"
    rc = run_main(["--data", "nope.h5ad", "--out", str(out), *argv])
    cap = capsys.readouterr()
    assert rc == 1 and needle in cap.err
    assert "preprocessing" not in cap.out
    assert not out.exists()


def test_run_rejects_non_positive_top_k_at_parse_time(tmp_path):
    with pytest.raises(SystemExit) as ei:
        run_main(["--data", "x.h5ad", "--out", str(tmp_path / "o"), "--overlap-k", "0"])
    assert ei.value.code == 2


def test_run_eval_crash_writes_failed_manifest(dataset, tmp_path, monkeypatch, capsys):
    src, tfs = dataset
    gold = tmp_path / "gold.tsv"
    gold.write_text("regulator\ttarget\nGENE100\tGENE101\n", encoding="utf-8")

    def boom(argv):
        raise RuntimeError("boom in eval")
    monkeypatch.setattr("grnbench.cli_eval.main", boom)
    out = tmp_path / "run"
    rc = run_main(["--data", str(src), "--out", str(out), "--tf-list", str(tfs),
                   "--methods", "spearman_signed", "--gold", str(gold), "--n-hvg", "all"])
    assert rc != 0
    manifest = json.loads((out / "run_manifest.json").read_text(encoding="utf-8"))
    assert "fail" in manifest["status"]
    diag = json.loads((out / "diagnostics.json").read_text(encoding="utf-8"))
    assert diag["outcome"] != "partial"


# 6 ---------------------------------------------------------------------------
def test_run_warns_about_eval_flags_without_gold(tmp_path, capsys):
    run_main(["--data", "nope.h5ad", "--out", str(tmp_path / "o"), "--stability", "--n-nulls", "7"])
    err = capsys.readouterr().err
    assert "--gold" in err and "--stability" in err and "--n-nulls" in err


# 7 ---------------------------------------------------------------------------
def test_nomenclature_check_without_usable_snapshot_exits_1(tmp_path, capsys):
    empty = tmp_path / "snap"
    empty.mkdir()
    assert nomenclature_main(["check", "--nomenclature", str(empty)]) == 1
    assert "not usable" in capsys.readouterr().out


# 8 ---------------------------------------------------------------------------
def test_infer_deduplicates_methods(dataset, tmp_path, capsys):
    src, tfs = dataset
    rc = infer_main([str(src), "--out", str(tmp_path / "o"), "--tf-list", str(tfs),
                     "--methods", "spearman_signed,spearman_signed"])
    assert rc == 0
    assert capsys.readouterr().out.count("running spearman_signed") == 1


# 9 ---------------------------------------------------------------------------
def test_duplicate_plugin_name_in_one_file_is_a_collision(tmp_path):
    p = tmp_path / "dup.json"
    p.write_text(json.dumps([{"name": "fx_dup", "command": ["echo"]},
                             {"name": "fx_dup", "command": ["echo", "2"]}]), encoding="utf-8")
    with pytest.raises(PluginError, match="fx_dup"):
        register_plugins([str(p)])


# 10 --------------------------------------------------------------------------
def test_eval_missing_prep_manifest_names_the_flag(gold_and_edges, tmp_path, capsys):
    edges, gold = gold_and_edges
    rc = eval_main([str(edges), "--gold", str(gold), "--out", str(tmp_path / "o"),
                    "--prep-manifest", str(tmp_path / "missing.json")])
    err = capsys.readouterr().err
    assert rc == 1
    assert "--prep-manifest" in err and "[GOLD ERROR]" not in err


# 11 --------------------------------------------------------------------------
def test_eval_warns_about_ignored_stability_and_thinning_flags(gold_and_edges, tmp_path, capsys):
    edges, gold = gold_and_edges
    eval_main([str(edges), "--gold", str(gold), "--out", str(tmp_path / "o"), "--skip-nulls",
               "--stability-n", "9", "--thinning-draws", "7"])
    err = capsys.readouterr().err
    assert "--stability-n" in err and "--stability-data" in err
    assert "--thinning-draws" in err and "--gold-thinning-sensitivity" in err


# 12 --------------------------------------------------------------------------
@pytest.mark.parametrize("payload", ["[]", "5", "null", '{"scenarios": 5}'])
def test_calibrate_non_object_config_is_clean(tmp_path, capsys, payload):
    cfg = tmp_path / "c.json"
    cfg.write_text(payload, encoding="utf-8")
    assert calibrate_main(["--config", str(cfg), "--out", str(tmp_path / "o")]) == 2
    assert "grnbench calibrate" in capsys.readouterr().err


# 13 --------------------------------------------------------------------------
@pytest.mark.parametrize("cmd", ["audit", "check-release"])
def test_help_usage_names_the_subcommand(cmd):
    r = subprocess.run([sys.executable, "-m", "grnbench", cmd, "--help"],
                       capture_output=True, text=True)
    assert r.stdout.startswith(f"usage: grnbench {cmd}"), r.stdout[:80]


def test_report_help_has_no_rst_backticks(capsys):
    with pytest.raises(SystemExit):
        grnbench_main(["report", "--help"])
    assert "``" not in capsys.readouterr().out
