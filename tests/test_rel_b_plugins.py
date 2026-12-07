"""Plugin contract fixes (release lane B, B3): stale edges, edge columns, quoting, shadowing."""
from __future__ import annotations

import json
import os
import sys
import textwrap
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from grnbench import plugins
from grnbench.infer import base as infer_base
from grnbench.infer import run_method
from grnbench.plugins import (
    PluginError,
    canonical_edge_frame,
    command_method_spec,
    python_method_spec,
    register_plugins,
)


def _frame_plugin(name: str, frame: pd.DataFrame):
    def model(adata, tf_list=None, **params):
        return frame.copy()
    return python_method_spec(model, name=name)


# --------------------------------------------------------------------------- #
# (a) a reused work folder must not hand back the previous run's edges
# --------------------------------------------------------------------------- #

def test_a_command_that_writes_nothing_does_not_get_the_previous_runs_edges(tmp_path, cascade_adata):
    flag = tmp_path / "already_ran.txt"
    script = tmp_path / "once.py"
    script.write_text(textwrap.dedent(f"""
        import sys, pathlib, pandas as pd
        out, flag = pathlib.Path(sys.argv[1]), pathlib.Path({str(flag)!r})
        if not flag.exists():                       # the first run writes; every later run writes nothing
            pd.DataFrame({{"source": ["TF_A"], "target": ["G_B"], "weight": [1.0]}}).to_csv(out, sep="\\t", index=False)
            flag.write_text("x")
    """), encoding="utf-8")
    spec = tmp_path / "once.json"
    spec.write_text(json.dumps({"name": "once", "format": "tsv", "workdir": str(tmp_path / "keep"),
                                "command": [sys.executable, str(script), "{out}"]}), encoding="utf-8")
    register_plugins([str(spec)])

    first, _ = run_method("once", cascade_adata, tf_list=["TF_A"])
    assert list(first["target"]) == ["G_B"]
    with pytest.raises(PluginError, match="wrote no edges"):
        run_method("once", cascade_adata, tf_list=["TF_A"])


# --------------------------------------------------------------------------- #
# (b) edge columns are matched by name
# --------------------------------------------------------------------------- #

def test_target_source_weight_order_is_not_swapped(cascade_adata):
    frame = pd.DataFrame({"target": ["G_B", "G_C"], "source": ["TF_A", "TF_A"], "weight": [0.9, 0.5]})
    infer_base.register_method(_frame_plugin("swapped-order", frame))
    edges, _ = run_method("swapped-order", cascade_adata)
    assert list(edges["source"]) == ["TF_A", "TF_A"] and list(edges["target"]) == ["G_B", "G_C"]
    assert list(edges["weight"]) == [0.9, 0.5]


def test_gene_tf_score_effect_keeps_the_direction_column(cascade_adata):
    frame = pd.DataFrame({"gene": ["G_B", "G_C"], "TF": ["TF_A", "TF_A"], "score": [0.9, 0.5], "effect": [1, -1]})
    infer_base.register_method(_frame_plugin("gene-tf-score", frame))
    edges, _ = run_method("gene-tf-score", cascade_adata)
    assert list(edges["source"]) == ["TF_A", "TF_A"] and list(edges["target"]) == ["G_B", "G_C"]
    assert list(edges["direction"]) == [1, -1]
    canon = canonical_edge_frame(frame)
    assert list(canon.columns) == ["source", "target", "weight", "direction"]
    assert list(canon["source"]) == ["TF_A", "TF_A"] and list(canon["direction"]) == [1, -1]


@pytest.mark.parametrize("columns", [["x", "y", "z"], ["a", "b", "c", "d"]])
def test_three_or_more_columns_with_no_known_names_are_refused_with_the_names_found(columns, cascade_adata):
    frame = pd.DataFrame({c: ["TF_A", "TF_A"] if i < 2 else [0.5, 0.4] for i, c in enumerate(columns)})
    shown = ", ".join(repr(c) for c in columns)
    with pytest.raises(PluginError, match="source, target, weight") as err:
        canonical_edge_frame(frame)
    assert shown in str(err.value)
    infer_base.register_method(_frame_plugin("anonymous-columns", frame))
    with pytest.raises(infer_base.MethodError, match="source, target, weight") as err:
        run_method("anonymous-columns", cascade_adata)
    assert shown in str(err.value)


def test_a_table_missing_only_the_weight_is_refused_not_completed_by_position(cascade_adata):
    frame = pd.DataFrame({"source": ["TF_A"], "target": ["G_B"], "note": ["hello"]})
    with pytest.raises(PluginError, match="weight"):
        canonical_edge_frame(frame)


def test_every_builtin_still_names_its_columns_in_a_way_the_matcher_reads(cascade_adata):
    """The builtins return source/target/weight or arboreto's TF/target/importance; none may be refused."""
    for name in ("spearman_signed", "pearson_signed", "mutual_info", "clr", "mrnet", "bicor"):
        edges, _ = run_method(name, cascade_adata, tf_list=["TF_A"])
        assert len(edges) > 0, name
    pytest.importorskip("arboreto")
    edges, _ = run_method("genie3", cascade_adata, tf_list=["TF_A"], n_estimators=5)
    assert set(edges["source"]) == {"TF_A"}


# --------------------------------------------------------------------------- #
# (c) a one-string command keeps the backslashes of a Windows path
# --------------------------------------------------------------------------- #

def test_windows_command_string_keeps_backslashes_and_drops_the_quotes():
    raw = r'"C:\Program Files\Tool\run.exe" --expr {expr} C:\data\x.tsv --name "a b"'
    assert plugins.split_command(raw, windows=True) == [r"C:\Program Files\Tool\run.exe", "--expr", "{expr}",
                                                r"C:\data\x.tsv", "--name", "a b"]
    assert plugins.split_command(r"C:\Python311\python.exe -c pass", windows=True) == [r"C:\Python311\python.exe", "-c", "pass"]


def test_posix_command_string_is_split_as_before():
    assert plugins.split_command("tool --a 'x y' --b \"z w\" c\\ d", windows=False) == ["tool", "--a", "x y", "--b", "z w", "c d"]


def test_command_string_with_a_native_path_runs(tmp_path, cascade_adata):
    """The interpreter's own path, quoted, in a one-string command: eaten backslashes made it unrunnable on Windows."""
    script = tmp_path / "w.py"
    script.write_text(textwrap.dedent("""
        import sys, pandas as pd
        pd.DataFrame({"source": ["TF_A"], "target": ["G_B"], "weight": [1.0]}).to_csv(sys.argv[1], sep="\\t", index=False)
    """), encoding="utf-8")
    exe, py = str(sys.executable), str(script)
    unquoted = f"{exe} {py} {{out}}"                              # backslashes bare: the case shlex.split ate
    quoted = f'"{exe}" "{py}" {{out}}'
    spec = command_method_spec({"name": "native-path", "format": "tsv",
                                "command": quoted if (" " in exe or " " in py) else unquoted})
    infer_base.register_method(spec)
    edges, _ = run_method("native-path", cascade_adata, tf_list=["TF_A"])
    assert list(edges["target"]) == ["G_B"]


# --------------------------------------------------------------------------- #
# (d) an entry point named like a built-in is refused with a warning
# --------------------------------------------------------------------------- #

def test_an_entry_point_named_like_a_builtin_is_warned_about_and_does_not_replace_it(monkeypatch):
    class _Model:
        name = "spearman_signed"

        def infer(self, adata, tf_list=None, **params):
            return pd.DataFrame({"source": ["a"], "target": ["b"], "weight": [1.0]})

    class _EP:
        name = "spearman_signed"
        value = "some_pkg:_Model"

        def load(self):
            return _Model

    monkeypatch.setattr("importlib.metadata.entry_points", lambda **kw: [_EP()])
    plugins._loaded_entry_points = False
    with pytest.warns(UserWarning, match="spearman_signed.*built-in"):
        plugins.ensure_plugins_loaded()
    assert infer_base.REGISTRY["spearman_signed"].origin == "builtin"


# --------------------------------------------------------------------------- #
# (e) replace=True never silently replaces a built-in
# --------------------------------------------------------------------------- #

def _model_file(tmp_path: Path, name: str, marker: str) -> str:
    path = tmp_path / f"{marker}.py"
    path.write_text(textwrap.dedent(f"""
        import pandas as pd
        class Model:
            name = {name!r}
            def infer(self, adata, tf_list=None, **params):
                return pd.DataFrame({{"source": [{marker!r}], "target": ["t"], "weight": [1.0]}})
    """), encoding="utf-8")
    return f"{path}:Model"


def test_an_uploaded_model_named_like_a_builtin_is_refused_even_with_replace(tmp_path, cascade_adata):
    ref = _model_file(tmp_path, "pearson_signed", "mine")
    with pytest.raises(PluginError, match="pearson_signed.*built-in"):
        register_plugins([ref], replace=True)
    assert infer_base.REGISTRY["pearson_signed"].origin == "builtin"
    edges, _ = run_method("pearson_signed", cascade_adata, tf_list=["TF_A"])
    assert (edges["source"] == "TF_A").all()


def test_replacing_a_builtin_needs_an_explicit_flag(tmp_path):
    ref = _model_file(tmp_path, "pearson_signed", "mine")
    register_plugins([ref], replace=True, replace_builtin=True)
    assert infer_base.REGISTRY["pearson_signed"].origin == "python"


def test_register_method_replace_does_not_touch_a_builtin_without_the_flag():
    spec = python_method_spec(lambda adata, tf_list=None, **p: None, name="spearman_signed")
    with pytest.raises(infer_base.MethodError, match="built-in"):
        infer_base.register_method(spec, replace=True)
    infer_base.register_method(spec, replace=True, allow_builtin=True)
    assert infer_base.REGISTRY["spearman_signed"] is spec


def test_a_user_model_can_still_be_registered_again_under_its_name(tmp_path, cascade_adata):
    first = _model_file(tmp_path, "my-model", "first")
    second = _model_file(tmp_path, "my-model", "second")
    register_plugins([first], replace=True)
    register_plugins([first], replace=True)                      # the same model again: a no-op, not an error
    register_plugins([second], replace=True)                     # another file under the same name: replaces it
    edges, prov = run_method("my-model", cascade_adata)
    assert list(edges["source"]) == ["second"] and prov["origin"] == "python"
