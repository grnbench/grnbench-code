"""Availability probes say what is wrong (release lane B, B8)."""
from __future__ import annotations

import os
import stat

import pytest

from grnbench.infer import aracne3, cistarget
from grnbench.infer.base import REGISTRY


def test_a_file_that_cannot_be_run_is_not_listed_as_available(monkeypatch, tmp_path):
    """On Windows ``os.access(X_OK)`` is true for any file, so a text file passed the probe and failed with
    WinError 193 at run time; there a program needs one of the PATHEXT endings."""
    exe = tmp_path / "ARACNe3_app_release"
    exe.write_text("not a program")
    exe.chmod(exe.stat().st_mode & ~(stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH))
    monkeypatch.setenv(aracne3.ENV_BIN, str(exe))
    ok, why = aracne3.aracne3_availability()
    assert not ok and "not executable" in why and str(tmp_path) not in why


@pytest.mark.skipif(os.name != "nt", reason="Windows decides by the file name's ending")
@pytest.mark.parametrize("suffix,runnable", [(".exe", True), (".EXE", True), (".cmd", True),
                                             (".sh", False), (".txt", False), ("", False)])
def test_on_windows_the_ending_decides(monkeypatch, tmp_path, suffix, runnable):
    exe = tmp_path / f"ARACNe3_app_release{suffix}"
    exe.write_text("x")
    monkeypatch.setenv(aracne3.ENV_BIN, str(exe))
    assert aracne3.aracne3_availability()[0] is runnable


def test_a_missing_cistarget_folder_says_it_does_not_exist_not_that_it_is_unset(monkeypatch, tmp_path):
    monkeypatch.delenv(cistarget.ENV_DIR, raising=False)
    ok, why = cistarget.cistarget_availability()
    assert not ok and "not set" in why

    monkeypatch.setenv(cistarget.ENV_DIR, str(tmp_path / "no-such-folder"))
    ok, why = cistarget.cistarget_availability()
    assert not ok and "does not exist" in why and "not set" not in why
    assert str(tmp_path) not in why                          # the reason goes into run manifests

    a_file = tmp_path / "rankings.feather"
    a_file.write_text("x")
    monkeypatch.setenv(cistarget.ENV_DIR, str(a_file))
    ok, why = cistarget.cistarget_availability()
    assert not ok and "not a folder" in why


def test_an_empty_cistarget_folder_still_says_what_is_missing(monkeypatch, tmp_path):
    pytest.importorskip("pyarrow")
    monkeypatch.setenv(cistarget.ENV_DIR, str(tmp_path))
    ok, why = cistarget.cistarget_availability()
    assert not ok and "no species with both" in why


@pytest.mark.parametrize("method,phrase", [
    ("ppcor", "not scale invariant"),
    ("lasso", "raw scale"),
    ("clr", "self term"),
    ("random_forest", "row and column order"),
    ("genie3", "row and column order"),
    ("grnboost2", "row and column order"),
])
def test_the_registry_description_carries_the_caveat(method, phrase):
    assert phrase in REGISTRY[method].description


def test_the_module_docstring_states_the_caveats():
    from grnbench.infer import classical
    doc = classical.__doc__.lower()
    for phrase in ("not scale invariant", "raw", "population", "row and column order"):
        assert phrase in doc, phrase
