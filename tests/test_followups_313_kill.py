"""Issue 313, item 8: on Windows ``taskkill /T /F`` exits non-zero also when one member of the tree had already
gone, so the process table, not that exit code alone, says whether anything survived.

``taskkill`` is replaced by a fake that fails. Windows only: the code under test is the Windows branch, and these
cases were not run on another system."""
import os
import subprocess
import sys
import time

import pytest

from grnbench import rbridge

psutil = pytest.importorskip("psutil")
pytestmark = pytest.mark.skipif(os.name != "nt", reason="the Windows branch of _kill_tree")

# the base interpreter: a venv's python.exe on Windows is a launcher that adds processes of its own
PYTHON = getattr(sys, "_base_executable", None) or sys.executable
SLEEP = "import time; time.sleep(120)"
PARENT = ("import pathlib, subprocess, sys, time\n"
          f"child = subprocess.Popen([sys.executable, '-c', {SLEEP!r}])\n"
          "pathlib.Path(sys.argv[1]).write_text(str(child.pid))\n"
          "time.sleep(120)\n")


@pytest.fixture
def tree(tmp_path):
    """A running process and the one child it started."""
    flag = tmp_path / "child.pid"
    parent = subprocess.Popen([PYTHON, "-c", PARENT, str(flag)])
    deadline = time.monotonic() + 30
    while not (flag.exists() and flag.read_text()):
        assert parent.poll() is None and time.monotonic() < deadline, "the child never started"
        time.sleep(0.05)
    child = psutil.Process(int(flag.read_text()))
    yield parent, child
    try:
        child.kill()
    except psutil.NoSuchProcess:
        pass
    parent.kill()
    parent.wait(timeout=30)


def _fake_taskkill(monkeypatch, kills=()):
    """A ``taskkill`` that kills ``kills`` and exits non-zero."""
    def run(cmd, **kwargs):
        for victim in kills:
            victim.kill()
        return subprocess.CompletedProcess(cmd, 128)

    monkeypatch.setattr(rbridge.subprocess, "run", run)


def test_a_nonzero_taskkill_is_confirmed_when_the_whole_tree_is_gone(tree, monkeypatch):
    parent, child = tree
    _fake_taskkill(monkeypatch, kills=[child])
    assert rbridge._kill_tree(parent) is True


def test_a_nonzero_taskkill_stays_unconfirmed_while_a_child_survives(tree, monkeypatch):
    parent, child = tree
    _fake_taskkill(monkeypatch)
    assert rbridge._kill_tree(parent) is False
    assert child.is_running()


def test_a_tree_that_cannot_be_listed_stays_unconfirmed(tree, monkeypatch):
    parent, child = tree
    _fake_taskkill(monkeypatch, kills=[child])

    def refuse(self, recursive=False):
        raise psutil.AccessDenied(self.pid)

    monkeypatch.setattr(psutil.Process, "children", refuse)
    assert rbridge._kill_tree(parent) is False
