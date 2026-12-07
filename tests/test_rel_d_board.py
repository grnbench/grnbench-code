"""D10: the digest does not swallow git failures.

``_git`` returned "" for any failure, so on Windows a repository under a long path made ``git show`` fail with
"Filename too long" and the digest reported every decision as added.
"""
from __future__ import annotations

import os
import subprocess
import sys

import pytest

from grnbench import board
from grnbench.board import GitError, digest, main

DECISIONS = "### D-001 | 2026-01-01 | a | ACTIVE | First\n"
CLAIMS = ("| # | claim | experiments | files | status | reproduced by |\n|---|---|---|---|---|---|\n"
          "| C1 | text | EXP-20260101-AA-1 (confirmatory) | `x` | {} | - |\n")
FAKE_GH = "import sys\nprint('[]')\n"


def _commit(repo, msg, date):
    env = {**os.environ, "GIT_AUTHOR_DATE": date, "GIT_COMMITTER_DATE": date}
    subprocess.run(["git", "-C", str(repo), "add", "-A"], check=True)
    subprocess.run(["git", "-C", str(repo), "-c", "user.name=t", "-c", "user.email=t@t", "commit", "-qm", msg],
                   check=True, env=env)


@pytest.fixture()
def repo(tmp_path):
    repo = tmp_path / "repo"
    for d in ("paper", "experiments", ".projectos"):
        (repo / d).mkdir(parents=True)
    subprocess.run(["git", "-C", str(repo), "init", "-q"], check=True)
    (repo / "pyproject.toml").write_text('[project]\nname = "grnbench"\n')
    (repo / ".projectos/STATE.md").write_text("# State\n")
    (repo / ".projectos/DECISIONS.md").write_text(DECISIONS)
    _commit(repo, "old", "2026-01-01T12:00:00")
    (repo / ".projectos/DECISIONS.md").write_text(DECISIONS + "### D-002 | 2026-02-10 | a | ACTIVE | Second\n")
    _commit(repo, "new", "2026-02-10T12:00:00")
    return repo


@pytest.fixture()
def gh(tmp_path):
    path = tmp_path / "fake_gh.py"
    path.write_text(FAKE_GH, encoding="utf-8")
    return [sys.executable, str(path)]


def _fail_git(monkeypatch, subcommand: str, message: str = "fatal: Filename too long"):
    real = subprocess.run

    def run(cmd, *a, **k):
        if cmd[:1] == ["git"] and subcommand in cmd[:5]:
            return subprocess.CompletedProcess(cmd, 128, stdout="", stderr=message)
        return real(cmd, *a, **k)
    monkeypatch.setattr(board.subprocess, "run", run)


def test_digest_reads_files_with_cat_file_not_show(repo, gh, monkeypatch):
    """`git show rev:path` is the call that dies on a long path; the digest must not depend on it."""
    _fail_git(monkeypatch, "show")
    out = digest("2026-02-01", gh=gh, root=repo)
    assert "- D-002: Second" in out and "D-001" not in out, out


def test_a_git_failure_is_an_error_not_an_empty_answer(repo, gh, monkeypatch):
    _fail_git(monkeypatch, "cat-file")
    with pytest.raises(GitError) as info:
        digest("2026-02-01", gh=gh, root=repo)
    assert "Filename too long" in str(info.value) and "cat-file" in str(info.value)


def test_the_command_reports_it_without_a_traceback(repo, gh, monkeypatch, capsys):
    monkeypatch.chdir(repo)
    monkeypatch.setenv("GRNBENCH_GH", f'"{gh[0]}" "{gh[1]}"')
    _fail_git(monkeypatch, "cat-file")
    assert main(["--digest", "--since", "2026-02-01"]) == 2
    err = capsys.readouterr().err
    assert "Filename too long" in err and "Traceback" not in err


def test_a_file_that_did_not_exist_yet_is_still_just_new(repo, gh):
    """DECISIONS.md existed in the old commit; CLAIMS.md did not: that is "(new)", not an error."""
    (repo / "paper/CLAIMS.md").write_text(CLAIMS.format("draft"))
    _commit(repo, "claims", "2026-02-11T12:00:00")
    out = digest("2026-02-01", gh=gh, root=repo)
    assert "- C1: (new) -> draft" in out


def test_a_missing_branch_probe_is_not_an_error(repo):
    assert board._git(repo, ["rev-parse", "--verify", "-q", "no-such-branch"], probe=True) == ""
    with pytest.raises(GitError):
        board._git(repo, ["rev-parse", "--verify", "no-such-branch"])
