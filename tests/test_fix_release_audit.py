"""Release audit: BOM-aware, all text types, generic secrets, no silent skips.

Every leak below is planted in a throw-away git repository, so the audit sees it the way it
sees a real tracked tree. All values are synthetic.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from grnbench import release_audit
from grnbench.release_audit import get_tracked_files, run_audit

PRIVACY_CATEGORIES = {
    "Privacy: Personal Paths",
    "Privacy: Email Addresses",
    "Privacy: Host Names",
    "Security: Credentials",
}


def _git_repo(tmp_path: Path, files: dict[str, bytes | str]) -> Path:
    repo = tmp_path / "repo"
    repo.mkdir()
    subprocess.run(["git", "init", "-q"], cwd=repo, check=True)
    for rel, content in files.items():
        target = repo / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(content if isinstance(content, bytes) else content.encode("utf-8"))
    subprocess.run(["git", "add", "-A"], cwd=repo, check=True)
    return repo


def _fails(report, category: str) -> list[str]:
    return sorted(f.target for f in report.findings if f.category == category and f.level == "FAIL")


def _levels(report, category: str) -> list[str]:
    return [f.level for f in report.findings if f.category == category]


def _utf16(text: str) -> bytes:
    return b"\xff\xfe" + text.encode("utf-16-le")


def test_utf16_log_with_a_windows_path_fails(tmp_path):
    repo = _git_repo(tmp_path, {
        "logs/run.log": _utf16("tmp_path = WindowsPath('C:/Users/somebody/AppData/Local/Temp/x')\r\n"),
    })
    report = run_audit(repo)
    assert _fails(report, "Privacy: Personal Paths") == ["logs/run.log"]
    assert all("somebody" not in f.message for f in report.findings)


@pytest.mark.parametrize("text", [
    r"D:\Users\somebody\data",                 # any drive letter
    "D:\\\\Users\\\\somebody\\\\data",          # JSON-style doubled backslashes
    "E:/Users/somebody/data",                  # forward slashes
])
def test_drive_letter_and_escaped_paths_fail(tmp_path, text):
    repo = _git_repo(tmp_path, {"notes/where.txt": text})
    assert _fails(run_audit(repo), "Privacy: Personal Paths") == ["notes/where.txt"]


@pytest.mark.parametrize("name,text", [
    ("table.tsv", "id\tpath\n1\t/home/jdoe/data/x.h5\n"),
    ("page.html", "<p>/Users/jdoe/Documents</p>"),
    ("out.out", "wrote /home/jdoe/results"),
    ("run.ps1", "cd /Users/jdoe/work"),
    ("conf.ini", "[a]\nroot = /home/jdoe/x\n"),
    ("tex/t.tex", "see /home/jdoe/paper"),
])
def test_unix_home_paths_fail_in_every_text_type(tmp_path, name, text):
    repo = _git_repo(tmp_path, {name: text})
    assert _fails(run_audit(repo), "Privacy: Personal Paths") == [name]


def test_placeholder_paths_pass(tmp_path):
    repo = _git_repo(tmp_path, {
        "docs.md": r"Use C:\Users\<name>\x or /home/<id>/y or ~/data or C:\\Users\\<name>.",
        "run.log": _utf16("saved to ~/grnbench_data\r\n"),
    })
    assert _levels(run_audit(repo), "Privacy: Personal Paths") == ["PASS"]


@pytest.mark.parametrize("name,text", [
    ("conf.ini", "[auth]\ntoken = ghp_" + "a1" * 18 + "\n"),
    ("conf2.ini", "[auth]\napi_key = " + "Ab12Cd34Ef56" + "Gh78Ij90Kl\n"),
    ("keys.txt", "OPENAI = sk-" + "Ab12" * 8),
    ("slack.log", "xoxb-" + "1234567890-" * 2 + "AbCdEf"),
    ("g.json", '{"k": "AIza' + "Ab1_" * 8 + 'abc"}'),
    ("aws.cfg", "AKIA" + "ABCD1234EFGH5678"),
    ("pw.yml", "database:\n  password: '" + "hunter2" * 2 + "'\n"),
    ("aws2.ini", "aws_secret_access_key = " + "AbCd/1234+" * 4),
    ("win.log", _utf16("export GH=ghp_" + "b2" * 18 + "\r\n")),
])
def test_credentials_fail_in_every_text_type(tmp_path, name, text):
    repo = _git_repo(tmp_path, {name: text})
    report = run_audit(repo)
    assert _fails(report, "Security: Credentials") == [name]
    # The secret is never echoed.
    assert all("hunter2" not in f.message and "Ab12Cd34" not in f.message for f in report.findings)


def test_email_in_a_log_fails(tmp_path):
    repo = _git_repo(tmp_path, {"run.log": "sent by private.person@example.com\n"})
    assert _fails(run_audit(repo), "Privacy: Email Addresses") == ["run.log"]


def test_email_in_utf16_log_fails(tmp_path):
    repo = _git_repo(tmp_path, {"run.log": _utf16("sent by private.person@example.com\r\n")})
    assert _fails(run_audit(repo), "Privacy: Email Addresses") == ["run.log"]


def test_hostname_in_utf16_xml_fails(tmp_path):
    repo = _git_repo(tmp_path, {"junit.xml": _utf16('<testsuite hostname="build-box-7"/>')})
    assert _fails(run_audit(repo), "Privacy: Host Names") == ["junit.xml"]


def test_clean_files_pass_every_privacy_check(tmp_path):
    repo = _git_repo(tmp_path, {
        "README.md": "Install with pip. Contact via the issue tracker.\n",
        "run.log": _utf16("all 12 tests passed in 3.2s\r\n"),
        "data.tsv": "a\tb\n1\t2\n",
        "conf.ini": "[a]\nname = risk-assessment-and-model-selection\ntimeout = 30\n",
        "code.py": "password = os.environ['PW']\ntoken = get_token_from_environment_variable_name\n",
        "bin.dat": b"\x00\x01\x02/home/jdoe\x00",     # binary: not text, not scanned
    })
    report = run_audit(repo)
    for category in PRIVACY_CATEGORIES:
        assert _levels(report, category) == ["PASS"], category


def test_files_over_5_mb_are_not_scanned(tmp_path):
    big = b"/home/jdoe/x\n" + b"a" * (release_audit.MAX_TRACKED_FILE_SIZE + 1)
    repo = _git_repo(tmp_path, {"big.log": big})
    assert _levels(run_audit(repo), "Privacy: Personal Paths") == ["PASS"]


def test_unreadable_file_yields_a_warning_not_a_silent_skip(tmp_path, monkeypatch):
    repo = _git_repo(tmp_path, {"locked.log": "x", "ok.log": "y"})
    real = Path.read_bytes

    def fake(self):
        if self.name == "locked.log":
            raise PermissionError("denied")
        return real(self)

    monkeypatch.setattr(Path, "read_bytes", fake)
    report = run_audit(repo)
    warns = [f for f in report.findings if f.level == "WARN" and f.target == "locked.log"]
    assert warns, "an unreadable file must produce a WARN"
    assert {f.category for f in warns} >= {"Privacy: Personal Paths", "Security: Credentials"}


def test_git_failure_warns_and_fallback_scans_dot_directories(tmp_path):
    repo = tmp_path / "plain"          # not a git repository
    (repo / ".hidden").mkdir(parents=True)
    (repo / ".hidden" / "leak.log").write_text("/home/jdoe/x", encoding="utf-8")
    (repo / "ok.md").write_text("fine", encoding="utf-8")

    assert sorted(get_tracked_files(repo)) == [".hidden/leak.log", "ok.md"]
    report = run_audit(repo)
    assert any(f.level == "WARN" and f.category == "Repository inventory" for f in report.findings)
    assert _fails(report, "Privacy: Personal Paths") == [".hidden/leak.log"]


def test_fallback_does_not_descend_into_dot_git(tmp_path):
    repo = tmp_path / "plain"
    (repo / ".git").mkdir(parents=True)
    (repo / ".git" / "config").write_text("/home/jdoe/x", encoding="utf-8")
    (repo / "ok.md").write_text("fine", encoding="utf-8")
    assert get_tracked_files(repo) == ["ok.md"]
