"""Unit tests for the release hygiene and privacy audit module."""

import json
from pathlib import Path
from grnbench.release_audit import (
    AuditFinding,
    AuditReport,
    check_credentials,
    check_data_and_generated_artifacts,
    check_dist_archives,
    check_email_addresses,
    check_host_names,
    check_hpc_hygiene,
    check_personal_paths,
    check_required_metadata,
    format_human_report,
    get_tracked_files,
    run_audit,
)


def test_audit_passes_on_current_repository():
    """Current repository worktree passes all release hygiene checks."""
    repo_root = Path(__file__).resolve().parents[1]
    report = run_audit(repo_root)
    assert not report.has_failures, f"Repository has failing audit checks:\n{format_human_report(report)}"
    assert report.summary_counts.get("PASS", 0) >= 12
    assert report.summary_counts.get("FAIL", 0) == 0


def test_personal_paths_detects_unallowed_leak(tmp_path):
    """Personal path check flags unallowlisted paths and allows allowlisted test paths."""
    repo = tmp_path / "repo"
    repo.mkdir()

    # Leaking file
    leak_file = repo / "leak.py"
    leak_file.write_text("path = '/Users/john_doe/secret_code.py'", encoding="utf-8")

    findings = check_personal_paths(repo, ["leak.py"])
    failures = [f for f in findings if f.level == "FAIL"]
    assert len(failures) == 1
    assert "john_doe" not in failures[0].message
    assert "values are redacted" in failures[0].message


def test_email_check_flags_personal_and_masked_addresses_and_allows_noreply(tmp_path):
    """A personal address, even partly masked, fails; noreply and allowlisted fixtures pass."""
    repo = tmp_path / "repo"
    repo.mkdir()
    (repo / "leak.json").write_text(
        '{"by": "private.person@example.com", "masked": "p***@example.com"}', encoding="utf-8"
    )
    (repo / "ok.md").write_text(
        "Co-Authored-By: Claude <noreply@anthropic.com>\n"
        "Author: 123+someone@users.noreply.github.com\n",
        encoding="utf-8",
    )

    failures = [f for f in check_email_addresses(repo, ["leak.json", "ok.md"]) if f.level == "FAIL"]
    assert [(f.target, f.details["count"]) for f in failures] == [("leak.json", 2)]
    assert "private.person" not in failures[0].message

    # The same fixture text is allowed only in the file whose allowlist names it.
    (repo / "tests").mkdir()
    (repo / "tests" / "test_release_audit.py").write_text(
        (repo / "leak.json").read_text(encoding="utf-8"), encoding="utf-8"
    )
    findings = check_email_addresses(repo, ["tests/test_release_audit.py", "ok.md"])
    assert [f.level for f in findings] == ["PASS"]


def test_host_name_check_flags_machine_name_and_allows_redacted(tmp_path):
    """junit XML hostname values other than redacted/localhost fail; values are not echoed."""
    repo = tmp_path / "repo"
    repo.mkdir()
    (repo / "leak.xml").write_text(
        '<testsuites><testsuite name="pytest" hostname="build-box-7"/></testsuites>', encoding="utf-8"
    )
    (repo / "ok.xml").write_text(
        '<testsuites><testsuite hostname="redacted"/><testsuite hostname="localhost"/></testsuites>',
        encoding="utf-8",
    )

    failures = [f for f in check_host_names(repo, ["leak.xml", "ok.xml"]) if f.level == "FAIL"]
    assert [f.target for f in failures] == ["leak.xml"]
    assert "build-box-7" not in failures[0].message
    assert [f.level for f in check_host_names(repo, ["ok.xml"])] == ["PASS"]


def test_personal_paths_scans_uppercase_r_extension(tmp_path):
    """R scripts remain text inputs after suffix normalisation."""
    repo = tmp_path / "repo"
    repo.mkdir()
    script = repo / "analysis.R"
    script.write_text("path <- '/Users/private_person/data'", encoding="utf-8")

    findings = check_personal_paths(repo, ["analysis.R"])

    assert any(finding.level == "FAIL" for finding in findings)


def test_filesystem_fallback_uses_paths_relative_to_dot_parent(tmp_path):
    """A dot in an ancestor path must not hide every file from the audit."""
    repo = tmp_path / ".x" / "repo"
    repo.mkdir(parents=True)
    (repo / "leak.py").write_text("path = '/Users/private_person/data'", encoding="utf-8")

    files = get_tracked_files(repo)
    assert files == ["leak.py"]
    findings = check_personal_paths(repo, files)
    assert any(finding.level == "FAIL" for finding in findings)


def test_empty_git_output_falls_back_for_untracked_subdirectory(tmp_path):
    """An untracked directory inside a repository is still audited."""
    import subprocess

    parent = tmp_path / "parent"
    parent.mkdir()
    subprocess.run(["git", "init", "-q"], cwd=parent, check=True)
    repo = parent / "untracked"
    repo.mkdir()
    (repo / "visible.txt").write_text("content", encoding="utf-8")

    assert get_tracked_files(repo) == ["visible.txt"]


def test_audit_fails_when_no_files_are_discovered(tmp_path):
    repo = tmp_path / "empty"
    repo.mkdir()

    report = run_audit(repo)

    assert report.scanned_files_count == 0
    assert report.has_failures
    assert any(
        finding.category == "Repository inventory" and finding.level == "FAIL"
        for finding in report.findings
    )


def test_credentials_detection_and_redaction(tmp_path):
    """Credentials detector flags secret tokens without echoing the secret value in message."""
    repo = tmp_path / "repo"
    repo.mkdir()

    secret_val = "ghp_" + "a" * 36
    token_file = repo / "token.py"
    token_file.write_text(f"TOKEN = '{secret_val}'", encoding="utf-8")

    findings = check_credentials(repo, ["token.py"])
    failures = [f for f in findings if f.level == "FAIL"]
    assert len(failures) == 1
    assert "GitHub Personal Access Token" in failures[0].message
    assert secret_val not in failures[0].message  # Secret values must NEVER be printed


def test_data_hygiene_flags_raw_data_files(tmp_path):
    """Data hygiene check flags raw single-cell files."""
    repo = tmp_path / "repo"
    repo.mkdir()
    (repo / "sample.h5ad").write_text("mock", encoding="utf-8")

    findings = check_data_and_generated_artifacts(repo, ["sample.h5ad"])
    failures = [f for f in findings if f.level == "FAIL"]
    assert len(failures) == 1
    assert "sample.h5ad" in failures[0].message


def test_hpc_hygiene_flags_tracked_env_hpc(tmp_path):
    """HPC hygiene check flags tracked .env.hpc."""
    repo = tmp_path / "repo"
    repo.mkdir()
    (repo / ".env.hpc").write_text("GRNBENCH_HPC_HOST=bocconi", encoding="utf-8")

    findings = check_hpc_hygiene(repo, [".env.hpc"])
    failures = [f for f in findings if f.level == "FAIL"]
    assert len(failures) == 1
    assert ".env.hpc" in failures[0].target


def test_metadata_check_flags_missing_license(tmp_path):
    """Metadata check flags missing LICENSE or CITATION."""
    repo = tmp_path / "repo"
    repo.mkdir()

    findings = check_required_metadata(repo)
    failures = [f for f in findings if f.level == "FAIL"]
    assert any("LICENSE" in f.target for f in failures)
    assert any("CITATION.cff" in f.target for f in failures)


def test_dist_audit_rejects_corrupt_archives(tmp_path):
    (tmp_path / "grnbench-0.0-py3-none-any.whl").write_bytes(b"not a zip")
    (tmp_path / "grnbench-0.0.tar.gz").write_bytes(b"not a tar")
    findings = check_dist_archives(tmp_path)
    failures = [finding for finding in findings if finding.level == "FAIL"]
    assert len(failures) == 2
    assert all("unreadable" in finding.message for finding in failures)
