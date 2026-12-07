"""Unit tests for the decision-gated release checker."""

from pathlib import Path

from conftest import requires_paths
from grnbench.release_check import (
    evaluate_release_readiness,
    parse_human_gates_from_checklist,
    source_fingerprint,
)


@requires_paths("RELEASE_CHECKLIST.md")  # the checklist is not in a publication export
def test_checker_returns_not_ready_on_current_repo():
    """NOT READY on a plain checkout: no qualified distribution is supplied (every human gate may be resolved)."""
    repo_root = Path(__file__).resolve().parents[1]
    report = evaluate_release_readiness(repo_root)

    assert report.overall_verdict == "NOT READY"
    assert not report.is_ready
    assert report.automated_total == 6
    assert report.automated_passed < report.automated_total
    assert report.human_resolved == report.human_total  # all resolved since 0.8.0: catches a gate that regresses
    assert report.human_total == 11
    by_id = {gate.gate_id: gate for gate in report.gates}
    assert by_id["A2"].status == "PENDING"  # no qualified --dist supplied
    assert by_id["A3"].status == "PENDING"


def test_human_gates_parser_extracts_all_gates(tmp_path):
    """Parser extracts gate IDs, names, statuses, and issue links."""
    mock_checklist = tmp_path / "RELEASE_CHECKLIST.md"
    mock_checklist.write_text("""
### Gate H1 — Linux Qualification
- **Requirement**: Run tests on Linux.
- **Current Status**: `PENDING`
- **Assigned Authority**: GB
- **Issue Link**: [#211](https://github.com/elle13eth/grnbench/issues/211)

### Gate H2 — Author Ordering
- **Requirement**: Agree on authors.
- **Current Status**: `RESOLVED`
- **Assigned Authority**: Team
- **Issue Link**: [#100](https://github.com/elle13eth/grnbench/issues/100)
""", encoding="utf-8")

    gates = parse_human_gates_from_checklist(mock_checklist)
    assert len(gates) == 2
    assert gates[0].gate_id == "H1"
    assert gates[0].status == "PENDING"
    assert gates[1].gate_id == "H2"
    assert gates[1].status == "RESOLVED"


def test_source_fingerprint_excludes_evidence_but_detects_source_changes(tmp_path):
    source = tmp_path / "source.txt"
    source.write_text("one\n", encoding="utf-8")
    evidence = tmp_path / "release" / "engineering_evidence.json"
    evidence.parent.mkdir()
    evidence.write_text("{}\n", encoding="utf-8")
    first = source_fingerprint(tmp_path, evidence)
    evidence.write_text('{"updated": true}\n', encoding="utf-8")
    assert source_fingerprint(tmp_path, evidence) == first
    source.write_bytes(b"one\r\n")
    assert source_fingerprint(tmp_path, evidence) == first
    source.write_text("two\n", encoding="utf-8")
    assert source_fingerprint(tmp_path, evidence) != first


def _build_mock_valid_evidence(repo_root: Path, dist_dir: Path) -> dict:
    from grnbench.release_check import _sha256
    wheel_path = dist_dir / "grnbench-0.7.0-py3-none-any.whl"
    sdist_path = dist_dir / "grnbench-0.7.0.tar.gz"
    wheel_sha = _sha256(wheel_path)
    sdist_sha = _sha256(sdist_path)
    return {
        "schema_version": 1,
        "source_fingerprint": source_fingerprint(repo_root),
        "platform": {
            "os": "Darwin",
            "architecture": "arm64",
            "python": "3.11.5",
        },
        "full_suite": {"exit_code": 0, "passed": 1799, "skipped": 5},
        "artifacts": [
            {"filename": wheel_path.name, "sha256": wheel_sha, "bytes": wheel_path.stat().st_size},
            {"filename": sdist_path.name, "sha256": sdist_sha, "bytes": sdist_path.stat().st_size},
        ],
        "non_editable_install": {
            "exit_code": 0,
            "demo_run_exit_code": 0,
            "wheel_sha256": wheel_sha,
            "entry_points": ["grnbench", "grnbench-prep", "grnbench-infer", "grnbench-eval", "grnbench-run"],
        },
        "quickstart": {
            "exit_code": 0,
            "validator_exit_code": 0,
        },
        "usability_kit": {
            "tests_exit_code": 0,
            "execution_status": "PENDING_EXTERNAL_HUMAN",
        },
    }


def test_checker_rejects_stale_source_fingerprint(tmp_path):
    """Evidence with mismatched source fingerprint is rejected, leaving gates PENDING."""
    repo_root = Path(__file__).resolve().parents[1]
    ev_path = tmp_path / "stale_evidence.json"
    ev_path.write_text('{"schema_version": 1, "source_fingerprint": "deadbeef"}', encoding="utf-8")
    report = evaluate_release_readiness(repo_root, evidence_path=ev_path)
    by_id = {g.gate_id: g for g in report.gates}
    assert by_id["A1"].status == "PENDING"
    assert "stale" in by_id["A1"].details


def test_checker_rejects_wrong_artifact_hash(tmp_path):
    """Mismatched artifact SHA256 in dist directory prevents A2 and A3 from passing."""
    import json
    repo_root = Path(__file__).resolve().parents[1]
    dist = tmp_path / "dist"
    dist.mkdir()
    (dist / "grnbench-0.7.0-py3-none-any.whl").write_bytes(b"dummy-wheel")
    (dist / "grnbench-0.7.0.tar.gz").write_bytes(b"dummy-sdist")
    ev_data = _build_mock_valid_evidence(repo_root, dist)
    ev_data["artifacts"][0]["sha256"] = "0000000000000000000000000000000000000000000000000000000000000000"
    ev_path = tmp_path / "tampered_evidence.json"
    ev_path.write_text(json.dumps(ev_data), encoding="utf-8")

    report = evaluate_release_readiness(repo_root, dist_dir=dist, evidence_path=ev_path)
    by_id = {g.gate_id: g for g in report.gates}
    assert by_id["A2"].status == "PENDING"
    assert by_id["A3"].status == "PENDING"


def test_checker_rejects_missing_smoke_entry_points_and_failed_validator(tmp_path):
    """Missing CLI entry points in install evidence and failed quickstart validator reject A3 and A4."""
    import json
    repo_root = Path(__file__).resolve().parents[1]
    dist = tmp_path / "dist"
    dist.mkdir()
    (dist / "grnbench-0.7.0-py3-none-any.whl").write_bytes(b"mock-wheel")
    (dist / "grnbench-0.7.0.tar.gz").write_bytes(b"mock-sdist")
    ev_data = _build_mock_valid_evidence(repo_root, dist)
    # Missing entry point in install smoke
    ev_data["non_editable_install"]["entry_points"] = ["grnbench", "grnbench-prep"]
    # Failed quickstart validator
    ev_data["quickstart"]["validator_exit_code"] = 1
    ev_path = tmp_path / "failed_smoke.json"
    ev_path.write_text(json.dumps(ev_data), encoding="utf-8")

    report = evaluate_release_readiness(repo_root, dist_dir=dist, evidence_path=ev_path)
    by_id = {g.gate_id: g for g in report.gates}
    assert by_id["A3"].status == "PENDING"
    assert by_id["A4"].status == "PENDING"


def test_checker_rejects_fabricated_platform_and_usability(tmp_path):
    """Non-Darwin OS or fabricated completed usability execution are rejected."""
    import json
    repo_root = Path(__file__).resolve().parents[1]
    dist = tmp_path / "dist"
    dist.mkdir()
    (dist / "grnbench-0.7.0-py3-none-any.whl").write_bytes(b"mock-wheel")
    (dist / "grnbench-0.7.0.tar.gz").write_bytes(b"mock-sdist")
    ev_data = _build_mock_valid_evidence(repo_root, dist)
    # Fabricated non-Darwin platform
    ev_data["platform"]["os"] = "Linux"
    # Fabricated usability completion
    ev_data["usability_kit"]["execution_status"] = "COMPLETED"
    ev_path = tmp_path / "fabricated.json"
    ev_path.write_text(json.dumps(ev_data), encoding="utf-8")

    report = evaluate_release_readiness(repo_root, dist_dir=dist, evidence_path=ev_path)
    by_id = {g.gate_id: g for g in report.gates}
    assert by_id["A1"].status == "PENDING"
    assert "Darwin" in by_id["A1"].details
    assert by_id["A5"].status == "PENDING"
    assert "PENDING_EXTERNAL_HUMAN" in by_id["A5"].details
