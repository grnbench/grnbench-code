"""Tests for the external usability evaluation kit and validator."""

import json
import subprocess
import sys
from pathlib import Path


def test_validator_fails_on_missing_dir(tmp_path):
    """Validator fails with exit code 1 when required run artifacts are missing."""
    validator = Path(__file__).resolve().parents[1] / "docs" / "usability" / "validate_usability_run.py"
    res = subprocess.run([sys.executable, str(validator), str(tmp_path)], capture_output=True, text=True)
    assert res.returncode == 1
    assert "Missing required artifact" in res.stderr or "Missing required artifact" in res.stdout


def test_validator_passes_on_complete_mock_run(tmp_path):
    """Validator succeeds with exit code 0 when all required artifacts exist and are valid."""
    run_dir = tmp_path / "mock_run"
    prep_dir = run_dir / "prep"
    eval_dir = run_dir / "eval"
    prep_dir.mkdir(parents=True)
    eval_dir.mkdir(parents=True)

    # Create required artifacts
    (prep_dir / "processed.h5ad").write_bytes(b"mock_h5ad_bytes")
    (prep_dir / "manifest.json").write_text(json.dumps({"stage": "prep", "status": "ok"}), encoding="utf-8")
    (prep_dir / "diagnostics.json").write_text(json.dumps({"qc": "passed"}), encoding="utf-8")
    (eval_dir / "eval_report.json").write_text(json.dumps({"metrics": {"auprc": 0.5}}), encoding="utf-8")
    (eval_dir / "eval_report.html").write_text("<html><body><table><tr><td>AUPRC</td></tr></table></body></html>", encoding="utf-8")
    (run_dir / "run_manifest.json").write_text(json.dumps({"pipeline": "complete", "status": "ok"}), encoding="utf-8")

    validator = Path(__file__).resolve().parents[1] / "docs" / "usability" / "validate_usability_run.py"
    res = subprocess.run([sys.executable, str(validator), str(run_dir)], capture_output=True, text=True)
    assert res.returncode == 0, f"Validator failed on mock run:\n{res.stderr}\n{res.stdout}"
    assert "Result: PASSED" in res.stdout


def test_validator_fails_privacy_leak_without_echoing_value(tmp_path):
    run_dir = tmp_path / "mock_run"
    prep_dir = run_dir / "prep"
    eval_dir = run_dir / "eval"
    prep_dir.mkdir(parents=True)
    eval_dir.mkdir(parents=True)
    (prep_dir / "processed.h5ad").write_bytes(b"mock")
    (prep_dir / "manifest.json").write_text('{"path": "/Users/private_person/data"}', encoding="utf-8")
    (prep_dir / "diagnostics.json").write_text("{}", encoding="utf-8")
    (eval_dir / "eval_report.json").write_text("{}", encoding="utf-8")
    (eval_dir / "eval_report.html").write_text("<html></html>", encoding="utf-8")
    (run_dir / "run_manifest.json").write_text("{}", encoding="utf-8")
    validator = Path(__file__).resolve().parents[1] / "docs" / "usability" / "validate_usability_run.py"
    res = subprocess.run([sys.executable, str(validator), str(run_dir)], capture_output=True, text=True)
    combined = res.stdout + res.stderr
    assert res.returncode == 1
    assert "Possible personal path leak" in combined
    assert "private_person" not in combined
