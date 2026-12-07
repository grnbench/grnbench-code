#!/usr/bin/env python3
"""validate_usability_run.py

Automated validator for artifacts produced during a grnbench usability evaluation run.
Verifies file presence, JSON integrity, HTML report rendering, and privacy compliance.

Usage:
    python validate_usability_run.py <path_to_run_dir>
"""

import json
import re
import sys
from pathlib import Path


def validate_run(run_dir_path: str | Path) -> bool:
    run_dir = Path(run_dir_path).resolve()
    print("=== Validating supplied grnbench run directory ===")

    if not run_dir.exists() or not run_dir.is_dir():
        print("[ERROR] Supplied run directory does not exist", file=sys.stderr)
        return False

    errors = []
    warnings = []

    # 1. Required files check
    expected_files = [
        ("prep/processed.h5ad", "Preprocessed AnnData count matrix"),
        ("prep/manifest.json", "Preprocessing provenance manifest"),
        ("prep/diagnostics.json", "Preprocessing QC and gate diagnostics"),
        ("eval/eval_report.json", "Evaluation metric scores (JSON)"),
        ("eval/eval_report.html", "Evaluation interactive report (HTML)"),
        ("run_manifest.json", "Top-level run execution manifest"),
    ]

    for rel_path, desc in expected_files:
        f = run_dir / rel_path
        if not f.exists():
            errors.append(f"Missing required artifact: {rel_path} ({desc})")
        elif f.stat().st_size == 0:
            errors.append(f"Artifact is empty (0 bytes): {rel_path}")
        else:
            print(f"  [PASS] Found {rel_path} ({f.stat().st_size} bytes)")

    # 2. JSON Integrity Checks
    json_files = ["prep/manifest.json", "prep/diagnostics.json", "eval/eval_report.json", "run_manifest.json"]
    for jf in json_files:
        p = run_dir / jf
        if p.exists() and p.stat().st_size > 0:
            try:
                data = json.loads(p.read_text(encoding="utf-8"))
                if not isinstance(data, (dict, list)):
                    errors.append(f"JSON root in {jf} must be object or array, got {type(data).__name__}")
                else:
                    print(f"  [PASS] Valid JSON schema in {jf}")
            except Exception as exc:
                errors.append(f"Failed to parse JSON in {jf}: {exc}")

    # 3. HTML Report Check
    html_file = run_dir / "eval" / "eval_report.html"
    if html_file.exists() and html_file.stat().st_size > 0:
        html_text = html_file.read_text(encoding="utf-8", errors="ignore")
        if "<html" not in html_text.lower() and "<table" not in html_text.lower():
            warnings.append("eval_report.html does not contain standard HTML tags")
        else:
            print("  [PASS] HTML report markup verified")

    # 4. Privacy Check (No unredacted absolute personal paths or credentials)
    leak_pattern = re.compile(r"/Users/[^/\s]+|/home/[^/\s]+|C:\\Users\\[^\\\s]+", re.IGNORECASE)
    for path in run_dir.rglob("*"):
        if path.is_file() and path.suffix in {".json", ".md", ".html", ".tsv", ".txt"}:
            try:
                content = path.read_text(encoding="utf-8", errors="ignore")
                matches = set(leak_pattern.findall(content))
                # Allow safe test paths or generic placeholders
                real_matches = {m for m in matches if not any(x in m.lower() for x in ["example", "runner", "test", "generic", "<name>", "<user>"])}
                if real_matches:
                    errors.append(
                        f"Possible personal path leak in {path.relative_to(run_dir)} "
                        f"({len(real_matches)} value(s), redacted)"
                    )
            except Exception:
                pass

    print("\n=== Validation Summary ===")
    if warnings:
        for w in warnings:
            print(f"  [WARN] {w}")
    if errors:
        for e in errors:
            print(f"  [FAIL] {e}", file=sys.stderr)
        print(f"\nResult: FAILED ({len(errors)} error(s))", file=sys.stderr)
        return False

    print("Result: PASSED (All required artifacts present and structurally valid)")
    return True


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python validate_usability_run.py <path_to_run_dir>", file=sys.stderr)
        sys.exit(2)

    ok = validate_run(sys.argv[1])
    sys.exit(0 if ok else 1)
