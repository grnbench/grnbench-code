"""Programmatic release readiness checker.

Enforces decision-gated release criteria by separating automated engineering
checks from human policy decisions. Returns NOT READY (exit code 1) until all
automated gates and human decisions are resolved.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

from grnbench.release_audit import get_tracked_files, run_audit


DEFAULT_EVIDENCE = Path("release/engineering_evidence.json")
EVIDENCE_SCHEMA_VERSION = 1


@dataclass
class GateStatus:
    gate_id: str
    name: str
    category: str  # "Automated" or "Human Decision"
    status: str    # "PASSED", "RESOLVED", "PENDING", "FAILED"
    link_or_evidence: str
    details: str = ""


@dataclass
class ReleaseCheckReport:
    repo_root: str
    overall_verdict: str  # "READY" or "NOT READY"
    automated_passed: int
    automated_total: int
    human_resolved: int
    human_total: int
    gates: list[GateStatus] = field(default_factory=list)

    @property
    def is_ready(self) -> bool:
        return self.overall_verdict == "READY"

    def to_dict(self) -> dict[str, Any]:
        return {
            "repo_root": self.repo_root,
            "overall_verdict": self.overall_verdict,
            "is_ready": self.is_ready,
            "automated_summary": f"{self.automated_passed}/{self.automated_total}",
            "human_summary": f"{self.human_resolved}/{self.human_total}",
            "gates": [asdict(g) for g in self.gates],
        }


def parse_human_gates_from_checklist(checklist_path: Path) -> list[GateStatus]:
    """Parse human decision gates from RELEASE_CHECKLIST.md."""
    if not checklist_path.exists():
        return [
            GateStatus(
                gate_id="H0",
                name="Checklist Presence",
                category="Human Decision",
                status="FAILED",
                link_or_evidence="RELEASE_CHECKLIST.md missing",
                details="RELEASE_CHECKLIST.md not found in repository root.",
            )
        ]

    content = checklist_path.read_text(encoding="utf-8", errors="ignore")
    gate_headers = re.findall(r"### Gate (H\d+) — ([^\n]+)\n(.*?)(?=### Gate |\Z)", content, re.DOTALL)

    gates = []
    for gid, name, block in gate_headers:
        status_match = re.search(r"\*\*Current Status\*\*:\s*`([^`]+)`", block)
        status = status_match.group(1).strip() if status_match else "PENDING"

        issue_match = re.search(r"\*\*Issue Link\*\*:\s*([^\n]+)", block)
        issue_link = issue_match.group(1).strip() if issue_match else "ISSUE NEEDED"

        req_match = re.search(r"\*\*Requirement\*\*:\s*([^\n]+)", block)
        req = req_match.group(1).strip() if req_match else ""

        gates.append(GateStatus(
            gate_id=gid,
            name=name.strip(),
            category="Human Decision",
            status=status,
            link_or_evidence=issue_link,
            details=req,
        ))

    return gates


def source_fingerprint(repo_root: Path, evidence_path: Path | None = None) -> str:
    """Hash the tracked source tree, excluding the evidence record itself.

    The fingerprint is content based, so it survives a squash merge while
    becoming stale as soon as any qualified source or documentation changes.
    """
    root = repo_root.resolve()
    excluded = {DEFAULT_EVIDENCE.as_posix()}
    if evidence_path is not None:
        try:
            excluded.add(evidence_path.resolve().relative_to(root).as_posix())
        except ValueError:
            pass
    digest = hashlib.sha256()
    for rel in sorted(get_tracked_files(root)):
        if rel in excluded:
            continue
        path = root / rel
        if not path.is_file():
            continue
        digest.update(rel.encode("utf-8"))
        digest.update(b"\0")
        content = path.read_bytes()
        try:
            content.decode("utf-8")
        except UnicodeDecodeError:
            pass
        else:
            # Git may materialise the same tracked text blob as LF or CRLF.
            # Qualification must follow content, not checkout line endings.
            content = content.replace(b"\r\n", b"\n")
        digest.update(content)
        digest.update(b"\0")
    return digest.hexdigest()


def _load_evidence(repo_root: Path, evidence_path: Path) -> tuple[dict[str, Any] | None, str]:
    if not evidence_path.is_file():
        return None, "missing engineering evidence record"
    try:
        evidence = json.loads(evidence_path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        return None, f"unreadable evidence record: {exc}"
    if evidence.get("schema_version") != EVIDENCE_SCHEMA_VERSION:
        return None, "unsupported engineering evidence schema"
    expected = source_fingerprint(repo_root, evidence_path)
    if evidence.get("source_fingerprint") != expected:
        return None, "engineering evidence is stale for the current tracked source tree"
    return evidence, "fresh engineering evidence matches the current tracked source tree"


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _gate(gate_id: str, name: str, status: str, evidence: str, details: str) -> GateStatus:
    return GateStatus(gate_id, name, "Automated", status, evidence, details)


def evaluate_release_readiness(
    repo_root: Path,
    dist_dir: Path | None = None,
    evidence_path: Path | None = None,
) -> ReleaseCheckReport:
    repo_root = repo_root.resolve()
    checklist_path = repo_root / "RELEASE_CHECKLIST.md"
    evidence_path = (evidence_path or repo_root / DEFAULT_EVIDENCE).resolve()
    evidence_label = (
        evidence_path.relative_to(repo_root).as_posix()
        if evidence_path.is_relative_to(repo_root)
        else "<external engineering evidence>"
    )
    evidence, evidence_note = _load_evidence(repo_root, evidence_path)

    gates: list[GateStatus] = []

    # A1: a full-suite qualification must have fresh, structured evidence on macOS (Darwin).
    full_suite = evidence.get("full_suite", {}) if evidence else {}
    platform_info = evidence.get("platform", {}) if evidence else {}
    platform_ok = (
        platform_info.get("os") == "Darwin"
        and str(platform_info.get("python", "")).startswith("3.11")
    )
    if evidence and platform_ok and full_suite.get("exit_code") == 0 and full_suite.get("passed", 0) > 0:
        gates.append(_gate(
            "A1", "macOS Full-Suite Qualification", "PASSED", evidence_label,
            f"{full_suite.get('passed')} passed, {full_suite.get('skipped', 0)} skipped; {evidence_note}.",
        ))
    else:
        gates.append(_gate(
            "A1", "macOS Full-Suite Qualification", "PENDING", evidence_label,
            evidence_note if evidence and platform_ok else (
                "qualification requires macOS (Darwin) and Python 3.11 runtime"
                if evidence and not platform_ok
                else evidence_note
            ),
        ))

    # A2: inspect the exact wheel and sdist and match them to the fresh evidence.
    expected_artifacts = {
        item.get("filename"): item.get("sha256")
        for item in (evidence or {}).get("artifacts", [])
        if item.get("filename") and item.get("sha256")
    }
    actual_artifacts: dict[str, str] = {}
    if dist_dir and dist_dir.is_dir():
        for path in sorted(dist_dir.iterdir()):
            if path.is_file() and (path.suffix == ".whl" or path.name.endswith(".tar.gz")):
                actual_artifacts[path.name] = _sha256(path)
    package_audit = run_audit(repo_root, dist_dir) if dist_dir else None
    packages_ok = (
        evidence is not None
        and len(expected_artifacts) == 2
        and expected_artifacts == actual_artifacts
        and package_audit is not None
        and not package_audit.has_failures
        and not package_audit.has_warnings
    )
    if packages_ok:
        gates.append(_gate(
            "A2", "Distributable Package Build Integrity", "PASSED", "<qualified dist>",
            "One wheel and one sdist match the fresh evidence hashes and pass archive inspection.",
        ))
    else:
        gates.append(_gate(
            "A2", "Distributable Package Build Integrity", "PENDING", "--dist required",
            "Provide the qualified dist directory; its exact artifact set and hashes must match fresh evidence.",
        ))

    # A3: the install smoke is evidence-backed and bound to the wheel hash.
    install = evidence.get("non_editable_install", {}) if evidence else {}
    required_entries = {"grnbench", "grnbench-prep", "grnbench-infer", "grnbench-eval", "grnbench-run"}
    wheel_hashes = {digest for name, digest in actual_artifacts.items() if name.endswith(".whl")}
    install_ok = (
        packages_ok
        and install.get("exit_code") == 0
        and install.get("demo_run_exit_code") == 0
        and set(install.get("entry_points", [])) == required_entries
        and install.get("wheel_sha256") in wheel_hashes
    )
    gates.append(_gate(
        "A3", "Non-Editable Install & Entry-Point Smokes", "PASSED" if install_ok else "PENDING",
        evidence_label,
        "Fresh evidence covers all five entry points and the end-to-end demo run."
        if install_ok else "Fresh install evidence and the matching qualified wheel are required.",
    ))

    # A4: documentation quickstart execution evidence.
    quickstart = evidence.get("quickstart", {}) if evidence else {}
    quickstart_ok = (
        evidence is not None
        and quickstart.get("exit_code") == 0
        and quickstart.get("validator_exit_code") == 0
    )
    gates.append(_gate(
        "A4", "Documentation Quickstart from Zero", "PASSED" if quickstart_ok else "PENDING",
        evidence_label,
        "The documented demo and staged workflows completed outside the checkout."
        if quickstart_ok else "Fresh quickstart execution and validator evidence are required.",
    ))

    # A5: kit files plus their focused tests in the fresh evidence.
    protocol = repo_root / "docs" / "usability" / "PROTOCOL.md"
    form = repo_root / "docs" / "usability" / "EVIDENCE_FORM.md"
    validator = repo_root / "docs" / "usability" / "validate_usability_run.py"
    kit = evidence.get("usability_kit", {}) if evidence else {}
    kit_ok = (
        all(path.is_file() for path in (protocol, form, validator))
        and kit.get("tests_exit_code") == 0
        and kit.get("execution_status") == "PENDING_EXTERNAL_HUMAN"
    )
    gates.append(_gate(
        "A5", "Usability Evaluation Test Kit", "PASSED" if kit_ok else "PENDING",
        "docs/usability/",
        "Protocol, blank form and validator exist and their focused tests passed."
        if kit_ok else "Complete kit files, passed tests, and PENDING_EXTERNAL_HUMAN status are required.",
    ))

    # A6: execute repository hygiene now; do not infer success from a test file.
    repo_audit = run_audit(repo_root)
    audit_ok = not repo_audit.has_failures and not repo_audit.has_warnings
    gates.append(_gate(
        "A6", "Release Hygiene, Licence & Privacy Audit", "PASSED" if audit_ok else "FAILED",
        "grnbench audit --repo .",
        f"PASS={repo_audit.summary_counts['PASS']} WARN={repo_audit.summary_counts['WARN']} "
        f"FAIL={repo_audit.summary_counts['FAIL']}",
    ))

    # 5. Parse Human Decision Gates
    human_gates = parse_human_gates_from_checklist(checklist_path)
    gates.extend(human_gates)

    # Calculate summaries
    auto_gates = [g for g in gates if g.category == "Automated"]
    h_gates = [g for g in gates if g.category == "Human Decision"]

    auto_passed = sum(1 for g in auto_gates if g.status == "PASSED")
    auto_total = len(auto_gates)

    human_resolved = sum(1 for g in h_gates if g.status in {"RESOLVED", "PASSED"})
    human_total = len(h_gates)

    # Decision rule: Release is READY iff ALL automated gates pass AND ALL human gates are resolved
    all_auto_ok = auto_passed == auto_total and auto_total > 0
    all_human_ok = human_resolved == human_total and human_total > 0

    overall = "READY" if (all_auto_ok and all_human_ok) else "NOT READY"

    return ReleaseCheckReport(
        repo_root="<repository>",
        overall_verdict=overall,
        automated_passed=auto_passed,
        automated_total=auto_total,
        human_resolved=human_resolved,
        human_total=human_total,
        gates=gates,
    )


def format_human_report(report: ReleaseCheckReport) -> str:
    lines = [
        "=" * 74,
        " grnbench Decision-Gated Release Readiness Report",
        "=" * 74,
        f"Repository Root : {report.repo_root}",
        f"Automated Gates : {report.automated_passed}/{report.automated_total} Passed",
        f"Human Decisions : {report.human_resolved}/{report.human_total} Resolved",
        f"Release Verdict : {report.overall_verdict}",
        "-" * 74,
        "AUTOMATED ENGINEERING GATES:",
    ]

    for g in report.gates:
        if g.category == "Automated":
            lines.append(f"  [{g.status:<8}] {g.gate_id}: {g.name:<42} ({g.link_or_evidence})")

    lines.append("-" * 74)
    lines.append("HUMAN DECISION GATES (Mandatory Human Team / Maintainer Resolutions):")

    for g in report.gates:
        if g.category == "Human Decision":
            lines.append(f"  [{g.status:<8}] {g.gate_id}: {g.name:<30}")
            lines.append(f"             Ref: {g.link_or_evidence}")
            if g.details:
                lines.append(f"             Req: {g.details[:70]}")

    lines.append("=" * 74)
    if not report.is_ready:
        pending = [
            g for g in report.gates
            if (g.category == "Automated" and g.status != "PASSED")
            or (g.category == "Human Decision" and g.status not in {"RESOLVED", "PASSED"})
        ]
        lines.append(f"BLOCKING GATES FOR RELEASE ({len(pending)} unresolved gate(s)):")
        for g in pending:
            lines.append(f"  - Gate {g.gate_id} [{g.status}]: {g.name} -> {g.link_or_evidence}")
        lines.append("=" * 74)

    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Check grnbench release readiness gates")
    parser.add_argument("--repo", default=".", help="Path to repository root")
    parser.add_argument("--dist", default=None, help="Optional path to directory with built packages")
    parser.add_argument("--evidence", default=None, help="Structured engineering evidence JSON")
    parser.add_argument("--json", action="store_true", help="Output machine-readable JSON")
    parser.add_argument("--quiet", action="store_true", help="Quiet output (exit code only)")

    args = parser.parse_args(argv)

    repo_path = Path(args.repo)
    dist_path = Path(args.dist) if args.dist else None
    evidence_path = Path(args.evidence) if args.evidence else None

    report = evaluate_release_readiness(repo_path, dist_path, evidence_path)

    if args.json:
        print(json.dumps(report.to_dict(), indent=2))
    elif not args.quiet:
        print(format_human_report(report))

    return 0 if report.is_ready else 1


if __name__ == "__main__":
    sys.exit(main())
