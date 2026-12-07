"""Deterministic, report-only consistency checker for grnbench manuscript and paper/CLAIMS.md.

Validates:
- Explicit manuscript claim-status tags map to paper/CLAIMS.md.
- Backticked claim result files and repository paths in ``src`` notes exist.
- Submission eligibility: non-reproduced claims (draft, confirmed, reproduced-computational)
  must carry explicit status labels and must not be presented as submission-ready or
  second-person reproduced.
- Experiment IDs cited in CLAIMS.md and manuscript text exist in experiments/ and are active.
- Quantitative paragraphs carry a source marker or generated-table reference.  This is a
  structural check, not proof that the source supports the sentence or that a number matches.

Rule: This checker is report-only; it NEVER rewrites manuscript or claims files.
"""
from __future__ import annotations

import argparse
import re
import sys
from dataclasses import dataclass
from enum import Enum
from pathlib import Path
from typing import Sequence


class Severity(Enum):
    PASS = "PASS"
    INFO = "INFO"
    WARNING = "WARNING"
    ERROR = "ERROR"


@dataclass
class Finding:
    category: str
    severity: Severity
    location: str
    message: str
    detail: str = ""


@dataclass
class ClaimRecord:
    claim_id: str
    text: str
    experiments: list[str]
    result_files: str
    status: str
    reproduced_by: str


VALID_STATUSES = ("reproduced-computational", "reproduced", "confirmed", "draft")
EXP_ID_PATTERN = re.compile(r"\b(EXP-\d{8}-[A-Za-z]+-\d+)\b")
CLAIM_ID_PATTERN = re.compile(r"\b(C[1-9]\d*)\b")
STATUS_PATTERN = re.compile(r"\b(C[1-9]\d*)\s*\(([^)]+)\)")
BACKTICK_PATH_PATTERN = re.compile(r"`([^`]+)`")
SOURCE_NOTE_PATTERN = re.compile(r"<!--\s*src:\s*(.*?)-->", re.DOTALL | re.IGNORECASE)
REPO_PATH_PATTERN = re.compile(
    r"(?<![\w/])((?:\.projectos|audit|benchmarks|docs|experiments|paper|requirements|src|tests)/"
    r"[A-Za-z0-9_.<>/\-]+|AGENTS\.md|CHANGELOG\.md|CITATION\.cff|LICENSE|README\.md|pyproject\.toml)"
)


def parse_claims_ledger(claims_path: Path) -> dict[str, ClaimRecord]:
    """Parse paper/CLAIMS.md table into structured ClaimRecord objects."""
    if not claims_path.exists():
        return {}

    records = {}
    content = claims_path.read_text(encoding="utf-8")
    for line in content.splitlines():
        if not line.startswith("|") or line.startswith("| #") or line.startswith("|---"):
            continue
        parts = [p.strip() for p in line.strip("|").split("|")]
        if len(parts) >= 6 and CLAIM_ID_PATTERN.fullmatch(parts[0]):
            cid = parts[0]
            ctext = parts[1]
            exps = EXP_ID_PATTERN.findall(parts[2])
            rfiles = parts[3]
            status = parts[4].lower()
            repro_by = parts[5]
            records[cid] = ClaimRecord(
                claim_id=cid,
                text=ctext,
                experiments=exps,
                result_files=rfiles,
                status=status,
                reproduced_by=repro_by,
            )
    return records


def parse_manuscript_sections(sections_dir: Path) -> dict[str, str]:
    """Read all markdown sections in paper/manuscript/sections/."""
    if not sections_dir.exists():
        return {}
    sections = {}
    for p in sorted(sections_dir.glob("*.md")):
        sections[p.name] = p.read_text(encoding="utf-8")
    return sections


def check_claims_ledger_integrity(claims: dict[str, ClaimRecord]) -> list[Finding]:
    """Verify that claims ledger itself is internally consistent."""
    findings = []
    if not claims:
        findings.append(Finding(
            category="CLAIMS_LEDGER",
            severity=Severity.ERROR,
            location="paper/CLAIMS.md",
            message="No claims parsed from claims ledger.",
        ))
        return findings

    for cid, record in claims.items():
        if record.status not in VALID_STATUSES:
            findings.append(Finding(
                category="CLAIMS_LEDGER",
                severity=Severity.ERROR,
                location=f"paper/CLAIMS.md:{cid}",
                message=f"Invalid status '{record.status}' for claim {cid}. Must be one of {sorted(VALID_STATUSES)}.",
            ))
        if record.status == "reproduced" and not any(
            marker in record.reproduced_by.lower() for marker in ("second person", "signed")
        ):
            findings.append(Finding(
                category="CLAIMS_LEDGER",
                severity=Severity.WARNING,
                location=f"paper/CLAIMS.md:{cid}",
                message=f"Claim {cid} marked reproduced without naming second-person reproduction.",
            ))
        if not record.experiments:
            findings.append(Finding(
                category="CLAIMS_LEDGER",
                severity=Severity.WARNING,
                location=f"paper/CLAIMS.md:{cid}",
                message=f"Claim {cid} has no experiment ID assigned.",
            ))
    return findings


def check_manuscript_claim_mappings(claims: dict[str, ClaimRecord], sections: dict[str, str]) -> list[Finding]:
    """Check that all claims cited in manuscript map to CLAIMS.md and have matching status."""
    findings = []

    # Map of explicit claim citations in manuscript
    # e.g., "C4 (reproduced-computational)", "C5 (reproduced)", "C7 (confirmed)"
    for filename, text in sections.items():
        lines = text.splitlines()
        for idx, line in enumerate(lines, 1):
            loc = f"{filename}:{idx}"
            # Check explicit claim status tags like "C4 (reproduced-computational)"
            for match in STATUS_PATTERN.finditer(line):
                cid = match.group(1)
                text_status = match.group(2).strip().lower()

                if cid not in claims:
                    findings.append(Finding(
                        category="MISSING_MAPPING",
                        severity=Severity.ERROR,
                        location=loc,
                        message=f"Manuscript mentions claim '{cid}' which does not exist in paper/CLAIMS.md.",
                        detail=line.strip(),
                    ))
                    continue

                ledger_status = claims[cid].status
                # If text status mentions a known status keyword, verify exact match
                for valid_s in VALID_STATUSES:
                    if valid_s in text_status:
                        if valid_s != ledger_status:
                            findings.append(Finding(
                                category="STATUS_MISMATCH",
                                severity=Severity.ERROR,
                                location=loc,
                                message=f"Status mismatch for {cid}: manuscript states '{valid_s}', ledger states '{ledger_status}'.",
                                detail=line.strip(),
                            ))
                        else:
                            findings.append(Finding(
                                category="STATUS_CHECK",
                                severity=Severity.PASS,
                                location=loc,
                                message=f"Claim {cid} status '{valid_s}' matches CLAIMS.md.",
                            ))
                        break

            # General mention of C1..C9 without status tag
            for match in CLAIM_ID_PATTERN.finditer(line):
                cid = match.group(1)
                if cid not in claims:
                    # Ignore C-prefixed code constants or false positives
                    if not line.startswith("<!--") and not line.startswith("#"):
                        findings.append(Finding(
                            category="MISSING_MAPPING",
                            severity=Severity.WARNING,
                            location=loc,
                            message=f"Unmapped claim identifier '{cid}' cited in manuscript.",
                            detail=line.strip(),
                        ))

    return findings


def check_submission_eligibility(
    claims: dict[str, ClaimRecord],
    sections: dict[str, str],
    submission_mode: bool = False,
) -> list[Finding]:
    """Enforce Rule 3: only reproduced claims are submission-eligible.

    Non-reproduced claims must not be presented as second-person reproduced
    or unconditionally submission-ready.  When submission_mode is True, every
    non-reproduced claim cited by the assembled manuscript is an error that
    fails closed.  Ledger entries excluded from the manuscript do not block a
    narrower submission.
    """
    findings = []
    non_reproduced = {cid: rec for cid, rec in claims.items() if rec.status != "reproduced"}

    submission_keywords = ("submission-ready", "ready for submission", "submission eligible")
    second_person_keywords = ("reproduced by a second person", "second-person reproduced", "second-person reproduction")

    from grnbench.manuscript import strip_source_comments

    manuscript_claims: set[str] = set()
    for filename, text in sections.items():
        # Only visible text is posted: a claim id inside an HTML source comment is not cited by the output.
        lines = strip_source_comments(text).splitlines()
        for idx, line in enumerate(lines, 1):
            loc = f"{filename}:{idx}"
            line_lower = line.lower()

            line_claims = set(CLAIM_ID_PATTERN.findall(line))
            manuscript_claims.update(line_claims)
            for cid, rec in non_reproduced.items():
                if cid in line_claims:
                    for kw in submission_keywords:
                        if kw in line_lower:
                            findings.append(Finding(
                                category="SUBMISSION_ELIGIBILITY",
                                severity=Severity.ERROR,
                                location=loc,
                                message=f"Claim {cid} ({rec.status}) falsely claimed as '{kw}'. Only 'reproduced' claims qualify.",
                                detail=line.strip(),
                            ))
                    for kw in second_person_keywords:
                        if kw in line_lower and f"not {kw}" not in line_lower and f"no {kw}" not in line_lower:
                            # Check if the sentence claims cid IS reproduced by second person
                            if f"{cid}" in line and "reproduced" in line_lower and "computational" not in line_lower:
                                findings.append(Finding(
                                    category="SUBMISSION_ELIGIBILITY",
                                    severity=Severity.ERROR,
                                    location=loc,
                                    message=f"Claim {cid} ({rec.status}) stated as second-person reproduced in manuscript.",
                                    detail=line.strip(),
                                ))

    # Confirm reproduced claims are recognized
    for cid, rec in claims.items():
        if rec.status == "reproduced":
            findings.append(Finding(
                category="SUBMISSION_ELIGIBILITY",
                severity=Severity.PASS,
                location=f"paper/CLAIMS.md:{cid}",
                message=f"Claim {cid} is verified 'reproduced' and eligible for submission.",
            ))
        else:
            included_in_manuscript = cid in manuscript_claims
            sev = Severity.ERROR if submission_mode and included_in_manuscript else Severity.INFO
            if submission_mode and included_in_manuscript:
                msg = (
                    f"Submission output forbidden under Rule 3: claim {cid} is '{rec.status}' "
                    f"(reproduction pending; only 'reproduced' claims qualify)."
                )
            elif submission_mode:
                msg = f"Claim {cid} is '{rec.status}' but is not cited by this manuscript output."
            else:
                msg = f"Claim {cid} is '{rec.status}'; internal working draft only (requires reproduction before submission)."
            findings.append(Finding(
                category="SUBMISSION_ELIGIBILITY",
                severity=sev,
                location=f"paper/CLAIMS.md:{cid}",
                message=msg,
            ))

    return findings


def _claim_result_candidates(repo_root: Path, record: ClaimRecord, token: str) -> list[Path]:
    """Return the repository locations a result token may denote.

    Fully qualified paths are relative to the repository root.  A basename such
    as REPORT_REAL.md or SUMMARY.md is resolved inside each experiment's
    committed result folder.
    """
    token = token.strip()
    if "/" in token:
        return [repo_root / token]
    return [repo_root / "benchmarks" / "results" / exp / token for exp in record.experiments]


def check_claim_result_files(claims: dict[str, ClaimRecord], repo_root: Path) -> list[Finding]:
    """Require every backticked result path in CLAIMS.md to resolve in the repository."""
    findings: list[Finding] = []
    for cid, record in claims.items():
        tokens = BACKTICK_PATH_PATTERN.findall(record.result_files)
        if not tokens:
            findings.append(Finding(
                category="CLAIM_RESULT_FILE",
                severity=Severity.ERROR,
                location=f"paper/CLAIMS.md:{cid}",
                message=f"Claim {cid} has no machine-readable backticked result path.",
            ))
            continue
        for token in tokens:
            candidates = _claim_result_candidates(repo_root, record, token)
            if any(path.exists() for path in candidates):
                findings.append(Finding(
                    category="CLAIM_RESULT_FILE",
                    severity=Severity.PASS,
                    location=f"paper/CLAIMS.md:{cid}",
                    message=f"Claim {cid} result path resolves: {token}.",
                ))
            else:
                findings.append(Finding(
                    category="CLAIM_RESULT_FILE",
                    severity=Severity.ERROR,
                    location=f"paper/CLAIMS.md:{cid}",
                    message=f"Claim {cid} result path does not resolve: {token}.",
                ))
    return findings


def check_source_note_paths(sections: dict[str, str], repo_root: Path) -> list[Finding]:
    """Check repository paths named in manuscript ``src`` notes.

    This validates existence only.  It deliberately does not claim that a
    cited line proves the adjacent sentence or that a quoted number matches.
    Those remain review tasks.
    """
    findings: list[Finding] = []
    for filename, text in sections.items():
        for note in SOURCE_NOTE_PATTERN.findall(text):
            for raw_path in REPO_PATH_PATTERN.findall(note):
                if "<" in raw_path or ">" in raw_path:
                    continue
                rel = raw_path.rstrip(".,;:)")
                if not (repo_root / rel).exists():
                    findings.append(Finding(
                        category="SOURCE_PATH",
                        severity=Severity.ERROR,
                        location=filename,
                        message=f"Source note names a missing repository path: {rel}.",
                    ))
    if not any(f.severity == Severity.ERROR for f in findings):
        findings.append(Finding(
            category="SOURCE_PATH",
            severity=Severity.PASS,
            location="paper/manuscript/sections",
            message="Every repository path parsed from a manuscript src note exists.",
        ))
    return findings


def check_experiment_ids(claims: dict[str, ClaimRecord], sections: dict[str, str], repo_root: Path) -> list[Finding]:
    """Verify that all experiment IDs cited in ledger or manuscript exist in experiments/."""
    findings = []
    exp_dir = repo_root / "experiments"

    cited_exps: dict[str, list[str]] = {}

    for cid, rec in claims.items():
        for exp in rec.experiments:
            cited_exps.setdefault(exp, []).append(f"paper/CLAIMS.md:{cid}")

    for filename, text in sections.items():
        for idx, line in enumerate(text.splitlines(), 1):
            for exp in EXP_ID_PATTERN.findall(line):
                cited_exps.setdefault(exp, []).append(f"{filename}:{idx}")

    for exp_id, locs in sorted(cited_exps.items()):
        exp_file = exp_dir / f"{exp_id}.md"
        primary_loc = locs[0]
        if not exp_file.exists():
            findings.append(Finding(
                category="STALE_EXP_ID",
                severity=Severity.ERROR,
                location=primary_loc,
                message=f"Experiment ID '{exp_id}' cited at {len(locs)} location(s) but has no record in experiments/.",
                detail=f"Locations: {', '.join(locs[:3])}",
            ))
        else:
            # Check if record notes retraction
            exp_content = exp_file.read_text(encoding="utf-8")
            if "retracted" in exp_content.lower() or "abandoned" in exp_content.lower():
                findings.append(Finding(
                    category="STALE_EXP_ID",
                    severity=Severity.WARNING,
                    location=primary_loc,
                    message=f"Experiment ID '{exp_id}' has record in experiments/ but is marked retracted/abandoned.",
                    detail=f"Record: {exp_file.name}",
                ))
            else:
                findings.append(Finding(
                    category="EXP_ID_INTEGRITY",
                    severity=Severity.PASS,
                    location=primary_loc,
                    message=f"Experiment ID '{exp_id}' has valid committed record in experiments/.",
                ))

    return findings


def check_generated_number_provenance(sections: dict[str, str]) -> list[Finding]:
    """Verify that quantitative sentences reporting results cite generated tables or source notes."""
    findings = []

    # Regex targeting sentences reporting quantitative benchmark findings
    # (e.g. effect size diffs like +0.18, 95% CI, p = 1e-6, or n = 20)
    quantitative_pattern = re.compile(r"([+-]\d+\.\d+|p\s*=\s*[\d.e-]+|95%\s*CI|\bn\s*=\s*\d+)")

    for filename, text in sections.items():
        # fig1_caption and 06_references don't contain benchmark result sentences
        if filename in ("06_references.md", "fig1_caption.md"):
            continue

        # Split into paragraphs or table blocks
        paragraphs = text.split("\n\n")
        line_num = 1
        for p in paragraphs:
            p_lines = p.splitlines()
            p_len = len(p_lines)
            p_text = " ".join(p_lines)

            # Skip header blocks, comments, or pure lists
            if p.strip().startswith("#") or p.strip().startswith("<!--"):
                line_num += p_len + 1
                continue

            # If paragraph asserts quantitative benchmark numbers
            if quantitative_pattern.search(p_text):
                # Must contain either <!-- src: ... --> or reference a generated table / file
                has_src_note = "<!-- src:" in p or "<!-- D-" in p
                has_table_ref = bool(re.search(r"\bT_[A-Za-z0-9_]+\.md\b", p_text))
                has_file_ref = bool(re.search(r"\b(benchmarks/results/|experiments/|REPORT_REAL\.md|CONFIRM\.json)\b", p_text))

                loc = f"{filename}:{line_num}"
                if has_src_note or has_table_ref or has_file_ref:
                    findings.append(Finding(
                        category="NUMBER_PROVENANCE",
                        severity=Severity.PASS,
                        location=loc,
                        message="Quantitative paragraph carries a source marker or generated-table citation.",
                    ))
                else:
                    findings.append(Finding(
                        category="MISSING_PROVENANCE",
                        severity=Severity.WARNING,
                        location=loc,
                        message="Quantitative assertion without adjacent '<!-- src: ... -->' note or generated table reference.",
                        detail=p_text[:120] + ("..." if len(p_text) > 120 else ""),
                    ))

            line_num += p_len + 1

    return findings


def run_paper_audit(repo_root: Path, submission_mode: bool = False) -> list[Finding]:
    """Execute all manuscript consistency checks deterministically."""
    claims_path = repo_root / "paper" / "CLAIMS.md"
    sections_dir = repo_root / "paper" / "manuscript" / "sections"

    claims = parse_claims_ledger(claims_path)
    sections = parse_manuscript_sections(sections_dir)

    all_findings: list[Finding] = []
    all_findings.extend(check_claims_ledger_integrity(claims))
    all_findings.extend(check_claim_result_files(claims, repo_root))
    all_findings.extend(check_manuscript_claim_mappings(claims, sections))
    all_findings.extend(check_submission_eligibility(claims, sections, submission_mode=submission_mode))
    all_findings.extend(check_experiment_ids(claims, sections, repo_root))
    all_findings.extend(check_source_note_paths(sections, repo_root))
    all_findings.extend(check_generated_number_provenance(sections))

    return all_findings


def format_markdown_report(findings: list[Finding]) -> str:
    """Format audit findings into a clean Markdown report."""
    n_pass = sum(1 for f in findings if f.severity == Severity.PASS)
    n_info = sum(1 for f in findings if f.severity == Severity.INFO)
    n_warn = sum(1 for f in findings if f.severity == Severity.WARNING)
    n_err = sum(1 for f in findings if f.severity == Severity.ERROR)

    lines = [
        "# Manuscript and Claims Consistency Audit Report",
        "",
        f"**Summary**: {n_pass} passed, {n_info} info, {n_warn} warnings, {n_err} errors.",
        "",
        "| Severity | Category | Location | Message |",
        "|---|---|---|---|",
    ]

    for f in findings:
        msg = f.message
        if f.detail:
            msg += f" (`{f.detail}`)"
        lines.append(f"| {f.severity.value} | {f.category} | `{f.location}` | {msg} |")

    lines.append("")
    return "\n".join(lines)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Deterministic manuscript / claims consistency audit")
    parser.add_argument("--repo-root", type=Path, default=Path.cwd(), help="Path to repository root")
    parser.add_argument("--out", type=Path, default=None, help="Output markdown report path")
    parser.add_argument(
        "--submission",
        action="store_true",
        help="fail closed when the manuscript cites a non-reproduced claim under paper/README rule 3",
    )
    args = parser.parse_args(argv)

    findings = run_paper_audit(args.repo_root, submission_mode=args.submission)
    report = format_markdown_report(findings)

    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(report, encoding="utf-8")
        print(f"Audit report written to {args.out}")
    else:
        print(report)

    has_errors = any(f.severity == Severity.ERROR for f in findings)
    return 1 if has_errors else 0


if __name__ == "__main__":
    sys.exit(main())
