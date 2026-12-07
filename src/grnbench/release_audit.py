"""Deterministic release licence, privacy, and repository hygiene audit.

Audits tracked files and distributable packages for:
1. Forbidden absolute personal paths (/Users/, /home/, C:\\Users\\), email addresses, and
   machine host names in junit/pytest XML (the project rules, section 11)
2. HPC identifiers and uncommitted environment configuration (.env.hpc)
3. Secret and credential patterns (API keys, private keys, tokens)
4. Tracked raw data files (.h5ad, .loom, .bam, etc.)
5. Oversized files in the tracked working tree
6. Required release metadata (LICENSE, README, CITATION.cff, pyproject.toml, CHANGELOG)
7. Dataset provenance and licence manifest (experiments/datasets.tsv)
8. Unexpected generated artifacts (desktop.ini, .DS_Store, __pycache__)
9. Built wheel and sdist package integrity (when dist dir provided)

All findings are classified as PASS, WARN, or FAIL. Secret values are never printed.
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import tarfile
import zipfile
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any


# --------------------------------------------------------------------------- #
# Patterns and Allowlists
# --------------------------------------------------------------------------- #

# A Windows user folder on any drive letter (either slash), or a Unix-style user or home folder.
# Doubled backslashes (JSON, Python reprs) are collapsed before matching.
PATH_PATTERN = re.compile(
    r"(?:[A-Za-z]:[\\/]+Users[\\/]+[a-zA-Z0-9_\-]+|/Users/[a-zA-Z0-9_\-]+|/home/[a-zA-Z0-9_\-]+)",
    re.IGNORECASE,
)

# Explicitly allowed paths in tests and documentation (test fixtures or past audit citations)
PATH_ALLOWLIST: dict[str, set[str]] = {
    "CHANGELOG.md": {"/home/y"},
    "audit/2026-09-27/findings.json": {"/home/user"},
    "tests/test_aracne3_smoke.py": {"/home/1234567"},
    "tests/test_board.py": {r"C:\Users\x"},
    "src/grnbench/board.py": {r"C:\Users\me"},
    "tests/test_diagnostics.py": {"/home/alice", r"C:\Users\someone"},
    "tests/test_plan_ab.py": {"/home/u"},
    "docs/HPC.md": {r"C:\Users\<name>"},
    "AGENTS.md": {r"C:\Users\<name>", "/home/<id>"},
    # The audit implementation and its tests necessarily contain synthetic
    # examples of the patterns they detect.  Keep every fixture explicit.
    "src/grnbench/release_audit.py": {
        "/home/y", "/home/user", "/home/1234567", "/home/alice", "/home/u", r"C:\Users\x",
        "/Users/john_doe", "/Users/private_person", "/Users/jdoe", "/home/jdoe",
        r"C:\Users\me", r"C:\Users\someone", r"C:\Users\somebody", r"D:\Users\somebody",
        r"E:\Users\somebody",
    },
    "tests/test_release_audit.py": {"/Users/john_doe", "/Users/private_person"},
    "tests/test_usability_kit.py": {"/Users/private_person"},
    "tests/test_fix_release_audit.py": {
        "/home/jdoe", "/Users/jdoe", r"C:\Users\somebody", r"D:\Users\somebody", r"E:\Users\somebody",
        "D:" + "\\\\Users\\\\" + "somebody",   # doubled backslashes; built in parts so this file does not match itself
    },
}

# Email addresses, including partly masked ones such as "p***@example.com": a mask that
# keeps the domain and part of the local part still identifies the person.
EMAIL_PATTERN = re.compile(
    r"[A-Za-z0-9._%+*\-]+@[A-Za-z0-9\-]+(?:\.[A-Za-z0-9\-]+)*\.[A-Za-z]{2,}"
)

# Addresses that identify no person: GitHub's per-account noreply form, commit
# trailer addresses, and GitHub service addresses.
EMAIL_ALLOWED_SUFFIXES = ("@users.noreply.github.com",)
EMAIL_ALLOWED_ADDRESSES = {"noreply@anthropic.com", "noreply@github.com", "git@github.com"}

# Explicitly allowed fixture addresses, per file (same style as PATH_ALLOWLIST).
EMAIL_ALLOWLIST: dict[str, set[str]] = {
    "tests/test_diagnostics.py": {"owner@example.org", "a.b@example.org"},
    # This file lists every fixture above, so it carries them all.
    "src/grnbench/release_audit.py": {
        "owner@example.org", "a.b@example.org", "private.person@example.com", "p***@example.com",
    },
    "tests/test_release_audit.py": {"private.person@example.com", "p***@example.com"},
    "tests/test_fix_release_audit.py": {"private.person@example.com"},
}

# junit/pytest XML records the machine name in hostname="...".
HOSTNAME_PATTERN = re.compile(r"""\bhostname\s*=\s*["']([^"']*)["']""", re.IGNORECASE)
HOSTNAME_ALLOWED_VALUES = {"redacted", "localhost"}

# Extensions that are never text; every other tracked file is decoded and scanned (UTF-8, or
# UTF-16 when a BOM says so), except files with NUL bytes and files over MAX_TRACKED_FILE_SIZE.
BINARY_EXTENSIONS = {
    ".png", ".jpg", ".jpeg", ".gif", ".bmp", ".ico", ".tif", ".tiff", ".webp", ".pdf", ".zip",
    ".gz", ".tgz", ".bz2", ".xz", ".7z", ".whl", ".npz", ".npy", ".pkl", ".pickle", ".pt",
    ".pth", ".ckpt", ".parquet", ".feather", ".woff", ".woff2", ".ttf", ".otf", ".eot", ".so",
    ".dll", ".exe", ".pyc", ".pyo", ".h5ad", ".h5", ".loom", ".bam", ".cram", ".mp4", ".mov",
}

# Credential patterns (matches are redacted immediately)
CREDENTIAL_PATTERNS = [
    ("GitHub Personal Access Token", re.compile(r"ghp_[a-zA-Z0-9]{36}")),
    ("GitHub Fine-Grained Token", re.compile(r"github_pat_[a-zA-Z0-9_]{82}")),
    ("GitHub Token", re.compile(r"gh[ousr]_[a-zA-Z0-9]{36}")),
    ("AWS Access Key", re.compile(r"\b(?:AKIA|ASIA)[0-9A-Z]{16}\b")),
    ("AWS Secret Key Assignment", re.compile(
        r"aws_secret_access_key\s*[:=]\s*['\"]?[A-Za-z0-9/+=]{40}", re.IGNORECASE)),
    ("OpenAI/Anthropic-style API Key", re.compile(r"(?<![A-Za-z0-9])sk-[A-Za-z0-9_\-]{20,}")),
    ("Slack Token", re.compile(r"xox[bpoas]-[A-Za-z0-9\-]{10,}")),
    ("Google API Key", re.compile(r"AIza[0-9A-Za-z_\-]{35}")),
    ("SSH/OpenSSL Private Key", re.compile(r"-----BEGIN (?:RSA|OPENSSH|EC|DSA) PRIVATE KEY-----")),
    ("Generic API Secret Assignment", re.compile(r"(?:api_key|access_token|secret_key)\s*=\s*['\"][a-zA-Z0-9_\-]{20,}['\"]", re.IGNORECASE)),
    # Unquoted values (ini/env files): require a digit and a letter, so identifiers do not match.
    ("Unquoted API Secret Assignment", re.compile(
        r"\b(?:api_?key|access_token|auth_token|secret_key|token)\s*[=:]\s*"
        r"(?=[A-Za-z0-9_\-/+=]*\d)(?=[A-Za-z0-9_\-/+=]*[A-Za-z])[A-Za-z0-9_\-/+=]{20,}(?![A-Za-z0-9_\-/+=(])",
        re.IGNORECASE)),
    ("Password Assignment", re.compile(
        r"\b(?:password|passwd|pwd)\s*[=:]\s*['\"][^'\"\s<>${}*]{8,}['\"]", re.IGNORECASE)),
]

FORBIDDEN_DATA_EXTENSIONS = {
    ".h5ad", ".h5", ".loom", ".mtx", ".bam", ".sam", ".fastq", ".fq", ".cram"
}

FORBIDDEN_GENERATED_NAMES = {
    "desktop.ini", ".DS_Store"
}

MAX_TRACKED_FILE_SIZE = 5 * 1024 * 1024  # 5 MB


# --------------------------------------------------------------------------- #
# Data structures
# --------------------------------------------------------------------------- #

@dataclass
class AuditFinding:
    category: str
    level: str  # "PASS", "WARN", "FAIL"
    target: str
    message: str
    details: dict[str, Any] = field(default_factory=dict)


@dataclass
class AuditReport:
    repo_root: str
    scanned_files_count: int
    findings: list[AuditFinding] = field(default_factory=list)

    @property
    def has_failures(self) -> bool:
        return any(f.level == "FAIL" for f in self.findings)

    @property
    def has_warnings(self) -> bool:
        return any(f.level == "WARN" for f in self.findings)

    @property
    def summary_counts(self) -> dict[str, int]:
        counts = {"PASS": 0, "WARN": 0, "FAIL": 0}
        for f in self.findings:
            counts[f.level] = counts.get(f.level, 0) + 1
        return counts

    def to_dict(self) -> dict[str, Any]:
        return {
            "repo_root": self.repo_root,
            "scanned_files_count": self.scanned_files_count,
            "summary": self.summary_counts,
            "has_failures": self.has_failures,
            "findings": [asdict(f) for f in self.findings],
        }


# --------------------------------------------------------------------------- #
# Check implementations
# --------------------------------------------------------------------------- #

def discover_files(repo_root: Path) -> tuple[list[str], list[AuditFinding]]:
    """Tracked files via git ls-files, or a filesystem walk; plus any WARN findings.

    The walk does not skip dot-directories (only .git itself): a leak in .claude/ or .github/
    must not hide. When git cannot run, a WARN says the list is not the tracked set.
    """
    def fallback_files() -> list[str]:
        files = []
        for path in repo_root.rglob("*"):
            if not path.is_file():
                continue
            relative = path.relative_to(repo_root)
            if ".git" in relative.parts:
                continue
            files.append(str(relative).replace("\\", "/"))
        return sorted(files)

    warnings: list[AuditFinding] = []
    try:
        res = subprocess.run(
            ["git", "ls-files"],
            cwd=str(repo_root),
            capture_output=True,
            text=True,
            check=True,
        )
        tracked = [f.strip() for f in res.stdout.splitlines() if f.strip()]
        if tracked:
            return tracked, warnings
    except (OSError, subprocess.SubprocessError) as exc:
        warnings.append(AuditFinding(
            category="Repository inventory",
            level="WARN",
            target="repo",
            message=(
                f"git ls-files failed ({type(exc).__name__}); scanning every file on disk "
                "instead of the tracked set."
            ),
        ))

    # A path can be inside a worktree while itself being wholly untracked. In
    # that case git exits successfully with an empty list, so empty output must
    # use the same filesystem fallback as a non-git directory.
    return fallback_files(), warnings


def get_tracked_files(repo_root: Path) -> list[str]:
    """Retrieve list of tracked files via git ls-files, or rglob fallback."""
    return discover_files(repo_root)[0]


def _decode_text(raw: bytes, suffix: str) -> str | None:
    """Decode bytes to text (UTF-16/UTF-8 BOM aware); None when the file is binary."""
    if raw[:2] in (b"\xff\xfe", b"\xfe\xff"):
        return raw.decode("utf-16", errors="ignore")
    if suffix.lower() in BINARY_EXTENSIONS or b"\x00" in raw[:8192]:
        return None
    return raw.decode("utf-8-sig", errors="ignore")


def _read_texts(
    repo_root: Path, tracked_files: list[str], category: str,
    only_suffixes: set[str] | None = None,
) -> tuple[list[tuple[str, str]], list[AuditFinding]]:
    """Read every scannable tracked file; an unreadable one becomes a WARN, never a skip.

    Binary files and files over MAX_TRACKED_FILE_SIZE are excluded (the size check reports
    the latter).
    """
    texts: list[tuple[str, str]] = []
    warnings: list[AuditFinding] = []
    for rel in tracked_files:
        p = repo_root / rel
        if only_suffixes is not None and p.suffix.lower() not in only_suffixes:
            continue
        try:
            if not p.is_file() or p.stat().st_size > MAX_TRACKED_FILE_SIZE:
                continue
            raw = p.read_bytes()
        except FileNotFoundError:
            continue
        except OSError as exc:
            warnings.append(AuditFinding(
                category=category,
                level="WARN",
                target=rel,
                message=f"File could not be read ({type(exc).__name__}); it was NOT scanned.",
            ))
            continue
        text = _decode_text(raw, p.suffix)
        if text is not None:
            texts.append((rel, text))
    return texts, warnings


def _normalise_for_paths(text: str) -> str:
    """Collapse doubled backslashes (JSON and repr escapes) into single ones."""
    return text.replace("\\\\", "\\")


def _path_key(match: str) -> str:
    """Canonical form of a match for the allowlist: drive paths use backslashes."""
    return match.replace("/", "\\") if re.match(r"[A-Za-z]:", match) else match


def check_personal_paths(repo_root: Path, tracked_files: list[str]) -> list[AuditFinding]:
    texts, findings = _read_texts(repo_root, tracked_files, "Privacy: Personal Paths")
    leaks = []

    for rel, content in texts:
        matches = {_path_key(m) for m in PATH_PATTERN.findall(_normalise_for_paths(content))}
        if not matches:
            continue

        allowed = PATH_ALLOWLIST.get(rel, set())
        unallowed = matches - allowed
        if unallowed:
            leaks.append((rel, sorted(unallowed)))

    if leaks:
        for rel, paths in leaks:
            findings.append(AuditFinding(
                category="Privacy: Personal Paths",
                level="FAIL",
                target=rel,
                message=f"Found {len(paths)} unredacted personal absolute path pattern(s); values are redacted.",
                details={"count": len(paths)},
            ))
    else:
        findings.append(AuditFinding(
            category="Privacy: Personal Paths",
            level="PASS",
            target="repo",
            message="No unredacted personal absolute paths found in tracked files.",
        ))

    return findings


def _email_allowed(rel: str, address: str) -> bool:
    lowered = address.lower()
    return (
        lowered.endswith(EMAIL_ALLOWED_SUFFIXES)
        or lowered in EMAIL_ALLOWED_ADDRESSES
        or address in EMAIL_ALLOWLIST.get(rel, set())
    )


def check_email_addresses(repo_root: Path, tracked_files: list[str]) -> list[AuditFinding]:
    leaks = []
    texts, warnings = _read_texts(repo_root, tracked_files, "Privacy: Email Addresses")
    for rel, content in texts:
        unallowed = {a for a in EMAIL_PATTERN.findall(content) if not _email_allowed(rel, a)}
        if unallowed:
            leaks.append((rel, len(unallowed)))

    if not leaks:
        return warnings + [AuditFinding(
            category="Privacy: Email Addresses",
            level="PASS",
            target="repo",
            message="No personal email addresses found in tracked files.",
        )]
    return warnings + [
        AuditFinding(
            category="Privacy: Email Addresses",
            level="FAIL",
            target=rel,
            message=f"Found {count} email address(es), possibly masked; values are redacted.",
            details={"count": count},
        )
        for rel, count in leaks
    ]


def check_host_names(repo_root: Path, tracked_files: list[str]) -> list[AuditFinding]:
    leaks = []
    texts, warnings = _read_texts(
        repo_root, tracked_files, "Privacy: Host Names", only_suffixes={".xml"}
    )
    for rel, content in texts:
        unallowed = {
            value for value in HOSTNAME_PATTERN.findall(content)
            if value.strip().lower() not in HOSTNAME_ALLOWED_VALUES
        }
        if unallowed:
            leaks.append((rel, len(unallowed)))

    if not leaks:
        return warnings + [AuditFinding(
            category="Privacy: Host Names",
            level="PASS",
            target="repo",
            message='No machine host names in hostname="..." attributes of tracked XML files.',
        )]
    return warnings + [
        AuditFinding(
            category="Privacy: Host Names",
            level="FAIL",
            target=rel,
            message=f'Found {count} hostname="..." value(s) other than redacted/localhost; values are redacted.',
            details={"count": count},
        )
        for rel, count in leaks
    ]


def check_credentials(repo_root: Path, tracked_files: list[str]) -> list[AuditFinding]:
    texts, findings = _read_texts(repo_root, tracked_files, "Security: Credentials")
    matches_found = []

    for rel, content in texts:
        for name, pat in CREDENTIAL_PATTERNS:
            if pat.search(content):
                matches_found.append((rel, name))

    if matches_found:
        by_file: dict[str, list[str]] = {}
        for rel, pattern_name in matches_found:
            by_file.setdefault(rel, []).append(pattern_name)
        for rel, names in by_file.items():
            findings.append(AuditFinding(
                category="Security: Credentials",
                level="FAIL",
                target=rel,
                message=f"Possible secret detected ({', '.join(names)}). Values are redacted.",
                details={"pattern": names[0], "patterns": names},
            ))
    else:
        findings.append(AuditFinding(
            category="Security: Credentials",
            level="PASS",
            target="repo",
            message="No credential patterns detected in tracked files.",
        ))

    return findings


def check_hpc_hygiene(repo_root: Path, tracked_files: list[str]) -> list[AuditFinding]:
    findings = []
    # 1. .env.hpc must not be tracked
    if ".env.hpc" in tracked_files or (repo_root / ".env.hpc").is_file() and ".env.hpc" in tracked_files:
        findings.append(AuditFinding(
            category="HPC: Configuration",
            level="FAIL",
            target=".env.hpc",
            message=".env.hpc is tracked by git; personal credentials must stay untracked.",
        ))
    else:
        ignored = False
        try:
            ignored = subprocess.run(
                ["git", "check-ignore", "--no-index", "--quiet", ".env.hpc"],
                cwd=str(repo_root),
                check=False,
            ).returncode == 0
        except OSError:
            gitignore = repo_root / ".gitignore"
            ignored = gitignore.is_file() and ".env.hpc" in gitignore.read_text(encoding="utf-8", errors="ignore").splitlines()
        if not ignored:
            findings.append(AuditFinding(
                category="HPC: Configuration",
                level="WARN",
                target=".env.hpc",
                message=".env.hpc is untracked but no matching ignore rule was verified.",
            ))
            return findings
        findings.append(AuditFinding(
            category="HPC: Configuration",
            level="PASS",
            target=".env.hpc",
            message=".env.hpc is correctly untracked and gitignored.",
        ))

    return findings


def check_data_and_generated_artifacts(repo_root: Path, tracked_files: list[str]) -> list[AuditFinding]:
    findings = []
    data_files = []
    junk_files = []
    oversized = []

    for rel in tracked_files:
        p = repo_root / rel
        ext = p.suffix.lower()
        if ext in FORBIDDEN_DATA_EXTENSIONS:
            data_files.append(rel)

        if p.name in FORBIDDEN_GENERATED_NAMES or "__pycache__" in rel or ext in {".pyc", ".pyo"}:
            junk_files.append(rel)

        if p.exists() and p.stat().st_size > MAX_TRACKED_FILE_SIZE:
            oversized.append((rel, p.stat().st_size))

    if data_files:
        findings.append(AuditFinding(
            category="Data Hygiene",
            level="FAIL",
            target="repo",
            message=f"Tracked raw data files found: {data_files}",
            details={"files": data_files},
        ))
    else:
        findings.append(AuditFinding(
            category="Data Hygiene",
            level="PASS",
            target="repo",
            message="Zero raw biological data files tracked in git repository.",
        ))

    if junk_files:
        findings.append(AuditFinding(
            category="Repository Cleanliness",
            level="FAIL",
            target="repo",
            message=f"Generated OS/cache files tracked: {junk_files}",
            details={"files": junk_files},
        ))
    else:
        findings.append(AuditFinding(
            category="Repository Cleanliness",
            level="PASS",
            target="repo",
            message="Zero desktop.ini, .DS_Store, or __pycache__ artifacts tracked.",
        ))

    if oversized:
        for rel, sz in oversized:
            findings.append(AuditFinding(
                category="Repository Size",
                level="WARN",
                target=rel,
                message=f"Tracked file exceeds {MAX_TRACKED_FILE_SIZE // (1024*1024)}MB: {sz / (1024*1024):.2f}MB",
                details={"bytes": sz},
            ))
    else:
        findings.append(AuditFinding(
            category="Repository Size",
            level="PASS",
            target="repo",
            message=f"Zero tracked files exceed {MAX_TRACKED_FILE_SIZE // (1024*1024)}MB threshold.",
        ))

    return findings


def check_required_metadata(repo_root: Path) -> list[AuditFinding]:
    findings = []

    required_files = [
        ("LICENSE", "Open source software licence"),
        ("README.md", "Repository overview and quickstart documentation"),
        ("CITATION.cff", "Software citation metadata"),
        ("pyproject.toml", "PEP 518/621 build configuration and dependency declarations"),
        ("CHANGELOG.md", "Version release and change tracking"),
        ("experiments/datasets.tsv", "Dataset provenance and SHA256 registry"),
    ]

    for rel, desc in required_files:
        p = repo_root / rel
        if not p.exists() or p.stat().st_size == 0:
            findings.append(AuditFinding(
                category="Release Metadata",
                level="FAIL",
                target=rel,
                message=f"Missing required release document: {rel} ({desc})",
            ))
        else:
            findings.append(AuditFinding(
                category="Release Metadata",
                level="PASS",
                target=rel,
                message=f"Verified presence of {rel} ({desc}).",
            ))

    # Verify CITATION.cff contents
    cff = repo_root / "CITATION.cff"
    if cff.exists():
        text = cff.read_text(encoding="utf-8", errors="ignore")
        if "cff-version:" in text and "title:" in text:
            findings.append(AuditFinding(
                category="Release Metadata: CITATION",
                level="PASS",
                target="CITATION.cff",
                message="CITATION.cff contains valid cff-version and title fields.",
            ))
        else:
            findings.append(AuditFinding(
                category="Release Metadata: CITATION",
                level="FAIL",
                target="CITATION.cff",
                message="CITATION.cff is missing standard cff-version or title fields.",
            ))

    return findings


def check_dist_archives(dist_dir: Path) -> list[AuditFinding]:
    findings = []
    if not dist_dir.exists() or not dist_dir.is_dir():
        findings.append(AuditFinding(
            category="Packaging: Archives",
            level="WARN",
            target=str(dist_dir),
            message="Dist directory does not exist; skipping package archive inspection.",
        ))
        return findings

    wheels = list(dist_dir.glob("*.whl"))
    sdists = list(dist_dir.glob("*.tar.gz"))

    if len(wheels) != 1:
        findings.append(AuditFinding(
            category="Packaging: Wheel",
            level="FAIL",
            target=str(dist_dir),
            message=f"Expected exactly one wheel in the qualified dist directory; found {len(wheels)}.",
        ))
    else:
        for whl in wheels:
            try:
                with zipfile.ZipFile(whl, "r") as z:
                    names = set(z.namelist())
                    bad_member = z.testzip()
            except (OSError, zipfile.BadZipFile) as exc:
                findings.append(AuditFinding(
                    category="Packaging: Wheel",
                    level="FAIL",
                    target=whl.name,
                    message=f"Wheel archive is unreadable: {type(exc).__name__}.",
                ))
                continue
            if bad_member:
                findings.append(AuditFinding(
                    category="Packaging: Wheel",
                    level="FAIL",
                    target=whl.name,
                    message="Wheel archive failed its CRC integrity check.",
                ))
                continue
                # Check forbidden
            bad = [n for n in names if any(f in n for f in FORBIDDEN_GENERATED_NAMES) or "__pycache__" in n or n.endswith(".pyc")]
            if bad:
                findings.append(AuditFinding(
                    category="Packaging: Wheel",
                    level="FAIL",
                    target=whl.name,
                    message=f"Wheel contains {len(bad)} forbidden cache or OS file(s).",
                ))
            else:
                findings.append(AuditFinding(
                    category="Packaging: Wheel",
                    level="PASS",
                    target=whl.name,
                    message="Wheel archive is readable and clean of OS/cache junk.",
                ))

            # Check runtime resources and install metadata.
            req_resources = ["grnbench/viz.mplstyle", "grnbench/r/_probe.R", "grnbench/r/_wrapper.R"]
            missing = [r for r in req_resources if r not in names]
            metadata_ok = any(n.endswith(".dist-info/METADATA") for n in names)
            entry_points_ok = any(n.endswith(".dist-info/entry_points.txt") for n in names)
            licence_ok = any(n.endswith(".dist-info/licenses/LICENSE") or n.endswith(".dist-info/LICENSE") for n in names)
            if missing or not (metadata_ok and entry_points_ok and licence_ok):
                findings.append(AuditFinding(
                    category="Packaging: Wheel Resources",
                    level="FAIL",
                    target=whl.name,
                    message="Wheel is missing required runtime resources or distribution metadata.",
                    details={"missing_resources": missing},
                ))
            else:
                findings.append(AuditFinding(
                    category="Packaging: Wheel Resources",
                    level="PASS",
                    target=whl.name,
                    message="Required runtime resources, metadata, entry points and licence are present.",
                ))

    if len(sdists) != 1:
        findings.append(AuditFinding(
            category="Packaging: Sdist",
            level="FAIL",
            target=str(dist_dir),
            message=f"Expected exactly one sdist in the qualified dist directory; found {len(sdists)}.",
        ))
    else:
        for sdist in sdists:
            try:
                with tarfile.open(sdist, "r:gz") as tar:
                    names = set(tar.getnames())
            except (OSError, tarfile.TarError) as exc:
                findings.append(AuditFinding(
                    category="Packaging: Sdist",
                    level="FAIL",
                    target=sdist.name,
                    message=f"Sdist archive is unreadable: {type(exc).__name__}.",
                ))
                continue
            bad = [n for n in names if any(f in n for f in FORBIDDEN_GENERATED_NAMES) or "__pycache__" in n or n.endswith(".pyc")]
            prefixes = {n.split("/", 1)[0] for n in names if "/" in n}
            prefix = next(iter(prefixes)) if len(prefixes) == 1 else ""
            required = {
                f"{prefix}/LICENSE", f"{prefix}/README.md", f"{prefix}/CHANGELOG.md",
                f"{prefix}/CITATION.cff", f"{prefix}/pyproject.toml", f"{prefix}/docs/HPC.md",
            }
            missing = sorted(required - names)
            if bad or missing:
                findings.append(AuditFinding(
                    category="Packaging: Sdist",
                    level="FAIL",
                    target=sdist.name,
                    message="Sdist contains forbidden files or is missing required release content.",
                    details={"forbidden_count": len(bad), "missing": missing},
                ))
            else:
                findings.append(AuditFinding(
                    category="Packaging: Sdist",
                    level="PASS",
                    target=sdist.name,
                    message="Sdist is readable, clean, and contains required release documents.",
                ))

    return findings


# --------------------------------------------------------------------------- #
# Runner and Formatter
# --------------------------------------------------------------------------- #

def run_audit(repo_root: Path, dist_dir: Path | None = None) -> AuditReport:
    repo_root = repo_root.resolve()
    tracked_files, discovery_warnings = discover_files(repo_root)

    report = AuditReport(
        repo_root="<repository>",
        scanned_files_count=len(tracked_files),
    )
    report.findings.extend(discovery_warnings)

    if not tracked_files:
        report.findings.append(AuditFinding(
            category="Repository inventory",
            level="FAIL",
            target="repo",
            message="No files were discovered; refusing a vacuous release audit.",
        ))

    report.findings.extend(check_personal_paths(repo_root, tracked_files))
    report.findings.extend(check_email_addresses(repo_root, tracked_files))
    report.findings.extend(check_host_names(repo_root, tracked_files))
    report.findings.extend(check_credentials(repo_root, tracked_files))
    report.findings.extend(check_hpc_hygiene(repo_root, tracked_files))
    report.findings.extend(check_data_and_generated_artifacts(repo_root, tracked_files))
    report.findings.extend(check_required_metadata(repo_root))

    if dist_dir:
        report.findings.extend(check_dist_archives(dist_dir.resolve()))

    return report


def format_human_report(report: AuditReport) -> str:
    lines = [
        "=" * 70,
        " grnbench Release Hygiene & Privacy Audit Report",
        "=" * 70,
        f"Repository Root : {report.repo_root}",
        f"Scanned Files   : {report.scanned_files_count}",
        "Summary Verdict : " + (
            "FAIL (blocking findings present)" if report.has_failures
            else "PASS WITH WARNINGS" if report.has_warnings
            else "PASS (clean)"
        ),
        f"Finding Counts  : PASS: {report.summary_counts.get('PASS', 0)} | WARN: {report.summary_counts.get('WARN', 0)} | FAIL: {report.summary_counts.get('FAIL', 0)}",
        "-" * 70,
    ]

    for f in report.findings:
        tag = f"[{f.level}]"
        lines.append(f"{tag:<8} {f.category:<28} | {f.target}")
        lines.append(f"         {f.message}")

    lines.append("=" * 70)
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Deterministic grnbench release hygiene audit")
    parser.add_argument("--repo", default=".", help="Path to repository root")
    parser.add_argument("--dist", default=None, help="Optional path to directory with built wheel/sdist")
    parser.add_argument("--out-json", default=None, help="Optional path to save machine-readable JSON report")
    parser.add_argument("--quiet", action="store_true", help="Suppress human-readable stdout summary")

    args = parser.parse_args(argv)

    repo_path = Path(args.repo)
    dist_path = Path(args.dist) if args.dist else None

    report = run_audit(repo_path, dist_path)

    if not args.quiet:
        print(format_human_report(report))

    if args.out_json:
        out_p = Path(args.out_json)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out_p.write_text(json.dumps(report.to_dict(), indent=2), encoding="utf-8")
        if not args.quiet:
            print(f"Machine-readable JSON report saved to: {out_p}")

    return 1 if report.has_failures else 0


if __name__ == "__main__":
    sys.exit(main())
