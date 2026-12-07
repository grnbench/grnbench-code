"""Comparison families frozen when a run is registered (audit 2026-09-27, section 7.13).

A runner's ``plan`` step writes its declared family (name, pairs, direction rule, metrics, arms,
unit, test, correction, Holm scope, family size) into the task manifest with a sha256; its ``run``
step pins the same family in ``RUN_CONFIG.json``, before any task runs. Reports read the family back
from the run (one family per run, under the fixed key ``comparison_family``) and apply only the copy
pinned in ``RUN_CONFIG.json``, so a later edit of the code's declaration
(``grnbench.declared_pairs``, ``candidate_study.CONFIRM_FAMILY``) cannot change the Holm family of a
registered run, and neither can a family written into a task manifest after the run started: that
is refused, never announced as "recorded at plan time". For the same reason ``run`` refuses to pin a
family on a folder that already holds scored rows and has no ``RUN_CONFIG.json`` (a legacy run), and a
report refuses a ``RUN_CONFIG.json`` whose ``config_sha256`` does not match the file (edited or typed
by hand). Reports apply the recorded pairs, metrics and arms; the test,
direction, correction, unit and Holm scope must match what the code computes, else the report is
refused. A recorded family that matches the code is said once; one that differs is said loudly,
naming the fields. A run planned before families were recorded falls back to the code's current
declaration and says that once.

The sha256 and the "differs" check cover the substantive fields only (``HASHED_FIELDS``, short
codes); the plain-language ``description`` is kept in the record but outside the hash, so a
wording edit never makes an older run look different.

Messages go to stderr, never into a generated file.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

CORRECTION = "holm"
DIRECTION = "both_directions_one_sided"
DIRECTION_TEXT = ("every pair (A, B) is two directed hypotheses, A > B and B > A, "
                  "each a one-sided paired t over the units")
# what the hash and the differs check cover; only "description" stays outside
HASHED_FIELDS = ("name", "pairs", "direction", "metrics", "arms", "unit", "test", "correction",
                 "holm_scope", "family_size")
# what a report applies from the record (pairs, metrics, arms; name and size follow from them)
APPLIED_FIELDS = ("pairs", "metrics", "arms")
# what the code computes (paired t, both directions, Holm, scope): a record asking for something
# else is refused, never silently recomputed with the code's method
COMPUTED_FIELDS = ("direction", "unit", "test", "correction", "holm_scope")
FALLBACK_NOTE = "family not recorded at plan time; using the code's current declaration"
# files of a run folder that can hold a family: RUN_CONFIG.json (scientific_config) is the record
# a report applies; the task manifests are only checked against it
PINNED_FILE = "RUN_CONFIG.json"
MANIFEST_FILES = ("real_tasks.json", "tasks.json")

_announced: set[str] = set()


def declare_family(name: str, pairs, *, metrics, arms, unit: str, test: str, holm_scope: str,
                   description: dict | None = None) -> dict:
    """The family as recorded: JSON types only (pairs as lists), so a record read back compares
    equal. ``unit``, ``test`` and ``holm_scope`` are short codes (hashed); ``description`` holds the
    plain-language text (not hashed)."""
    family = {"name": name, "pairs": [[str(a), str(b)] for a, b in pairs], "direction": DIRECTION,
              "metrics": list(metrics), "arms": list(arms), "unit": unit, "test": test,
              "correction": CORRECTION, "holm_scope": holm_scope, "family_size": 2 * len(pairs),
              "description": {"direction": DIRECTION_TEXT, **(description or {})}}
    return json.loads(json.dumps(family))


def family_sha256(family: dict) -> str:
    """sha256 of the substantive fields only (HASHED_FIELDS): a wording edit of ``description``
    leaves it unchanged; a changed pair, direction, metric, arm, unit, test, correction, scope or
    size changes it."""
    core = {k: family.get(k) for k in HASHED_FIELDS}
    return hashlib.sha256(json.dumps(core, sort_keys=True, separators=(",", ":"),
                                     ensure_ascii=True).encode()).hexdigest()


def family_pairs(family: dict) -> list[tuple[str, str]]:
    return [(str(a), str(b)) for a, b in family["pairs"]]


def checked_family(holder: dict, where) -> dict | None:
    """``holder["comparison_family"]`` after checking its recorded sha256; None when absent."""
    family, claimed = holder.get("comparison_family"), holder.get("comparison_family_sha256")
    if family is None and claimed is None:
        return None
    if not isinstance(family, dict) or claimed != family_sha256(family):
        raise ValueError(f"{where}: comparison family hash mismatch")
    return family


def config_sha256(config: dict) -> str:
    """sha256 of a run configuration without its own ``config_sha256`` entry: how ``run`` writes
    ``RUN_CONFIG.json`` and how a report checks that it was not edited or typed by hand."""
    body = {k: v for k, v in config.items() if k != "config_sha256"}
    return hashlib.sha256(json.dumps(body, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def _from_file(path: Path) -> dict | None:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):          # legacy task list
        return None
    if path.name == PINNED_FILE:
        if payload.get("config_sha256") != config_sha256(payload):
            raise ValueError(f"{path}: config_sha256 does not match the file (edited after `run` wrote "
                             "it, or written by hand); a report applies only a family pinned by `run`")
        return checked_family(payload.get("scientific_config") or {}, path)
    return checked_family(payload, path)


def recorded_family(run_dir, manifests=()) -> dict | None:
    """The family pinned for the run in ``run_dir``: key ``comparison_family`` of ``RUN_CONFIG.json``,
    which ``run`` writes (inside ``config_sha256``, verified here: an edited or hand-written file is
    refused) before any task runs; None when it holds none.
    A run has one family: it is found by that fixed key, never by name, so a record is never taken
    for absent. The task manifests in the folder and any extra ``manifests`` are checked against it:
    one that disagrees is an error, one that agrees is the same record. A family found only in a
    manifest (no RUN_CONFIG.json, or one pinned without a family) was added after the run started and
    is refused: nothing shows it was the family the run was planned with."""
    run_dir = Path(run_dir)
    pinned_path = run_dir / PINNED_FILE
    pinned = _from_file(pinned_path) if pinned_path.is_file() else None
    found: dict[str, tuple[Path, dict]] = {}
    if pinned is not None:
        found[family_sha256(pinned)] = (pinned_path, pinned)
    in_manifests: list[tuple[Path, dict]] = []
    seen = {str(pinned_path.resolve())}
    for path in [run_dir / f for f in MANIFEST_FILES] + [Path(m) for m in manifests if m]:
        key = str(path.resolve())
        if key in seen or not path.is_file():
            continue
        seen.add(key)
        family = _from_file(path)
        if family is not None:
            in_manifests.append((path, family))
            found.setdefault(family_sha256(family), (path, family))
    if len(found) > 1:
        where = ", ".join(str(p) for p, _ in found.values())
        raise ValueError(f"the comparison family is recorded differently in {where}")
    if pinned is None and in_manifests:
        where = ", ".join(str(p) for p, _ in in_manifests)
        raise ValueError(
            f"{where}: a comparison family is in the task manifest but {pinned_path} pins none, so it was "
            "added after the run started and cannot be the family the run was planned with (`run` pins "
            "the family in RUN_CONFIG.json before any task runs); a report applies only the pinned family")
    return pinned


def _announce(message: str) -> None:
    if message not in _announced:              # once per process: report + LaTeX share a run
        _announced.add(message)
        print(message, file=sys.stderr, flush=True)


def resolve_family(recorded: dict | None, current: dict, where, computed=COMPUTED_FIELDS) -> dict:
    """The family a report must use: the recorded one when there is one, else the code's.

    The report applies the recorded pairs, metrics and arms. ``computed`` lists the fields the
    caller's code computes itself (default: direction, unit, test, correction, Holm scope; a runner
    with one fixed endpoint adds ``metrics``): a record that differs there cannot be applied and is
    refused with the same "differs" wording, never recomputed silently with the code's method."""
    if recorded is None:
        _announce(f"{where}: {FALLBACK_NOTE}")
        return current
    rec_sha, cur_sha = family_sha256(recorded), family_sha256(current)
    if rec_sha == cur_sha:
        _announce(f"{where}: the comparison family recorded at plan time (sha256 {rec_sha[:12]}) "
                  "matches the code's declaration; using it")
        return recorded
    changed = [k for k in HASHED_FIELDS if recorded.get(k) != current.get(k)]
    head = (f"{where}: the comparison family recorded at plan time (sha256 {rec_sha[:12]}) differs from "
            f"the code's current declaration ({cur_sha[:12]}) in {', '.join(changed)}")
    blocked = [k for k in changed if k in computed]
    if blocked:
        detail = "; ".join(f"{k}: recorded {recorded.get(k)!r}, this code computes {current.get(k)!r}"
                           for k in blocked)
        raise ValueError(f"{head}. This code cannot apply the recorded family ({detail}); report the "
                         "run with the code that planned it")
    applied = [k for k in APPLIED_FIELDS if k not in computed]
    _announce(f"WARNING {head}; using the recorded {', '.join(applied)}")
    return recorded


def run_family(run_dir, current: dict, manifests=(), computed=COMPUTED_FIELDS) -> dict:
    """``resolve_family`` for the run in ``run_dir``."""
    return resolve_family(recorded_family(run_dir, manifests), current, Path(run_dir).resolve(),
                          computed=computed)
