"""Lane H: skip guards for trees without the private files, and the pinned BEELINE reference (GPL, not shipped)."""
from __future__ import annotations

import hashlib
import re
import subprocess
from pathlib import Path

import pytest

import test_provenance_reliable as provenance
from conftest import REPO_ROOT, requires_git_checkout, requires_paths


def test_requires_paths_skips_only_when_a_path_is_missing():
    present = requires_paths("pyproject.toml", "src")
    assert present.name == "skipif" and present.args == (False,)
    absent = requires_paths("pyproject.toml", "audit/no-such-folder/file.json")
    assert absent.args == (True,)
    assert "audit/no-such-folder/file.json" in absent.kwargs["reason"]
    assert "pyproject.toml" not in absent.kwargs["reason"]
    assert requires_paths("nothing/here", reason="my reason").kwargs["reason"] == "my reason"


def test_requires_git_checkout_follows_the_dot_git_entry():
    assert requires_git_checkout.args == (not (REPO_ROOT / ".git").exists(),)
    assert "git checkout" in requires_git_checkout.kwargs["reason"]


def test_beeline_reference_is_skipped_with_instructions_when_absent(tmp_path, monkeypatch):
    monkeypatch.setenv("GRNBENCH_BEELINE_REFERENCE", str(tmp_path / "absent.py"))
    with pytest.raises(pytest.skip.Exception) as info:
        provenance.beeline_reference_or_skip()
    text = str(info.value)
    assert "GPL-3.0" in text and "Murali-group/Beeline" in text and "37464085" in text and "utils/generateExpInputs.py" in text


def test_beeline_reference_must_be_the_pinned_file(tmp_path, monkeypatch):
    wrong = tmp_path / "ref.py"
    wrong.write_text("print('not the BEELINE script')\n")
    monkeypatch.setenv("GRNBENCH_BEELINE_REFERENCE", str(wrong))
    with pytest.raises(AssertionError, match="not the pinned BEELINE script"):
        provenance.beeline_reference_or_skip()


def test_git_blob_algorithm_matches_git(tmp_path):
    path = tmp_path / "x.txt"
    path.write_bytes(b"hello\n")
    expected = subprocess.run(["git", "hash-object", "--no-filters", str(path)], capture_output=True, text=True).stdout.strip()
    assert provenance.git_blob_sha(b"hello\n") == expected == hashlib.sha1(b"blob 6\0hello\n").hexdigest()


def test_pinned_blob_id_is_accepted_when_the_file_is_available_from_history(tmp_path, monkeypatch):
    blob = subprocess.run(["git", "-C", str(REPO_ROOT), "cat-file", "blob", provenance.BEELINE_REFERENCE_BLOB],
                          capture_output=True)
    if blob.returncode != 0:
        pytest.skip("the pinned BEELINE blob is not in this repository's history (it is not shipped; see the test above)")
    copy = tmp_path / "ref.py"
    copy.write_bytes(blob.stdout)
    monkeypatch.setenv("GRNBENCH_BEELINE_REFERENCE", str(copy))
    assert provenance.beeline_reference_or_skip() == copy


def test_no_stray_gene_list_at_the_repository_root():
    """A two-gene `tfs.txt` sat at the root, read by nothing (README, tests and scripts use their own paths)."""
    assert not (REPO_ROOT / "tfs.txt").exists()


# ---- the experiment ids that hpc/ cites must have a record (H5: hpc/README.md cited one that does not exist)
EXP_ID = re.compile(r"\bEXP-\d{8}-[A-Z]{2,3}-\d+\b")


def missing_records(texts: dict[str, str], experiments: Path) -> dict[str, set[str]]:
    """Experiment ids cited in ``texts`` (path -> text) that have no ``experiments/<id>.md`` record."""
    out: dict[str, set[str]] = {}
    for name, text in texts.items():
        gone = {i for i in EXP_ID.findall(text) if not (experiments / f"{i}.md").is_file()}
        if gone:
            out[name] = gone
    return out


def test_missing_records_names_a_cited_id_without_a_record(tmp_path):
    (tmp_path / "EXP-20261018-GB-1.md").write_text("record\n")
    texts = {"hpc/README.md": "smoke EXP-20261018-GB-1 and a busy folder (EXP-20261019-GB-1)", "hpc/x.sh": "# none"}
    assert missing_records(texts, tmp_path) == {"hpc/README.md": {"EXP-20261019-GB-1"}}


@requires_paths("experiments/README.md", "hpc/README.md")
def test_every_experiment_id_cited_under_hpc_has_a_record():
    texts = {p.relative_to(REPO_ROOT).as_posix(): p.read_text(encoding="utf-8", errors="replace")
             for p in (REPO_ROOT / "hpc").iterdir() if p.is_file()}
    assert missing_records(texts, REPO_ROOT / "experiments") == {}
