"""CITATION.cff of the 0.8.0 release (lane F, finding F3), checked without cffconvert."""

import re
import tomllib
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
CFF_TEXT = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
CFF = yaml.safe_load(CFF_TEXT)


def test_required_keys_and_values():
    assert CFF["cff-version"] == "1.2.0"
    assert CFF["type"] == "software"
    assert CFF["license"] == "MIT"
    for key in ("message", "title", "authors", "version", "abstract", "keywords", "doi"):
        assert CFF.get(key), key


def test_version_equals_pyproject():
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    assert str(CFF["version"]) == project["version"]
    assert "dev" not in str(CFF["version"])


def test_reserved_doi_and_no_unreadable_repository_link():
    assert CFF["doi"] == "10.5281/zenodo.24262690"
    assert re.fullmatch(r"10\.\d{4,9}/\S+", CFF["doi"])
    assert "repository-code" not in CFF  # the repository is private; readers use the archive
    assert "date-released" not in CFF  # the tag date is not known yet


def test_authors_are_the_three_code_authors_in_alphabetical_order():
    names = [(a["family-names"], a["given-names"]) for a in CFF["authors"]]
    assert names == [("Bambini", "Gabriele"), ("De Santis", "Lorenzo"), ("Mascaro", "Luca")]
    assert [n[0] for n in names] == sorted(n[0] for n in names)
    for author in CFF["authors"]:
        assert re.fullmatch(r"https://orcid\.org/\d{4}-\d{4}-\d{4}-\d{3}[\dX]", author["orcid"])
        assert author["affiliation"]


def test_no_leftover_undecided_wording():
    lowered = CFF_TEXT.lower()
    assert "to be decided" not in lowered
    assert "undecided" not in lowered
    assert "0.8.0-dev" not in lowered


def test_abstract_is_two_or_three_sentences():
    sentences = [s for s in re.split(r"(?<=[.!?])\s+", CFF["abstract"].strip()) if s]
    assert 2 <= len(sentences) <= 3


def test_audit_still_accepts_the_file():
    from grnbench.release_audit import check_required_metadata

    findings = [f for f in check_required_metadata(ROOT) if f.target == "CITATION.cff"]
    assert findings and all(f.level == "PASS" for f in findings)

