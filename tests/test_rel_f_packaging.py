"""Packaging metadata of the 0.8.0 release (lane F, findings F1 and F2).

These tests read pyproject.toml, the lock file and the README; none needs a network or a build.
"""

import os
import re
import subprocess
import sys
import tomllib
from pathlib import Path

import pytest
from packaging.requirements import Requirement
from packaging.version import Version

ROOT = Path(__file__).resolve().parents[1]
PYPROJECT = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
LOCK_TEXT = (ROOT / "requirements" / "lock-py311.txt").read_text(encoding="utf-8")


def _lock_pins() -> dict[str, Version]:
    pins = {}
    for line in LOCK_TEXT.splitlines():
        line = line.split("#", 1)[0].split(";", 1)[0].strip()
        if not line:
            continue
        match = re.fullmatch(r"([A-Za-z0-9_.\-]+)==(\S+)", line)
        assert match, f"lock line is not an exact pin: {line!r}"
        pins[re.sub(r"[-_.]+", "-", match.group(1)).lower()] = Version(match.group(2))
    return pins


def _declared_requirements() -> list[Requirement]:
    project = PYPROJECT["project"]
    texts = list(project["dependencies"])
    for extra in project["optional-dependencies"].values():
        texts.extend(extra)
    return [Requirement(t) for t in texts]


def _lower_bounds(name: str) -> list[Version]:
    out = []
    for req in _declared_requirements():
        if re.sub(r"[-_.]+", "-", req.name).lower() != name:
            continue
        lows = [Version(s.version) for s in req.specifier if s.operator in (">=", "==", "~=")]
        assert lows, f"{req} has no lower bound"
        out.append(max(lows))
    return out


# Floors found by installing every direct dependency at its declared minimum (F1).
FLOORS = {
    "pandas": "2.1.4",
    "dask": "2024.4.2",
    "distributed": "2024.4.2",
    "plotly": "5.5",
    "decoupler": "1.7",
}


@pytest.mark.parametrize("name,floor", FLOORS.items())
def test_declared_lower_bounds_are_high_enough(name, floor):
    bounds = _lower_bounds(name)
    assert bounds, f"{name} is not declared"
    assert all(b >= Version(floor) for b in bounds), f"{name}: {bounds} below {floor}"


def test_build_backend_is_pinned_exactly_and_matches_the_lock():
    requires = PYPROJECT["build-system"]["requires"]
    assert requires == ["hatchling==1.32.4"]
    assert _lock_pins()["hatchling"] == Version("1.32.4")


def test_dev_extra_has_what_the_tests_import():
    dev = {Requirement(t).name.lower() for t in PYPROJECT["project"]["optional-dependencies"]["dev"]}
    assert {"pytest", "hatchling", "loompy"} <= dev


def test_every_lock_pin_satisfies_every_declared_requirement():
    pins = _lock_pins()
    for req in _declared_requirements():
        key = re.sub(r"[-_.]+", "-", req.name).lower()
        if key in pins:
            assert pins[key] in req.specifier, f"lock pins {key}=={pins[key]}, pyproject asks {req}"


# ------------------------------------------------------------------ the lock file (F2)

ADVISORY_FLOORS = {
    "streamlit": "1.67.0",  # needed for pillow 13 (streamlit 1.64 caps pillow below 13)
    "pillow": "13.0.0",
    "tornado": "6.6.1",
    "msgpack": "1.2.4",
    "certifi": "2026.11.20",
}


@pytest.mark.parametrize("name,floor", ADVISORY_FLOORS.items())
def test_lock_has_the_patched_versions(name, floor):
    assert _lock_pins()[name] >= Version(floor)


def test_lock_has_loompy_and_no_orphan_filelock():
    pins = _lock_pins()
    assert "loompy" in pins and "numpy-groupies" in pins and "setuptools" in pins
    assert "filelock" not in pins


def test_lock_header_describes_the_current_file():
    head = "\n".join(line for line in LOCK_TEXT.splitlines() if line.startswith("#"))
    assert "loompy" in head and "pip-audit" in head
    assert "1.64.0 -> 1.67.0" in head


def test_numerical_pins_were_not_moved():
    """The release changes no package that influences numbers (reference values from the 0.7.0 lock)."""
    pins = _lock_pins()
    expected = {
        "numpy": "2.4.6", "scipy": "1.17.1", "pandas": "2.3.3", "scikit-learn": "1.9.1", "scanpy": "1.11.5",
        "anndata": "0.12.19", "statsmodels": "0.15.0", "arboreto": "0.1.6", "dask": "2026.8.0", "numba": "0.67.0",
    }
    for name, value in expected.items():
        assert pins[name] == Version(value), name


# ------------------------------------------------------------------ the sdist list (F1)

def _sdist_includes() -> list[str]:
    return PYPROJECT["tool"]["hatch"]["build"]["targets"]["sdist"]["include"]


def _readme_docs() -> set[str]:
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    return set(re.findall(r"\(docs/([A-Za-z_]+\.md)\)", readme))


def test_sdist_ships_exactly_the_documents_the_readme_links():
    in_sdist = {p[len("/docs/"):] for p in _sdist_includes() if p.startswith("/docs/")}
    assert in_sdist == _readme_docs()
    for name in in_sdist:
        assert (ROOT / "docs" / name).is_file()


def test_sdist_leaves_out_tests_benchmarks_and_the_team_files():
    inc = set(_sdist_includes())
    for banned in ("/tests", "/benchmarks", "/hpc", "/configs", "/requirements", "/tfs.txt", "/docs"):
        assert banned not in inc, banned
    assert not any("START_HERE" in p or "history" in p or "runbooks" in p for p in inc)
    assert {"/src", "/README.md", "/LICENSE", "/CHANGELOG.md", "/CITATION.cff", "/examples"} <= inc


# ------------------------------------------------------------------ one version everywhere (F1)

def test_pyproject_and_citation_agree_on_the_version():
    import yaml

    cff = yaml.safe_load((ROOT / "CITATION.cff").read_text(encoding="utf-8"))
    assert str(cff["version"]) == PYPROJECT["project"]["version"] == "0.8.0"


def test_grnbench_version_command_prints_the_pyproject_version():
    """`grnbench version` reads grnbench.__version__ (src/grnbench/__init__.py, lane D)."""
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join([str(ROOT / "src"), env.get("PYTHONPATH", "")]).rstrip(os.pathsep)
    env["PYTHONUTF8"] = "1"
    res = subprocess.run([sys.executable, "-m", "grnbench", "version"], capture_output=True, text=True, env=env,
                         cwd=ROOT)
    assert res.returncode == 0, res.stderr
    assert res.stdout.strip() == f"grnbench {PYPROJECT['project']['version']}"
