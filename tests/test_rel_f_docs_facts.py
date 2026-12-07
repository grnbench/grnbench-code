"""Statements in the documents that a command can check (lane F, finding F5)."""

import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _read(rel: str) -> str:
    return (ROOT / rel).read_text(encoding="utf-8")


def test_readme_strategies_table_has_every_registered_strategy():
    from grnbench.strategies import REGISTRY

    section = _read("README.md").split("## Preprocessing strategies", 1)[1].split("\n## ", 1)[0]
    listed = set(re.findall(r"^\| `([a-z0-9_]+)` \|", section, flags=re.MULTILINE))
    assert listed == set(REGISTRY)
    assert f"all {len(REGISTRY)}" in section or "all nine" in section


def test_readme_method_counts_match_the_registry():
    from grnbench.infer import list_methods

    methods = list_methods()
    default = sum(1 for m in methods if m["default"])
    readme = _read("README.md")
    assert f"{len(methods)} methods are registered, {default} of them in the default" in readme.replace("\n", " ")
    catalog = _read("docs/models_catalog.md")
    assert f"{len(methods)} methods are registered: {default} default" in catalog.replace("\n", " ")
    assert f"## 1. Built in, default ({default})" in catalog


def test_readme_runnable_count_matches_this_environment_or_is_skipped():
    from grnbench.infer import list_methods

    methods = list_methods()
    runnable = sum(1 for m in methods if m["available"])
    if runnable != 21:  # a machine with extra packages or resources: the README states the plain-install count
        pytest.skip(f"{runnable} methods runnable here; the README states the plain-install number")
    assert "21 of the 29 run without external resources" in _read("README.md").replace("\n", " ")


def test_compare_examples_name_the_required_out_option():
    import subprocess
    import sys

    for rel in ("README.md", "docs/tutorial.md"):
        text = _read(rel)
        for block in re.findall(r"grnbench compare[^\n`]*(?:\n\s+--[^\n`]*)*", text):
            if "--unit-description" in block:
                assert "--out" in block, f"{rel}: {block!r}"
    out = subprocess.run([sys.executable, "-m", "grnbench", "compare", "--help"], capture_output=True, text=True,
                         cwd=ROOT, env={**__import__("os").environ, "PYTHONPATH": str(ROOT / "src")})
    assert "--out OUT" in out.stdout


def test_hpc_sentence_matches_the_sbatch_script():
    sbatch = _read("hpc/grnbench.sbatch")
    readme = _read("README.md")
    assert "conda activate" in sbatch and "pip install" not in sbatch
    assert "creates the venv" not in readme and "installs the\n`all` extra" not in readme
    assert "hpc/setup_env.sh" in readme


def test_beeline_record_named_is_the_one_the_scripts_download():
    fetch = _read("hpc/fetch_beeline.sh")
    bench = _read("benchmarks/README.md")
    record = re.search(r"zenodo\.org/records/(\d+)", fetch).group(1)
    assert f"Zenodo record {record}" in bench
    # the other id may be named only to say it is not used
    for other in set(re.findall(r"3378975", bench)):
        assert "no script uses it" in bench


def test_experiment_index_has_a_row_for_every_record_and_statuses_follow_the_ledger():
    index = _read("experiments/README.md")
    for record in sorted((ROOT / "experiments").glob("EXP-*.md")):
        assert f"[{record.stem}]({record.name})" in index, f"no index row for {record.stem}"
    claims = _read("paper/CLAIMS.md")
    reproduced = set()
    for row in claims.splitlines():
        cells = [c.strip() for c in row.strip().strip("|").split("|")]
        if len(cells) >= 6 and re.fullmatch(r"C\d+", cells[0]) and cells[4] == "reproduced":
            # the reproduced experiment is the confirmatory one, not an exploratory run it was developed on
            reproduced |= set(re.findall(r"(EXP-\d{8}-[A-Z]+-\d+) \(confirmatory\)", cells[2]))
    assert reproduced
    for row in index.splitlines():
        match = re.match(r"\| \[(EXP-[^\]]+)\]", row)
        if match and match.group(1) in reproduced:
            status = [c.strip() for c in row.strip().strip("|").split("|")][3]
            assert status == "reproduced", f"{match.group(1)}: index says {status}, the ledger says reproduced"
