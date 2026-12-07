"""D1: ``grnbench version`` and ``grnbench --help`` must not pay for the scientific stack.

``import grnbench`` used to import pipeline -> features -> scanpy/anndata, so the two cheapest commands took
14-17 s on a loaded machine (2.5 s for a bare interpreter). The package now resolves its public names lazily
(PEP 562); the commands that only print text import nothing heavy.
"""
from __future__ import annotations

import json
import subprocess
import sys

import pytest

HEAVY = ("scanpy", "anndata", "pandas", "scipy", "sklearn")


def _run(code: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=300)


def _heavy_after(argv: list[str]) -> dict:
    code = (
        "import json, sys\n"
        "from grnbench.cli_main import main\n"
        f"rc = main({argv!r})\n"
        f"heavy = [m for m in {HEAVY!r} if m in sys.modules]\n"
        "print(json.dumps({'rc': rc, 'heavy': heavy}), file=sys.stderr)\n"
    )
    res = _run(code)
    assert res.returncode == 0, res.stderr
    return {"stdout": res.stdout, **json.loads(res.stderr.strip().splitlines()[-1])}


@pytest.mark.parametrize("argv", [["version"], ["--version"], ["--help"], [], ["help"], ["methods", "--help"]])
def test_cheap_commands_do_not_import_the_scientific_stack(argv):
    got = _heavy_after(argv)
    assert got["heavy"] == [], f"`grnbench {' '.join(argv)}` imported {got['heavy']}"


def test_import_grnbench_alone_imports_nothing_heavy():
    res = _run("import sys, grnbench\n"
               f"print([m for m in {HEAVY!r} if m in sys.modules])")
    assert res.returncode == 0, res.stderr
    assert res.stdout.strip() == "[]"


def test_version_is_available_without_the_lazy_hook():
    res = _run("import grnbench; print(grnbench.__version__)")
    assert res.returncode == 0, res.stderr
    assert res.stdout.strip() == __import__("grnbench").__version__


def test_public_names_still_resolve_lazily():
    import grnbench
    from grnbench.pipeline import PrepResult, run_prep
    from grnbench.qc import Thresholds, run_qc
    from grnbench.recommend import recommend_strategy
    from grnbench.strategies import list_strategies

    expected = {"PrepResult": PrepResult, "Thresholds": Thresholds, "run_prep": run_prep, "run_qc": run_qc,
                "recommend_strategy": recommend_strategy, "list_strategies": list_strategies}
    for name, obj in expected.items():
        assert getattr(grnbench, name) is obj, name
        assert name in dir(grnbench)
        assert name in grnbench.__all__
    namespace: dict = {}
    exec("from grnbench import *", namespace)
    assert all(name in namespace for name in expected)
    assert "__version__" in namespace


def test_unknown_attribute_is_an_attribute_error():
    import grnbench
    with pytest.raises(AttributeError, match="no_such_name"):
        grnbench.no_such_name  # noqa: B018
    assert not hasattr(grnbench, "no_such_name")


def test_documented_python_api_still_imports_in_a_fresh_interpreter():
    """The README's Python API line, character for character."""
    code = (
        "from grnbench import run_prep\n"
        "from grnbench.infer import run_method, register_method\n"
        "from grnbench.eval import evaluate_ranking, null_metrics, subsample_stability\n"
        "from grnbench.html_report import render_html\n"
        "import grnbench\n"
        "assert grnbench.run_prep is run_prep\n"
        "print('ok')\n"
    )
    res = _run(code)
    assert res.returncode == 0, res.stderr
    assert res.stdout.strip() == "ok"


def test_python_dash_m_grnbench_runs_the_command_line():
    res = subprocess.run([sys.executable, "-m", "grnbench", "version"], capture_output=True, text=True, timeout=300)
    assert res.returncode == 0, res.stderr
    assert res.stdout.startswith("grnbench ")


def test_importing_dunder_main_does_not_run_the_command_line():
    """Plain import of ``grnbench.__main__`` (documentation tools, test collectors) must not call main()."""
    code = (
        "import sys\n"
        "sys.argv = ['grnbench', 'frobnicate']\n"
        "import grnbench.__main__ as m\n"
        "assert callable(m.main)\n"
        "print('imported')\n"
    )
    res = _run(code)
    assert res.returncode == 0, res.stderr
    assert res.stdout.strip() == "imported"
