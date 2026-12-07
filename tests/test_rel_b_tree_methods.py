"""GENIE3 / GRNBoost2 without a dask cluster (release lane B, B1).

The adapters used to start a ``dask.distributed`` client, which listens on every network interface
(dashboard and scheduler) even with ``dashboard_address=None``. They now call arboreto's per-target
function in a thread pool. These tests pin two things: nothing listens during a run, and the edges are
the ones the dask run produced.
"""
from __future__ import annotations

import importlib.util

import numpy as np
import pandas as pd
import pytest

from grnbench.infer import tree_methods

pytestmark = pytest.mark.skipif(tree_methods.ARBORETO_UNAVAILABLE is not None, reason="arboreto not installed")


def _expr(n_cells: int = 70, n_genes: int = 8, seed: int = 3) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    base = rng.normal(size=(n_cells, n_genes)).astype("float32")
    base[:, 3] += 1.5 * base[:, 0]                       # a planted dependence, so importances are not all noise
    if n_genes > 5:
        base[:, 5] -= 1.2 * base[:, 1]
    return pd.DataFrame(base, columns=[f"G{i}" for i in range(n_genes)])


def _listening_ports() -> list:
    psutil = pytest.importorskip("psutil")
    proc = psutil.Process()
    conns = proc.net_connections(kind="inet") if hasattr(proc, "net_connections") else proc.connections(kind="inet")
    return sorted((c.laddr.port for c in conns if c.status == psutil.CONN_LISTEN))


@pytest.mark.parametrize("runner", ["genie3_runner", "grnboost2_runner"])
def test_a_run_opens_no_listening_socket_and_starts_no_dask_client(monkeypatch, runner):
    """Seen with psutil on distributed 2026.8.0: the old client listened on a dashboard and a scheduler port."""
    from arboreto import core

    seen = {"listening": [], "client": [], "calls": 0}
    real = core.infer_partial_network

    def spy(*args, **kwargs):
        seen["calls"] += 1
        seen["listening"].append(_listening_ports())
        if importlib.util.find_spec("distributed") is not None:
            import distributed
            try:
                seen["client"].append(distributed.get_client())
            except ValueError:
                pass                                    # "no global client": what we want
        return real(*args, **kwargs)

    monkeypatch.setattr(core, "infer_partial_network", spy)
    before = _listening_ports()
    expr = _expr()
    getattr(tree_methods, runner)(expr, tf_names=["G0", "G1"], seed=5, threads=2, n_estimators=8)

    assert seen["calls"] == expr.shape[1], "one regression per target gene"
    assert all(ports == before for ports in seen["listening"]), (before, seen["listening"])
    assert seen["client"] == []
    assert _listening_ports() == before


def test_the_removed_dask_client_helper_is_gone():
    assert not hasattr(tree_methods, "_quiet_client")


def test_a_run_in_a_fresh_interpreter_never_imports_dask_distributed():
    """Not only no client: the module is not even loaded (``arboreto.algo`` imports it, ``arboreto.core`` does not)."""
    import subprocess
    import sys
    from pathlib import Path

    import grnbench

    code = "; ".join([
        "import sys, numpy as np, pandas as pd",
        "from grnbench.infer.tree_methods import genie3_runner, grnboost2_runner",
        "e = pd.DataFrame(np.random.default_rng(0).normal(size=(40, 5)), columns=list('ABCDE'))",
        "genie3_runner(e, tf_names=['A', 'B'], seed=1, threads=2, n_estimators=4)",
        "grnboost2_runner(e, tf_names=['A', 'B'], seed=1, threads=2, n_estimators=8)",
        "print('distributed' in sys.modules)",
    ])
    env = {**__import__("os").environ, "PYTHONPATH": str(Path(grnbench.__file__).resolve().parents[1])}
    run = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=env, timeout=300)
    assert run.returncode == 0, run.stderr[-800:]
    assert run.stdout.strip().splitlines()[-1] == "False"


# --------------------------------------------------------------------------- #
# the edges are the dask run's edges
# --------------------------------------------------------------------------- #

def _legacy_run_arboreto(expr, tf_names, seed, *, regressor_type, early_stop_window_length,
                         n_estimators=None, limit=None, threads=None):
    """The implementation this release replaced (a dask client and ``create_graph``), kept as the reference."""
    from dask.distributed import Client
    core, rf_kwargs, sgbm_kwargs = tree_methods._load()
    kwargs = dict(rf_kwargs if regressor_type.upper() == "RF" else sgbm_kwargs)
    if n_estimators is not None:
        kwargs["n_estimators"] = int(n_estimators)
    matrix = expr.to_numpy(dtype="float32")
    gene_names = [str(g) for g in expr.columns]
    tf_list = [str(t) for t in tf_names] if tf_names else gene_names
    sized = {} if threads is None else {"n_workers": 1, "threads_per_worker": int(threads)}
    client = Client(processes=False, dashboard_address=None, **sized)
    try:
        links_graph, _meta = core.create_graph(
            expression_matrix=matrix, gene_names=gene_names, tf_names=tf_list, regressor_type=regressor_type,
            regressor_kwargs=kwargs, client=client, include_meta=True,
            early_stop_window_length=int(early_stop_window_length), limit=limit,
            seed=int(seed) if seed is not None else core.DEMON_SEED)
        links = client.compute(links_graph, sync=True)
    finally:
        client.close()
    return links.sort_values("importance", ascending=False).reset_index(drop=True)


def _text(frame: pd.DataFrame) -> str:
    return frame.to_csv(sep="\t", index=False, float_format="%.17g")


@pytest.mark.skipif(importlib.util.find_spec("distributed") is None, reason="distributed not installed")
@pytest.mark.parametrize("regressor_type,window,kwargs", [
    ("RF", 0, {"n_estimators": 10}),
    ("RF", 0, {"n_estimators": 10, "limit": 12}),
    ("GBM", 25, {"n_estimators": 60}),
])
@pytest.mark.parametrize("threads", [1, 2])
def test_edges_equal_the_dask_runs_edges(regressor_type, window, kwargs, threads):
    expr = _expr(n_cells=80, n_genes=8)
    tfs = ["G0", "G1", "G2"]
    new = tree_methods._run_arboreto(expr, tfs, 11, regressor_type=regressor_type,
                                     early_stop_window_length=window, threads=threads, **kwargs)
    old = _legacy_run_arboreto(expr, tfs, 11, regressor_type=regressor_type,
                               early_stop_window_length=window, threads=threads, **kwargs)
    assert list(new.columns) == list(old.columns) == ["TF", "target", "importance"]
    assert _text(new) == _text(old)


@pytest.mark.parametrize("runner", ["genie3_runner", "grnboost2_runner"])
def test_the_thread_budget_does_not_change_the_edges(runner):
    expr = _expr()
    one = getattr(tree_methods, runner)(expr, tf_names=["G0", "G1", "G2"], seed=2, threads=1, n_estimators=10)
    three = getattr(tree_methods, runner)(expr, tf_names=["G0", "G1", "G2"], seed=2, threads=3, n_estimators=10)
    assert _text(one) == _text(three)


def test_a_target_that_is_its_own_only_regulator_is_skipped_not_fatal():
    """arboreto skips a target whose regulator set is empty after removing itself; so does the thread pool."""
    expr = _expr(n_genes=4)
    edges = tree_methods.genie3_runner(expr, tf_names=["G0"], seed=1, threads=2, n_estimators=5)
    assert set(edges["TF"]) == {"G0"} and "G0" not in set(edges["target"])


def test_no_regulator_gives_an_empty_frame_with_the_same_columns():
    expr = pd.DataFrame(np.zeros((6, 0)), columns=[])
    edges = tree_methods.genie3_runner(expr, tf_names=None, seed=1, threads=1)
    assert list(edges.columns) == ["TF", "target", "importance"] and len(edges) == 0


def test_the_thread_budget_sizes_the_pool(monkeypatch):
    seen = []
    real = tree_methods.ThreadPoolExecutor

    class _Spy(real):
        def __init__(self, max_workers=None, *a, **k):
            seen.append(max_workers)
            super().__init__(max_workers, *a, **k)

    monkeypatch.setattr(tree_methods, "ThreadPoolExecutor", _Spy)
    expr = _expr(n_genes=4)
    tree_methods.genie3_runner(expr, tf_names=["G0"], seed=1, threads=3, n_estimators=3)
    tree_methods.genie3_runner(expr, tf_names=["G0"], seed=1, threads=None, n_estimators=3)
    assert seen[0] == 3 and seen[1] >= 1
