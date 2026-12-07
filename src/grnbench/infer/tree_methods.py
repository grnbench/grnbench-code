"""GENIE3 / GRNBoost2 adapters over the arboreto package.

arboreto builds one regression per target gene and normally farms them out to a dask cluster.
That cluster is not needed here and is a liability: a ``dask.distributed`` client opens a dashboard
and a scheduler that listen on every network interface (found with ``psutil`` on distributed
2026.8.0, even with ``dashboard_address=None``), and the arboreto wrappers also fail on modern dask
("Must supply at least one delayed object" when ``include_meta=False``).

So the per-target function of arboreto, ``arboreto.core.infer_partial_network``, is called directly,
once per target gene, in a thread pool sized by the ``threads`` budget. It is the very function the
dask graph ran (same regressor settings, same seed for every target, same GRNBoost2 early stopping),
and the edge table is assembled in the same way, so the output is the same as the dask run's
(``tests/test_rel_b_tree_methods.py`` compares the two on 80 cell x 8 gene synthetic matrices).
The regressions release the GIL while they fit trees, so threads do run side by side.
Nothing listens on a network port and ``dask.distributed`` is never started.
"""
from __future__ import annotations

import importlib.util
import os
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

ARBORETO_UNAVAILABLE = (
    None if importlib.util.find_spec("arboreto") is not None
    else "arboreto not installed - pip install 'grnbench[infer]'"
)


def _load():
    if ARBORETO_UNAVAILABLE is not None:
        from grnbench.infer.base import MethodError
        raise MethodError(f"unavailable: {ARBORETO_UNAVAILABLE}")
    from arboreto import core          # not arboreto.algo: it imports dask.distributed, which this module never needs
    return core, dict(core.RF_KWARGS), dict(core.SGBM_KWARGS)


def _thread_budget(threads: int | None) -> int:
    """The ``threads`` budget; without one, every core of the machine (what an unsized dask client took)."""
    return max(1, int(threads)) if threads else max(1, os.cpu_count() or 1)


def _run_arboreto(expr: pd.DataFrame,
                  tf_names: list[str] | None,
                  seed: int,
                  *,
                  regressor_type: str,
                  early_stop_window_length: int,
                  n_estimators: int | None = None,
                  limit: int | None = None,
                  threads: int | None = None) -> pd.DataFrame:
    core, rf_kwargs, sgbm_kwargs = _load()
    kwargs = dict(rf_kwargs if regressor_type.upper() == "RF" else sgbm_kwargs)
    if n_estimators is not None:
        kwargs["n_estimators"] = int(n_estimators)

    matrix = expr.to_numpy(dtype="float32")
    gene_names = [str(g) for g in expr.columns]
    tf_list = [str(t) for t in tf_names] if tf_names else gene_names
    run_seed = int(seed) if seed is not None else core.DEMON_SEED
    tf_matrix, tf_matrix_gene_names = core.to_tf_matrix(matrix, gene_names, tf_list)

    def one_target(index: int) -> pd.DataFrame:
        return core.infer_partial_network(
            regressor_type, kwargs, tf_matrix, tf_matrix_gene_names,
            gene_names[index], matrix[:, index], False, int(early_stop_window_length), run_seed)

    with ThreadPoolExecutor(max_workers=_thread_budget(threads)) as pool:
        frames = list(pool.map(one_target, range(len(gene_names))))      # in target order
    links = (pd.concat(frames, ignore_index=True) if frames
             else pd.DataFrame({"TF": pd.Series(dtype=object), "target": pd.Series(dtype=object),
                                "importance": pd.Series(dtype="float64")}))
    if limit:                                            # arboreto's own top-links cut, before the final sort
        links = links.nlargest(int(limit), columns=["importance"])
    return links.sort_values("importance", ascending=False).reset_index(drop=True)


def genie3_runner(expr: pd.DataFrame, tf_names: list[str] | None = None,
                  seed: int = 42, **params) -> pd.DataFrame:
    return _run_arboreto(
        expr, tf_names, seed,
        regressor_type="RF",
        early_stop_window_length=0,   # unused by RF profile (no OOB heuristic)
        n_estimators=params.pop("n_estimators", None),
        limit=params.pop("limit", None),
        threads=params.pop("threads", None),
    )


def grnboost2_runner(expr: pd.DataFrame, tf_names: list[str] | None = None,
                     seed: int = 42, **params) -> pd.DataFrame:
    return _run_arboreto(
        expr, tf_names, seed,
        regressor_type="GBM",
        early_stop_window_length=25,
        n_estimators=params.pop("n_estimators", None),
        limit=params.pop("limit", None),
        threads=params.pop("threads", None),
    )
