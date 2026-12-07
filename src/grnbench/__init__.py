"""GRN-Bench: explicit preprocessing and evaluation contracts for GRN inference.

Four stages, one edge schema, full provenance:

    grnbench.pipeline    ingest -> QC gates -> strategy -> features -> processed.h5ad
    grnbench.infer       adapters (built-in + plugins) -> [source, target, weight]
    grnbench.eval        gold standards, metrics, nulls, subsample stability
    grnbench.html_report self-contained comparison report

Bring your own model with :mod:`grnbench.plugins` — a Python object exposing
``infer(adata, tf_list, **params)`` (declared as a ``grnbench.methods`` entry
point, or passed as ``--plugin module:Class``) or an external command / Docker
image reading ``expr.parquet`` and writing ``edges.parquet``.
"""
from __future__ import annotations

__version__ = "0.8.0"

# The package imports nothing heavy: ``import grnbench`` (and so ``grnbench version`` and ``grnbench --help``)
# must not pay for scanpy/anndata, which take 15 s on a loaded machine. The public names below are resolved on
# first use (PEP 562), so ``from grnbench import run_prep`` and ``grnbench.run_prep`` work as before.
_LAZY = {
    "PrepResult": "grnbench.pipeline",
    "run_prep": "grnbench.pipeline",
    "Thresholds": "grnbench.qc",
    "run_qc": "grnbench.qc",
    "recommend_strategy": "grnbench.recommend",
    "list_strategies": "grnbench.strategies",
}

__all__ = [*_LAZY, "__version__"]


def __getattr__(name: str):
    module = _LAZY.get(name)
    if module is None:
        raise AttributeError(f"module 'grnbench' has no attribute {name!r}")
    import importlib

    value = getattr(importlib.import_module(module), name)
    globals()[name] = value          # resolved once; later lookups skip this hook
    return value


def __dir__() -> list[str]:
    return sorted({*globals(), *_LAZY})
