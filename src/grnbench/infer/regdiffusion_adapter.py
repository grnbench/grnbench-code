"""RegDiffusion adapter (Zhu & Slonim, J Comput Biol 31:1087, 2024; Apache-2.0).

A diffusion model whose learned gene x gene adjacency is the network. Input is
the log-normalized cells x genes matrix (what :func:`prepare_adata` hands every
``expr`` method); runs on CPU in about a minute for ~2,000 genes and 1,000 steps.
``adj[i, j]`` is the edge i -> j (RegDiffusion's own ``extract_node_sources``
reads column j); weight = |adj|, direction = its sign.
"""
from __future__ import annotations

import importlib.util
import warnings

import numpy as np
import pandas as pd

REGDIFFUSION_UNAVAILABLE = (
    None if importlib.util.find_spec("regdiffusion") is not None
    else "regdiffusion not installed - pip install regdiffusion (needs torch)"
)


def _non_constant_regulators(expr: pd.DataFrame, tf_names: list[str] | None):
    """(expression without constant genes, regulators among them).

    RegDiffusion refuses constant genes, and a cell subsample can make a gene constant
    (issue #13). They carry no co-variation, so they get no edges. A constant regulator that was
    asked for is named in a warning; if every requested regulator is constant, that is the error.
    """
    from grnbench.infer.classical import _regulators
    from grnbench.tfs import TFListError

    requested = _regulators(expr, tf_names)
    varying = expr.std(axis=0).to_numpy() > 0
    kept = expr.loc[:, varying]
    present = set(kept.columns)
    regulators = [g for g in requested if g in present]
    dropped = [g for g in requested if g not in present]
    if tf_names is not None and dropped:
        if not regulators:
            raise TFListError(f"all {len(requested):,} requested regulators are constant (zero variance) in "
                              f"these cells (e.g. {', '.join(dropped[:3])}), so RegDiffusion has nothing to learn from")
        warnings.warn(f"{len(dropped):,} requested regulator(s) are constant (zero variance) in these cells and "
                      f"get no edges: {', '.join(dropped[:5])}{' ...' if len(dropped) > 5 else ''}", UserWarning,
                      stacklevel=3)
    return kept, regulators


def regdiffusion_runner(expr: pd.DataFrame, tf_names: list[str] | None = None, *,
                        n_steps: int = 1000, seed: int = 0, device: str = "cpu",
                        **_) -> pd.DataFrame:
    import regdiffusion as rd

    from grnbench.infer.classical import _long

    expr, regulators = _non_constant_regulators(expr, tf_names)
    X = expr.to_numpy(dtype=np.float32)
    trainer = rd.RegDiffusionTrainer(X, n_steps=int(n_steps), device=device, seed=int(seed))
    trainer.train()
    adj = np.asarray(trainer.get_adj(), dtype=float)
    rows = [expr.columns.get_loc(g) for g in regulators]
    block = adj[rows, :]
    return _long(regulators, expr.columns, np.abs(block), np.sign(block))
