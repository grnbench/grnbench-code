"""Pair-free degree baselines and a per-TF AUPRC ratio (EXP-20261105-LM-1).

A pooled AUPRC ratio ranks every TF-target pair in one list, so a score that only knows which TFs have many
targets, or which genes are targets of many TFs, already beats random (Stock et al., bioRxiv
10.64898/2025.12.19.695616). The three baselines below score every candidate pair from degrees in a reference
half the model never sees (the *selection* half of ``screen.split_reference``): they carry no information on
which target a given TF regulates. They are reference-informed floors, never models, and never members of a
comparison family.

The per-TF AUPRC ratio is the mean over TFs of each TF's own row: its average precision (expected over a
uniformly random order inside tied blocks, ``expected_average_precision``) divided by the exact expected average
precision of a random order of that row (``random_average_precision``). Dividing by the prevalence instead would
put a random ranking well above 1 when a TF has few positives (about 2.6 for 5 positives among 5,000 genes). A
score that is constant within every TF (``tf_degree``) gets exactly 1 for each TF, so TF-level reweighting cannot
raise this metric. ``labelled`` restricts every row to targets that some TF regulates in the reference, so that
knowing which genes are targets at all cannot raise it either.
"""
from __future__ import annotations

from collections import Counter

import numpy as np
import pandas as pd

from grnbench.eval.metrics import GoldIndex, expected_average_precision
from grnbench.eval.universe import align_ranking, canonical_pairs

DEGREE_BASELINES = ("tf_degree", "target_degree", "degree_product")
MIN_POS_TF = 5          # evaluation positives a TF needs to enter the per-TF mean (as EXP-20261003-GB-1)


def degree_baselines(universe: pd.DataFrame, reference_pairs) -> dict[str, pd.DataFrame]:
    """Score every universe pair from the reference's degrees (names matched case-insensitively).

    ``tf_degree``: out-degree of the source; ``target_degree``: in-degree of the target;
    ``degree_product``: (1 + out-degree) x (1 + in-degree), the configuration-model expectation up to a constant.
    """
    pairs = canonical_pairs(universe, name="universe")
    ref = {(str(s).upper(), str(t).upper()) for s, t in reference_pairs}   # case-only duplicates count once
    out_deg, in_deg = Counter(s for s, _ in ref), Counter(t for _, t in ref)
    d_out = pairs["source"].map(out_deg).fillna(0).to_numpy(dtype=float)
    d_in = pairs["target"].map(in_deg).fillna(0).to_numpy(dtype=float)
    return {name: pairs.assign(weight=w) for name, w in
            (("tf_degree", d_out), ("target_degree", d_in), ("degree_product", (1 + d_out) * (1 + d_in)))}


def random_average_precision(n: int, r: int) -> float:
    """Exact expected average precision of a uniformly random order of ``n`` items with ``r`` positives.

    A positive at rank k has 1 + (k - 1)(r - 1)/(n - 1) positives at or above it on average, so
    E[AP] = (H_n + (r - 1)/(n - 1) (n - H_n)) / n, with H_n the n-th harmonic number.
    """
    if r < 1 or n < r:
        return float("nan")
    h = float(np.sum(1.0 / np.arange(1, n + 1)))
    return (h + ((r - 1) / (n - 1) if n > 1 else 0.0) * (n - h)) / n


def per_tf_auprc_ratio(edges: pd.DataFrame, gold, universe: pd.DataFrame, min_pos: int = MIN_POS_TF,
                       labelled=None) -> dict:
    """Mean over TFs (with at least ``min_pos`` evaluation positives in their row) of E[AP] / E[AP of random].

    Pairs of the universe missing from ``edges`` tie at the bottom, as in ``evaluate_ranking``. ``labelled``: a set of
    target names; each row keeps only those targets. Returns the mean, the number of TFs it averages and the
    per-TF values (NaN mean when no TF qualifies).
    """
    gi = GoldIndex.coerce(gold)
    aligned = align_ranking(edges, universe, case_sensitive=gi.case_sensitive)
    if labelled is not None:
        keep = {str(t).upper() for t in labelled}
        aligned = aligned[aligned["target"].str.upper().isin(keep)]
    y = gi.labels(aligned).astype(int)
    w = aligned["weight"].to_numpy(dtype=float)
    per_tf = {}
    for tf, idx in aligned.groupby("source", sort=True).indices.items():
        yt = y[idx]
        if yt.sum() >= min_pos:
            per_tf[tf] = expected_average_precision(w[idx], yt) / random_average_precision(len(yt), int(yt.sum()))
    vals = list(per_tf.values())
    return {"macro_auprc_ratio": float(np.mean(vals)) if vals else float("nan"),
            "n_tfs": len(vals), "per_tf": per_tf}
