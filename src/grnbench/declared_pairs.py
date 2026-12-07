"""Canonical pre-declared comparison family for real benchmark reports.

Declared before runs (2026-09-25): does the motif prior add to each base model,
does expression add to the prior alone, and do the newer models beat the Pearson default?

The family is declared here, in the package, so a report needs no ``benchmarks/`` folder (wheel
installs). ``real_bench.py plan`` records ``declared_family()`` in the task manifest, ``run`` pins it
in ``RUN_CONFIG.json`` and reports read the pinned copy back (``grnbench.eval.family``); editing the
lists below never changes a run planned before the edit (audit 2026-09-27, 7.13).
"""
from __future__ import annotations

DECLARED_PAIRS: list[tuple[str, str]] = [
    ("pearson_motif", "pearson_signed"),
    ("grnboost2_motif", "grnboost2"),
    ("regdiffusion_motif", "regdiffusion"),
    ("grnboost2_cistarget", "grnboost2"),
    ("pearson_motif", "motif_prior"),
    ("grnboost2", "pearson_signed"),
    ("regdiffusion", "pearson_signed"),
]
METRICS = ("auprc_ratio", "epr")          # declared with the pairs: one Holm family per metric and arm
MODEL_ARMS = ("auto", "baseline")


def declared_family() -> dict:
    """The family the code declares now, in the form a run records at plan time
    (``grnbench.eval.family``); reports read the recorded copy, not this one (audit 7.13)."""
    from grnbench.eval.family import declare_family

    return declare_family(
        "real_bench.DECLARED_PAIRS", DECLARED_PAIRS, metrics=METRICS, arms=MODEL_ARMS,
        unit="dataset", test="paired_t", holm_scope="per_metric_and_arm",
        description={"test": "paired t over datasets (compare_units)",
                     "holm_scope": "per metric and arm, over the declared pairs whose two models both "
                                   "have a score on at least 3 datasets"})
