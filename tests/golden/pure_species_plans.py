"""Golden plans of single-species samples, written by the code of PR #187's head (4f33ea8) before the mixed-species guard.

    PYTHONPATH=<checkout>/src python tests/golden/pure_species_plans.py OUT.json

The guard (D-036, D-038: a sample that mixes species takes no species-specific curated list) must change the plan of
a mixed sample only. This file pins what the plan of a pure human, mouse, zebrafish or unverifiable-organism sample,
a 1% stray of another species, and metadata that contradict each other (no field names several species) were
before it, and ``tests/test_mixed_guard.py`` compares the current code with it. A plan is pinned where the guard
could reach it: the context (facts and sources read), the profile, every choice, the warnings, the ``tf_source``
decision, and the selector's scores for the regulator and gene-name decisions. The whole plans of the simulator
presets and the demo are pinned by ``option_availability_main.json``.

Since 2026-11-23 (issue #245, D-036 update) the pinned `unverifiable/no_tfs` plan is the one that chooses all genes
(`tf_source` none) instead of the unrunnable "file"; the other plans are as PR #187's head wrote them.

The variants are the demo data (1,200 cells, 900 genes) with ``uns`` entries or ``obs`` columns added and, for the
mouse and zebrafish ones, gene names in mouse casing.
"""
from __future__ import annotations

import json
import shutil
import sys
import tempfile
from pathlib import Path

REGISTERED_ENV = frozenset({"py:scanpy", "py:decoupler"})      # as tests/golden/plan_values.py: no R, scvi, magic


def _plain(obj):
    return json.loads(json.dumps(obj, default=str))


def _mouse_case(gene: str) -> str:
    return gene[:1] + gene[1:].lower()


def _column(*parts):
    out = []
    for value, n in parts:
        out += [value] * n
    return out


# name -> (uns entries, obs columns, rename genes, plans also with the demo's TF list)
VARIANTS = {
    "human": ({}, {}, None, True),
    "human_curated": ({"organism": "Homo sapiens", "organism_ontology_term_id": "NCBITaxon:9606"}, {}, None, False),
    "mouse": ({"organism": "Mus musculus"}, {}, _mouse_case, True),
    "zebrafish": ({"organism": "Danio rerio", "organism_ontology_term_id": "NCBITaxon:7955"}, {}, _mouse_case, False),
    "unverifiable": ({}, {"organism": "Healthy donor"}, None, False),
    "stray_mouse_label": ({}, {"organism": _column(("Homo sapiens", 1188), ("Mus musculus", 12))}, None, False),
    "contradiction": ({"organism": "Homo sapiens"}, {"organism": "Mus musculus"}, _mouse_case, False),
}


def variant(paths, folder: Path, uns, obs, rename):
    """Write the demo with ``uns``/``obs`` added and genes renamed into ``folder``; return the diagnosis."""
    import anndata as ad
    import pandas as pd

    from grnbench.autoprep import diagnose

    adata = ad.read_h5ad(paths["counts"])
    if rename is not None:
        adata.var_names = [rename(g) for g in adata.var_names]
    adata.uns.update(uns)
    for col, value in obs.items():
        adata.obs[col] = pd.Categorical(value if isinstance(value, list) else [value] * adata.n_obs)
    folder.mkdir()
    for f in paths["counts"].parent.iterdir():
        if f.name != "counts.h5ad":
            shutil.copy(f, folder / f.name)
    adata.write_h5ad(folder / "counts.h5ad")
    return diagnose(folder / "counts.h5ad")


def plan_slice(plan) -> dict:
    """The parts of a plan the guard could change."""
    doc = plan.to_dict()
    results = doc["selection"]["results"]
    return _plain({"context": doc["context"], "profile": doc["profile"], "choices": doc["choices"],
                   "warnings": doc["warnings"], "tf_source": doc["decisions"]["tf_source"],
                   "regulators": results["regulators"], "identifier_mapping": results["identifier_mapping"]})


def plans(workdir) -> dict:
    """``{"<variant>/<tfs|no_tfs>": slice}`` for every variant, planned in the environment of the registered runs
    (``REGISTERED_ENV``, as ``plan_values.py``), so the values do not depend on the machine's packages."""
    from grnbench import kb
    from grnbench.autoprep import plan_preprocessing
    from grnbench.demo import write_demo

    work = Path(workdir)
    paths = write_demo(work / "demo", n_cells=1200, n_genes=900, n_tfs=15, targets_per_tf=10)
    tfs = paths["tfs"].read_text(encoding="utf-8").split()
    out = {}
    have = kb._have
    kb._have = lambda req: req in REGISTERED_ENV
    try:
        for name, (uns, obs, rename, with_tfs) in VARIANTS.items():
            diag = variant(paths, work / name, uns, obs, rename)
            for label, tf_list in (("no_tfs", None),) + ((("tfs", tfs),) if with_tfs else ()):
                out[f"{name}/{label}"] = plan_slice(plan_preprocessing(diag, tf_list=tf_list, methods=[]))
    finally:
        kb._have = have
    return out


def main(out: str) -> None:
    with tempfile.TemporaryDirectory() as tmp:
        doc = {"plans": plans(tmp)}
    Path(out).write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv[1])
