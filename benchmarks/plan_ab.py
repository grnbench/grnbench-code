"""Plan A/B of two code trees on real datasets: which cleaning plans, and which cleaned matrices, change.

No model runs and no score is computed. Every dataset is diagnosed and planned in a fresh child process
whose ``sys.path`` starts with the tree's ``src`` folder, so two trees are compared on the same files
with the same TF list (built by this branch's ``real_bench._reference``, as ``real_bench`` builds it).

    python benchmarks/plan_ab.py list    --root NAME=DATA_ROOT:REFS_DIR ...
    python benchmarks/plan_ab.py run     --src MAIN/src --tag main --src NEW/src --tag new \\
                                         --root NAME=DATA_ROOT:REFS_DIR ... --out OUT --workers 8
    python benchmarks/plan_ab.py execute --src-main MAIN/src --src-new NEW/src --root ... --out OUT
    python benchmarks/plan_ab.py compare --out OUT

``run`` writes one JSON row per dataset and tree (``OUT/rows/<tag>/<root>__<dataset>.json``): the
with-TF and without-TF plans (choices, every decision's value, reason and source, contexts, warnings),
the profile and context facts the changes under test read, wall time and peak memory. An error is a
row (``status: error``), never a crash of the job; existing rows are skipped, so a resubmit resumes
(``--retry-errors`` reruns the error rows). ``execute`` runs ``execute_plan`` (default seed) with each
tree only where the with-TF plans differ in choices, decision values or contexts, records per context
the shape and the sha256 of X, var_names and obs_names, then deletes the processed files.
``compare`` writes ``OUT/compare.json`` and ``OUT/COMPARE.md`` from the rows only and attributes
every difference to the change that explains it, else ``UNEXPLAINED``. With no dataset that has a run
row for both tags (a portable result folder without ``rows/``, or a wrong tag) it exits 2 and writes
nothing.

The parent process never imports grnbench (a forked or reused interpreter would run the parent's
tree); children are fresh interpreters. Paths below HOME are written as ``~/...`` (the project rules,
section 11). Datasets are found as ``data.h5ad`` with a ``truth.json`` next to it (the layout
``benchmarks/fetch_cellxgene.py`` writes), following symbolic links.
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import time
import traceback
from pathlib import Path

SCHEMA = "plan_ab/1"
HERE = Path(__file__).resolve().parent
VARIANTS = ("tfs", "notfs")
DEFAULT_BIG_MB = 1000.0
# Plan keys that reach run_prep (autoprep.RUN_PREP_KEYS + THRESHOLD_KEYS on main d1f40d0): a matrix change
# can only follow from a difference in one of these, or in the contexts.
EXECUTABLE_KEYS = frozenset({
    "strategy", "n_hvg", "batch_key", "group_key", "stratify_key", "subsample_cells", "subsample_mode",
    "drop_doublets", "orientation", "exclude_qc_genes", "per_batch_bounds", "cells_per_metacell",
    "cell_calling", "force", "min_genes_per_cell", "min_cells_per_gene", "max_genes_per_cell",
    "max_counts_per_cell", "max_pct_mito_cell", "mito_warn", "mito_fail"})
# Registered roots whose changed datasets COMPARE.md lists by name (root name -> claim / experiment).
REGISTERED = {
    "lm2repro": "C4 (EXP-20260925-LM-2)",
    "lm1repro": "C5 (EXP-20260926-LM-1)",
    "fresh1repro": "C6/C7 (EXP-20261002-LM-1, EXP-20261003-LM-1)",
    "grnbench_data": "LD-1 (EXP-20261001-LD-1)",
}
UNEXPLAINED = "UNEXPLAINED"
# Added after EXP-20261025-GB-1 ran (its record, deviation 2026-10-25): a warning D-034 changes only through a
# number it changes, checked on the rows; and D-036's organism votes and sources when nothing D-036 decides moved.
KNOCK_ON = "D-034 knock-on"
VOTE_TEXT = "D-036 vote text"
CLASSES = ("#161", "#162", "D-034", KNOCK_ON, "D-036", VOTE_TEXT, UNEXPLAINED)
# Text of the notes and warnings each change adds (first match wins, in this order).
TEXT_PATTERNS = (
    ("#161", re.compile(r"naturally rich in mitochondrial|mito_fraction|default 25% would refuse", re.I)),
    ("D-034", re.compile(r"missing-label|have no label in", re.I)),
    ("D-036", re.compile(r"organism|species|curated|ncbitaxon|dorothea covers", re.I)),
    ("#162", re.compile(r"ensembl ids|found only by symbol|empty-droplet cliff|knee called no cells|"
                        r"does not look unfiltered|minimum the planner uses|no cell calling was requested|"
                        r"--cell-calling knee", re.I)),
)
ORGANISM_FACTS = ("organism", "organism_unverified", "organism_votes", "organism_conflict", "organism_sources")
# D-036 re-weights the curated fields, so these differ on every dataset; alone they change nothing D-036 decides.
VOTE_FACTS = ("organism_votes", "organism_sources")
# The two warnings whose numbers D-034 changes (a missing-label group no longer counts as a cell type, or as a
# context): attributed only when the numbers match the rows (``knock_on``), never by their wording alone.
TYPE_COUNT_WARNING = re.compile(r"^(\d[\d,]*) cell types have >= (\d[\d,]*) cells; the \d+ largest are inferred "
                                r"separately")
METACELL_WARNING = re.compile(r"^metacells: the smallest context has (\d[\d,]*) cells")
TYPE_FACTS = ("n_cell_types", "min_cells_per_type", "n_cell_types_with_enough_cells", "type_counts")
TREE_ONLY_FACTS = ("missing_label_values",)     # what a tree can say, not what the data are


# --------------------------------------------------------------------------- helpers (no grnbench)
def _homes() -> list[str]:
    out = []
    for h in (str(Path.home()), os.path.realpath(str(Path.home()))):
        for v in (h, h.replace("\\", "/")):
            if v and v not in out and len(v) > 3:
                out.append(v)
    return sorted(out, key=len, reverse=True)


def scrub(text):
    """Free text with every home folder written as ``~`` (the project rules, section 11)."""
    if not isinstance(text, str):
        return text
    for h in _homes():
        text = text.replace(h, "~")
    return text


def portable(path) -> str | None:
    """``~/...`` for a path below HOME, else the path itself (scrubbed)."""
    if path is None:
        return None
    p = Path(path)
    for home in (Path.home(), Path(os.path.realpath(str(Path.home())))):
        for cand in (p, Path(os.path.realpath(str(p)))):
            try:
                return (Path("~") / cand.relative_to(home)).as_posix()
            except ValueError:
                continue
    return scrub(str(p))


def jsonable(obj):
    """JSON-safe copy: numpy scalars as Python values, NaN/inf as strings, sets sorted, text scrubbed."""
    if isinstance(obj, dict):
        return {str(scrub(k)): jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [jsonable(v) for v in obj]
    if isinstance(obj, (set, frozenset)):
        return sorted((jsonable(v) for v in obj), key=str)
    if type(obj).__name__ == "ndarray" and hasattr(obj, "tolist"):
        return jsonable(obj.tolist())
    if hasattr(obj, "item") and callable(obj.item) and type(obj).__module__ == "numpy":
        obj = obj.item()
    if isinstance(obj, bool) or obj is None or isinstance(obj, int):
        return obj
    if isinstance(obj, float):
        if math.isnan(obj):
            return "NaN"
        if math.isinf(obj):
            return "Infinity" if obj > 0 else "-Infinity"
        return obj
    if isinstance(obj, str):
        return scrub(obj)
    if isinstance(obj, Path):
        return portable(obj)
    return scrub(str(obj))


def atomic_json(path: Path, payload) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(jsonable(payload), indent=1, sort_keys=True, allow_nan=False) + "\n",
                   encoding="utf-8", newline="\n")       # LF on every OS: a rerun is byte-identical
    os.replace(tmp, path)


def read_json(path: Path):
    try:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def peak_memory_mb() -> tuple[float | None, str | None]:
    """Peak resident memory of this process: ``ru_maxrss`` on Linux, the peak working set on Windows."""
    try:
        import resource
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return round(rss / (1024.0 * 1024.0 if sys.platform == "darwin" else 1024.0), 1), "ru_maxrss"
    except ImportError:
        pass
    try:
        import psutil
        info = psutil.Process().memory_info()
        peak = getattr(info, "peak_wset", None)
        if peak:
            return round(peak / 2 ** 20, 1), "psutil.peak_wset"
    except Exception:  # noqa: BLE001 - memory is a measurement, never a failure
        pass
    return None, None


def tail(text: str, n: int = 20) -> list[str]:
    return [scrub(line) for line in str(text).splitlines()[-n:]]


def parse_root(spec: str) -> tuple[str, Path, Path | None]:
    """``NAME=DATA_ROOT:REFS_DIR`` (REFS optional). A Windows drive colon ('C:') is not a separator."""
    name, sep, rest = spec.partition("=")
    if not sep or not re.fullmatch(r"[A-Za-z0-9_.-]+", name or ""):
        raise argparse.ArgumentTypeError(f"--root wants NAME=DATA_ROOT:REFS_DIR, got {spec!r}")
    split = None
    for i, ch in enumerate(rest):
        if ch == ":" and not (i == 1 and rest[0].isalpha()):
            split = i
            break
    data, refs = (rest, "") if split is None else (rest[:split], rest[split + 1:])
    if not data:
        raise argparse.ArgumentTypeError(f"--root {spec!r}: no data root")
    return name, Path(data).expanduser(), (Path(refs).expanduser() if refs else None)


def _manifest_ids(data_root: Path) -> dict[str, str]:
    """Dataset folder (resolved) -> CELLxGENE dataset_id, from the manifest.tsv files fetch_cellxgene writes."""
    out = {}
    for base in (data_root, data_root / "cellxgene"):
        path = base / "manifest.tsv"
        if not path.exists():
            continue
        try:
            with open(path, encoding="utf-8") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    if r.get("folder") and r.get("dataset_id"):
                        out[os.path.realpath(str(base / r["folder"]))] = r["dataset_id"]
        except (OSError, csv.Error):
            continue
    return out


def discover(roots) -> tuple[list[dict], list[dict]]:
    """Every ``data.h5ad`` with a ``truth.json`` next to it under each root (symbolic links followed,
    each real folder once). Returns ``(datasets, skipped)``."""
    datasets, skipped, keys = [], [], set()
    for name, data, refs in roots:
        if not data.is_dir():
            skipped.append({"root": name, "path": portable(data), "reason": "data root not found"})
            continue
        ids = _manifest_ids(data)
        seen: set[str] = set()
        for dirpath, dirnames, filenames in os.walk(data, followlinks=True):
            real = os.path.realpath(dirpath)
            if real in seen:
                dirnames[:] = []
                continue
            seen.add(real)
            dirnames.sort()
            if "data.h5ad" not in filenames:
                continue
            folder = Path(dirpath)
            rel = folder.relative_to(data).as_posix()
            if not (folder / "truth.json").exists():
                skipped.append({"root": name, "path": portable(folder / "data.h5ad"), "reason": "no truth.json"})
                continue
            short = rel[len("cellxgene/"):] if rel.startswith("cellxgene/") else rel
            dataset = short.replace("/", "__") if short not in ("", ".") else "root"
            if f"{name}__{dataset}" in keys:          # two folders, one name: keep both, apart
                dataset += "-" + hashlib.sha1(rel.encode("utf-8")).hexdigest()[:8]
            keys.add(f"{name}__{dataset}")
            size = os.path.getsize(folder / "data.h5ad")
            datasets.append({
                "root": name, "dataset": dataset, "folder": rel, "key": f"{name}__{dataset}",
                "dataset_id": ids.get(real) or (folder.name.rsplit("__", 1)[-1] if "__" in folder.name else None),
                "path": str(folder / "data.h5ad"), "refs": str(refs) if refs else None,
                "bytes": int(size), "mb": round(size / 1e6, 1),
                "has_readme": any((folder / n).exists() for n in ("README.md", "README.txt", "README")),
            })
    datasets.sort(key=lambda d: (-d["bytes"], d["key"]))
    return datasets, skipped


# --------------------------------------------------------------------------- child processes
def _import_tree(src: str):
    """Import grnbench from ``src`` (first on sys.path); refuse any other tree."""
    src_path = Path(src).resolve()
    sys.path.insert(0, str(src_path))
    import grnbench
    got = Path(grnbench.__file__).resolve()
    try:
        got.relative_to(src_path)
    except ValueError as exc:
        raise ImportError(f"grnbench imported from {got}, not from the tree {src_path}") from exc
    return grnbench, got


def _import_real_bench():
    sys.path.insert(1, str(HERE))
    import real_bench
    return real_bench


def _code_commit(src: str) -> str | None:
    for base in (Path(src).resolve().parent, Path(src).resolve()):
        path = base / "GIT_COMMIT"
        if path.exists():
            return path.read_text(encoding="utf-8").strip() or None
    try:
        out = subprocess.run(["git", "-C", str(Path(src).resolve().parent), "rev-parse", "HEAD"],
                             capture_output=True, text=True, timeout=30)
        return (out.stdout.strip() or None) if out.returncode == 0 else None
    except (OSError, subprocess.SubprocessError):
        return None


def _error_fields(exc: BaseException) -> dict:
    return {"error_type": type(exc).__name__, "error": scrub(str(exc))[:2000],
            "traceback_tail": tail(traceback.format_exc(), 15)}


def _tf_list(real_bench, refs, organism, var_names):
    pairs = real_bench._reference(Path(refs) if refs else None, organism, var_names)
    tfs = sorted({s for s, _ in pairs}) or None
    return pairs, tfs


def _ref_file(refs, organism) -> dict:
    if not refs or organism not in ("human", "mouse"):
        return {"file": None, "sha256": None}
    path = Path(refs) / f"collectri_{organism}.tsv"
    if not path.exists():
        return {"file": path.name, "sha256": None}
    return {"file": path.name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def plan_dict(plan) -> dict:
    return {"choices": dict(plan.choices),
            "decisions": {k: {"value": d.value, "reason": d.reason, "source": d.source}
                          for k, d in plan.decisions.items()},
            "contexts": list(plan.contexts),
            "warnings": list(plan.warnings),
            "blocked": sorted((plan.option_notes or {}).get("blocked", {}))}


def _safe(fn):
    try:
        return fn()
    except Exception as exc:  # noqa: BLE001 - a fact the tree cannot give is recorded, not fatal
        return f"<unavailable: {type(exc).__name__}: {scrub(str(exc))[:200]}>"


def _facts(diag, plan) -> dict:
    ctx, prof = diag.context, (plan.profile if plan is not None else {})
    obs = diag.adata.obs
    key = prof.get("cell_type_key")

    def evidence(k):
        return [{"value": f.value, "source": f.source, "weight": f.weight} for f in ctx.evidence(k)]

    def type_counts():
        if not key or key not in obs.columns:
            return None
        labels = obs[key]
        named = labels.astype(object).where(labels.notna(), "<NaN>").astype(str)
        counts = named.value_counts()
        out = {str(k): int(v) for k, v in counts.head(500).items()}
        if len(counts) > 500:
            out["<more labels>"] = int(len(counts) - 500)
        return out

    def missing_values():
        try:
            from grnbench.hygiene import missing_label_mask
        except ImportError:
            return None          # the tree has no missing-label tokens (NaN only)
        if not key or key not in obs.columns:
            return {}
        labels = obs[key]
        mask = missing_label_mask(labels) & labels.notna().to_numpy()
        return {str(k): int(v) for k, v in labels[mask].astype(str).value_counts().items()}

    facts = {
        "organism": prof.get("organism"),
        "organism_unverified": prof.get("organism_unverified"),
        "organism_votes": _safe(lambda: ctx.votes("organism")),
        "organism_conflict": _safe(lambda: ctx.conflicts().get("organism")),
        "organism_sources": _safe(lambda: evidence("organism")),
        "tissue": _safe(lambda: ctx.get("tissue")),
        "tissue_sources": _safe(lambda: evidence("tissue")),
        "technology": prof.get("technology"),
        "id_verdict": prof.get("id_verdict"),
        "cell_type_key": key,
        "n_cell_types": prof.get("n_cell_types"),
        "min_cells_per_type": prof.get("min_cells_per_type"),
        "n_cell_types_with_enough_cells": prof.get("n_cell_types_with_enough_cells"),
        "type_counts": _safe(type_counts),
        "missing_label_values": _safe(missing_values),
        "batch_key": prof.get("batch_key"),
        "n_hvg": plan.value("n_hvg") if plan is not None else None,
        "median_pct_mito": _safe(lambda: diag.qc.metrics.get("median_pct_mito")),
        "n_mito_genes": _safe(lambda: diag.qc.metrics.get("n_mito_genes")),
        "qc_gates": _safe(lambda: [{"name": g.name, "status": g.status} for g in diag.qc.gates]),
        "raw_droplets": bool(getattr(diag, "raw_droplets", False)),
    }
    return facts


def _base_row(spec: dict, stage: str) -> dict:
    return {"schema": SCHEMA, "stage": stage, "tag": spec["tag"], "root": spec["root"],
            "dataset": spec["dataset"], "folder": spec["folder"], "dataset_id": spec.get("dataset_id"),
            "path": portable(spec["path"]), "file_bytes": spec["bytes"], "file_mb": spec["mb"],
            "has_readme": spec.get("has_readme"), "src": portable(spec["src"]),
            "code_commit": _code_commit(spec["src"]), "python": platform.python_version(),
            "platform": sys.platform, "status": "running"}


def child_run(spec: dict) -> int:
    t0 = time.time()
    row = _base_row(spec, "run")
    seconds = {}
    try:
        _, gb_file = _import_tree(spec["src"])
        row["grnbench_file"] = portable(gb_file)
        from grnbench.autoprep import diagnose, plan_preprocessing
        real_bench = _import_real_bench()
        truth = json.loads((Path(spec["path"]).parent / "truth.json").read_text(encoding="utf-8"))
        row["truth"] = truth
        t = time.time()
        diag = diagnose(spec["path"])
        seconds["diagnose"] = round(time.time() - t, 2)
        X = diag.adata.X
        row["n_cells"], row["n_genes"] = int(diag.adata.n_obs), int(diag.adata.n_vars)
        row["nnz"] = int(X.nnz) if hasattr(X, "nnz") else int((X != 0).sum())
        row["x_dtype"] = str(X.dtype)
        pairs, tfs = _tf_list(real_bench, spec.get("refs"), truth.get("organism"), diag.adata.var_names)
        row["reference"] = _ref_file(spec.get("refs"), truth.get("organism"))
        row["reference_pairs"], row["n_tfs"] = len(pairs), len(tfs or [])
        row["tfs_sha256"] = hashlib.sha256("\n".join(tfs or []).encode("utf-8")).hexdigest()
        row["plans"], plans, failures = {}, {}, []
        for variant, tf_list in (("tfs", tfs), ("notfs", None)):
            t = time.time()
            try:
                plans[variant] = plan_preprocessing(diag, tf_list=tf_list)
                row["plans"][variant] = plan_dict(plans[variant])
            except Exception as exc:  # noqa: BLE001 - a planner failure is a result
                row["plans"][variant] = _error_fields(exc)
                failures.append(row["plans"][variant])
            seconds[f"plan_{variant}"] = round(time.time() - t, 2)
        row["facts"] = _facts(diag, plans.get("tfs") or plans.get("notfs"))
        if failures:
            row.update(status="error", **{k: failures[0][k] for k in ("error_type", "error", "traceback_tail")})
        else:
            row["status"] = "ok"
    except Exception as exc:  # noqa: BLE001 - an error in one dataset is a row
        row.update(status="error", **_error_fields(exc))
    seconds["total"] = round(time.time() - t0, 2)
    row["seconds"] = seconds
    row["peak_mb"], row["peak_source"] = peak_memory_mb()
    row["finished_at"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    atomic_json(Path(spec["row_path"]), row)
    return 0


def _sha(*parts: bytes) -> str:
    h = hashlib.sha256()
    for p in parts:
        h.update(len(p).to_bytes(8, "little"))
        h.update(p)
    return h.hexdigest()


def matrix_hash(X) -> dict:
    """sha256 of X: CSR with duplicates summed and indices sorted (data, indices, indptr), or dense bytes."""
    import numpy as np
    import scipy.sparse as sp

    if sp.issparse(X):
        m = sp.csr_matrix(X, copy=True)
        m.sum_duplicates()
        m.sort_indices()
        digest = _sha(b"csr", str(m.shape).encode(), str(m.dtype).encode(), np.ascontiguousarray(m.data).tobytes(),
                      np.ascontiguousarray(m.indices, dtype=np.int64).tobytes(),
                      np.ascontiguousarray(m.indptr, dtype=np.int64).tobytes())
        return {"x_format": "csr", "x_dtype": str(m.dtype), "x_nnz": int(m.nnz), "x_sha256": digest}
    a = np.ascontiguousarray(np.asarray(X))
    return {"x_format": "dense", "x_dtype": str(a.dtype), "x_nnz": int(np.count_nonzero(a)),
            "x_sha256": _sha(b"dense", str(a.shape).encode(), str(a.dtype).encode(), a.tobytes())}


def _names_sha(names) -> str:
    return hashlib.sha256("\n".join(map(str, names)).encode("utf-8")).hexdigest()


def executable_view(plan: dict) -> dict:
    """What decides the cleaned matrix: choices, decision values, contexts."""
    return {"choices": plan.get("choices"),
            "values": {k: d.get("value") for k, d in (plan.get("decisions") or {}).items()},
            "contexts": plan.get("contexts")}


def child_execute(spec: dict) -> int:
    t0 = time.time()
    row = _base_row(spec, "execute")
    tmp = Path(spec["tmp"])
    try:
        _, gb_file = _import_tree(spec["src"])
        row["grnbench_file"] = portable(gb_file)
        import anndata as ad
        from grnbench import autoprep
        real_bench = _import_real_bench()
        truth = json.loads((Path(spec["path"]).parent / "truth.json").read_text(encoding="utf-8"))
        diag = autoprep.diagnose(spec["path"])
        _, tfs = _tf_list(real_bench, spec.get("refs"), truth.get("organism"), diag.adata.var_names)
        plan = autoprep.plan_preprocessing(diag, tf_list=tfs)
        del diag
        stored = (read_json(Path(spec["run_row"])) or {}).get("plans", {}).get("tfs", {})
        mine, theirs = jsonable(executable_view(plan_dict(plan))), executable_view(stored)
        row["replan_matches_row"] = mine == theirs
        row["seed"] = getattr(autoprep, "DEFAULT_SEED", None)
        shutil.rmtree(tmp, ignore_errors=True)
        t = time.time()
        records = autoprep.execute_plan(plan, spec["path"], tmp, tf_list=tfs)
        row["seconds_execute"] = round(time.time() - t, 2)
        contexts = []
        for rec in records:
            entry = {"context": rec.get("context"), "status": "error" if rec.get("error") else "ok",
                     "error": scrub(rec.get("error")), "seed": rec.get("seed")}
            if rec.get("processed"):
                a = ad.read_h5ad(rec["processed"])
                entry.update(n_obs=int(a.n_obs), n_vars=int(a.n_vars), **matrix_hash(a.X),
                             var_sha256=_names_sha(a.var_names), obs_sha256=_names_sha(a.obs_names))
                del a
                manifest = read_json(Path(rec["manifest"])) if rec.get("manifest") else None
                if manifest:
                    entry["steps"] = [s.get("step") for s in manifest.get("steps", [])]
                    entry["manifest_warnings"] = list(manifest.get("warnings", []))
            contexts.append(entry)
        row["contexts"] = contexts
        row["status"] = "ok"
    except Exception as exc:  # noqa: BLE001 - an error in one dataset is a row
        row.update(status="error", **_error_fields(exc))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    row["seconds"] = {"total": round(time.time() - t0, 2)}
    row["peak_mb"], row["peak_source"] = peak_memory_mb()
    row["finished_at"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    atomic_json(Path(spec["row_path"]), row)
    return 0


# --------------------------------------------------------------------------- scheduler
class _Job:
    def __init__(self, task: dict):
        self.task, self.proc, self.t0, self.log = task, None, None, None


def _child_env(src: str) -> dict:
    env = dict(os.environ)
    env["PYTHONPATH"] = str(Path(src).resolve())
    env["PYTHONNOUSERSITE"] = "1"
    for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env.setdefault(k, "1")
    return env


def _fail_row(task: dict, error_type: str, message: str, log_path: Path, seconds: float) -> dict:
    spec = task["spec"]
    row = {"schema": SCHEMA, "stage": task["stage"], "tag": spec["tag"], "root": spec["root"],
           "dataset": spec["dataset"], "folder": spec["folder"], "dataset_id": spec.get("dataset_id"),
           "path": portable(spec["path"]), "file_bytes": spec["bytes"], "file_mb": spec["mb"],
           "src": portable(spec["src"]), "status": "error", "error_type": error_type, "error": message,
           "seconds": {"total": round(seconds, 2)}, "peak_mb": None, "peak_source": None,
           "finished_at": time.strftime("%Y-%m-%dT%H:%M:%S")}
    try:
        row["traceback_tail"] = tail(log_path.read_text(encoding="utf-8", errors="replace"), 20)
    except OSError:
        row["traceback_tail"] = []
    return row


def schedule(tasks: list[dict], workers: int, timeout: float, big_mb: float, out: Path,
             max_running_mb: float = 0.0) -> dict:
    """Run every task in its own child process, ``workers`` at a time, at most one task on a file above
    ``big_mb`` at once and, when ``max_running_mb`` > 0, files totalling at most that many MB at once (a
    task alone always runs). A child that crashes or overruns ``timeout`` gets an error row."""
    pending, running, done = [ _Job(t) for t in tasks ], [], collections.Counter()
    n = len(pending)
    finished = 0

    def launch(job: _Job):
        spec = job.task["spec"]
        log = out / "logs" / job.task["stage"] / spec["tag"] / f"{spec['root']}__{spec['dataset']}.log"
        log.parent.mkdir(parents=True, exist_ok=True)
        job.log = log
        Path(spec["row_path"]).unlink(missing_ok=True)
        argv = [sys.executable, "-u", str(Path(__file__).resolve()), f"_child-{job.task['stage']}",
                "--spec", json.dumps(spec)]
        with open(log, "w", encoding="utf-8") as fh:
            job.proc = subprocess.Popen(argv, stdout=fh, stderr=subprocess.STDOUT, env=_child_env(spec["src"]),
                                        cwd=str(out))
        job.t0 = time.time()

    while pending or running:
        for job in list(running):
            rc = job.proc.poll()
            elapsed = time.time() - job.t0
            timed_out = rc is None and timeout and elapsed > timeout
            if timed_out:
                job.proc.kill()
                job.proc.wait()
            if rc is None and not timed_out:
                continue
            running.remove(job)
            finished += 1
            spec = job.task["spec"]
            row_path = Path(spec["row_path"])
            if timed_out:
                atomic_json(row_path, _fail_row(job.task, "Timeout", f"child killed after {timeout:g} s",
                                                job.log, elapsed))
            elif read_json(row_path) is None:
                atomic_json(row_path, _fail_row(job.task, "ChildCrashed",
                                                f"child exited with code {rc} without writing its row",
                                                job.log, elapsed))
            row = read_json(row_path) or {}
            done[row.get("status", "?")] += 1
            print(f"[{finished}/{n}] {job.task['stage']} {spec['tag']} {spec['root']}/{spec['dataset']} "
                  f"{row.get('status')} {elapsed:.1f}s peak {row.get('peak_mb')} MB"
                  + (f" {row.get('error_type')}: {str(row.get('error'))[:160]}" if row.get("status") == "error" else ""),
                  flush=True)
        big_running = any(j.task["spec"]["mb"] > big_mb for j in running)
        running_mb = sum(j.task["spec"]["mb"] for j in running)

        def fits(j: _Job) -> bool:
            mb = j.task["spec"]["mb"]
            if big_running and mb > big_mb:
                return False
            return not (max_running_mb and running and running_mb + mb > max_running_mb)

        while len(running) < max(1, workers):
            idx = next((i for i, j in enumerate(pending) if fits(j)), None)
            if idx is None:
                break
            job = pending.pop(idx)
            launch(job)
            running.append(job)
            big_running = big_running or job.task["spec"]["mb"] > big_mb
            running_mb += job.task["spec"]["mb"]
        if pending or running:
            time.sleep(0.2)
    return dict(done)


# --------------------------------------------------------------------------- commands
def _row_name(d: dict) -> str:
    return f"{d['key']}.json"


def _needs_run(path: Path, retry_errors: bool) -> bool:
    row = read_json(path)
    if row is None or row.get("status") not in ("ok", "error"):
        return True
    return retry_errors and row["status"] == "error"


def _spec(d: dict, tag: str, src: Path, row_path: Path) -> dict:
    return {k: d[k] for k in ("root", "dataset", "folder", "dataset_id", "path", "refs", "bytes", "mb",
                              "has_readme")} | {"tag": tag, "src": str(src), "row_path": str(row_path)}


def cmd_list(a) -> int:
    datasets, skipped = discover(a.root)
    by_root = collections.defaultdict(list)
    for d in datasets:
        by_root[d["root"]].append(d)
    for name, _, refs in a.root:
        ds = by_root.get(name, [])
        total = sum(d["bytes"] for d in ds) / 1e9
        print(f"{name}: {len(ds)} datasets, {total:.2f} GB, refs {portable(refs) if refs else 'none'}")
        for d in ds[:a.show]:
            print(f"    {d['mb']:9.1f} MB  {d['dataset']}")
    for s in skipped:
        print(f"skipped {s['root']} {s['path']}: {s['reason']}")
    print(f"total {len(datasets)} datasets, {sum(d['bytes'] for d in datasets) / 1e9:.2f} GB, "
          f"{sum(d['mb'] > a.big_mb for d in datasets)} above {a.big_mb:g} MB, skipped {len(skipped)}")
    return 0


def write_listing(path: Path, datasets: list[dict], skipped: list[dict]) -> None:
    """``datasets.json``: what this call found, merged with earlier listings by key. A dataset an earlier
    call listed but this one cannot see (a root not readable now) is kept, marked ``missing_now``, and said."""
    now = {d["key"]: {k: v for k, v in d.items() if k != "refs"} | {"path": portable(d["path"]),
                                                                    "refs": portable(d["refs"])} for d in datasets}
    old = {d["key"]: d for d in (read_json(path) or {}).get("datasets", []) if "key" in d}
    gone = sorted(set(old) - set(now))
    if gone:
        print(f"warning: {len(gone)} datasets of the earlier listing are not found now (kept, marked "
              f"missing_now): {', '.join(gone[:10])}{' ...' if len(gone) > 10 else ''}", flush=True)
    merged = [now.get(k) or (old[k] | {"missing_now": True}) for k in sorted(set(old) | set(now))]
    atomic_json(path, {"datasets": merged, "skipped": skipped})


def cmd_run(a) -> int:
    if len(a.src) != len(a.tag) or not a.src:
        raise SystemExit("give one --tag per --src")
    out = Path(a.out).expanduser().resolve()
    datasets, skipped = discover(a.root)
    write_listing(out / "datasets.json", datasets, skipped)
    trees = [(tag, Path(src).expanduser().resolve()) for src, tag in zip(a.src, a.tag)]
    tasks, n_skip = [], 0
    for d in datasets:                       # largest first; the trees of one dataset next to each other
        for tag, src in trees:
            path = out / "rows" / tag / _row_name(d)
            if not _needs_run(path, a.retry_errors):
                n_skip += 1
                continue
            tasks.append({"stage": "run", "spec": _spec(d, tag, src, path)})
    print(f"run: {len(datasets)} datasets x {len(trees)} trees, {n_skip} rows already done, {len(tasks)} to run, "
          f"{len(skipped)} skipped data files", flush=True)
    counts = schedule(tasks, a.workers, a.timeout, a.big_mb, out, a.max_running_mb)
    print(f"run done: {counts}", flush=True)
    return 0


def _plans_differ(main: dict | None, new: dict | None) -> bool:
    try:
        pm, pn = main["plans"]["tfs"], new["plans"]["tfs"]
    except (KeyError, TypeError):
        return False
    if "error" in pm or "error" in pn:
        return False
    return executable_view(pm) != executable_view(pn)


def cmd_execute(a) -> int:
    out = Path(a.out).expanduser().resolve()
    datasets, _ = discover(a.root)
    trees = [(a.tag_main, Path(a.src_main).expanduser().resolve()), (a.tag_new, Path(a.src_new).expanduser().resolve())]
    chosen = []
    for d in datasets:
        rows = {tag: read_json(out / "rows" / tag / _row_name(d)) for tag, _ in trees}
        if _plans_differ(rows[a.tag_main], rows[a.tag_new]):
            chosen.append(d)
    if a.max:
        chosen = chosen[:a.max]
    tasks, n_skip = [], 0
    for d in chosen:
        for tag, src in trees:
            path = out / "exec" / tag / _row_name(d)
            if not _needs_run(path, a.retry_errors):
                n_skip += 1
                continue
            spec = _spec(d, tag, src, path)
            spec["tmp"] = str(out / "tmp" / tag / d["key"])
            spec["run_row"] = str(out / "rows" / tag / _row_name(d))
            tasks.append({"stage": "execute", "spec": spec})
    print(f"execute: {len(chosen)} datasets with different with-TF plans, {n_skip} rows already done, "
          f"{len(tasks)} to run", flush=True)
    counts = schedule(tasks, a.workers, a.timeout, a.big_mb, out, a.max_running_mb)
    shutil.rmtree(out / "tmp", ignore_errors=True)
    print(f"execute done: {counts}", flush=True)
    return 0


# --------------------------------------------------------------------------- compare
def classify_text(text) -> str | None:
    for cls, pat in TEXT_PATTERNS:
        if pat.search(str(text or "")):
            return cls
    return None


def _note(main: str, new: str) -> str:
    """What a reason gained or lost: the appended part when one text extends the other, else both."""
    main, new = str(main or ""), str(new or "")
    if new.startswith(main):
        return new[len(main):]
    if main.startswith(new):
        return main[len(new):]
    return f"{main} || {new}"


def _organism_warnings(plan: dict) -> collections.Counter:
    return collections.Counter(w for w in plan.get("warnings") or [] if classify_text(w) == "D-036")


def triggers(main: dict, new: dict, variant: str) -> dict:
    """Per dataset and variant: which change under test is at work, read from the two rows. D-036 fires
    when the organism (or its unverified flag), the regulators choice, the ``tf_source`` value or the
    organism warnings differ; organism votes and sources alone differ on every dataset (every tree
    records them) and do not fire it."""
    pm = (main.get("plans") or {}).get(variant) or {}
    pn = (new.get("plans") or {}).get(variant) or {}
    dm, dn = pm.get("decisions") or {}, pn.get("decisions") or {}
    mito = {k for k in ("mito_warn", "mito_fail") if k in dm} != {k for k in ("mito_warn", "mito_fail") if k in dn}
    fm, fn = main.get("facts") or {}, new.get("facts") or {}
    organism = (any(fm.get(k) != fn.get(k) for k in ("organism", "organism_unverified"))
                or (pm.get("choices") or {}).get("regulators") != (pn.get("choices") or {}).get("regulators")
                or (dm.get("tf_source") or {}).get("value") != (dn.get("tf_source") or {}).get("value")
                or _organism_warnings(pm) != _organism_warnings(pn))
    missing = fn.get("missing_label_values")
    return {"#161": bool(mito or (dm.get("mito_warn") or {}).get("reason") != (dn.get("mito_warn") or {}).get("reason")),
            "D-036": bool(organism), "D-034": bool(isinstance(missing, dict) and missing)}


def _int(text) -> int:
    return int(str(text).replace(",", ""))


def knock_on(diff: dict, main: dict, new: dict, variant: str, trig: dict) -> bool:
    """A warning D-034 changes only through a number it changes, checked on the two rows (D-034 at work):

    - ``N cell types have >= T cells; the 4 largest ...``: N is that tree's ``n_cell_types_with_enough_cells``
      and the main count exceeds the new one by exactly the missing-label groups with >= T cells;
    - ``metacells: the smallest context has N cells``: the trees' contexts differ by removed missing-label
      contexts only, and N is the smallest label count among that tree's contexts.
    """
    field = diff["field"]
    if not trig.get("D-034") or field not in ("warnings.removed", "warnings.added"):
        return False
    tree, text = (main, diff["main"]) if field == "warnings.removed" else (new, diff["new"])
    fm, fn, ft = main.get("facts") or {}, new.get("facts") or {}, tree.get("facts") or {}
    missing = fn.get("missing_label_values") if isinstance(fn.get("missing_label_values"), dict) else {}
    m = TYPE_COUNT_WARNING.match(str(text or ""))
    if m:
        n, threshold = _int(m.group(1)), _int(m.group(2))
        km, kn = fm.get("n_cell_types_with_enough_cells"), fn.get("n_cell_types_with_enough_cells")
        if not (isinstance(km, int) and isinstance(kn, int)):
            return False
        dropped = sum(isinstance(c, int) and c >= threshold for c in missing.values())
        return dropped > 0 and km - kn == dropped and n == ft.get("n_cell_types_with_enough_cells")
    m = METACELL_WARNING.match(str(text or ""))
    if m:
        cm = ((main.get("plans") or {}).get(variant) or {}).get("contexts") or []
        cn = ((new.get("plans") or {}).get(variant) or {}).get("contexts") or []
        removed = [c for c in cm if c not in cn]
        if not removed or any(c.get("subset_key") != fn.get("cell_type_key")
                              or str(c.get("subset_value")) not in missing for c in removed):
            return False
        counts = ft.get("type_counts") if isinstance(ft.get("type_counts"), dict) else {}
        sizes = [counts.get(str(c.get("subset_value"))) for c in (cm if tree is main else cn)]
        return bool(sizes) and all(isinstance(s, int) for s in sizes) and _int(m.group(1)) == min(sizes)
    return False


def classify(field: str, main, new, trig: dict) -> str:
    parts = field.split(".")
    kind = parts[0]
    if kind == "decisions":
        key, attr = parts[1], parts[2]
        if key in ("mito_warn", "mito_fail"):
            return "#161"
        if key == "force":
            return "#161" if trig["#161"] or classify_text(_note(main, new)) == "#161" else (
                classify_text(_note(main, new)) or UNEXPLAINED)
        if key == "tf_source":
            return "D-036" if trig["D-036"] or classify_text(_note(main, new)) == "D-036" else UNEXPLAINED
        if key == "context_scope":
            return "D-034" if trig["D-034"] or classify_text(_note(main, new)) == "D-034" else UNEXPLAINED
        if attr == "reason":
            return classify_text(_note(main, new)) or UNEXPLAINED
        return UNEXPLAINED
    if kind == "choices":
        if parts[1] == "regulators":
            return "D-036" if trig["D-036"] else UNEXPLAINED
        if parts[1] == "context_scope":
            return "D-034" if trig["D-034"] else UNEXPLAINED
        return UNEXPLAINED
    if kind == "contexts":
        return "D-034" if trig["D-034"] else UNEXPLAINED
    if kind == "warnings":
        return classify_text(new if new is not None else main) or UNEXPLAINED
    if kind == "facts":
        if parts[1] in VOTE_FACTS:
            return "D-036" if trig["D-036"] else VOTE_TEXT
        if parts[1] in ORGANISM_FACTS:
            return "D-036" if trig["D-036"] else UNEXPLAINED
        if parts[1] in TYPE_FACTS:
            return "D-034" if trig["D-034"] else UNEXPLAINED
        return UNEXPLAINED
    return UNEXPLAINED


def plan_diffs(pm: dict, pn: dict) -> list[dict]:
    """Field-level differences between two plans of one variant: ``{field, main, new}``."""
    out = []
    cm, cn = pm.get("choices") or {}, pn.get("choices") or {}
    for k in sorted(set(cm) | set(cn)):
        if cm.get(k) != cn.get(k):
            out.append({"field": f"choices.{k}", "main": cm.get(k), "new": cn.get(k)})
    dm, dn = pm.get("decisions") or {}, pn.get("decisions") or {}
    for k in sorted(set(dm) | set(dn)):
        a, b = dm.get(k), dn.get(k)
        if a is None or b is None:
            out.append({"field": f"decisions.{k}.presence", "main": a, "new": b})
            continue
        for attr in ("value", "reason", "source"):
            if a.get(attr) != b.get(attr):
                out.append({"field": f"decisions.{k}.{attr}", "main": a.get(attr), "new": b.get(attr)})
    if pm.get("contexts") != pn.get("contexts"):
        out.append({"field": "contexts", "main": pm.get("contexts"), "new": pn.get("contexts")})
    wm, wn = collections.Counter(pm.get("warnings") or []), collections.Counter(pn.get("warnings") or [])
    for w in sorted((wm - wn).elements()):
        out.append({"field": "warnings.removed", "main": w, "new": None})
    for w in sorted((wn - wm).elements()):
        out.append({"field": "warnings.added", "main": None, "new": w})
    return out


def fact_diffs(main: dict, new: dict) -> list[dict]:
    out = []
    fm, fn = main.get("facts") or {}, new.get("facts") or {}
    for k in sorted(set(fm) | set(fn)):
        if k in TREE_ONLY_FACTS:
            continue
        if fm.get(k) != fn.get(k):
            out.append({"field": f"facts.{k}", "main": fm.get(k), "new": fn.get(k)})
    for k in ("n_cells", "n_genes", "nnz", "x_dtype", "tfs_sha256", "reference_pairs"):
        if main.get(k) != new.get(k):
            out.append({"field": f"data.{k}", "main": main.get(k), "new": new.get(k)})
    return out


def _is_executable(diff: dict) -> bool:
    """A difference that can change what run_prep does (a matrix change must follow from one of these)."""
    f = diff["field"]
    if f == "contexts":
        return True
    parts = f.split(".")
    return parts[0] == "decisions" and parts[1] in EXECUTABLE_KEYS and parts[2] in ("value", "presence")


def _is_plan_value(diff: dict) -> bool:
    """A difference ``execute`` selects on (``executable_view``): a choice, a decision value, the contexts."""
    f = diff["field"]
    return (f == "contexts" or f.startswith("choices.")
            or (f.startswith("decisions.") and f.split(".")[2] in ("value", "presence")))


# What decides that a context's cleaned matrix is the same on both trees (``exec_diffs``, ``shared_contexts``);
# a context that fails on both trees is the same only with the same error.
CONTEXT_FIELDS = ("status", "error", "seed", "n_obs", "n_vars", "x_dtype", "x_nnz", "x_sha256", "var_sha256",
                  "obs_sha256")


def shared_contexts(em: dict, en: dict) -> dict:
    """The evidence for the contexts both trees ran: per context, both trees' status, error, seed, shape and
    sha256 of X, ``var_names`` and ``obs_names`` as their execute rows record them; ``identical`` when all are
    equal and a matrix exists, ``failed_both`` when all are equal and the context failed on both trees (the same
    error, no matrix to compare). Kept in ``compare.json``, so the counts can be checked without the rows."""
    cm = {c["context"]: c for c in em.get("contexts") or []}
    cn = {c["context"]: c for c in en.get("contexts") or []}
    rows = []
    for name in sorted(set(cm) & set(cn), key=str):
        a, b = ({k: c.get(k) for k in CONTEXT_FIELDS} for c in (cm[name], cn[name]))
        rows.append({"context": name, "identical": a == b and a["status"] == "ok",
                     "failed_both": a == b and a["status"] != "ok", "main": a, "new": b})
    return {"compared": len(rows), "identical": sum(r["identical"] for r in rows),
            "failed_both": sum(r["failed_both"] for r in rows), "contexts": rows}


def exec_diffs(em: dict, en: dict, plan_classes: set[str], trig: dict) -> list[dict]:
    """Per context: status, shape and hashes of the two trees' cleaned matrices."""
    out = []
    cm = {c["context"]: c for c in em.get("contexts") or []}
    cn = {c["context"]: c for c in en.get("contexts") or []}
    base = sorted(plan_classes) if plan_classes else [UNEXPLAINED]
    for name in sorted(set(cm) | set(cn), key=str):
        a, b = cm.get(name), cn.get(name)
        if a is None or b is None:
            out.append({"context": name, "what": "only in " + ("new" if a is None else "main"),
                        "classes": ["D-034"] if trig["D-034"] else base})
            continue
        changed = [k for k in CONTEXT_FIELDS if a.get(k) != b.get(k)]
        if not changed:
            continue
        classes = (["#161"] if ("status" in changed and trig["#161"])
                   else [UNEXPLAINED] if "seed" in changed else base)     # the trees ran at different seeds
        out.append({"context": name, "what": ", ".join(changed),
                    "main": {k: a.get(k) for k in changed + ["error"]},
                    "new": {k: b.get(k) for k in changed + ["error"]}, "classes": classes})
    return out


def manifest_warning_diffs(em: dict, en: dict) -> list[dict]:
    """Run-time warnings (each processed context's manifest) that one tree writes and the other does not,
    for the contexts both trees ran; classified by their text like the plan warnings (#162 adds some)."""
    out = []
    cm = {c["context"]: c for c in em.get("contexts") or []}
    cn = {c["context"]: c for c in en.get("contexts") or []}
    for name in sorted(set(cm) & set(cn), key=str):
        wm = collections.Counter(cm[name].get("manifest_warnings") or [])
        wn = collections.Counter(cn[name].get("manifest_warnings") or [])
        for w in sorted((wm - wn).elements()):
            out.append({"context": name, "field": "warnings.removed", "main": w, "new": None,
                        "class": classify_text(w) or UNEXPLAINED})
        for w in sorted((wn - wm).elements()):
            out.append({"context": name, "field": "warnings.added", "main": None, "new": w,
                        "class": classify_text(w) or UNEXPLAINED})
    return out


def _exec_error(row: dict) -> dict:
    """The error of an execute row: type, message and the last source line of its traceback."""
    where = next((line.strip() for line in reversed(row.get("traceback_tail") or [])
                  if line.strip().startswith('File "')), None)
    return {"type": row.get("error_type"), "error": str(row.get("error"))[:500], "where": where}


def _decision_value(plan: dict, key: str):
    return ((plan.get("decisions") or {}).get(key) or {}).get("value")


def status_diff(main: dict, new: dict, em: dict | None, en: dict | None, trig: dict, exe_classes: set[str],
                tags: tuple[str, str] = ("main", "new")) -> dict | None:
    """The change that explains an execute row that failed or is missing on one tree, else UNEXPLAINED.

    - a row missing on one tree: UNEXPLAINED (no change under test removes a row);
    - both trees failed: no A/B difference when the error type and its last source line match (``None``:
      nothing is compared, and ``execute_errors`` counts it), else UNEXPLAINED;
    - one tree failed: D-034 only when the rows prove #169's empty stratified pool, every check below true:
      the main tree failed with ``ZeroDivisionError`` in ``_stratified_indices``; the contexts only main runs
      are groups of the cell-type column whose value both trees list as a missing label (main excludes them
      from the stratified pool, new drops them as contexts: D-034 at work); main's with-TF plan subsamples
      ``subsample_cells`` cells stratified by that column, below the cells of at least one such group, so its
      pool is empty; every other context of main is a group of a real label of that column; the plans'
      executable differences are all D-034; both re-plans match their run rows; the new tree ran every
      context of its plan. Only an all-missing-label context can give an empty pool: a context of a real
      label keeps every one of its cells in the pool (and is subsampled only when it has more cells than
      ``subsample_cells``), so the error is in a context D-034 removes."""
    tm, tn = tags
    missing = [t for t, r in ((tm, em), (tn, en)) if r is None]
    if missing:
        return {"class": UNEXPLAINED, "missing": missing, "why": "no execute row on " + ", ".join(missing)}
    failed = [t for t, r in ((tm, em), (tn, en)) if r.get("status") != "ok"]
    if len(failed) == 2:
        if (_exec_error(em)["type"], _exec_error(em)["where"]) == (_exec_error(en)["type"], _exec_error(en)["where"]):
            return None
        return {"class": UNEXPLAINED, "failed": failed, "why": "both trees failed, with different errors"}
    if not failed:
        return None
    pm, pn = ((main.get("plans") or {}).get("tfs") or {}), ((new.get("plans") or {}).get("tfs") or {})
    fm, fn = main.get("facts") or {}, new.get("facts") or {}
    key = fn.get("cell_type_key")
    miss_m = fm.get("missing_label_values") if isinstance(fm.get("missing_label_values"), dict) else {}
    miss_n = fn.get("missing_label_values") if isinstance(fn.get("missing_label_values"), dict) else {}
    counts = fm.get("type_counts") if isinstance(fm.get("type_counts"), dict) else {}
    cn_names = [c.get("name") for c in pn.get("contexts") or []]
    removed = [c for c in pm.get("contexts") or [] if c not in (pn.get("contexts") or [])]
    n_keep = _decision_value(pm, "subsample_cells")
    err = _exec_error(em)
    ran = en.get("contexts") or []
    checks = {
        "d034_trigger": bool(trig.get("D-034")),
        "executable_differences_all_d034": exe_classes == {"D-034"},
        "replans_match_rows": em.get("replan_matches_row") is True and en.get("replan_matches_row") is True,
        "failing_tree_is_main": failed == [tm],
        "other_tree_ran_every_context": (en.get("status") == "ok" and bool(ran)
                                         and all(c.get("status") == "ok" for c in ran)
                                         and [c.get("context") for c in ran] == cn_names),
        "error_is_empty_stratified_pool": (failed == [tm] and err["type"] == "ZeroDivisionError"
                                           and str(err["where"] or "").endswith("in _stratified_indices")),
        "removed_contexts_are_missing_labels": bool(removed) and bool(key) and all(
            c.get("subset_key") == key and str(c.get("subset_value")) in miss_m
            and str(c.get("subset_value")) in miss_n for c in removed),
        "shared_contexts_are_labelled_groups": bool(key) and all(
            c.get("subset_key") == key and str(c.get("subset_value")) not in miss_m
            for c in pm.get("contexts") or [] if c not in removed),
        "stratified_on_the_subset_column": (_decision_value(pm, "subsample_mode") == "stratified"
                                            and bool(key) and _decision_value(pm, "stratify_key") == key),
        "removed_context_above_subsample": isinstance(n_keep, int) and any(
            isinstance(counts.get(str(c.get("subset_value"))), int) and counts[str(c.get("subset_value"))] > n_keep
            for c in removed),
    }
    return {"class": "D-034" if all(checks.values()) else UNEXPLAINED, "failed": failed[0], "checks": checks,
            "removed_contexts": [{"context": c.get("name"), "cells": counts.get(str(c.get("subset_value")))}
                                 for c in removed],
            "subsample_cells": n_keep, "stratify_key": _decision_value(pm, "stratify_key")}


def _exec_classes(ex: dict) -> set[str]:
    return ({c for x in ex.get("contexts") or [] for c in x.get("classes") or []}
            | {w["class"] for w in ex.get("manifest_warnings") or []}
            | ({ex["status_diff"]["class"]} if ex.get("status_diff") else set()))


def _rows(folder: Path) -> dict[str, dict]:
    out = {}
    for p in sorted(folder.glob("*.json")) if folder.is_dir() else []:
        row = read_json(p)
        if row is not None:
            out[p.stem] = row
    return out


class NoComparableRows(RuntimeError):
    """``compare`` has no dataset with a run row for both requested tags; nothing was written."""


def _check_comparable(out: Path, tag_main: str, tag_new: str, rm: dict, rn: dict) -> None:
    """Refuse before any write when the tag pair has nothing to compare. A portable result (``compare.json`` and
    ``COMPARE.md`` without ``rows/`` and ``exec/``) must never be overwritten by an empty 0-dataset one."""
    if set(rm) & set(rn):
        return
    rows = out / "rows"
    found = sorted(p.name for p in rows.iterdir() if p.is_dir() and any(p.glob("*.json"))) if rows.is_dir() else []
    empty = [f"rows/{t}" for t, r in ((tag_main, rm), (tag_new, rn)) if not r]
    what = (f"no run rows in {' and '.join(empty)}" if empty
            else f"rows/{tag_main} and rows/{tag_new} share no dataset")
    raise NoComparableRows(
        f"compare: {what} under {portable(out)} (tags found under rows/: {', '.join(found) or 'none'}); nothing was written, "
        "existing compare.json and COMPARE.md are unchanged. A portable result folder has no rows/ or exec/: they "
        "stay on the HPC, so run compare there (or on a full copy of OUT) with the tag pair that ran.")


def compare(out: Path, tag_main: str = "main", tag_new: str = "new", registered: dict | None = None) -> dict:
    registered = REGISTERED if registered is None else registered
    rm, rn = _rows(out / "rows" / tag_main), _rows(out / "rows" / tag_new)
    _check_comparable(out, tag_main, tag_new, rm, rn)
    xm, xn = _rows(out / "exec" / tag_main), _rows(out / "exec" / tag_new)
    commits = {t: (out / f"CODE_COMMIT_{t}").read_text(encoding="utf-8").strip()
               if (out / f"CODE_COMMIT_{t}").exists() else None for t in (tag_main, tag_new)}
    keys = sorted(set(rm) | set(rn))
    per = []
    for key in keys:
        a, b = rm.get(key), rn.get(key)
        ref = a or b
        entry = {"key": key, "root": ref.get("root"), "dataset": ref.get("dataset"),
                 "dataset_id": ref.get("dataset_id"), "file_mb": ref.get("file_mb"),
                 "in_main": a is not None, "in_new": b is not None,
                 "status_main": (a or {}).get("status"), "status_new": (b or {}).get("status")}
        if a is None or b is None:
            entry["state"] = "missing"
            per.append(entry)
            continue
        if a.get("status") != "ok" or b.get("status") != "ok":
            entry["state"] = "crashed"
            entry["errors"] = {t: {"type": r.get("error_type"), "error": str(r.get("error"))[:500]}
                               for t, r in ((tag_main, a), (tag_new, b)) if r.get("status") != "ok"}
            per.append(entry)
            continue
        variants, classes, values = {}, set(), set()
        for v in VARIANTS:
            trig = triggers(a, b, v)
            diffs = plan_diffs(a["plans"][v], b["plans"][v])
            for d in diffs:
                d["class"] = classify(d["field"], d["main"], d["new"], trig)
                if d["class"] == UNEXPLAINED and knock_on(d, a, b, v, trig):
                    d["class"] = KNOCK_ON
                classes.add(d["class"])
                if _is_plan_value(d):
                    values.add(v)
            variants[v] = {"triggers": trig, "diffs": diffs}
        trig = triggers(a, b, "tfs")
        facts = fact_diffs(a, b)
        for d in facts:
            d["class"] = classify(d["field"], d["main"], d["new"], trig)
        entry.update(variants=variants, facts=facts,
                     plan_classes=sorted(classes), fact_classes=sorted({d["class"] for d in facts}))
        changed = any(variants[v]["diffs"] for v in VARIANTS)
        entry["state"] = ("identical" if not changed else "differ_executable" if "tfs" in values
                          else "differ_notfs_values" if values else "differ_text")
        ea, eb = xm.get(key), xn.get(key)
        if ea is not None or eb is not None:
            ex = {"executed_main": ea is not None, "executed_new": eb is not None,
                  "status_main": (ea or {}).get("status"), "status_new": (eb or {}).get("status"),
                  "replan_matches_row": {tag_main: (ea or {}).get("replan_matches_row"),
                                         tag_new: (eb or {}).get("replan_matches_row")}}
            exe_classes = {d["class"] for d in variants["tfs"]["diffs"] if _is_executable(d)}
            if ea and eb and ea.get("status") == "ok" and eb.get("status") == "ok":
                ex["contexts"] = exec_diffs(ea, eb, exe_classes, trig)
                ex["shared"] = shared_contexts(ea, eb)
                ex["manifest_warnings"] = manifest_warning_diffs(ea, eb)
            else:       # one tree failed or has no row: say what the other one ran; nothing is compared
                pairs = ((tag_main, ea), (tag_new, eb))
                ex["errors"] = {t: _exec_error(r) for t, r in pairs if r and r.get("status") != "ok"}
                ex["missing"] = [t for t, r in pairs if r is None]
                ex["ran"] = {t: {"status": "ok", "contexts": [c.get("context") for c in r.get("contexts") or []],
                                 "contexts_ok": sum(c.get("status") == "ok" for c in r.get("contexts") or [])}
                             for t, r in pairs if r and r.get("status") == "ok"}
                ex["status_diff"] = status_diff(a, b, ea, eb, trig, exe_classes, (tag_main, tag_new))
            entry["execute"] = ex
        per.append(entry)

    def summarise(entries) -> dict:
        s = collections.Counter()
        for e in entries:
            s["datasets"] += 1
            s["in_main"] += e["in_main"]
            s["in_new"] += e["in_new"]
            s["ran_on_both"] += e["in_main"] and e["in_new"]
            s["crashed_main"] += e.get("status_main") == "error"
            s["crashed_new"] += e.get("status_new") == "error"
            s["crashed_either"] += e["state"] == "crashed"
            s["identical"] += e["state"] == "identical"
            s["differ"] += e["state"].startswith("differ")
            s["differ_executable"] += e["state"] == "differ_executable"
            s["differ_notfs_values_only"] += e["state"] == "differ_notfs_values"
            s["differ_text_only"] += e["state"] == "differ_text"
            s["facts_differ"] += bool(e.get("facts"))
            s["unexplained"] += UNEXPLAINED in (set(e.get("plan_classes", [])) | set(e.get("fact_classes", []))
                                                | _exec_classes(e.get("execute") or {}))
            ex = e.get("execute")
            if ex:
                s["executed_both"] += ex["executed_main"] and ex["executed_new"]
                s["execute_errors"] += bool(ex.get("errors"))
                s["matrices_differ"] += bool(ex.get("contexts"))
                s["shared_contexts"] += (ex.get("shared") or {}).get("compared", 0)
                s["shared_identical"] += (ex.get("shared") or {}).get("identical", 0)
                s["shared_failed_both"] += (ex.get("shared") or {}).get("failed_both", 0)
        return dict(s)

    roots = sorted({e["root"] for e in per})
    by_class = collections.defaultdict(lambda: {"datasets": set(), "field_diffs": 0})
    for e in per:
        for v in VARIANTS:
            for d in ((e.get("variants") or {}).get(v) or {}).get("diffs", []):
                by_class[d["class"]]["datasets"].add(e["key"])
                by_class[d["class"]]["field_diffs"] += 1
        for d in e.get("facts") or []:
            by_class[d["class"]]["datasets"].add(e["key"])
            by_class[d["class"]]["field_diffs"] += 1
    result = {
        "schema": SCHEMA, "tags": {"main": tag_main, "new": tag_new}, "code_commits": commits,
        "overall": summarise(per), "per_root": {r: summarise([e for e in per if e["root"] == r]) for r in roots},
        "by_class": {c: {"datasets": sorted(v["datasets"]), "n_datasets": len(v["datasets"]),
                         "field_diffs": v["field_diffs"]} for c, v in sorted(by_class.items())},
        "registered": {r: {"label": lbl, "changed": [e["dataset"] for e in per if e["root"] == r
                                                     and e["state"].startswith("differ")],
                           "states": {e["dataset"]: [e["state"]] + e.get("plan_classes", [])
                                      for e in per if e["root"] == r and e["state"].startswith("differ")},
                           "crashed": [e["dataset"] for e in per if e["root"] == r and e["state"] == "crashed"],
                           "present": r in roots}
                       for r, lbl in registered.items()},
        "timing": _timing(rm, rn, xm, xn, tag_main, tag_new),
        "datasets": per,
    }
    atomic_json(out / "compare.json", result)
    (out / "COMPARE.md").write_text(render_markdown(result), encoding="utf-8", newline="\n")
    return result


def _timing(rm, rn, xm, xn, tag_main, tag_new) -> dict:
    out = {}
    for stage, rows in (("run", (rm, rn)), ("execute", (xm, xn))):
        for tag, rr in zip((tag_main, tag_new), rows):
            secs = [r["seconds"]["total"] for r in rr.values() if (r.get("seconds") or {}).get("total") is not None]
            peaks = [(r["peak_mb"], r.get("file_mb"), r.get("dataset")) for r in rr.values()
                     if isinstance(r.get("peak_mb"), (int, float))]
            top = max(peaks, key=lambda p: p[0]) if peaks else (None, None, None)
            out[f"{stage}_{tag}"] = {
                "rows": len(rr), "seconds_sum": round(sum(secs), 1), "seconds_max": max(secs) if secs else None,
                "peak_mb_max": top[0], "peak_dataset": top[2], "peak_file_mb": top[1]}
    return out


def _short(v, n: int = 220) -> str:
    s = json.dumps(v, ensure_ascii=False, sort_keys=True) if not isinstance(v, str) else v
    s = s.replace("|", "\\|").replace("\n", " ")
    return s if len(s) <= n else s[:n] + " ..."


HASH_LABELS = {"x_sha256": "X", "var_sha256": "var_names", "obs_sha256": "obs_names"}


def _shared_line(c: dict) -> str:
    """One shared context in COMPARE.md: the values when identical, else the fields that differ (hashes cut to
    12 characters; ``compare.json`` keeps them whole)."""
    def show(v: dict, keys) -> str:
        return ", ".join(f"{HASH_LABELS[k]} {str(v.get(k))[:12]}" if k in HASH_LABELS
                         else f"{k} {_short(v.get(k), 120)}" for k in keys)
    a, b = c["main"], c["new"]
    if c["identical"]:
        return f"`{c['context']}`: identical, {a['n_obs']} x {a['n_vars']}, " + show(a, HASH_LABELS)
    if c.get("failed_both"):
        return f"`{c['context']}`: failed on both trees with the same error: {_short(a.get('error'), 200)}"
    changed = [k for k in CONTEXT_FIELDS if a.get(k) != b.get(k)] or ["status"]
    return f"`{c['context']}`: differ in {', '.join(changed)} (main {show(a, changed)}, new {show(b, changed)})"


def _status_why(sd: dict) -> str:
    """One line on why a one-tree execute failure or missing row got its class (``status_diff``)."""
    if "checks" not in sd:
        return f"why {sd['class']}: {sd['why']}"
    other = "new" if sd["failed"] == "main" else "main"
    groups = ", ".join(f"`{c['context']}` ({c['cells']} cells)" for c in sd["removed_contexts"]) or "none"
    if sd["class"] != UNEXPLAINED:
        return (f"why {sd['class']}: the contexts only {sd['failed']} runs, {groups}, are missing-label groups that "
                f"D-034 removes; its plan subsamples {sd['subsample_cells']} cells stratified by "
                f"`{sd['stratify_key']}`, so their stratified pool is empty: the ZeroDivisionError in "
                f"`_stratified_indices`; {other} ran every context of its plan")
    bad = ", ".join(k for k, ok in sd["checks"].items() if not ok)
    return (f"why {UNEXPLAINED}: {sd['failed']} failed and the rows do not prove the D-034 empty stratified pool "
            f"(failed checks: {bad})")


def render_markdown(r: dict) -> str:
    t = r["tags"]
    lines = [f"# Plan A/B: `{t['main']}` vs `{t['new']}`", "",
             "Generated by `benchmarks/plan_ab.py compare` from the rows only; every number below comes from "
             "`compare.json`. No model was run and no score was computed.", "",
             f"- code: {t['main']} = `{r['code_commits'].get(t['main'])}`, {t['new']} = "
             f"`{r['code_commits'].get(t['new'])}`", ""]
    cols = ["datasets", "ran_on_both", "crashed_main", "crashed_new", "identical", "differ", "differ_executable",
            "differ_notfs_values_only", "differ_text_only", "facts_differ", "unexplained", "executed_both",
            "execute_errors", "matrices_differ", "shared_contexts", "shared_identical", "shared_failed_both"]
    lines += ["## Summary", "", "| root | " + " | ".join(cols) + " |", "|---|" + "---|" * len(cols)]
    for name, s in list(r["per_root"].items()) + [("**overall**", r["overall"])]:
        lines.append(f"| {name} | " + " | ".join(str(s.get(c, 0)) for c in cols) + " |")
    lines += ["", "`differ_executable`: the with-TF plans differ in choices, decision values or contexts (these "
              "are executed); `differ_notfs_values_only`: only the without-TF plans do (not executed); "
              "`differ_text_only`: reasons, sources or warnings only. `shared_contexts`: contexts both trees "
              "executed (where both execute rows are ok); `shared_identical`: those whose status, seed, shape and "
              "sha256 of X, var_names and obs_names are equal on the two trees; `shared_failed_both`: those that "
              "failed on both trees with the same error (no matrix to compare). Per context in `compare.json`, "
              "`execute.shared`.", "",
              "## Differences by the change that explains them", "",
              "| class | datasets | field differences |", "|---|---|---|"]
    for c in CLASSES:
        v = r["by_class"].get(c)
        if v:
            lines.append(f"| {c} | {v['n_datasets']} | {v['field_diffs']} |")
    if not r["by_class"]:
        lines.append("| (none) | 0 | 0 |")
    lines += ["", "## Registered roots: datasets whose plan changes", ""]
    for name, reg in r["registered"].items():
        if not reg["present"]:
            lines.append(f"- {reg['label']} (`{name}`): root not in this run")
            continue
        changed = ", ".join(f"`{d}` ({'; '.join(reg['states'][d])})" for d in reg["changed"]) or "none"
        lines.append(f"- {reg['label']} (`{name}`): {len(reg['changed'])} changed: {changed}"
                     + (f"; crashed on either tree: {', '.join(f'`{d}`' for d in reg['crashed'])}" if reg["crashed"] else ""))
    lines += ["", "## Timing and memory", "", "| stage/tree | rows | seconds (sum) | seconds (max) | peak MB (max) | at file MB |",
              "|---|---|---|---|---|---|"]
    for k, v in r["timing"].items():
        lines.append(f"| {k} | {v['rows']} | {v['seconds_sum']} | {v['seconds_max']} | {v['peak_mb_max']} | {v['peak_file_mb']} |")
    crashed = [e for e in r["datasets"] if e["state"] in ("crashed", "missing")]
    if crashed:
        lines += ["", "## Crashed or missing on either tree", ""]
        for e in crashed:
            errs = "; ".join(f"{tag}: {x['type']}: {_short(x['error'], 160)}" for tag, x in (e.get("errors") or {}).items())
            lines.append(f"- `{e['root']}/{e['dataset']}` ({e['state']}) {errs}")
    lines += ["", "## Per differing dataset", ""]
    any_diff = False
    for e in r["datasets"]:
        if not e["state"].startswith("differ") and not e.get("facts"):
            continue
        any_diff = True
        lines += [f"### `{e['root']}/{e['dataset']}` ({e['state']}, {e.get('file_mb')} MB)", ""]
        for v in VARIANTS:
            diffs = e["variants"][v]["diffs"]
            if not diffs:
                continue
            trig = [k for k, on in e["variants"][v]["triggers"].items() if on]
            lines += [f"- plan `{v}` (triggers: {', '.join(trig) or 'none'}):", "",
                      "  | field | main | new | class |", "  |---|---|---|---|"]
            for d in diffs:
                lines.append(f"  | {d['field']} | {_short(d['main'])} | {_short(d['new'])} | {d['class']} |")
            lines.append("")
        if e.get("facts"):
            lines += ["- facts:", "", "  | field | main | new | class |", "  |---|---|---|---|"]
            for d in e["facts"]:
                lines.append(f"  | {d['field']} | {_short(d['main'])} | {_short(d['new'])} | {d['class']} |")
            lines.append("")
        ex = e.get("execute")
        if ex:
            if ex.get("errors") or ex.get("missing"):
                parts = [f"{tag} failed: {x['type']}: {_short(x['error'], 200)}"
                         + (f" ({_short(x['where'], 160)})" if x.get("where") else "")
                         for tag, x in (ex.get("errors") or {}).items()]
                parts += [f"{tag} has no execute row" for tag in ex.get("missing") or []]
                parts += [f"{tag} ran: {x['status']}, contexts {', '.join(f'`{c}`' for c in x['contexts']) or 'none'} "
                          f"({x['contexts_ok']} of {len(x['contexts'])} ok)" for tag, x in (ex.get("ran") or {}).items()]
                sd = ex.get("status_diff")
                lines.append("- execute: " + "; ".join(parts) + "; the cleaned matrices are not compared"
                             + (f" [{sd['class']}]" if sd else " (the same error on both trees: no A/B difference)"))
                if sd:
                    lines.append("  - " + _status_why(sd))
            else:
                sh = ex.get("shared") or {"compared": 0, "identical": 0, "failed_both": 0, "contexts": []}
                lines.append(f"- execute: {sh['compared']} contexts in both trees compared, {sh['identical']} identical"
                             + (f", {sh['failed_both']} failed on both trees with the same error"
                                if sh.get("failed_both") else "")
                             + " (status, seed, shape, sha256 of X, var_names, obs_names; the full hashes of both "
                               "trees are in compare.json):")
                lines += ["  - " + _shared_line(c) for c in sh["contexts"]]
                if ex.get("contexts"):
                    lines.append("- execute: contexts that differ:")
                    for c in ex["contexts"]:
                        vals = (f" (main {_short(c.get('main'), 160)}; new {_short(c.get('new'), 160)})"
                                if "main" in c else "")
                        lines.append(f"  - `{c['context']}`: {c['what']}{vals} [{', '.join(c['classes'])}]")
                elif sh.get("failed_both"):
                    lines.append("- execute: no context differs; the ones that failed did so on both trees with the "
                                 "same error")
                else:
                    lines.append("- execute: every context identical (status, shape, hashes of X, var_names, obs_names)")
            if ex.get("manifest_warnings"):
                lines.append("- execute: run-time warnings that differ in shared contexts:")
                for w in ex["manifest_warnings"]:
                    text = w["new"] if w["new"] is not None else w["main"]
                    lines.append(f"  - `{w['context']}` {w['field']}: {_short(text)} [{w['class']}]")
            rp = ex.get("replan_matches_row") or {}
            if any(v is False for v in rp.values()):
                lines.append(f"- execute: the re-plan did not match the run row: {rp}")
            lines.append("")
    if not any_diff:
        lines.append("None.")
    while lines and not lines[-1]:          # one newline at the end, no blank line (git diff --check)
        lines.pop()
    return "\n".join(lines) + "\n"


def cmd_compare(a) -> int:
    registered = dict(REGISTERED)
    for item in a.registered or []:
        name, _, label = item.partition("=")
        registered[name] = label or name
    try:
        r = compare(Path(a.out).expanduser().resolve(), a.tag_main, a.tag_new, registered)
    except NoComparableRows as e:
        print(e, file=sys.stderr)
        return 2
    o = r["overall"]
    print(f"compare: {o.get('datasets', 0)} datasets, {o.get('identical', 0)} identical, {o.get('differ', 0)} differ "
          f"({o.get('differ_executable', 0)} executable), {o.get('crashed_either', 0)} crashed, "
          f"{o.get('unexplained', 0)} with unexplained changes, {o.get('matrices_differ', 0)} with matrices that differ, "
          f"{o.get('shared_contexts', 0)} shared contexts: {o.get('shared_identical', 0)} identical, "
          f"{o.get('shared_failed_both', 0)} failed on both trees with the same error")
    return 0


# --------------------------------------------------------------------------- main
def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] in ("_child-run", "_child-execute"):
        p = argparse.ArgumentParser()
        p.add_argument("--spec", required=True)
        spec = json.loads(p.parse_args(argv[1:]).spec)
        return child_run(spec) if argv[0] == "_child-run" else child_execute(spec)

    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    def roots(q, required=True):
        q.add_argument("--root", action="append", type=parse_root, required=required, default=None,
                       metavar="NAME=DATA_ROOT:REFS_DIR")

    def pool(q, timeout):
        q.add_argument("--out", required=True)
        q.add_argument("--workers", type=int, default=4)
        q.add_argument("--timeout", type=float, default=timeout, help="seconds per child (0 = none)")
        q.add_argument("--big-mb", type=float, default=DEFAULT_BIG_MB,
                       help="files above this size run one at a time")
        q.add_argument("--max-running-mb", type=float, default=0.0,
                       help="files running at once total at most this many MB (0 = no limit; one always runs)")
        q.add_argument("--retry-errors", action="store_true")

    q = sub.add_parser("list", help="datasets found under each root (no data read)")
    roots(q)
    q.add_argument("--show", type=int, default=5)
    q.add_argument("--big-mb", type=float, default=DEFAULT_BIG_MB)
    q.set_defaults(fn=cmd_list)
    q = sub.add_parser("run", help="diagnose + plan every dataset with each tree")
    q.add_argument("--src", action="append", required=True, help="a tree's src folder (repeat with --tag)")
    q.add_argument("--tag", action="append", required=True)
    roots(q)
    pool(q, 7200)
    q.set_defaults(fn=cmd_run)
    q = sub.add_parser("execute", help="execute_plan with both trees where the with-TF plans differ")
    q.add_argument("--src-main", required=True)
    q.add_argument("--src-new", required=True)
    q.add_argument("--tag-main", default="main")
    q.add_argument("--tag-new", default="new")
    q.add_argument("--max", type=int, default=0, help="at most this many datasets (largest first; 0 = all)")
    roots(q)
    pool(q, 14400)
    q.set_defaults(fn=cmd_execute)
    q = sub.add_parser("compare", help="compare.json + COMPARE.md from the rows")
    q.add_argument("--out", required=True)
    q.add_argument("--tag-main", default="main")
    q.add_argument("--tag-new", default="new")
    q.add_argument("--registered", action="append", metavar="ROOT=LABEL",
                   help="a registered root to list by name (adds to or replaces the defaults)")
    q.set_defaults(fn=cmd_compare)
    a = p.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
