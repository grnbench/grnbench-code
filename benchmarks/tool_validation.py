"""Validate the tool on simulated data with a known network (record EXP-20261120-GB-1).

What it answers: with the preprocessing the source papers use (none: the data are already continuous, so the
tool runs with ``assume_normalized=True``), do the built-in models recover the planted network, do the numbers
sit where the BEELINE and SERGIO papers say they should, and does the tool behave like a tool (same seed, same
edges; gene order does not matter; a null ranking and a label-shuffled truth sit at chance).

It does NOT exercise the cleaning engine (no counts, no dropout, no batch).

    python benchmarks/tool_validation.py plan   --data-root D --out R
    python benchmarks/tool_validation.py run    --tasks R/tasks.json --data-root D --out R --jobs 4 --threads 2
    python benchmarks/tool_validation.py report --out R

Layout expected under D (data stay outside git):

    D/sergio/DSk/gt_GRN.csv                      no header, two integer gene indices per line (source,target)
    D/sergio/DS2/simulated_noNoise_<r>.csv       genes x cells, first column = gene index, header = cell-type ids
    D/sergio/DS4/simulated_noNoise_T_<r>.csv     DS4-DS8: total expression (S and U are the split counts)
    D/beeline/BEELINE-data/inputs/Synthetic/dyn-LI/dyn-LI-500/dyn-LI-500-1/ExpressionData.csv  (genes x cells)
        + GroundTruthNetwork.csv in the same folder (Gene1,Gene2,Type)
    D/beeline/BEELINE-data/inputs/Curated/HSC/HSC-2000-1/ExpressionData.csv
        + one GroundTruthNetwork.csv per network, in D/beeline/BEELINE-data/inputs/Curated/HSC/

The unit of analysis is the NETWORK: replicates of one network are simulations of the same truth, so they are
summarised by their median and never counted as independent datasets. ``report`` writes every number from the
row files; nothing is typed by hand. The criteria V1-V8 mirror the registration in
``experiments/EXP-20261120-GB-1.md``; a new threshold needs a dated deviation line there, not an edit here.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import multiprocessing as mp
import os
import platform
import re
import subprocess
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

# --------------------------------------------------------------------------- #
# registered constants (experiments/EXP-20261120-GB-1.md, section 1)
# --------------------------------------------------------------------------- #
SERGIO_NETWORKS = ("DS2", "DS4", "DS5", "DS6", "DS7", "DS8")
SERGIO_REPLICATES = 5
SERGIO_STABILITY = ("DS1", range(3, 15))                 # seen network, replicates outside the pilot
SERGIO_REPEAT = ("DS4", "DS5", "DS6", "DS7", "DS8")      # replicate 0 gets the determinism/invariance checks
BEELINE_SYNTHETIC = ("dyn-LI", "dyn-LL", "dyn-CY", "dyn-BF", "dyn-BFC", "dyn-TF")
BEELINE_SYNTHETIC_SIZES = (500, 2000, 5000)
BEELINE_CURATED = ("HSC", "mCAD", "VSC")
BEELINE_CURATED_SIZE = 2000
BEELINE_JUDGED_SIZES = (2000, 5000)                      # the sizes the BEELINE summary uses; 500 is descriptive

DETERMINISTIC = ("pearson_signed", "spearman_signed", "mutual_info", "clr", "ppcor")
V3_METHODS = ("genie3", "grnboost2", "pearson_signed", "spearman_signed", "mutual_info", "clr", "random_forest")
V4_METHODS = ("genie3", "grnboost2", "pearson_signed", "spearman_signed", "mutual_info", "clr", "ppcor")

CHANCE_RATIO = (0.7, 1.4)
CHANCE_AUROC = (0.45, 0.55)
V3_MIN_RATIO, V3_MIN_NETWORKS = {"sergio": 2.0, "sergio_tflist": 2.0}, 5      # "clearly above chance"; see the amendment in the record
# the universe each family is scored on (plan_tasks): the candidate set the methods were given, all ordered pairs unless named
ALL_PAIRS = "all ordered gene pairs"
FAMILY_UNIVERSE = {"sergio_tflist": "TF x genes (the true regulators were handed to the methods, so the candidate set is TF x genes)"}
V4_LI_MIN, V4_LI_METHODS = 2.0, 5
V4_LL_MIN, V4_LL_METHODS = 5.0, 2
V4_TF_CEIL, V4_TF_MAX_METHODS = 2.0, 1
V5_VSC_MIN = 2.5
V5_HSC_RANGE = (1.5, 3.0)
V5_MCAD_MAX = 1.5
OBS_THRESHOLD_ORDER = 1e-9                               # V7: AUPRC after a gene-order shuffle
SMALL_DATASET_GENES = 200                                # V8 applies up to this many genes
TIMEOUT_METHOD_S = 2400                                  # no progress for this long: the method running is killed
SEED = 0

METRIC_KEYS = ("auprc", "auprc_ratio", "epr", "auroc", "prevalence", "n_edges", "n_gold_in_universe",
               "missing_predictions")


# --------------------------------------------------------------------------- #
# small helpers
# --------------------------------------------------------------------------- #
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _json_default(o):
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, Path):
        return str(o)
    raise TypeError(f"not JSON serialisable: {type(o).__name__}")


def _clean(o):
    """NaN and inf become None so the files are valid JSON."""
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (float, np.floating)):
        return float(o) if np.isfinite(o) else None
    return o


def write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(_clean(obj), indent=1, default=_json_default), encoding="utf-8")
    os.replace(tmp, path)


def seed_for(task_id: str) -> int:
    return int(hashlib.sha256(task_id.encode()).hexdigest()[:8], 16)


def count_genes(path: Path) -> int:
    with open(path, "rb") as fh:
        return sum(1 for _ in fh) - 1


# --------------------------------------------------------------------------- #
# plan
# --------------------------------------------------------------------------- #
def _task(task_id, family, network, replicate, size, kind, root, expr, gold, tf_mode, repeat):
    expr_p, gold_p = root / expr, root / gold
    return {
        "id": task_id, "family": family, "network": network, "replicate": int(replicate),
        "size": None if size is None else int(size), "kind": kind,
        "expr": expr.as_posix(), "gold": gold.as_posix(), "tf_mode": tf_mode, "repeat": bool(repeat),
        "n_genes": count_genes(expr_p),
        "sha256": {expr.as_posix(): sha256_file(expr_p), gold.as_posix(): sha256_file(gold_p)},
    }


def _sergio_expr(ds: str, r: int) -> Path:
    name = f"simulated_noNoise_T_{r}.csv" if ds in ("DS4", "DS5", "DS6", "DS7", "DS8") else f"simulated_noNoise_{r}.csv"
    return Path("sergio") / ds / name


SERGIO_MODES = {"none": ("sergio", "sergio"),                   # mode -> (family, task id prefix)
                "gold_regulators": ("sergio_tflist", "sergiotf")}


def plan_tasks(root: Path, *, sergio_networks=SERGIO_NETWORKS, sergio_replicates=SERGIO_REPLICATES,
               stability=True, beeline=True, sergio_tf_modes=("none", "gold_regulators")) -> list[dict]:
    """SERGIO runs in two modes, both registered, never mixed in one table:

    * ``none`` (family ``sergio``): every gene may regulate, scored on all ordered gene pairs.
    * ``gold_regulators`` (family ``sergio_tflist``): the TRUE regulators are handed to the methods as ``tf_list``, the
      setting of the SERGIO paper, and the candidate set is TF x genes, so the universe is TF x genes too. Scoring that
      run on all pairs would let any ranker, a random one included, score about n_genes/n_TFs (measured on DS1:
      ratio 10.3, AUROC 0.96 for ``random_baseline``): the candidate set carries the information."""
    bad = [m for m in sergio_tf_modes if m not in SERGIO_MODES]
    if bad:
        raise ValueError(f"unknown tf mode {bad}")
    tasks = []
    for ds in sergio_networks:
        for r in range(sergio_replicates):
            for mode in sergio_tf_modes:
                fam, prefix = SERGIO_MODES[mode]
                tasks.append(_task(f"{prefix}-{ds}-r{r}", fam, ds, r, None, "sergio", root,
                                   _sergio_expr(ds, r), Path("sergio") / ds / "gt_GRN.csv", mode,
                                   mode == "none" and ds in SERGIO_REPEAT and r == 0))
    if stability:
        ds, reps = SERGIO_STABILITY
        for r in reps:
            if (root / _sergio_expr(ds, r)).exists():
                tasks.append(_task(f"sergio-{ds}-r{r}", "sergio_stability", ds, r, None, "sergio", root,
                                   _sergio_expr(ds, r), Path("sergio") / ds / "gt_GRN.csv", "none", False))
    if beeline and (root / "beeline").exists():
        pat = re.compile(r"^(?P<net>[A-Za-z0-9]+(?:-[A-Za-z]+)?)-(?P<size>\d+)-(?P<rep>\d+)$")
        for expr in sorted((root / "beeline").rglob("ExpressionData.csv")):
            d = expr.parent
            m = pat.match(d.name)
            if not m:
                continue
            ancestors = {p.name for p in d.parents}
            net, size, rep = m["net"], int(m["size"]), int(m["rep"])
            gt = d / "GroundTruthNetwork.csv"
            if (not gt.exists()) and (d.parent / "GroundTruthNetwork.csv").exists():
                gt = d.parent / "GroundTruthNetwork.csv"                      # Curated keeps one truth per network
            if not gt.exists():
                continue
            # the folder names are checked, so the dropout variants (HSC-q50, ...) and sizes outside the plan never match
            if ("Synthetic" in ancestors and net in BEELINE_SYNTHETIC and size in BEELINE_SYNTHETIC_SIZES
                    and 1 <= rep <= 10 and d.parent.name == f"{net}-{size}" and d.parent.parent.name == net):
                fam, repeat = "beeline_synthetic", size == 500 and rep == 1
            elif ("Curated" in ancestors and net in BEELINE_CURATED and size == BEELINE_CURATED_SIZE
                  and 1 <= rep <= 10 and d.parent.name == net):
                fam, repeat = "beeline_curated", rep == 1
            else:
                continue
            tasks.append(_task(f"{fam}-{net}-{size}-{rep}", fam, net, rep, size, "beeline", root,
                               d.relative_to(root) / "ExpressionData.csv", gt.relative_to(root), "none", repeat))
    ids = [t["id"] for t in tasks]
    if len(ids) != len(set(ids)):
        raise SystemExit("duplicate task ids in the plan: two BEELINE folders with the same name")
    return tasks


def cmd_plan(args) -> None:
    root, out = Path(args.data_root), Path(args.out)
    nets = tuple(args.sergio_networks.split(",")) if args.sergio_networks else SERGIO_NETWORKS
    tasks = plan_tasks(root, sergio_networks=nets, sergio_replicates=args.sergio_replicates,
                       stability=not args.skip_stability, beeline=not args.skip_beeline,
                       sergio_tf_modes=tuple(args.sergio_tf_modes.split(",")))
    if not tasks:
        raise SystemExit(f"no task found under {root}")
    body = {"record": "EXP-20261120-GB-1", "data_root_name": root.name, "tasks": tasks}
    body["tasks_sha256"] = hashlib.sha256(json.dumps(tasks, sort_keys=True).encode()).hexdigest()
    write_json(out / "tasks.json", body)
    by = pd.DataFrame(tasks).groupby(["family", "network"]).size()
    print(f"planned {len(tasks)} datasets, {by.shape[0]} networks -> {out / 'tasks.json'}")
    print(by.to_string())


# --------------------------------------------------------------------------- #
# loading and scoring one dataset
# --------------------------------------------------------------------------- #
def load_task(task: dict, root: Path):
    """AnnData (cells x genes), gold pairs (list of (source, target)), TF list or None."""
    import anndata as ad
    sim = pd.read_csv(root / task["expr"], index_col=0)                  # genes x cells
    if task["kind"] == "sergio":
        genes = [f"G{int(i)}" for i in sim.index]
        gt = pd.read_csv(root / task["gold"], header=None, names=["source", "target"])
        pairs = [(f"G{int(s)}", f"G{int(t)}") for s, t in zip(gt["source"], gt["target"])]
    else:
        genes = [str(g) for g in sim.index]
        ref = pd.read_csv(root / task["gold"])                           # Gene1, Gene2, Type (+ / -); sign is not scored
        pairs = [(str(a), str(b)) for a, b in zip(ref["Gene1"], ref["Gene2"])]
    if len(set(genes)) != len(genes):
        raise ValueError("duplicate gene names in the expression file")
    X = sim.to_numpy(dtype="float32").T
    adata = ad.AnnData(X=X)
    adata.var_names = genes
    adata.obs_names = [f"c{j}" for j in range(X.shape[0])]               # SERGIO headers repeat the cell-type id
    gene_set = set(genes)
    pairs = list(dict.fromkeys((s, t) for s, t in pairs if s != t and s in gene_set and t in gene_set))
    tfs = sorted({s for s, _ in pairs})              # the regulators of the truth: used to score, not to run, unless tf_mode says so
    return adata, pairs, tfs


def universe_all(genes) -> pd.DataFrame:
    g = list(genes)
    return pd.DataFrame([(a, b) for a in g for b in g if a != b], columns=["source", "target"])


def universe_tf(tfs, genes) -> pd.DataFrame:
    g = list(genes)
    return pd.DataFrame([(a, b) for a in tfs for b in g if a != b], columns=["source", "target"])


def shuffled_gold(pairs, genes, seed: int, sources: str = "tf"):
    """Truth with the TF labels shuffled among TFs and the target labels shuffled among genes.

    ``sources='all'`` shuffles the source labels among ALL genes instead (only valid when the universe is every ordered
    pair): the shuffled positives then keep no trace of which genes are the true regulators."""
    rng = np.random.default_rng(seed)
    srcs = sorted({s for s, _ in pairs}) if sources == "tf" else sorted(genes)
    perm_s = dict(zip(srcs, [str(x) for x in rng.permutation(srcs)]))
    if sources == "all":
        perm_s = {s: perm_s[s] for s in {s for s, _ in pairs}}
    perm_t = dict(zip(genes, [str(x) for x in rng.permutation(list(genes))]))
    out = [(perm_s[s], perm_t[t]) for s, t in pairs]
    return list(dict.fromkeys((s, t) for s, t in out if s != t))


def score(edges: pd.DataFrame, gold_pairs, universe) -> dict:
    from grnbench.eval.metrics import evaluate_ranking
    m = evaluate_ranking(edges, gold_pairs, universe=universe, with_curve=False)
    return {k: m.get(k) for k in METRIC_KEYS}


def same_edges(a: pd.DataFrame, b: pd.DataFrame) -> bool:
    a = a.sort_values(["source", "target"]).reset_index(drop=True)
    b = b.sort_values(["source", "target"]).reset_index(drop=True)
    return (len(a) == len(b) and a["source"].equals(b["source"]) and a["target"].equals(b["target"])
            and bool(np.allclose(a["weight"].to_numpy(float), b["weight"].to_numpy(float), rtol=1e-9, atol=1e-12)))


def process_method(task: dict, adata, pairs, tfs, method: str, seed: int, threads: int, out: Path) -> dict:
    from grnbench.infer.base import MethodError, run_method, save_edges
    genes = list(adata.var_names)
    row = {k: task[k] for k in ("id", "family", "network", "replicate", "size", "n_genes")}
    row.update({"task": task["id"], "method": method, "status": "ok", "seed": seed, "threads": threads, "error": None})
    tf_list = tfs if task["tf_mode"] == "gold_regulators" else None       # the registered runs never hand over the truth
    t0 = time.time()
    try:
        edges, prov = run_method(method, adata, tf_list=tf_list, assume_normalized=True, seed=seed, threads=threads)
    except MethodError as e:
        row.update(status="refused", error=str(e)[:500], seconds=time.time() - t0)
        return row
    except Exception as e:                                                # noqa: BLE001 - recorded, never swallowed
        tail = "".join(traceback.format_exception_only(type(e), e)).strip()
        row.update(status="error", error=tail[-500:], seconds=time.time() - t0)
        return row
    row["seconds"] = time.time() - t0
    row["n_edges"] = int(len(edges))
    row["normalization"] = prov.get("normalization")
    try:
        save_edges(edges, out / "edges" / task["id"], method)
        # the primary universe is the candidate set the method was given: TF x genes when it got the list, else all pairs
        u_all = universe_tf(tfs, genes) if task["tf_mode"] == "gold_regulators" else universe_all(genes)
        row["all"] = score(edges, pairs, u_all)
        # secondary, SERGIO without a list only: the same edges restricted AFTER the run to the sources that are true
        # regulators. An oracle view: the prevalence on this universe is about n_genes/n_TFs times higher, so read the
        # ratio next to random_baseline's on the same universe, never against the all-pairs numbers.
        row["tf"] = (score(edges[edges["source"].isin(tfs)], pairs, universe_tf(tfs, genes))
                     if task["kind"] == "sergio" and task["tf_mode"] == "none" else None)
        row["shuffled"] = score(edges, shuffled_gold(pairs, genes, seed_for(task["id"])), u_all)
        if task["repeat"]:
            rep = {}
            e2, _ = run_method(method, adata, tf_list=tf_list, assume_normalized=True, seed=seed, threads=threads)
            rep["deterministic"] = same_edges(edges, e2)
            e3, _ = run_method(method, adata, tf_list=tf_list, assume_normalized=True, seed=seed + 1, threads=threads)
            rep["seed_differs"] = not same_edges(edges, e3)
            if method in DETERMINISTIC:
                perm = np.random.default_rng(seed_for(task["id"]) + 1).permutation(adata.n_vars)
                e4, _ = run_method(method, adata[:, perm].copy(), tf_list=tf_list, assume_normalized=True, seed=seed,
                                   threads=threads)
                a4 = score(e4, pairs, u_all)["auprc"]
                rep["order_auprc_diff"] = abs(a4 - row["all"]["auprc"])
                rep["order_invariant"] = bool(rep["order_auprc_diff"] <= OBS_THRESHOLD_ORDER)
            row["repeat"] = rep
    except Exception as e:                                                # noqa: BLE001 - an evaluation failure is a finding
        tail = "".join(traceback.format_exception_only(type(e), e)).strip()
        row.update(status="error", error="after the run: " + tail[-480:])
    return row


def _row_path(out: Path, task_id: str, method: str) -> Path:
    return out / "rows" / task_id / f"{method}.json"


def _marker(out: Path, task_id: str) -> Path:
    return out / "rows" / task_id / ".running"          # holds the name of the method being run, and when it started


def _needs_run(path: Path, retry_failed: bool) -> bool:
    """A finished row (ok, a named refusal, a declared skip) is final; any other row is rerun only with --retry-failed."""
    if not path.exists():
        return True
    if not retry_failed:
        return False
    return json.loads(path.read_text(encoding="utf-8")).get("status") not in ("ok", "refused", "skipped")


def _worker_main(task, root, out, methods, threads, seed, retry_failed) -> None:
    root, out = Path(root), Path(out)
    adata, pairs, tfs = load_task(task, root)
    marker = _marker(out, task["id"])
    for method in methods:
        path = _row_path(out, task["id"], method)
        if not _needs_run(path, retry_failed):
            continue
        marker.parent.mkdir(parents=True, exist_ok=True)
        marker.write_text(method, encoding="utf-8")                       # its mtime is the start of this method
        write_json(path, process_method(task, adata, pairs, tfs, method, seed, threads, out))
    marker.unlink(missing_ok=True)


def keep_awake() -> None:
    """Windows: ask the system not to sleep while the run lasts (a no-op elsewhere)."""
    if sys.platform != "win32":
        return
    try:
        import ctypes
        ctypes.windll.kernel32.SetThreadExecutionState(0x80000000 | 0x00000001)   # ES_CONTINUOUS | ES_SYSTEM_REQUIRED
    except Exception:                                                     # noqa: BLE001
        pass


def failure_row(task: dict, method: str, status: str, reason: str, seconds: float) -> dict:
    return {"task": task["id"], "id": task["id"], "family": task["family"], "network": task["network"],
            "replicate": task["replicate"], "size": task["size"], "n_genes": task["n_genes"], "method": method,
            "status": status, "error": reason, "seconds": seconds}


def resolve_failure(out: Path, task: dict, ms: list, status: str, reason: str, attempt: int, seconds: float):
    """A process died or stalled. Blame the method it was running, write its failure row, and return the methods
    still to run (the job is rescheduled for them). With no culprit to name (it died before or between methods),
    retry twice, then every missing method gets the failure row: nothing is dropped and nothing becomes a zero."""
    marker = _marker(out, task["id"])
    culprit = marker.read_text(encoding="utf-8").strip() if marker.exists() else None
    marker.unlink(missing_ok=True)
    todo = [m for m in ms if not _row_path(out, task["id"], m).exists()]
    if culprit in todo:
        write_json(_row_path(out, task["id"], culprit), failure_row(task, culprit, status, reason, seconds))
        return [m for m in todo if m != culprit], 0
    if todo and attempt < 2:
        return todo, attempt + 1
    for m in todo:
        write_json(_row_path(out, task["id"], m), failure_row(task, m, status, reason + " (no method to blame)", seconds))
    return [], 0


# --------------------------------------------------------------------------- #
# run
# --------------------------------------------------------------------------- #
def _git(*a) -> str:
    try:
        return subprocess.run(["git", *a], cwd=Path(__file__).resolve().parent, capture_output=True, text=True,
                              timeout=30).stdout.strip()
    except Exception:                                                     # noqa: BLE001
        return ""


def available_builtin_methods():
    from grnbench.infer.base import list_methods
    ms = [m for m in list_methods() if m["origin"] == "builtin"]
    return [m["name"] for m in ms if m["available"]], {m["name"]: m["unavailable_reason"] for m in ms if not m["available"]}


def cmd_run(args) -> None:
    out, root = Path(args.out), Path(args.data_root)
    body = json.loads(Path(args.tasks).read_text(encoding="utf-8"))
    tasks = body["tasks"]
    if not (root / tasks[0]["expr"]).exists():
        raise SystemExit(f"data not found under {root}")
    avail, unavailable = available_builtin_methods()
    methods = [m.strip() for m in args.methods.split(",")] if args.methods else avail
    missing = [m for m in methods if m not in avail]
    if missing:
        raise SystemExit(f"methods not available here: {missing}")
    dirty = _git("status", "--porcelain")
    if dirty and not args.allow_dirty:
        raise SystemExit("the working tree is not clean: commit first, a registered run cites a clean commit")
    cfg = {"record": "EXP-20261120-GB-1", "code_commit": _git("rev-parse", "HEAD"), "tree_dirty": bool(dirty),
           "python": platform.python_version(), "platform": platform.platform(), "methods_run": methods,
           "methods_unavailable": unavailable, "seed": SEED, "threads": args.threads, "jobs": args.jobs,
           "tasks_sha256": body.get("tasks_sha256"), "n_tasks": len(tasks),
           "method_cap_s": args.method_cap_s, "retry_failed": bool(args.retry_failed),
           "started": time.strftime("%Y-%m-%d %H:%M:%S")}
    try:
        import grnbench
        cfg["grnbench_version"] = getattr(grnbench, "__version__", None)
        cfg["grnbench_from_site_packages"] = "site-packages" in Path(grnbench.__file__).parts   # wheel, not a source tree
        cfg["pythonpath_set"] = bool(os.environ.get("PYTHONPATH"))
    except Exception:                                                     # noqa: BLE001
        pass
    write_json(out / "RUN_CONFIG.json", cfg)
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[var] = str(args.threads)                               # children inherit the BLAS cap

    keep_awake()
    cap = args.method_cap_s
    skip_costly = [m.strip() for m in args.skip_large_none.split(",") if m.strip()]
    pending = []                                                          # (task, methods, attempt)
    for t in tasks:
        _marker(out, t["id"]).unlink(missing_ok=True)
        if t["n_genes"] >= SMALL_DATASET_GENES and t["tf_mode"] == "none":
            for m in skip_costly:                                         # declared before the run, named in the report
                if m in methods and not _row_path(out, t["id"], m).exists():
                    write_json(_row_path(out, t["id"], m), failure_row(
                        t, m, "skipped", f"cost: {t['n_genes']} genes and every gene a candidate regulator; "
                        "measured on 100 genes (GENIE3 701 s, gradient boosting 139 s), about 16x that here: at or past the "
                        "cap of one method", 0.0))
        todo = [m for m in methods if _needs_run(_row_path(out, t["id"], m), args.retry_failed)]
        if not todo:
            continue
        if t["n_genes"] >= SMALL_DATASET_GENES:
            pending += [(t, [m], 0) for m in todo]                        # a big dataset: one process per method
        else:
            pending.append((t, todo, 0))                                  # a small one: one process, methods in order
    total = len(pending)
    print(f"{total} processes to run ({len(tasks)} datasets, {len(methods)} methods), {args.jobs} at a time, "
          f"{cap:g} s without progress = timeout", flush=True)

    ctx = mp.get_context("spawn")
    active, done, t_start = [], 0, time.time()
    while pending or active:
        while pending and len(active) < args.jobs:
            task, ms, attempt = pending.pop(0)
            p = ctx.Process(target=_worker_main, args=(task, str(root), str(out), ms, args.threads, SEED, args.retry_failed))
            p.start()
            active.append((p, task, ms, attempt, time.time()))
        time.sleep(0.5 if cap < 10 else 1.0)
        still = []
        for p, task, ms, attempt, t0 in active:
            if p.exitcode is None:
                try:
                    progress = max(t0, _marker(out, task["id"]).stat().st_mtime)  # start of the method now running
                except FileNotFoundError:
                    progress = t0
                if time.time() - progress <= cap:
                    still.append((p, task, ms, attempt, t0))
                    continue
                p.terminate()
                p.join(10)
                status, reason = "timeout", f"no progress for {cap:g} s, killed"
            elif p.exitcode == 0:
                p.join(0)
                done += 1
                print(f"[{time.time() - t_start:7.0f}s] {done}/{total} {task['id']} "
                      f"{ms[0] if len(ms) == 1 else str(len(ms)) + ' methods'}", flush=True)
                continue
            else:
                status, reason = "crash", f"process exit code {p.exitcode}"
            rest, attempt = resolve_failure(out, task, ms, status, reason, attempt, time.time() - t0)
            print(f"[{time.time() - t_start:7.0f}s] {task['id']}: {status}, {len(rest)} methods rescheduled", flush=True)
            if rest:
                pending.insert(0, (task, rest, attempt))
                total += 1
            else:
                done += 1
        active = still
    cfg["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    write_json(out / "RUN_CONFIG.json", cfg)
    print("run finished", flush=True)


# --------------------------------------------------------------------------- #
# report
# --------------------------------------------------------------------------- #
def load_rows(out: Path) -> pd.DataFrame:
    recs = []
    for p in sorted((out / "rows").glob("*/*.json")):
        r = json.loads(p.read_text(encoding="utf-8"))
        flat = {k: r.get(k) for k in ("task", "family", "network", "replicate", "size", "n_genes", "method", "status",
                                       "error", "seconds", "n_edges")}
        for pref, key in (("all", "all"), ("tf", "tf"), ("shuf", "shuffled")):
            d = r.get(key) or {}
            for k in ("auprc", "auprc_ratio", "epr", "auroc", "prevalence"):
                flat[f"{pref}_{k}"] = d.get(k)
            flat[f"{pref}_n"] = d.get("n_edges")                  # candidate pairs in the universe
            flat[f"{pref}_k"] = d.get("n_gold_in_universe")       # true pairs in the universe
        rep = r.get("repeat") or {}
        for k in ("deterministic", "seed_differs", "order_invariant", "order_auprc_diff"):
            flat[k] = rep.get(k)
        recs.append(flat)
    return pd.DataFrame(recs)


def _crit(cid: str, text: str, passed, detail: str) -> dict:
    return {"id": cid, "text": text, "passed": passed, "detail": detail}


def _fmt(x) -> str:
    return "n/a" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:.3g}"


def network_medians(ok: pd.DataFrame, metric: str, sizes=None) -> pd.DataFrame:
    d = ok if sizes is None else ok[ok["size"].isin(sizes)]
    return d.groupby(["network", "method"])[metric].median().unstack("method")


_AP_CACHE: dict = {}


def expected_random_ap(n: int, k: int) -> float:
    """Mean AP of a uniformly random ranking of n candidates with k true ones: the exact closed form.

    On a tiny network a random ranking scores noticeably above AP = prevalence (finite-sample effect: about 1.3x on 42
    pairs and 8 true edges), so "at chance" has to be read against this value, not against the prevalence.

    The registered run estimated this by Monte Carlo (2,000 draws, 200 above 20,000 pairs), which was off by up to
    +45% with one true pair among 20,000; the closed form of ``grnbench.eval.degree.random_average_precision`` has no
    sampling error (deviation 5 of the record: every verdict is the same)."""
    from grnbench.eval.degree import random_average_precision
    key = (int(n), int(k))
    if key not in _AP_CACHE:
        _AP_CACHE[key] = (float(random_average_precision(*key)) if 0 < key[1] <= key[0] else float("nan"))
    return _AP_CACHE[key]


def with_chance_ratio(df: pd.DataFrame) -> pd.DataFrame:
    """Adds all_chance_ratio and shuf_chance_ratio: AUPRC divided by the expected AUPRC of a random ranking."""
    df = df.copy()
    for pref in ("all", "shuf"):
        exp = [expected_random_ap(n, k) if pd.notna(n) and pd.notna(k) else float("nan")
               for n, k in zip(df[f"{pref}_n"], df[f"{pref}_k"])]
        df[f"{pref}_chance_ratio"] = pd.to_numeric(df[f"{pref}_auprc"], errors="coerce") / np.array(exp, dtype=float)
    return df


def _chance_per_family(d: pd.DataFrame, ratio_col: str, auroc_col: str):
    """(passed, detail) over families: every family's median must sit inside the chance bands."""
    parts, passed = [], True
    for fam, g in d.groupby("family"):
        r, a = g[ratio_col].median(), g[auroc_col].median()
        good = bool(CHANCE_RATIO[0] <= r <= CHANCE_RATIO[1] and CHANCE_AUROC[0] <= a <= CHANCE_AUROC[1])
        passed &= good
        parts.append(f"{fam} (n={len(g)}): ratio {_fmt(r)}, AUROC {_fmt(a)}{'' if good else ' OUT'}")
    return passed, "; ".join(parts)


def criteria(rows: pd.DataFrame, methods_run, tasks=None) -> list[dict]:
    ok = rows[rows["status"] == "ok"]
    out = []
    if not ok.empty:
        ok = with_chance_ratio(ok)
    # V1
    rb = ok[ok["method"] == "random_baseline"] if not ok.empty else ok
    if rb.empty:
        out.append(_crit("V1", "random_baseline at chance", None, "random_baseline did not run"))
    else:
        p, det = _chance_per_family(rb, "all_chance_ratio", "all_auroc")
        out.append(_crit("V1", f"random_baseline, each family: median AUPRC / expected random AUPRC in {CHANCE_RATIO}, "
                         f"median AUROC in {CHANCE_AUROC}", bool(p), det))
    # V2
    if ok.empty:
        out.append(_crit("V2", "label-shuffled truth at chance", None, "no ok rows"))
    else:
        p, det = _chance_per_family(ok, "shuf_chance_ratio", "shuf_auroc")
        out.append(_crit("V2", f"shuffled truth, all models, each family: median AUPRC / expected random AUPRC in "
                         f"{CHANCE_RATIO}, median AUROC in {CHANCE_AUROC}", bool(p), det))
    # V3 (one verdict per SERGIO mode: V3a without a TF list, V3b with the true regulators handed over)
    for cid, fam, floor in (("V3a", "sergio", V3_MIN_RATIO["sergio"]), ("V3b", "sergio_tflist", V3_MIN_RATIO["sergio_tflist"])):
        s = ok[ok["family"] == fam]
        label = "no TF list" if fam == "sergio" else "true regulators as TF list, TF x genes"
        if s.empty:
            out.append(_crit(cid, f"signal on SERGIO ({label})", None, f"no {fam} rows"))
            continue
        med = network_medians(s, "all_chance_ratio")
        n_net = med.shape[0]
        parts, passed = [], True
        for m in V3_METHODS:
            if m not in med.columns:
                parts.append(f"{m}: not run")
                continue
            k = int((med[m] >= floor).sum())
            passed &= k >= V3_MIN_NETWORKS             # the registered floor, never lowered to the networks present
            parts.append(f"{m}: {k}/{n_net}")
        # a verdict needs every registered method and all registered networks; a method that skipped one network (the
        # DS2 skips of GENIE3 and gradient boosting, amendment 2) is still present, and only loses that network from k
        gaps = []
        missing = [m for m in V3_METHODS if m not in med.columns]
        if missing:
            gaps.append("methods missing: " + ", ".join(missing))
        if n_net < len(SERGIO_NETWORKS):
            gaps.append(f"networks missing: {n_net} of the {len(SERGIO_NETWORKS)} registered")
        detail = "; ".join(parts)
        if gaps:
            passed, detail = None, f"NOT EVALUABLE ({'; '.join(gaps)}): {detail}"
        out.append(_crit(cid, f"SERGIO ({label}): network-median AUPRC / expected random AUPRC >= {floor:g} on >= "
                         f"{V3_MIN_NETWORKS} of the networks, each method", None if passed is None else bool(passed), detail))
    # V4
    b = ok[ok["family"] == "beeline_synthetic"]
    if b.empty:
        out.append(_crit("V4", "BEELINE synthetic class level", None, "no BEELINE synthetic rows"))
    else:
        med = network_medians(b, "all_auprc_ratio", BEELINE_JUDGED_SIZES)
        ms = [m for m in V4_METHODS if m in med.columns]
        missing_v4 = [m for m in V4_METHODS if m not in med.columns]
        sub, det = [], []
        # the registered counts (5 of 7, 2 of 7), never lowered to the methods present, as V3 does since its fix
        for tag, net, cond in (("a", "dyn-LI", lambda v: int((v > V4_LI_MIN).sum()) >= V4_LI_METHODS),
                               ("b", "dyn-LL", lambda v: int((v > V4_LL_MIN).sum()) >= V4_LL_METHODS),
                               ("c", "dyn-TF", lambda v: int((v >= V4_TF_CEIL).sum()) <= V4_TF_MAX_METHODS)):
            if net not in med.index:
                sub.append(None)
                det.append(f"({tag}) {net} missing")
                continue
            v = med.loc[net, ms]
            sub.append(bool(cond(v)))
            det.append(f"({tag}) {net}: " + ", ".join(f"{m} {_fmt(x)}" for m, x in v.items()))
        if all(n in med.index for n in ("dyn-LI", "dyn-LL", "dyn-TF")):
            li, ll, tf = (float(med.loc[n, ms].median()) for n in ("dyn-LI", "dyn-LL", "dyn-TF"))
            sub.append(bool(li > tf and ll > tf))
            det.append(f"(d) median over methods LI {_fmt(li)}, LL {_fmt(ll)}, TF {_fmt(tf)}")
        else:
            sub.append(None)
        passed = None if any(x is None for x in sub) else bool(all(sub))
        detail = " | ".join(det)
        if missing_v4:                                     # a verdict needs every registered method
            passed, detail = None, f"NOT EVALUABLE (methods missing: {', '.join(missing_v4)}): {detail}"
        out.append(_crit("V4", "BEELINE synthetic (2000 and 5000 cells): (a) LI >2 for >=5 methods, (b) LL >5 for >=2, "
                         "(c) TF >=2 for <=1, (d) LI and LL above TF", passed, detail))
    # V5
    c = ok[ok["family"] == "beeline_curated"]
    if c.empty:
        out.append(_crit("V5", "BEELINE curated", None, "no curated rows"))
    else:
        med = network_medians(c, "all_auprc_ratio")
        sub, det = [], []
        for net, test, text in (("VSC", lambda x: x > V5_VSC_MIN, f"> {V5_VSC_MIN}"),
                                ("HSC", lambda x: V5_HSC_RANGE[0] <= x <= V5_HSC_RANGE[1], f"in {V5_HSC_RANGE}"),
                                ("mCAD", lambda x: x <= V5_MCAD_MAX, f"<= {V5_MCAD_MAX}")):
            for m in ("genie3", "grnboost2"):
                if net in med.index and m in med.columns:
                    x = float(med.loc[net, m])
                    sub.append(bool(test(x)))
                    det.append(f"{net} {m} {_fmt(x)} ({text})")
                else:
                    sub.append(None)
                    det.append(f"{net} {m} missing")
        passed = None if any(x is None for x in sub) else bool(all(sub))
        out.append(_crit("V5", "BEELINE curated: VSC >2.5, HSC in [1.5, 3.0], mCAD <=1.5 for genie3 and grnboost2", passed, "; ".join(det)))
    # V6, V7
    rep = ok[ok["deterministic"].notna()]
    if rep.empty:
        out.append(_crit("V6", "same seed, same edges", None, "no repeat datasets"))
        out.append(_crit("V7", "gene-order invariance", None, "no repeat datasets"))
    else:
        bad = rep[rep["deterministic"] == False]                                     # noqa: E712
        detail = f"{len(rep)} method runs; non-deterministic: " + (", ".join(sorted(bad["method"].unique())) or "none")
        passed = bool(bad.empty)
        rb2 = rep[rep["method"] == "random_baseline"]
        if not rb2.empty:
            detail += f"; random_baseline changes with another seed in {int(rb2['seed_differs'].sum())}/{len(rb2)} runs"
            passed = passed and bool(rb2["seed_differs"].all())
        out.append(_crit("V6", "same seed run twice gives identical edges, every method on every repeat dataset", passed, detail))
        inv = rep[rep["order_invariant"].notna()]
        if inv.empty:
            out.append(_crit("V7", "gene-order invariance", None, "no deterministic method on a repeat dataset"))
        else:
            bad = inv[inv["order_invariant"] == False]                               # noqa: E712
            out.append(_crit("V7", f"AUPRC unchanged (within {OBS_THRESHOLD_ORDER:g}) after a gene-column shuffle: " + ", ".join(DETERMINISTIC),
                             bool(bad.empty), f"{len(inv)} runs; changed: " + (", ".join(sorted(bad["method"].unique())) or "none")))
    # V8
    small = rows[rows["n_genes"] <= SMALL_DATASET_GENES]
    n_small = (sum(1 for t in tasks if t["n_genes"] <= SMALL_DATASET_GENES) if tasks is not None
               else small["task"].nunique())
    expected = n_small * len(methods_run)
    got = int(small["status"].isin(["ok", "refused"]).sum())
    bad = small[~small["status"].isin(["ok", "refused"])]
    lines = [f"{r.task}/{r.method}: {r.status}" for r in bad.itertuples()][:15]
    out.append(_crit("V8", f"every (dataset, method) of <= {SMALL_DATASET_GENES} genes has a result or a named refusal",
                     bool(got == expected and bad.empty),
                     f"{got}/{expected} present" + (f"; not ok: {', '.join(lines)}" if lines else "")))
    return out


def _md_table(df: pd.DataFrame, floatfmt="{:.3g}") -> str:
    cols = ["network"] + [str(c) for c in df.columns]
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for idx, r in df.iterrows():
        lines.append("| " + " | ".join([str(idx)] + [("" if pd.isna(v) else floatfmt.format(v)) for v in r.values]) + " |")
    return "\n".join(lines)


def cmd_report(args) -> None:
    out = Path(args.out)
    rows = load_rows(out)
    cfg = json.loads((out / "RUN_CONFIG.json").read_text(encoding="utf-8")) if (out / "RUN_CONFIG.json").exists() else {}
    tasks = json.loads((out / "tasks.json").read_text(encoding="utf-8"))["tasks"] if (out / "tasks.json").exists() else None
    methods_run = cfg.get("methods_run") or sorted(rows["method"].unique())
    crit = criteria(rows, methods_run, tasks)
    ok = rows[rows["status"] == "ok"]
    L = ["# EXP-20261120-GB-1 report (generated by benchmarks/tool_validation.py; every number comes from rows/*.json)", "",
         f"- code commit: {cfg.get('code_commit') or 'unknown'} (tree dirty: {cfg.get('tree_dirty')}); Python {cfg.get('python')}",
         f"- rows: {len(rows)} ({', '.join(f'{k} {v}' for k, v in rows['status'].value_counts().items())}); "
         f"datasets: {rows['task'].nunique()}; networks: {rows[['family', 'network']].drop_duplicates().shape[0]}",
         f"- methods run: {', '.join(methods_run)}",
         f"- methods not run (unavailable here, not failures): {', '.join(sorted((cfg.get('methods_unavailable') or {}).keys())) or 'none'}", ""]
    L += ["## Criteria", "", "| id | verdict | what | measured |", "|---|---|---|---|"]
    for c in crit:
        v = {True: "PASS", False: "FAIL", None: "n/a"}[c["passed"]]
        L.append(f"| {c['id']} | {v} | {c['text']} | {c['detail']} |")
    L += ["", "## Network medians of the AUPRC ratio, one table per family (each table names the universe it is scored on)", ""]
    csvs = {}
    for fam in ("sergio", "sergio_tflist", "beeline_synthetic", "beeline_curated", "sergio_stability"):
        d = ok[ok["family"] == fam]
        if d.empty:
            continue
        sizes = BEELINE_JUDGED_SIZES if fam == "beeline_synthetic" else None
        med = network_medians(d, "all_auprc_ratio", sizes)
        csvs[f"{fam}_auprc_ratio"] = med
        L += [f"### {fam}" + (" (2000 and 5000 cells)" if sizes else ""), "", f"Universe: {FAMILY_UNIVERSE.get(fam, ALL_PAIRS)}.",
              "", _md_table(med), ""]
        auroc = network_medians(d, "all_auroc", sizes)
        csvs[f"{fam}_auroc"] = auroc
        L += ["AUROC, same networks:", "", _md_table(auroc), ""]
        if fam == "sergio":
            tf = network_medians(d, "tf_auprc_ratio")
            csvs["sergio_auprc_ratio_tf_universe"] = tf
            L += ["AUPRC ratio on the secondary universe TF x genes:", "", _md_table(tf), ""]
        csvs[f"{fam}_replicate_range"] = d.groupby(["network", "method"])["all_auprc_ratio"].agg(["min", "median", "max"])
    sm = ok[(ok["family"] == "beeline_synthetic") & (ok["size"] == 500)]
    if not sm.empty:
        med = network_medians(sm, "all_auprc_ratio")
        csvs["beeline_synthetic_500_auprc_ratio"] = med
        L += ["### beeline_synthetic, 500 cells (descriptive, not judged)", "", f"Universe: {ALL_PAIRS}.", "", _md_table(med), ""]
    t = ok.groupby("method")["seconds"].median().sort_values()
    L += ["## Median run time per method (seconds, over all datasets)", "", "| method | seconds |", "|---|---|"]
    L += [f"| {m} | {v:.3g} |" for m, v in t.items()]
    bad = rows[~rows["status"].isin(["ok"])]
    L += ["", "## Not ok (refusals, errors, timeouts), every one named", ""]
    if bad.empty:
        L.append("none")
    else:
        L += ["| dataset | method | status | message |", "|---|---|---|---|"]
        L += [f"| {r.task} | {r.method} | {r.status} | {str(r.error)[:160].replace('|', '/')} |" for r in bad.itertuples()]
    (out / "REPORT.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    for name, df in csvs.items():
        df.to_csv(out / f"{name}.csv")
    rows.to_csv(out / "rows.csv.gz", index=False)                   # every row, flattened: what the tables are made of
    write_json(out / "criteria.json", crit)
    print("\n".join(f"{c['id']}: {({True: 'PASS', False: 'FAIL', None: 'n/a'})[c['passed']]}  {c['detail'][:200]}" for c in crit))
    print(f"report -> {out / 'REPORT.md'}")


# --------------------------------------------------------------------------- #
# post hoc: the null checks again, with independent draws (added after the verdicts of the registered run)
# --------------------------------------------------------------------------- #
def cmd_null_check(args) -> None:
    """V1 and V2 redone with INDEPENDENT randomness, because the registered run used one seed for every replicate:
    ``random_baseline`` then drew the same ranking on every replicate of a network (one AUROC value per network), and
    the shuffled truth of a replicate was scored for 21 correlated methods, so the "n" of those criteria was far smaller
    than it looks. Here ``random_baseline`` gets ``--draws`` seeds per dataset and the truth is shuffled ``--shuffles``
    times per dataset on the saved edges of two methods. The same bands as V1 and V2 are read per family. Post hoc: it
    does not change a registered verdict."""
    from grnbench.infer.base import load_edges, run_method
    out, root = Path(args.out), Path(args.data_root)
    tasks = json.loads((out / "tasks.json").read_text(encoding="utf-8"))["tasks"]
    recs = []
    for t in tasks:
        adata, pairs, tfs = load_task(t, root)
        genes = list(adata.var_names)
        tfmode = t["tf_mode"] == "gold_regulators"
        uni = universe_tf(tfs, genes) if tfmode else universe_all(genes)
        base = seed_for(t["id"]) % (2 ** 31)
        for k in range(args.draws):
            edges, _ = run_method("random_baseline", adata, tf_list=tfs if tfmode else None, assume_normalized=True,
                                  seed=base + k, threads=1)
            m = score(edges, pairs, uni)
            recs.append({"check": "V1", "family": t["family"], "task": t["id"], "auprc": m["auprc"], "auroc": m["auroc"],
                         "n": m["n_edges"], "k": m["n_gold_in_universe"]})
        if t["n_genes"] > SMALL_DATASET_GENES:
            continue
        for method in args.shuffle_methods.split(","):
            f = out / "edges" / t["id"] / f"{method}.edges.tsv.gz"
            if not f.exists():
                continue
            edges = load_edges(f)
            for k in range(args.shuffles):
                m = score(edges, shuffled_gold(pairs, genes, base + 7919 * (k + 1)), uni)
                recs.append({"check": "V2", "family": t["family"], "task": t["id"], "method": method, "auprc": m["auprc"],
                             "auroc": m["auroc"], "n": m["n_edges"], "k": m["n_gold_in_universe"]})
                if not tfmode:                     # V2b: sources shuffled among all genes, valid on the all-pairs universe
                    m = score(edges, shuffled_gold(pairs, genes, base + 7919 * (k + 1), sources="all"), uni)
                    recs.append({"check": "V2b", "family": t["family"], "task": t["id"], "method": method,
                                 "auprc": m["auprc"], "auroc": m["auroc"], "n": m["n_edges"], "k": m["n_gold_in_universe"]})
        print(f"{t['id']} done", flush=True)
    df = with_chance_ratio_generic(pd.DataFrame(recs))
    lines = ["# EXP-20261120-GB-1: V1 and V2 again with independent draws (post hoc; the registered verdicts stand)", "",
             f"`random_baseline`: {args.draws} seeds per dataset. Shuffled truth: {args.shuffles} shuffles per dataset on the "
             f"saved edges of {args.shuffle_methods} (datasets of at most {SMALL_DATASET_GENES} genes). Bands as registered: "
             f"AUPRC / expected random AUPRC in {CHANCE_RATIO}, AUROC in {CHANCE_AUROC}.", "",
             "| check | family | draws | median ratio | 5th-95th ratio | median AUROC | 5th-95th AUROC | in both bands |",
             "|---|---|---|---|---|---|---|---|"]
    summary = []
    for (chk, fam), g in df.groupby(["check", "family"]):
        r, a = g["chance_ratio"], g["auroc"]
        good = bool(CHANCE_RATIO[0] <= r.median() <= CHANCE_RATIO[1] and CHANCE_AUROC[0] <= a.median() <= CHANCE_AUROC[1])
        summary.append({"check": chk, "family": fam, "draws": int(len(g)), "median_ratio": float(r.median()),
                        "median_auroc": float(a.median()), "in_bands": good})
        lines.append(f"| {chk} | {fam} | {len(g)} | {r.median():.3g} | {r.quantile(.05):.3g}-{r.quantile(.95):.3g} | "
                     f"{a.median():.3g} | {a.quantile(.05):.3g}-{a.quantile(.95):.3g} | {'yes' if good else 'NO'} |")
    (out / "NULL_CHECK.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    write_json(out / "null_check.json", summary)
    print("\n".join(lines))


def with_chance_ratio_generic(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    exp = [expected_random_ap(n, k) for n, k in zip(df["n"], df["k"])]
    df["chance_ratio"] = pd.to_numeric(df["auprc"], errors="coerce") / np.array(exp, dtype=float)
    return df


# --------------------------------------------------------------------------- #
def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("plan")
    p.add_argument("--data-root", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--skip-stability", action="store_true")
    p.add_argument("--skip-beeline", action="store_true")
    p.add_argument("--sergio-networks", default=None, help="comma list; default: the registered six (DS2, DS4-DS8)")
    p.add_argument("--sergio-replicates", type=int, default=SERGIO_REPLICATES)
    p.add_argument("--sergio-tf-modes", default="none,gold_regulators",
                   help="comma list of none (all genes may regulate) and gold_regulators (the SERGIO paper's setting)")
    p.set_defaults(func=cmd_plan)
    p = sub.add_parser("run")
    p.add_argument("--tasks", required=True)
    p.add_argument("--data-root", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--methods", default=None, help="comma list; default: every available built-in method")
    p.add_argument("--allow-dirty", action="store_true")
    p.add_argument("--retry-failed", action="store_true", help="rerun rows that are error, timeout or crash")
    p.add_argument("--skip-large-none", default="genie3,gradient_boosting",
                   help="methods not run on datasets of >= 200 genes without a TF list (cost); recorded as 'skipped'")
    p.add_argument("--method-cap-s", type=float, default=TIMEOUT_METHOD_S,
                   help="a method that makes no progress for this long is killed and recorded as a timeout")
    p.set_defaults(func=cmd_run)
    p = sub.add_parser("report")
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_report)
    p = sub.add_parser("null-check", help="post hoc: V1/V2 again with independent draws")
    p.add_argument("--out", required=True)
    p.add_argument("--data-root", required=True)
    p.add_argument("--draws", type=int, default=20)
    p.add_argument("--shuffles", type=int, default=50)
    p.add_argument("--shuffle-methods", default="pearson_signed,genie3")
    p.set_defaults(func=cmd_null_check)
    args = ap.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
