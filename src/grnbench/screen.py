"""Screen candidate preprocessing pipelines on the data itself.

Each candidate plan (the recommended one and one-change alternatives from the
selector) is executed and scored with cheap, comparable measurements:

* **retention** - cells, genes and TFs that survive;
* **depth leakage** - median |Spearman rho| between genes and log library size
  after processing (lower = normalization removed more depth signal);
* **batch leakage** - silhouette of batch labels on the processed PCA
  (lower = batches mixed; only with a batch column);
* **edge stability** - Jaccard overlap of the top-k edges inferred from two
  disjoint halves of the cells (higher = less noise-driven);
* **reference recovery** - AUPRC ratio of a fast proxy method against the
  *selection half* of a reference network.

Anti-circularity: the reference is split in two halves by edges within each
TF (:func:`split_reference`). Screening only ever sees the selection half; the
evaluation half is written next to the results and reserved for benchmarking
the models, so the pipeline is never chosen on the edges it is judged on.
"""
from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

SCREEN_METHOD = "pearson_signed"   # seconds per dataset; a proxy, not a verdict
STABILITY_TOP_K = 500
STABILITY_HALF_CELLS = 150         # equal-size halves: stability must not reward cell count
MAX_SCREEN_CELLS = 3000
# Name of the cell-sampling rule (D-024). Runners pin it in RUN_CONFIG.json; bump it if the rule changes.
CELL_SAMPLING = "blake2b64-seed-barcode-v1"
REGULATOR_UNIVERSE_WARNING = (
    "Screening compares candidate pipelines that request different regulator universes. "
    "Scores across those universes are shown for information only; the automatic winner is "
    "restricted to candidates sharing the recommended plan's standard regulator universe."
)


def _regulator_universe(provenance: dict) -> str:
    """Portable identity of the biological regulator scope used by one candidate."""
    resolved = provenance.get("resolved_list") or {}
    if resolved.get("sha256"):
        return f"list:{resolved['sha256']}"
    return "all_genes"


def split_reference(pairs, seed: int = 0) -> tuple[set, set]:
    """Split reference edges into (selection, evaluation) halves, balanced per TF."""
    rng = np.random.default_rng(seed)
    by_tf: dict[str, list] = {}
    for s, t in sorted(pairs):
        by_tf.setdefault(str(s), []).append((str(s), str(t)))
    select, evaluate = set(), set()
    for edges in by_tf.values():
        order = rng.permutation(len(edges))
        for rank, i in enumerate(order):
            (select if rank % 2 == 0 else evaluate).add(edges[i])
    return select, evaluate


def _dense(X) -> np.ndarray:
    return np.asarray(X.toarray() if hasattr(X, "toarray") else X, dtype=np.float32)


def _library(adata) -> np.ndarray:
    src = adata.layers["counts"] if "counts" in adata.layers else adata.X
    return np.asarray(src.sum(axis=1)).ravel()


def depth_leakage(adata, n_genes: int = 300) -> float:
    """Median |Spearman rho| between the most variable genes and log library size."""
    from scipy.stats import rankdata
    X = _dense(adata.X)
    lib = np.log1p(_library(adata))
    if X.shape[0] < 10 or np.std(lib) == 0:
        return float("nan")
    var = X.var(axis=0)
    cols = np.argsort(-var)[: min(n_genes, X.shape[1])]
    cols = cols[var[cols] > 0]
    r_lib = rankdata(lib)
    r_lib = (r_lib - r_lib.mean()) / r_lib.std()
    rhos = []
    for c in cols:
        r = rankdata(X[:, c])
        sd = r.std()
        if sd > 0:
            rhos.append(abs(float(np.mean((r - r.mean()) / sd * r_lib))))
    return float(np.median(rhos)) if rhos else float("nan")


def batch_leakage(adata, batch_key: str | None, seed: int = 0) -> float | None:
    from sklearn.decomposition import PCA
    from sklearn.metrics import silhouette_score

    if not batch_key or batch_key not in adata.obs.columns:
        return None
    labels = adata.obs[batch_key].astype(str).to_numpy()
    if len(set(labels)) < 2 or adata.n_obs < 20:
        return None
    X = _dense(adata.X)
    n = min(20, X.shape[0] - 1, X.shape[1] - 1)
    pcs = PCA(n_components=n, random_state=seed).fit_transform(X - X.mean(axis=0))
    return float(silhouette_score(pcs, labels, random_state=seed))


def stable_cell_order(obs_names, seed: int = 0) -> np.ndarray:
    """Positions of the cells ordered by a hash of seed and barcode.

    Independent of row order, so a few cells more or fewer upstream change only
    those cells in a sample (positional sampling reshuffles everything).
    Duplicate names are ordered by position. Rule name: `CELL_SAMPLING`. The cap
    (`stable_subsample`) keeps all cells at or below K, but the fixed-size halves of
    `edge_stability` come from this order too, so they differ from the positional
    ones on any matrix large enough to have two halves.
    """
    keys = np.array([int.from_bytes(hashlib.blake2b(f"{seed}|{n}".encode(), digest_size=8).digest(), "big")
                     for n in obs_names], dtype=np.uint64)
    return np.argsort(keys, kind="stable")


def stable_subsample(obs_names, k: int, seed: int = 0) -> np.ndarray:
    """Sorted positions of k cells chosen by `stable_cell_order` (all when n <= k)."""
    return np.sort(stable_cell_order(obs_names, seed=seed)[:k])


def _top_pairs(edges: pd.DataFrame, k: int) -> set:
    top = edges.reindex(edges["weight"].abs().sort_values(ascending=False).index).head(k)
    return set(zip(top["source"].astype(str).str.upper(), top["target"].astype(str).str.upper()))


def edge_stability(adata, tf_list, method: str = SCREEN_METHOD, k: int = STABILITY_TOP_K,
                   seed: int = 0) -> float:
    from grnbench.infer import run_method

    if adata.n_obs < 40:
        return float("nan")
    # Fixed-size halves: with all cells, a pooled pipeline (more cells) always
    # looks more stable than a per-cell-type one, whatever its quality.
    half = min(adata.n_obs // 2, STABILITY_HALF_CELLS)
    order = stable_cell_order(adata.obs_names, seed=seed)
    halves = [adata[np.sort(order[:half])].copy(), adata[np.sort(order[half:2 * half])].copy()]
    tops = []
    for h in halves:
        edges, _ = run_method(method, h, tf_list=tf_list, assume_normalized=True)
        tops.append(_top_pairs(edges, k))
    union = tops[0] | tops[1]
    return float(len(tops[0] & tops[1]) / len(union)) if union else float("nan")


def screen_processed(path, tf_list=None, reference_pairs=None, batch_key: str | None = None,
                     method: str = SCREEN_METHOD, seed: int = 0, proxy_methods=None,
                     reference_groups: dict[str, set] | None = None) -> dict:
    """All screening measurements for one processed.h5ad."""
    import anndata as ad
    from grnbench.eval.metrics import evaluate_ranking
    from grnbench.infer import run_method
    from grnbench.tfs import resolve_tf_names

    t0 = time.time()
    adata = ad.read_h5ad(path)
    X = adata.X.data if hasattr(adata.X, "toarray") else np.asarray(adata.X)
    n_bad = int((~np.isfinite(X)).sum())
    if n_bad:
        raise ValueError(f"processed matrix has {n_bad} non-finite value(s) (NaN/inf); cannot screen")
    if adata.n_obs > MAX_SCREEN_CELLS:
        idx = stable_subsample(adata.obs_names, MAX_SCREEN_CELLS, seed=seed)
        adata = adata[idx].copy()
    tfs = resolve_tf_names(adata.var_names, tf_list) if tf_list else None
    row = {"n_cells": int(adata.n_obs), "n_genes": int(adata.n_vars),
           "n_tfs": len(tfs) if tfs else None,
           "depth_leakage": depth_leakage(adata),
           "batch_leakage": batch_leakage(adata, batch_key, seed),
           "edge_stability": edge_stability(adata, tfs, method, seed=seed)}
    groups = reference_groups or ({"all": set(reference_pairs)} if reference_pairs else {})
    if groups:
        genes = pd.Index(adata.var_names).astype(str)
        sources = tfs if tfs else list(genes)
        universe = pd.DataFrame([(s, g) for s in sources for g in genes if s != g],
                                columns=["source", "target"])
        ratios = []
        proxies = list(proxy_methods or [method])
        proxy_errors: dict[str, str] = {}
        for m_name in proxies:
            try:
                edges, _ = run_method(m_name, adata, tf_list=tfs, assume_normalized=True)
                per_context = []
                reachable = []
                for pairs in groups.values():
                    m = evaluate_ranking(edges, set(pairs), with_curve=False, universe=universe)
                    per_context.append(float(m.get("auprc_ratio", np.nan)))
                    reachable.append(int(m.get("n_gold_in_universe", 0)))
                finite_contexts = [v for v in per_context if np.isfinite(v)]
                value = float(np.mean(finite_contexts)) if finite_contexts else float("nan")
            except Exception as exc:  # noqa: BLE001 - a proxy that cannot run scores NaN, and says why
                reachable, value = [], float("nan")
                proxy_errors[m_name] = f"{type(exc).__name__}: {exc}"
            row[f"reference_auprc_ratio__{m_name}"] = value
            ratios.append(value)
            if reachable:
                # This is a sum over context-specific evaluations: one shared edge can therefore
                # contribute once per context. It is not the size of a deduplicated pooled universe.
                row.setdefault("reference_context_edge_instances_in_universe", int(sum(reachable)))
        finite = [v for v in ratios if np.isfinite(v)]
        row["reference_auprc_ratio"] = float(np.mean(finite)) if finite else float("nan")
        row["reference_contexts"] = int(len(groups))
        # A proxy that failed leaves its reason, not a bare NaN. Not ``row["error"]``: that would make the context
        # (and, with the default single proxy, every candidate) a failed one, so the winner would flip from the
        # fixed baseline to none; the ranking keeps its fallback and says why it fell back (``rank_candidates``).
        for m_name, why in proxy_errors.items():
            row[f"reference_error__{m_name}"] = why
        if proxy_errors:
            row["reference_error"] = "; ".join(f"{m}: {why}" for m, why in proxy_errors.items())
    row["screen_seconds"] = round(time.time() - t0, 2)
    return row


# The fixed pipeline every benchmark compares against; screened as "baseline" (D-021).
BASELINE_CHOICES = {"cell_qc_thresholds": "fixed", "doublets": "none", "context_scope": "pooled",
                    "normalization": "cpm_log1p", "batch": "none", "sparsity": "single_cells",
                    "hvg": "tf_plus_1000", "gene_filter": "min_cells", "subsample": "none",
                    "confounders": "none"}

# (metric, higher_is_better, relative change that counts as a difference)
_COMPARE = [("n_cells", True, 0.05), ("n_tfs", True, 0.05), ("depth_leakage", False, 0.10),
            ("batch_leakage", False, 0.10), ("edge_stability", True, 0.05),
            ("reference_auprc_ratio", True, 0.05)]


def pros_cons(rows: pd.DataFrame, baseline: str = "recommended") -> dict[str, dict]:
    """Per candidate: which measurements are better/worse than the baseline."""
    out = {}
    if baseline not in set(rows["candidate"]):
        return out
    base = rows[rows["candidate"] == baseline].mean(numeric_only=True)
    for name, grp in rows.groupby("candidate", sort=False):
        cur = grp.mean(numeric_only=True)
        pros, cons = [], []
        for metric, higher, tol in _COMPARE:
            b, c = base.get(metric), cur.get(metric)
            if b is None or c is None or pd.isna(b) or pd.isna(c) or name == baseline:
                continue
            rel = (c - b) / abs(b) if b else (c - b)
            if abs(rel) < tol:
                continue
            (pros if (rel > 0) == higher else cons).append(f"{metric}: {b:.3g} -> {c:.3g}")
        out[name] = {"pros": pros, "cons": cons}
    return out


def _reference_unusable(rows: pd.DataFrame, method: str | None) -> str | None:
    """Why a reference that WAS supplied could not rank the candidates, or None when none was supplied.

    A run with a reference records ``reference_contexts``; a candidate whose proxy failed also records the
    exception text in ``reference_error__<proxy>``. Without that trace the ranking used to fall back to the
    no-reference rule and say "no reference", which was untrue.
    """
    if "reference_contexts" not in rows or not rows["reference_contexts"].notna().any():
        return None
    columns = [f"reference_error__{method}"] if method else [c for c in rows if c.startswith("reference_error__")]
    seen = {}
    for column in columns:
        if column in rows:
            for text in rows[column].dropna().astype(str):
                seen.setdefault(column.removeprefix("reference_error__"), text)
    if seen:
        return "a proxy failed: " + "; ".join(f"{proxy}: {text[:200]}" for proxy, text in seen.items())
    return ("no candidate has a finite reference score" if not method
            else f"no candidate has a finite reference score for {method}")


def rank_candidates(rows: pd.DataFrame, method: str | None = None) -> tuple[pd.DataFrame, str]:
    """Order candidates by a stated rule; returns ``(ranking, rule)``.

    With a reference: AUPRC ratio on the selection half - of ``method`` when
    given (the best cleaning depends on the model: per-cell-type contexts help
    correlation methods and starve mutual-information ones), else the mean over
    the proxy methods; edge stability breaks ties. Failed or unrankable (any non-finite score)
    candidates rank last; among the rest, a candidate whose scored contexts are a strict subset of
    another's is ranked after the others and marked ``fewer_contexts`` (D-023).
    Without a reference (D-021):
    the fixed ``"baseline"`` pipeline when it has no failed context, else edge
    stability (on equal-size cell halves) minus depth and batch leakage. Failed
    contexts rank a candidate last - a pipeline that cannot run is not better.
    """
    ok = rows[rows["error"].isna()] if "error" in rows else rows
    failed = set(rows.loc[rows["error"].notna(), "candidate"]) if "error" in rows else set()
    if ok.empty:
        first = next((str(e) for e in rows["error"].dropna()), "") if "error" in rows else ""
        return (pd.DataFrame({"score": -np.inf}, index=pd.Index(sorted(failed), name="candidate")),
                "every candidate pipeline failed on at least one context"
                + (f" (first error: {first[:300]})" if first else ""))
    agg = ok.groupby("candidate", sort=False).mean(numeric_only=True)
    for needed in ("edge_stability", "depth_leakage"):
        if needed not in agg:
            agg[needed] = np.nan
    col = f"reference_auprc_ratio__{method}" if method else "reference_auprc_ratio"
    if col in agg and agg[col].notna().any():
        agg["score"] = agg[col] + 1e-3 * agg["edge_stability"].fillna(0)
        rule = (f"AUPRC ratio of {method or 'the proxy methods (mean)'} on the selection half of "
                "the reference (edge stability breaks ties); failed candidates and candidates with a non-finite "
                "score rank last; among the others a candidate scored on a strict subset of another's "
                "contexts is ranked after it (D-023)")
        failed |= set(ok.loc[~np.isfinite(ok[col].astype(float)), "candidate"]) if col in ok else set()
        sets = ok[~ok["candidate"].isin(failed)].groupby("candidate", sort=False)["context"].agg(frozenset)
        agg["fewer_contexts"] = [i in sets.index and any(sets[i] < o for o in sets) for i in agg.index]
    else:
        agg["score"] = (agg["edge_stability"].fillna(0) - agg["depth_leakage"].fillna(0)
                        - agg.get("batch_leakage", pd.Series(0, index=agg.index)).fillna(0).clip(lower=0))
        unusable = _reference_unusable(rows, method)
        rule = (("no reference" if unusable is None else f"reference unusable ({unusable})")
                + ": the fixed baseline pipeline (D-021); fallback when it fails: "
                "edge stability - depth leakage - batch leakage")
        if "baseline" in agg.index and "baseline" not in failed:
            agg.loc[agg.index.isin(failed), "score"] = -np.inf
            rest = agg.drop(index="baseline").sort_values("score", ascending=False)
            return pd.concat([agg.loc[["baseline"]], rest]), rule
    agg.loc[agg.index.isin(failed), "score"] = -np.inf
    agg = agg.sort_values("score", ascending=False)
    if "fewer_contexts" in agg:  # stable: after the others, before the failed
        agg = agg.iloc[np.argsort(agg.index.isin(failed) * 2 + agg["fewer_contexts"], kind="stable")]
    return agg, rule


def screen_candidates(diag, input_path, out_dir, *, tf_list=None, reference_pairs=None,
                      reference_pairs_by_context: dict[str, set] | None = None,
                      selection=None, max_candidates: int = 4, seed: int = 0,
                      method: str = SCREEN_METHOD, extra: list[dict] | None = None,
                      proxy_methods: list[str] | None = None,
                      gene_mapping_path=None,
                      always_vary: tuple = (), goal: str = "pooled") -> dict:
    """Execute and screen the recommended plan and its one-change alternatives.

    ``extra`` adds user-proposed candidates: ``[{"name": ..., "choices": {decision: option}}]``
    (choices not given keep the recommended option). The fixed ``"baseline"`` pipeline is always
    screened too (D-021) unless the caller passes a candidate of that name.

    Returns ``{"rows": DataFrame, "pros_cons": {...}, "plans": {name: PrepPlan},
    "records": {name: [context records]}, "reference": {...}}`` and writes
    ``screening.csv`` and ``reference_split.json`` into ``out_dir``.
    """
    from grnbench.autoprep import execute_plan, plan_preprocessing
    from grnbench.goals import reference_for_context, validate_truth_for_goal
    from grnbench.profile import build_profile
    from grnbench.selector import select

    goal = validate_truth_for_goal(
        goal, reference_pairs=reference_pairs,
        reference_pairs_by_context=reference_pairs_by_context)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    if selection is None:
        prof = build_profile(diag.adata, diag.qc.metrics, diag.context,
                             id_verdict=diag.id_verdict, tf_list=tf_list,
                             raw_droplets=diag.raw_droplets)
        selection = select(prof)
    nomenclature = None
    if selection.chosen().get("identifier_mapping") == "official_symbols" and (reference_pairs or reference_pairs_by_context):
        # D-030: every candidate gives the data official names (no candidate varies this decision),
        # so the reference takes them from the same snapshot before it is split
        from grnbench import nomenclature as nm
        nom = nm.get(diag.context.get("organism"))
        if nom is not None:
            # names whose rename the matrix will block stay as the data carry them
            keep = nm.blocked_names(nom.harmonize(list(map(str, diag.adata.var_names))).audit)
            if reference_pairs:
                reference_pairs = nm.converge_pairs(reference_pairs, nom, keep=keep)[0]
            if reference_pairs_by_context:
                reference_pairs_by_context = {k: nm.converge_pairs(v, nom, keep=keep)[0]
                                              for k, v in reference_pairs_by_context.items()}
            nomenclature = {"authority": nom.authority,
                            "files": {k: v["sha256"] for k, v in nom.provenance["files"].items()}}
    if reference_pairs_by_context:
        context_union = set().union(*(set(v) for v in reference_pairs_by_context.values()))
        reference_pairs = set(reference_pairs or set()) | context_union
    select_half = eval_half = None
    select_by_context = eval_by_context = None
    if reference_pairs:
        select_half, eval_half = split_reference(reference_pairs, seed)
        if reference_pairs_by_context:
            select_by_context = {str(k): set(v) & select_half
                                 for k, v in reference_pairs_by_context.items()}
            eval_by_context = {str(k): set(v) & eval_half
                               for k, v in reference_pairs_by_context.items()}
        (out / "reference_split.json").write_text(json.dumps(
            {"selection_half": sorted(map(list, select_half)),
             "evaluation_half": sorted(map(list, eval_half)),
             "selection_by_context": ({k: sorted(map(list, v))
                                        for k, v in select_by_context.items()}
                                       if select_by_context else None),
             "evaluation_by_context": ({k: sorted(map(list, v))
                                         for k, v in eval_by_context.items()}
                                        if eval_by_context else None),
             "note": "screening used only the selection half; benchmark models on the evaluation half",
             **({"nomenclature": nomenclature} if nomenclature else {})},
            indent=1), encoding="utf-8")
    rows, plans, records = [], {}, {}
    from grnbench.goals import context_scope_for_goal, validate_goal_context
    goal_scope = context_scope_for_goal(goal)
    candidates = selection.candidates(max_candidates=max_candidates, always=always_vary, goal=goal)
    for e in extra or []:
        validate_goal_context(goal, e["choices"].get("context_scope"))
        choices = {**selection.chosen(), **e["choices"], "context_scope": goal_scope}
        candidates.append({"name": e["name"], "choices": choices})
    # By name even when another candidate has the same choices: the no-reference rule looks it
    # up by name, so a duplicate run is the price of never silently falling back.
    if not any(c["name"] == "baseline" for c in candidates):
        candidates.append({"name": "baseline", "choices": {
            **selection.chosen(), **BASELINE_CHOICES, "context_scope": goal_scope}})
    names = [c["name"] for c in candidates]
    duplicated = sorted({n for n in names if names.count(n) > 1})
    if duplicated:       # a repeated name would overwrite the earlier candidate's plan, records and out folder
        raise ValueError(f"candidate name(s) used twice: {', '.join(map(repr, duplicated))}; "
                         "give each extra candidate a name of its own")
    # Every candidate is planned before any runs: one with an option grnbench cannot run (an
    # ``extra`` included) fails loudly here, and no candidate is ranked under a name that never ran.
    planned = [(c["name"], plan_preprocessing(diag, tf_list=tf_list, selection=selection,
                                              choices=c["choices"], goal=goal)) for c in candidates]
    if len({plan.value("tf_source") for _, plan in planned}) > 1:
        for _, plan in planned:
            if REGULATOR_UNIVERSE_WARNING not in plan.warnings:
                plan.warnings.append(REGULATOR_UNIVERSE_WARNING)
    regulator_universes: dict[str, str] = {}
    # 'my pipe: a' and 'my pipe| a' are two candidates but one safe name; the later gets its own folder
    from grnbench.autoprep import resolved_tf_snapshot, unique_folder_names
    folders = dict(zip((name for name, _ in planned), unique_folder_names([str(name) for name, _ in planned])))
    for name, plan in planned:
        plans[name] = plan
        safe = folders[name]
        mapping_kwargs = ({"gene_mapping_path": gene_mapping_path}
                          if gene_mapping_path is not None else {})
        recs = execute_plan(
            plan, input_path, out / safe, tf_list=tf_list,
            seed=seed, **mapping_kwargs)
        try:
            candidate_tfs, candidate_provenance = resolved_tf_snapshot(recs)
        except ValueError as exc:
            # Test doubles and third-party wrappers around execute_plan may not
            # materialise the new provenance sidecar. Preserve the older
            # screen contract for their failed/stub records; real executions
            # always create regulators.json before returning.
            if "regulator provenance is missing" not in str(exc):
                raise
            from grnbench.report import sequence_identity
            candidate_tfs = None if tf_list is None else [str(v) for v in tf_list]
            candidate_provenance = {
                "source": "user_file" if candidate_tfs is not None else "all_genes",
                "organism": None,
                "resolved_list": (sequence_identity(candidate_tfs) if candidate_tfs is not None else None),
            }
        regulator_universes[name] = _regulator_universe(candidate_provenance)
        records[name] = recs
        for rec, context in zip(recs, plan.contexts):
            rec["subset_key"] = context.get("subset_key")
            rec["subset_value"] = context.get("subset_value")
            row = {"candidate": name, "context": rec["context"], "error": rec["error"],
                   "strategy": plan.value("strategy"),
                   "regulator_universe": regulator_universes[name]}
            if rec["processed"]:
                groups = None
                if select_by_context is not None and goal == "pooled":
                    # D-019: one pooled prediction is judged separately against
                    # every context's held-out truth and the context scores are
                    # macro-averaged. This does not turn it into per-cell-type
                    # output or put the two goal families in one ranking.
                    groups = select_by_context
                elif select_by_context is not None:
                    context_value = context.get("subset_value")
                    context_truth = reference_for_context(
                        select_by_context, rec["context"], context_value)
                    if context_truth is None:
                        available = ", ".join(sorted(map(str, select_by_context))) or "none"
                        row["error"] = rec["error"] = (
                            f"screening failed: no context-specific reference for "
                            f"{rec['context']!r}; available contexts: {available}"
                        )
                        rows.append(row)
                        continue
                    groups = {str(context_value or rec["context"]): context_truth}
                try:
                    row.update(screen_processed(rec["processed"], candidate_tfs, select_half,
                                                plan.value("batch_key"), method, seed,
                                                proxy_methods=proxy_methods,
                                                reference_groups=groups))
                except Exception as exc:  # noqa: BLE001 - one bad context fails its candidate only
                    row["error"] = rec["error"] = f"screening failed: {type(exc).__name__}: {exc}"
            rows.append(row)
    table = pd.DataFrame(rows)
    standard_universe = regulator_universes.get("recommended")
    if len(table):
        table["eligible_for_winner"] = table["regulator_universe"].eq(standard_universe)
    table.to_csv(out / "screening.csv", index=False)
    ranking, rule = rank_candidates(table) if len(table) else (pd.DataFrame(), "")
    eligible = [name for name in ranking.index
                if regulator_universes.get(str(name)) == standard_universe]
    best = next((str(name) for name in eligible
                 if np.isfinite(ranking.loc[name, "score"])), None)
    if len(set(regulator_universes.values())) > 1:
        rule += ("; candidates from a different regulator universe are informational only and "
                 "cannot become the automatic winner (D-033)")
    best_per_method = {}
    if reference_pairs and len(table):
        for m_name in (proxy_methods or [method]):
            r_m, _ = rank_candidates(table, m_name)
            eligible_m = [name for name in r_m.index
                          if regulator_universes.get(str(name)) == standard_universe]
            chosen = next((str(name) for name in eligible_m
                           if np.isfinite(r_m.loc[name, "score"])), None)
            if chosen is not None:
                best_per_method[m_name] = chosen
    (out / "screening_summary.json").write_text(json.dumps(
        {"goal": goal, "goal_schema_version": 1,
         "best": best, "best_per_method": best_per_method, "rule": rule,
         "ranking": ranking.reset_index().to_dict("records"),
         "regulator_universes": regulator_universes,
         "standard_regulator_universe": standard_universe,
         "regulator_universe_warning": (REGULATOR_UNIVERSE_WARNING
                                         if len(set(regulator_universes.values())) > 1 else None),
         "choices": {k: p.choices for k, p in plans.items()}}, indent=1, default=str), encoding="utf-8")
    from grnbench.diagnostics import screen_document, try_write_diagnostics
    try_write_diagnostics(out / "diagnostics.json", screen_document,
                          plans, records, table, selected=best)
    return {"goal": goal, "rows": table,
            "pros_cons": pros_cons(table[table["error"].isna()]) if len(table) else {},
            "ranking": ranking, "rule": rule, "best": best, "best_per_method": best_per_method,
            "regulator_universes": regulator_universes,
            "standard_regulator_universe": standard_universe,
            "plans": plans, "records": records,
            "reference": {"selection": select_half, "evaluation": eval_half,
                          "selection_by_context": select_by_context,
                          "evaluation_by_context": eval_by_context}}
