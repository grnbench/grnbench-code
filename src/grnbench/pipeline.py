"""End-to-end preprocessing pipeline.

    load (counts-verified) -> QC gates -> filters -> strategy -> features -> outputs

Every run emits ``processed.h5ad``, ``qc_metrics.json``, ``manifest.json``
(full provenance: steps, params, environment, input fingerprint) and a
human-readable ``report.md``.
"""
from __future__ import annotations

import dataclasses
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

from grnbench.features import select_features
from grnbench.ingest import IdentifierPolicyError, load_any
from grnbench.qc import QCReport, Thresholds, run_qc, without_stored_zeros
from grnbench.recommend import recommend_strategy
from grnbench.report import (build_manifest, file_fingerprint, render_report, write_json,
                             sequence_identity, require_empty_output)
from grnbench.retention import RetentionLedger
from grnbench.strategies import REGISTRY, apply_strategy, get_strategy
from grnbench.tfs import match_tfs_in_data, resolve_tf_names, snapshot_tf_matching


class PrepError(RuntimeError):
    """QC gate failure or unrecoverable preprocessing condition."""


@dataclass
class PrepResult:
    out_dir: Path
    processed_path: Path
    manifest_path: Path
    report_path: Path
    qc_metrics_path: Path
    diagnostics_path: Path
    strategy: str
    manifest: dict


def _nnz_per_gene(X) -> np.ndarray:
    # stored sparse zeros are not detections (the dense path counts > 0); the caller's matrix is not changed
    return without_stored_zeros(X).getnnz(axis=0) if sp.issparse(X) else (np.asarray(X) > 0).sum(axis=0)


def _stratified_indices(labels: np.ndarray, n_keep: int,
                        rng: np.random.Generator) -> tuple[np.ndarray, dict]:
    """Largest-remainder proportional allocation, >=1 per class when ``n_keep`` allows it.

    Returns ``(indices, info)``; ``info`` records what the allocation could not
    honour, because a stratified subsample that quietly drops strata is worse
    than one that refuses.

    The previous version bumped every zero-quota class to 1 and then sliced
    ``picked[:n_keep]``. Since ``picked`` is built in ``np.unique`` (alphabetical)
    class order, that truncation deleted whole classes from the tail: 200
    singleton classes plus one class holding half the cells kept **zero** cells
    of the majority class, while the manifest still read "stratified by 'ct'".
    """
    classes, counts = np.unique(labels, return_counts=True)
    n_keep = int(n_keep)

    # Largest-remainder allocation already sums to exactly n_keep and keeps each
    # class's share proportional. The ">=1 per class" nicety is applied only
    # while there is room for it: bumping unconditionally is what used to
    # overshoot and force the truncation that deleted whole classes.
    quota = counts * (n_keep / len(labels))
    take = np.floor(quota).astype(int)
    remainder = int(n_keep - take.sum())
    order = np.argsort(-(quota - take), kind="stable")
    for i in range(remainder):
        take[order[i % len(classes)]] += 1
    take = np.minimum(take, counts)

    # spend anything still unallocated on classes that would otherwise get none
    spare = n_keep - int(take.sum())
    if spare > 0:
        for i in np.argsort(-counts, kind="stable"):
            if spare == 0:
                break
            if take[i] == 0 and counts[i] > 0:
                take[i] = 1
                spare -= 1

    reserved = False
    if n_keep >= len(classes) and (take == 0).any():
        # Room for every class but proportional rounding gave some none (a class of 5 among 2000 cells with
        # 10 to keep): reserve one cell per class (a class of one keeps its only cell), then spread the rest
        # proportionally, never above a class's size. Output differs from plain largest-remainder only here.
        reserved = True
        take = np.ones(len(classes), dtype=int)
        rest = n_keep - len(classes)
        while rest > 0:
            room = counts - take
            open_ = room > 0
            if not open_.any():
                break
            quota = np.where(open_, counts, 0) * (rest / counts[open_].sum())
            add = np.minimum(np.floor(quota).astype(int), room)
            left = rest - int(add.sum())
            for i in np.argsort(-(quota - np.floor(quota)), kind="stable"):
                if left == 0:
                    break
                if open_[i] and add[i] < room[i]:
                    add[i] += 1
                    left -= 1
            take += add
            rest = left

    zero = np.flatnonzero(take == 0)
    info: dict = {
        "n_classes": int(len(classes)),
        "classes_dropped": int(len(zero)),
        "classes_dropped_examples": [str(c) for c in classes[zero][:5]],
        "min_per_class_honoured": bool(len(zero) == 0),
        "policy": "largest-remainder proportional allocation",
    }
    if reserved:
        info["policy"] += ", one cell reserved per class"

    picked: list[int] = []
    for cls, k in zip(classes, take):
        if k <= 0:
            continue
        pool = np.flatnonzero(labels == cls)
        picked.extend(rng.choice(pool, size=int(min(k, len(pool))),
                                 replace=False).tolist())
    info["n_kept"] = len(picked)
    return np.sort(np.asarray(picked, dtype=int)), info


def _official_names(adata, tf_list, choice: str, species: str | None, nomenclature_dir,
                    override_species_check: str | None = None):
    """Apply ``identifier_mapping`` (D-030); the TF list converges through the same snapshot.

    Returns the renamed AnnData, the TF list to use, the manifest record and the full audit
    (written next to the manifest). Refuses rather than silently keeping names the plan asked
    to change, and refuses a ``species`` the data contradict (``nomenclature.species_check``)
    unless ``override_species_check`` gives the recorded reason.
    """
    from grnbench import nomenclature as nm
    if choice not in ("ensembl_to_symbol", "official_symbols"):
        raise PrepError(f"unknown identifier mapping {choice!r} (keep, ensembl_to_symbol, official_symbols)")
    if species not in nm.SPECIES:
        raise PrepError(f"identifier mapping '{choice}' needs the organism: official gene names exist here for "
                        f"human (HGNC) and mouse (MGI), got {species!r}. Pass --species, or keep the names "
                        "with --identifier-mapping keep")
    try:
        check = nm.species_check(adata, species, override_species_check)    # before any name changes
        nom = nm.get(species, nomenclature_dir)
    except nm.NomenclatureError as exc:
        raise PrepError(f"identifier mapping '{choice}': {exc}") from exc
    if nom is None:
        raise PrepError(f"identifier mapping '{choice}' needs a registered nomenclature snapshot: run "
                        f"`grnbench nomenclature fetch --out DIR`, then set {nm.ENV_DIR}=DIR or pass "
                        "--nomenclature DIR (or keep the names with --identifier-mapping keep). Without a "
                        "snapshot, Ensembl IDs are mapped at ingest from an input symbol column or "
                        "--gene-mapping TABLE (D-028)")
    mapped, audit = nom.apply_to_adata(adata, rules={"ensembl"} if choice == "ensembl_to_symbol" else None)
    record = {"choice": choice, "species": species, "species_check": check, "snapshot": nom.provenance,
              "summary": nm.summary(audit), "matrix": nm.compact(audit)}
    full = {"choice": choice, "species": species, "species_check": check, "snapshot": nom.provenance,
            "matrix": audit}
    if tf_list is not None and choice == "official_symbols":
        # a TF whose rename the matrix blocked stays as the data carry it (SEPT7 next to CDC10)
        tf_list, tf_audit = nom.harmonize_list(tf_list, keep=nm.blocked_names(audit))
        record["tf_list"] = full["tf_list"] = tf_audit
    return mapped, tf_list, record, full


def run_prep(
    input_path: str | Path,
    out_dir: str | Path,
    *,
    strategy: str = "auto",
    tf_list: list[str] | None = None,
    n_hvg: int | str | None = None,
    group_key: str | None = None,
    label_key: str | None = None,
    label_mapping: dict[str, str] | None = None,
    gene_mapping_path: str | Path | None = None,
    stratify_key: str | None = None,
    batch_key: str | None = None,
    min_group_cells: int | None = None,
    downcast: bool = True,
    thresholds: Thresholds | None = None,
    subsample_cells: int | None = None,
    subsample_mode: str | None = None,
    orientation: str = "auto",
    drop_doublets: bool = False,
    force: bool = False,
    seed: int = 42,
    subset_key: str | None = None,
    subset_value: str | None = None,
    cell_calling: str | None = None,
    exclude_qc_genes: bool = False,
    per_batch_bounds: dict | None = None,
    cells_per_metacell: int | None = None,
    goal: str | None = None,
    tf_provenance: dict | None = None,
    identifier_mapping: str = "keep",
    species: str | None = None,
    nomenclature_dir: str | Path | None = None,
    override_species_check: str | None = None,
    allow_mixed_nomenclature: bool = False,
    mixed_nomenclature_reason: str | None = None,
) -> PrepResult:
    """Preprocess a dataset for GRN inference. See module docstring.

    ``n_hvg``: a number of highly variable genes (TFs always kept), ``None`` or ``"all"`` for every filtered
    gene, or ``"auto"`` for the planner's default rule (``autoprep.default_n_hvg``, D-035; the command-line
    default). ``"auto"`` is resolved on the matrix as loaded, after cell calling and before any QC filter,
    subset or subsample, the numbers the planner's profile uses (an unfiltered droplet matrix without
    ``cell_calling``: the knee's called-cell count, as the planner's diagnosis; and a warning to use
    ``--cell-calling knee``); ``manifest['args']['n_hvg']`` records the resolved value and
    ``manifest['n_hvg_auto']`` that it came from ``auto``, and why.
    ``identifier_mapping``, ``species``, ``nomenclature_dir``, ``override_species_check``: official gene
    names from a registered nomenclature snapshot (D-030); ``keep`` (the default) changes no name. Mapping
    from an input symbol column or a user table (``gene_mapping_path``, D-028) happens in ingest, before
    this step, and needs no snapshot.
    ``allow_mixed_nomenclature`` and ``mixed_nomenclature_reason``: the double lock of D-038. A sample that
    mixes species is refused unless both are given (either alone is refused, and so
    is a placeholder reason); an accepted override is recorded in ``manifest['args']``, in
    ``manifest['nomenclature_override']``, in the warnings, at the top of ``report.md`` and in the portable
    diagnostics. ``manifest['args']`` names the two only when the lock was used, so other runs are unchanged.
    """
    from grnbench.context import MixedNomenclatureError, override_problem, override_warning, refuse_mixed_nomenclature
    from grnbench.context import refuse_mixed_before_identifier_policy as refuse_before_identifiers
    from grnbench.goals import validate_goal
    lock_problem = override_problem(allow_mixed_nomenclature, mixed_nomenclature_reason)
    if lock_problem:
        raise PrepError(lock_problem)
    # Historical low-level calls that explicitly subset a context predate the
    # goal field.  Interpret them as per-cell-type; a new unsliced run is pooled.
    if goal is None and subset_key is not None:
        goal = "per_cell_type"
    goal = validate_goal(goal)
    if goal == "pooled" and subset_key is not None:
        raise PrepError("goal='pooled' cannot use --subset-key/--subset-value; "
                        "choose goal='per_cell_type' for a context-specific network")
    if goal == "per_cell_type" and (subset_key is None or subset_value is None):
        raise PrepError("goal='per_cell_type' requires one explicit --subset-key/--subset-value "
                        "context for this low-level prep command; the planner executes all eligible contexts")
    if override_species_check is not None and identifier_mapping == "keep":
        raise PrepError("override_species_check only applies with identifier_mapping ensembl_to_symbol or "
                        "official_symbols: with 'keep' no name changes and no organism is checked")
    if isinstance(n_hvg, str) and n_hvg.strip().lower() in ("auto", "all"):
        n_hvg = n_hvg.strip().lower()
    elif n_hvg is not None and (isinstance(n_hvg, (bool, str)) or not float(n_hvg).is_integer() or n_hvg < 1):
        raise PrepError(f"n_hvg must be 'auto', 'all', None or a whole number >= 1 (got {n_hvg!r})")
    if subsample_mode not in {None, "random", "stratified"}:
        raise PrepError("subsample_mode must be 'random' or 'stratified'")
    if subsample_mode is not None and subsample_cells is None:
        raise PrepError("subsample_mode needs subsample_cells")
    if subsample_mode == "stratified" and not (stratify_key or group_key or label_key):
        raise PrepError("subsample_mode='stratified' needs --stratify-key, --group-key or --label-key")
    if tf_list is not None and not [name for name in map(str, tf_list) if name.strip()]:
        from grnbench.tfs import TFListError           # checked first: nothing is written for an unusable list
        raise TFListError("empty TF list: provide at least one regulator identifier")
    t = thresholds or Thresholds()
    out = require_empty_output(out_dir)
    input_identity = file_fingerprint(input_path)
    resolved_tf_provenance = dict(tf_provenance or {
        "source": "user_file" if tf_list is not None else "all_genes",
        "organism": None,
        "resolved_list": None,
    })
    if tf_list is not None and resolved_tf_provenance.get("resolved_list") is None:
        ident = sequence_identity(tf_list)
        resolved_tf_provenance["resolved_list"] = {"count": ident["count"], "sha256": ident["sha256"]}
    # ``snapshot_file`` describes where execute_plan materialised the resolved
    # list, not an input to run_prep.  Keeping it out of ``args`` makes the
    # recorded CLI replay stable while the top-level provenance still points
    # to the exact snapshot used by this run.
    execution_tf_provenance = dict(resolved_tf_provenance)
    execution_tf_provenance.pop("snapshot_file", None)
    execution_params = {
        'goal': goal, 'strategy': strategy, 'n_hvg': n_hvg, 'group_key': group_key,
        'label_key': label_key, 'label_mapping': label_mapping,
        'gene_mapping_supplied': gene_mapping_path is not None,
        'stratify_key': stratify_key, 'batch_key': batch_key,
        'min_group_cells': min_group_cells, 'downcast': downcast,
        'thresholds': dataclasses.asdict(t), 'subsample_cells': subsample_cells,
        'orientation': orientation, 'drop_doublets': drop_doublets,
        'force': force, 'seed': seed,
        'subset_key': subset_key, 'subset_value': subset_value, 'cell_calling': cell_calling,
        'exclude_qc_genes': exclude_qc_genes, 'per_batch_bounds': per_batch_bounds,
        'cells_per_metacell': cells_per_metacell,
        'requested_tfs': sequence_identity(tf_list) if tf_list is not None else None,
        'tf_provenance': execution_tf_provenance,
    }
    if subsample_mode is not None:
        execution_params['subsample_mode'] = subsample_mode
    if allow_mixed_nomenclature:            # D-038: named only when used, so a run without the lock is unchanged
        execution_params['allow_mixed_nomenclature'] = True
        execution_params['mixed_nomenclature_reason'] = " ".join(str(mixed_nomenclature_reason).split())
    if identifier_mapping != "keep":   # recorded only when names change, so default manifests are unchanged
        execution_params.update(identifier_mapping=identifier_mapping, species=species,
                                override_species_check=override_species_check)
    rng = np.random.default_rng(seed)
    steps: list[dict] = []
    warnings_list: list[str] = []
    warnings_list.extend(str(w) for w in resolved_tf_provenance.get("warnings") or [])
    # Accounting only: one row per cell- or gene-removing step, in step order, plus a warning when
    # a gene filter drops a detected TF of the list. ``before`` is released right after each row,
    # so no matrix outlives its step.
    ledger = RetentionLedger(tf_list or None, subset_key=subset_key, subset_value=subset_value)

    # -- 1. ingest (counts-verified) ---------------------------------------- #
    try:
        adata, ingest_rep = load_any(
            input_path, orientation=orientation, gene_mapping_path=gene_mapping_path)
    except IdentifierPolicyError as exc:
        # D-038 reads the raw names before D-028 maps or validates them; D-028 still stands with both locks
        try:
            refuse_before_identifiers(exc, allow=allow_mixed_nomenclature, reason=mixed_nomenclature_reason)
        except MixedNomenclatureError as mixed:
            raise PrepError(str(mixed)) from mixed
        raise
    steps.append({"step": "ingest",
                  "detail": f"format={ingest_rep.fmt}, counts_source={ingest_rep.counts_source}"})
    warnings_list.extend(ingest_rep.warnings)  # e.g. counts that look non-raw (issue #42)
    if subset_key is not None and subset_key not in adata.obs.columns:
        raise PrepError(f"subset key '{subset_key}' not in obs")
    if stratify_key is not None and stratify_key not in adata.obs.columns:
        # a mistyped key used to fall back to random subsampling without a word (an explicit
        # subsample_mode='stratified' still refuses it at the subsample step)
        cols = ", ".join(map(str, adata.obs.columns[:25]))
        warnings_list.append(
            f"stratify key '{stratify_key}' is not a column of obs and is ignored: subsampling is not stratified by "
            f"it (random, or by the group/label key when one is given). Check the spelling (columns: {cols})")
    if cell_calling is not None:
        if cell_calling != "knee":
            raise PrepError(f"unknown cell calling method {cell_calling!r} (available: knee)")
        from grnbench.hygiene import knee_cell_threshold
        totals = np.asarray(adata.X.sum(axis=1)).ravel()
        call = knee_cell_threshold(totals)
        if call is None:
            raise PrepError("knee cell calling found no clear cell/empty-droplet cliff in the "
                            "barcode-rank curve; is this an unfiltered droplet matrix?")
        before = adata
        adata = adata[totals >= call["threshold"]].copy()
        steps.append({"step": "cell_calling", "n_cells_after": int(adata.n_obs),
                      "n_genes_after": int(adata.n_vars), **call,
                      "detail": f"knee: kept {call['n_called']} of {call['n_barcodes']} barcodes with "
                                f">= {call['threshold']:.0f} counts"})
        warnings_list.extend(ledger.record("cell_calling", before, adata))
        del before

    # -- 1a. mixed nomenclature (D-038): read on the called cells, as autoprep.diagnose reads them -------- #
    try:
        nomenclature_override = refuse_mixed_nomenclature(adata, allow=allow_mixed_nomenclature,
                                                          reason=mixed_nomenclature_reason)
    except MixedNomenclatureError as exc:
        raise PrepError(str(exc)) from exc
    if nomenclature_override is not None:
        warnings_list.insert(0, override_warning(nomenclature_override))
    elif allow_mixed_nomenclature:
        warnings_list.append("--allow-mixed-nomenclature was given, but the sample does not mix species: nothing "
                             "was overridden (D-038)")
    # -- 1b. --n-hvg auto: the planner's rule on the numbers its profile uses (D-035) -------- #
    # An unfiltered droplet matrix without --cell-calling: the planner knee-calls it at diagnosis
    # (`autoprep.diagnose`, the same test and knee), so auto counts the knee's called cells, or every barcode
    # when the knee finds no cliff (the planner then keeps them all). QC and the processed matrix still see
    # every barcode, so run_prep warns (whatever --n-hvg is).
    n_rule_cells = adata.n_obs
    if cell_calling is None:
        from grnbench.hygiene import knee_cell_threshold
        from grnbench.profile import looks_unfiltered
        totals = np.asarray(adata.X.sum(axis=1)).ravel()
        if looks_unfiltered(totals):
            call = knee_cell_threshold(totals)
            if call is not None:
                n_rule_cells = int(call["n_called"])
                warnings_list.append(
                    f"the matrix looks unfiltered ({adata.n_obs:,} barcodes, most with < 100 counts; the "
                    f"barcode-rank knee calls {n_rule_cells:,} of them) and no cell calling was requested, so QC "
                    "and the processed matrix count empty droplets as cells: use --cell-calling knee, as the "
                    "planner does")
            else:       # --cell-calling knee would stop here: advise what can work
                warnings_list.append(
                    f"the matrix looks unfiltered ({adata.n_obs:,} barcodes, most with < 100 counts) and the "
                    "barcode-rank knee finds no clear cell/empty-droplet cliff, so --cell-calling knee would stop: "
                    "QC and the processed matrix count empty droplets as cells; use a filtered matrix (such as "
                    "Cell Ranger's filtered_feature_bc_matrix) or call cells with another tool first")
    n_hvg_auto = None
    if n_hvg == "auto":
        from grnbench.autoprep import default_n_hvg
        n_hvg, hvg_reason = default_n_hvg(n_rule_cells, adata.n_vars)
        kept = ("every gene" if n_hvg is None else f"{n_hvg:,} highly variable genes plus the TFs")
        note = (f"--n-hvg auto: {kept} (the planner's default for {n_rule_cells:,} cells x {adata.n_vars:,} "
                f"genes: {hvg_reason})")
        n_hvg_auto = {"requested": "auto", "resolved": n_hvg, "n_cells": int(n_rule_cells),
                      "n_genes": int(adata.n_vars), "reason": hvg_reason, "note": note}
        if n_rule_cells != adata.n_obs:
            n_hvg_auto["n_barcodes"] = int(adata.n_obs)
            n_hvg_auto["note"] = note = (f"{note}; the {n_rule_cells:,} cells are the knee's call among "
                                         f"{adata.n_obs:,} barcodes: the matrix looks unfiltered")
        steps.append({"step": "n_hvg_auto", "n_hvg": n_hvg, "detail": note})
    elif n_hvg == "all":
        n_hvg = None
    execution_params["n_hvg"] = n_hvg       # what runs: a number, or None for every gene

    # -- 1b. memory hygiene + metadata context ------------------------------- #
    from grnbench import hygiene as hyg
    if hyg.sparsify_if_dense(adata):
        steps.append({"step": "sparsify",
                      "detail": "dense matrix with >=80% zeros converted to CSR"})
    if downcast and hyg.downcast_floats(adata):
        steps.append({"step": "downcast", "detail": "float64 -> float32"})

    id_verdict = hyg.detect_id_type(adata.var_names)
    organism = hyg.organism_hint(adata.var_names)

    # -- 1c. gene names -> official nomenclature (D-030), before QC finds MT- genes by name -- #
    nomenclature_record = nomenclature_full = None
    # the organism of the names when this run maps them; TF matching takes it instead of a guess
    names_species = species if identifier_mapping != "keep" else None
    if identifier_mapping != "keep":
        adata, tf_list, nomenclature_record, nomenclature_full = _official_names(
            adata, tf_list, identifier_mapping, species, nomenclature_dir, override_species_check)
        nomenclature_record["input_gene_id_type"] = id_verdict
        steps.append({"step": "identifier_mapping", "n_cells_after": int(adata.n_obs),
                      "n_genes_after": int(adata.n_vars), "detail": nomenclature_record["summary"]})
        id_verdict = hyg.detect_id_type(adata.var_names)
        organism = hyg.organism_hint(adata.var_names)
    n_dup_barcodes = hyg.duplicate_barcodes_report(adata)
    if n_dup_barcodes:
        # Cells are never matched to anything by name, so a suffix costs nothing;
        # duplicated names, on the other hand, make every obs lookup ambiguous.
        adata.obs["barcode_as_loaded"] = adata.obs_names.astype(str).to_numpy()
        adata.obs_names_make_unique()
        steps.append({"step": "dedup_barcodes", "n_duplicates": int(n_dup_barcodes),
                      "detail": f"{n_dup_barcodes} duplicated obs_names made unique with "
                                "numeric suffixes; originals kept in obs['barcode_as_loaded']"})
    batch_col, batch_how = hyg.detect_batch_column(adata, explicit=batch_key)
    if batch_col is not None:
        steps.append({"step": "batch_detect",
                      "detail": f"column '{batch_col}' ({batch_how})"})
    if organism == "mouse-like":
        warnings_list.append(
            "gene symbols look mouse-like: make sure the TF list matches the "
            "organism (human TF lists will silently under-match)")

    label_report = None
    if label_key is not None:
        if label_key not in adata.obs.columns:
            raise PrepError(f"label key '{label_key}' not in obs")
        # label_mapping arrives already parsed (dict old->new)
        adata.obs[label_key], label_report = hyg.normalize_labels(
            adata.obs[label_key], mapping=label_mapping)
        if adata.obs[label_key].isna().all():
            # an all-missing object column cannot be written to h5ad at the very end of the run
            adata.obs[label_key] = pd.Series(pd.Categorical([np.nan] * adata.n_obs, categories=[]),
                                             index=adata.obs_names)
        steps.append({"step": "label_hygiene",
                      "detail": ", ".join(f"{k}={v}" for k, v in label_report.items()
                                          if k.startswith("n_"))})
        if label_report["n_missing"]:
            warnings_list.append(
                f"{label_report['n_missing']} cells have no usable '{label_key}' label "
                f"(tokens seen: {label_report['missing_tokens_seen']}); they are kept in "
                "the matrix and excluded from stratified subsampling - pass the column as "
                "--group-key instead if unlabelled cells should be dropped")

    if group_key is not None and group_key in adata.obs.columns:
        adata.obs[group_key], _grp_rep = hyg.normalize_labels(adata.obs[group_key])
        missing = adata.obs[group_key].isna()
        if missing.any():
            before = adata
            adata = adata[~missing].copy()
            steps.append({"step": "drop_unlabelled_groups",
                          "n_cells_after": int(adata.n_obs),
                          "n_genes_after": int(adata.n_vars),
                          "detail": f"removed {int(missing.sum())} cells with "
                                    f"missing '{group_key}'"})
            warnings_list.extend(ledger.record("drop_unlabelled_groups", before, adata))
            del before
            if adata.n_obs == 0:
                raise PrepError(f"every cell has a missing '{group_key}' label (or a token such as 'unknown'): "
                                "no cell is left to analyse; check the column or pass another --group-key")

    # -- 2. QC on the (hygiene-passed) matrix -------------------------------- #
    qc_report: QCReport = run_qc(adata, t, group_key=group_key, label_key=label_key,
                                 batch_key=batch_col, id_verdict=id_verdict,
                                 n_dup_barcodes=n_dup_barcodes)
    steps.append({"step": "qc", "detail": f"{len(qc_report.gates)} gates evaluated"})
    if hyg.ensembl_without_mito(id_verdict, qc_report.metrics.get("n_mito_genes", 0)):     # issue #149 item 1
        warnings_list.append(hyg.ensembl_mito_note(id_verdict, "the per-cell mito filter removes no cell"))

    # -- 3. recommendations + strategy choice -------------------------------- #
    med_cells_group = n_groups = None
    if group_key is not None:
        if group_key not in adata.obs.columns:
            cols = ", ".join(map(str, adata.obs.columns[:25]))
            raise PrepError(f"group key '{group_key}' not in obs (columns: {cols})")
        counts = adata.obs[group_key].astype(str).value_counts()
        med_cells_group, n_groups = float(counts.median()), int(len(counts))
    recommendations = recommend_strategy(
        qc_report.metrics, group_key=group_key, n_groups=n_groups,
        median_cells_per_group=med_cells_group,
    )

    if strategy == "auto":
        chosen = "cpm_log1p"
        for rec in recommendations:
            spec = REGISTRY.get(rec["strategy"])
            if spec is None or spec.unavailable is not None:
                continue
            if rec["strategy"] == "pseudobulk" and group_key is None:
                continue  # not applicable without a group key
            chosen = rec["strategy"]
            break
    else:
        chosen = strategy
    get_strategy(chosen)  # validates availability early

    # -- 4. gate enforcement ------------------------------------------------- #
    if qc_report.has_failures and not force:
        failed = [g for g in qc_report.gates if g.status == "fail"]
        detail = "; ".join(f"{g.name}: {g.detail}" for g in failed)
        raise PrepError(f"QC gate failure(s) - {detail}")

    # -- 5. cell / gene filters (logged) -------------------------------------- #
    n_context_before = (None if subset_key is None else
                        int((adata.obs[subset_key].astype(str).to_numpy() == str(subset_value)).sum()))
    low_genes = adata.obs["_n_genes"].to_numpy() < t.min_genes_per_cell
    zero_total = adata.obs["_total_counts"].to_numpy() <= 0
    upper = {}
    upper_text = {}
    for label, col, bound, phrase in (("> max genes", "_n_genes", t.max_genes_per_cell, "above {b:g} genes"),
                                      ("> max counts", "_total_counts", t.max_counts_per_cell, "above {b:g} counts"),
                                      ("> max % mito", "_pct_mito", t.max_pct_mito_cell,
                                       "above {b:g} % mitochondrial counts")):
        if bound is not None:
            upper[f"{label} ({bound:g})"] = adata.obs[col].to_numpy() > bound
            upper_text[f"{label} ({bound:g})"] = phrase.format(b=bound)
    if per_batch_bounds:
        if batch_col is None:
            raise PrepError("per_batch_bounds needs a batch column (--batch-key)")
        labels = hyg.label_strings(adata.obs[batch_col]).to_numpy()
        unknown = sorted(set(map(str, per_batch_bounds)) - set(labels))
        if unknown:
            raise PrepError(f"per_batch_bounds names batches not in '{batch_col}': {unknown[:5]}")
        hit = np.zeros(adata.n_obs, dtype=bool)
        for b, bounds in per_batch_bounds.items():
            rows = labels == str(b)
            for key, col, below in (("min_genes_per_cell", "_n_genes", True),
                                    ("max_genes_per_cell", "_n_genes", False),
                                    ("max_counts_per_cell", "_total_counts", False),
                                    ("max_pct_mito_cell", "_pct_mito", False)):
                if bounds.get(key) is None:
                    continue
                v = adata.obs[col].to_numpy()
                hit |= rows & ((v < bounds[key]) if below else (v > bounds[key]))
        upper[f"outside per-batch bounds ('{batch_col}')"] = hit
        upper_text[f"outside per-batch bounds ('{batch_col}')"] = f"outside the per-batch bounds ('{batch_col}')"
    mask_cells = ~(low_genes | zero_total)
    for hit in upper.values():
        mask_cells &= ~hit
    before = adata
    if not mask_cells.all():
        adata = adata[mask_cells].copy()
    # A zero-count cell is necessarily also a low-gene cell, so reporting both
    # counts side by side double-counted every one of them and the numbers did
    # not add up to the cells actually removed. Report the union, then each
    # reason with the cells it flags (a cell can fail several tests: the parts may sum to more).
    n_removed = int((~mask_cells).sum())
    n_low = int((low_genes | zero_total).sum())
    parts = ([f"{n_low} with < {t.min_genes_per_cell} genes"
              + (f" (of which {int(zero_total.sum())} had zero counts)" if zero_total.any() else "")] if n_low else [])
    parts += [f"{int(hit.sum())} {upper_text[label]}" for label, hit in upper.items() if hit.any()]
    n_flags = n_low + sum(int(hit.sum()) for hit in upper.values())
    detail = f"removed {n_removed} cells" + (": " + ", ".join(parts) if n_removed else "")
    if n_flags > n_removed:
        detail += f" (a cell failing several tests is counted in each: {n_flags} flags for {n_removed} cells)"
    steps.append({"step": "filter_cells",
                  "n_cells_after": int(adata.n_obs), "n_genes_after": int(adata.n_vars),
                  "n_cells_removed": n_removed, "detail": detail})
    warnings_list.extend(ledger.record("filter_cells", before, adata))
    del before
    if adata.n_obs == 0:
        raise PrepError(f"every cell was removed by the cell filters, leaving an empty matrix ({n_removed} cells; min genes per "
                        f"cell {t.min_genes_per_cell}, zero-count cells and any upper bounds): nothing is left to analyse. "
                        "Check the thresholds (--min-genes-per-cell) and that the input holds raw counts")

    mask_genes = _nnz_per_gene(adata.X) >= t.min_cells_per_gene
    before = adata
    if not mask_genes.all():
        adata = adata[:, mask_genes].copy()
    steps.append({"step": "filter_genes",
                  "n_cells_after": int(adata.n_obs), "n_genes_after": int(adata.n_vars),
                  "detail": f"removed {int((~mask_genes).sum())} genes "
                            f"detected in < {t.min_cells_per_gene} cells"})
    warnings_list.extend(ledger.record("filter_genes", before, adata))
    del before
    if adata.n_vars == 0 and adata.n_obs > 0:       # (with no cells left the cell-filter refusal above has spoken)
        raise PrepError(f"every gene was filtered out: none is detected in {t.min_cells_per_gene} or more of the "
                        f"{adata.n_obs} cells that passed cell QC (--min-cells-per-gene)")
    if exclude_qc_genes:
        from grnbench.ingest import ribo_gene_mask
        from grnbench.qc import MITO_PREFIXES, pd_index_upper
        upper_names = pd_index_upper(adata.var_names)
        qc_genes = ribo_gene_mask(adata.var_names)         # ribosomal-protein genes only (not RPS6KA1, RPL22L1)
        for pref in tuple(MITO_PREFIXES):
            qc_genes |= upper_names.str.startswith(pref)
        before = adata
        if qc_genes.any():
            adata = adata[:, ~qc_genes].copy()
        steps.append({"step": "exclude_qc_genes",
                      "n_cells_after": int(adata.n_obs), "n_genes_after": int(adata.n_vars),
                      "detail": f"removed {int(qc_genes.sum())} mitochondrial/ribosomal genes "
                                "from the features (they track cell quality, not regulation)"})
        warnings_list.extend(ledger.record("exclude_qc_genes", before, adata))
        del before

    if drop_doublets:
        method, is_dbl, dbl_warning, dbl_groups = hyg.detect_doublets(
            adata, batch_key=batch_col, seed=seed)
        if dbl_warning:
            warnings_list.append(dbl_warning)
        n_dbl = int(is_dbl.sum())
        rate = n_dbl / max(adata.n_obs, 1)
        if rate > t.doublet_rate_max:
            # On data without cluster structure scrublet's simulated doublets look
            # like everything else and the auto-threshold lands inside the singlet
            # mode: 83% of a homogeneous test set came back "doublet". That is a
            # failed threshold, not a doublet population; dropping it is data loss.
            raise PrepError(
                f"{method} called {n_dbl}/{adata.n_obs} cells ({rate:.0%}) doublets, above "
                f"the {t.doublet_rate_max:.0%} ceiling. Real doublet rates are ~1-10%; a call "
                "rate like this means the threshold failed (no cluster structure, or batches "
                "too small), not that most cells are doublets. Nothing was dropped. Inspect "
                "the scores without --drop-doublets, or raise --max-doublet-rate deliberately.")
        before = adata
        if n_dbl:
            adata = adata[~is_dbl].copy()
        steps.append({"step": "drop_doublets", "method": method,
                      "fallback": method != "scrublet",
                      "fallback_reason": dbl_warning if method != "scrublet" else None,
                      "n_removed": n_dbl, "scrublet_groups": dbl_groups,
                      "n_cells_after": int(adata.n_obs), "n_genes_after": int(adata.n_vars),
                      "detail": f"removed {n_dbl} predicted doublets ({method}"
                                + (f", per batch '{batch_col}'" if batch_col and method == "scrublet" else "")
                                + "); scores kept in obs['doublet_score']"
                                + (f"; {dbl_warning}" if dbl_warning and method == "scrublet" else "")})
        warnings_list.extend(ledger.record("drop_doublets", before, adata))
        del before

    # Context subsetting comes after cell QC and doublet calling on ALL cells:
    # inside one cell type there is no cluster structure, and doublet callers
    # over-call (scrublet flagged 22-28% of a single demo cell type). Genes are
    # then re-filtered within the context.
    if subset_key is not None:
        keep = adata.obs[subset_key].astype(str).to_numpy() == str(subset_value)
        if not keep.any():
            raise PrepError(f"no cells with {subset_key} == {subset_value!r} after QC")
        before = adata
        adata = adata[keep].copy()
        steps.append({"step": "subset_context", "n_cells_after": int(adata.n_obs),
                      "n_genes_after": int(adata.n_vars),
                      "detail": f"kept {int(keep.sum())} cells with {subset_key} == {subset_value!r}"})
        warnings_list.extend(ledger.record("subset_context", before, adata))
        del before
        from grnbench.profile import MIN_CELLS_PER_CONTEXT
        if adata.n_obs < MIN_CELLS_PER_CONTEXT:     # issue #149 item 4: the plan counted cells before QC
            # True for a planner context and for a --subset-key/--subset-value the user chose alike.
            removed = "cell QC and doublet removal" if drop_doublets else "cell QC"
            warnings_list.append(
                f"context {subset_key} == {subset_value!r} has {adata.n_obs:,} cells after {removed} "
                f"({n_context_before:,} before), fewer than {MIN_CELLS_PER_CONTEXT} cells, the minimum the "
                "planner uses for a per-cell-type context")
        mask_ctx = _nnz_per_gene(adata.X) >= t.min_cells_per_gene
        before = adata
        if not mask_ctx.all():
            adata = adata[:, mask_ctx].copy()
        steps.append({"step": "filter_genes_in_context",
                      "n_cells_after": int(adata.n_obs), "n_genes_after": int(adata.n_vars),
                      "detail": f"removed {int((~mask_ctx).sum())} genes detected in < "
                                f"{t.min_cells_per_gene} cells of this context"})
        warnings_list.extend(ledger.record("filter_genes_in_context", before, adata))
        del before
        if adata.n_vars == 0 and adata.n_obs > 0:
            raise PrepError(f"every gene was filtered out of {subset_key} == {subset_value!r}: none is detected in "
                            f"{t.min_cells_per_gene} or more of its {adata.n_obs} cells (--min-cells-per-gene)")

    if subsample_cells is not None and int(subsample_cells) >= adata.n_obs:
        relation = "<" if adata.n_obs < int(subsample_cells) else "="
        note = f"{adata.n_obs:,} cells {relation} target {int(subsample_cells):,}, nothing subsampled"
        warnings_list.append(note)
    if subsample_cells is not None and int(subsample_cells) < adata.n_obs:
        available_strat_col = stratify_key or group_key or label_key
        has_strat_col = (available_strat_col is not None
                         and available_strat_col in adata.obs.columns)
        effective_subsample_mode = subsample_mode or (
            "stratified" if has_strat_col else "random")
        if (subsample_mode == "stratified"
                and not has_strat_col):
            raise PrepError(
                f"subsample_mode='stratified' key {available_strat_col!r} is not in obs")
        strat_col = available_strat_col if effective_subsample_mode == "stratified" else None
        n_unlabelled = 0
        if strat_col is not None and strat_col in adata.obs.columns:
            # Missing labels are not a stratum. Folding them into a literal "nan"
            # class gave them a proportional quota like any real class.
            unlabelled = hyg.missing_label_mask(adata.obs[strat_col])
            n_unlabelled = int(unlabelled.sum())
            pool = np.flatnonzero(~unlabelled)
            if not len(pool):
                raise PrepError(
                    f"cannot stratify a subsample by '{strat_col}': all {adata.n_obs} cells "
                    "in this context have missing labels; use random subsampling or a "
                    "different stratification column")
            if n_unlabelled:
                warnings_list.append(
                    f"{n_unlabelled} cells with missing '{strat_col}' were excluded from "
                    f"the stratified subsample")
            rel, strat_info = _stratified_indices(
                adata.obs[strat_col].iloc[pool].astype(str).to_numpy(),
                min(int(subsample_cells), len(pool)), rng)
            idx = pool[rel]
            kind = f"stratified by '{strat_col}'"
            if strat_info["classes_dropped"]:
                ex = ", ".join(strat_info["classes_dropped_examples"])
                warn = (f"the {min(int(subsample_cells), len(pool))} cells to keep are fewer than the "
                        f"{strat_info['n_classes']} classes in '{strat_col}': "
                        f"{strat_info['classes_dropped']} class(es) are absent from "
                        f"the subsample (e.g. {ex}). The largest classes were kept.")
                warnings_list.append(warn)
                kind += f", {strat_info['classes_dropped']} class(es) dropped"
        else:
            strat_info = None
            idx = np.sort(rng.choice(adata.n_obs, size=int(subsample_cells),
                                     replace=False))
            kind = ("random (requested)" if subsample_mode == "random"
                    else "random (no stratify key)")
        before = adata
        adata = adata[idx].copy()
        steps.append({"step": "subsample_cells",
                      "n_cells_after": int(adata.n_obs), "n_genes_after": int(adata.n_vars),
                      "mode": effective_subsample_mode,
                      "stratification": strat_info, "n_unlabelled_excluded": n_unlabelled,
                      "detail": f"{kind}, to {int(subsample_cells)} cells (seed={seed})"})
        warnings_list.extend(ledger.record("subsample_cells", before, adata))
        del before

    # -- 6. normalization strategy ------------------------------------------- #
    params: dict = {}
    if chosen == "pseudobulk":
        if group_key is None:
            raise PrepError("strategy 'pseudobulk' requires --group-key")
        params["group_key"] = group_key
        if min_group_cells is not None:
            params["min_group_cells"] = int(min_group_cells)
    if chosen == "cpm_log1p_center_batch":
        if batch_col is None:
            raise PrepError("strategy 'cpm_log1p_center_batch' needs a batch column")
        params["batch_key"] = batch_col
    if chosen == "metacells":
        params.update(batch_key=batch_col, label_key=stratify_key or label_key, seed=seed)
        if cells_per_metacell is not None:
            params["cells_per_metacell"] = int(cells_per_metacell)
    if chosen == "cpm_log1p_combat":
        if batch_col is None:
            raise PrepError("strategy 'cpm_log1p_combat' needs a batch column: pass "
                            "--batch-key, or have a batch/donor/sample-like obs column")
        params["batch_key"] = batch_col
    # A strategy warns via warnings.warn (e.g. pseudobulk dropping tiny groups);
    # that is invisible to anyone who only reads manifest.json/report.md, so it
    # is captured here rather than left to whoever happens to see stderr.
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        processed, prov = apply_strategy(chosen, adata, **params)
    warnings_list.extend(str(w.message) for w in caught)
    if processed.n_obs == 0 or processed.n_vars == 0:
        raise PrepError(
            f"strategy '{chosen}' produced an empty matrix ({processed.n_obs} cells x "
            f"{processed.n_vars} genes) - check --min-group-cells and group sizes; "
            "an empty processed.h5ad cannot feed inference"
        )
    Xp = processed.X.data if sp.issparse(processed.X) else np.asarray(processed.X)
    n_bad = int((~np.isfinite(Xp)).sum())
    if n_bad:
        raise PrepError(f"strategy '{chosen}' produced {n_bad} non-finite value(s) (NaN/inf) in "
                        f"the processed matrix; refusing to write it, inference cannot use it")
    steps.append({"step": "strategy", **prov,
                  "n_cells_after": int(processed.n_obs), "n_genes_after": int(processed.n_vars)})
    # pseudobulk and metacells return aggregates, not a subset of the cells they were given
    warnings_list.extend(ledger.record(
        "strategy", adata, processed,
        aggregated=not bool(processed.obs_names.isin(adata.obs_names).all())))

    # -- 7. optional feature selection (HVG union TFs) ------------------------ #
    feature_report = None
    if n_hvg is not None:
        before = processed
        processed, feature_report = select_features(processed, n_hvg=int(n_hvg),
                                                    tf_list=tf_list, species=names_species)
        if feature_report.get("note"):
            warnings_list.append(f"Feature selection: {feature_report['note']}")
        steps.append({"step": "feature_selection",
                      "n_cells_after": int(processed.n_obs),
                      "n_genes_after": int(processed.n_vars),
                      "detail": ", ".join(f"{k}={v}" for k, v in feature_report.items())})
        warnings_list.extend(ledger.record("feature_selection", before, processed))
        del before
    tf_coverage = None
    if tf_list:
        matched, requested = match_tfs_in_data(tf_list, processed.var_names, species=names_species)
        tf_coverage = {"requested": requested, "matched_in_final_matrix": len(matched)}
        rate = (len(matched) / requested) if requested else 0.0
        if rate < 0.3:
            warnings_list.append(
                f"TF coverage low: only {len(matched)}/{requested} "
                f"({rate:.0%}) TFs found in the final matrix - check organism "
                "and gene-ID type before trusting TF-restricted inference")

    # -- 8. outputs ----------------------------------------------------------- #
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    processed_path = out / "processed.h5ad"
    qc_path = out / "qc_metrics.json"
    manifest_path = out / "manifest.json"
    report_path = out / "report.md"
    diagnostics_path = out / "diagnostics.json"

    hyg.plain_strings_for_write(processed)       # nullable strings read from a pandas 3 file: not writable on anndata 0.12
    processed.write_h5ad(processed_path, compression="gzip")
    write_json(qc_path, {"qc": qc_report.to_dict(), "ingest": ingest_rep.to_dict(),
                         "thresholds": dataclasses.asdict(t)})

    outputs = {"processed_h5ad": str(processed_path), "qc_metrics": str(qc_path),
               "manifest": str(manifest_path), "diagnostics": str(diagnostics_path),
               "report": str(report_path)}
    nomenclature_extra = {}
    if nomenclature_record is not None:
        nomenclature_path = out / "nomenclature.json"
        write_json(nomenclature_path, nomenclature_full)
        outputs["nomenclature"] = str(nomenclature_path)
        nomenclature_extra = {"nomenclature": nomenclature_record}
    # D-030: names of the TF list matched through a registered snapshot, also when the names were kept
    # (GRNBENCH_NOMENCLATURE_DIR is read in the TF matching), are on record next to effective_tfs
    tf_nomenclature = snapshot_tf_matching(processed.var_names, tf_list, species=names_species)
    if tf_nomenclature:
        nomenclature_extra["tf_nomenclature"] = tf_nomenclature
    manifest = build_manifest(
        input_fp=input_identity,
        ingest=ingest_rep.to_dict(),
        qc=qc_report.to_dict(),
        steps=steps,
        strategy=chosen,
        recommendations=recommendations,
        outputs=outputs,
        extra={
            'args': execution_params,
            'effective_genes': sequence_identity(processed.var_names),
            'effective_tfs': sequence_identity(resolve_tf_names(processed.var_names, tf_list,
                                                                species=names_species)),
            "seed": seed,
            "forced_past_gates": bool(force and qc_report.has_failures),
            "thresholds": dataclasses.asdict(t),
            "feature_selection": feature_report,
            **({"n_hvg_auto": n_hvg_auto} if n_hvg_auto is not None else {}),
            "tf_coverage": tf_coverage,
            "tf_provenance": resolved_tf_provenance,
            "warnings": warnings_list,
            "label_audit": label_report,
            "gene_id_type": id_verdict,
            "organism_hint": organism,
            "retention": ledger.rows,
            **({"nomenclature_override": nomenclature_override} if nomenclature_override else {}),
            **nomenclature_extra,
        },
    )
    write_json(manifest_path, manifest)
    from grnbench.diagnostics import context_label, prep_document, read_diagnostics, try_write_diagnostics
    diagnostic_context = context_label(subset_key=subset_key, subset_value=subset_value)
    try_write_diagnostics(diagnostics_path, prep_document, manifest,
                          context=diagnostic_context)
    diagnostics = read_diagnostics(diagnostics_path)
    report_path.write_text(render_report(manifest, diagnostics), encoding="utf-8")

    return PrepResult(out_dir=out, processed_path=processed_path,
                      manifest_path=manifest_path, report_path=report_path,
                      qc_metrics_path=qc_path, diagnostics_path=diagnostics_path,
                      strategy=chosen, manifest=manifest)
