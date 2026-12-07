"""Command-line interface.

    grnbench-prep DATA --out DIR [--strategy auto] [--tf-list FILE]
                      [--n-hvg auto|all|N] [--group-key COL] [--force]

Exit codes: 0 success - 2 QC gate failure (use --force to override) - 1 error.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from grnbench.hygiene import load_label_mapping
from grnbench.goals import GOALS
from grnbench.pipeline import PrepError, run_prep
from grnbench.qc import Thresholds
from grnbench.report import require_empty_output
from grnbench.strategies import list_strategies
from grnbench.tfs import load_tf_list


N_HVG_HELP = ("highly variable genes kept, unioned with the TFs: 'auto' (default) = the planner's default rule "
              "(the TFs plus 1,000 HVGs; 500 under 500 cells; every gene under 1,500 genes or when the matrix has at "
              "most 1.5 x the HVG count), 'all' = every filtered gene, or a number")


def n_hvg_value(text: str):
    """``--n-hvg``: 'auto' (the planner's rule, D-035), 'all' (every filtered gene) or a whole number."""
    low = str(text).strip().lower()
    if low in ("auto", "all"):
        return low
    try:
        return int(low)
    except ValueError:
        raise argparse.ArgumentTypeError(f"expected auto, all or a number of genes, got {text!r}") from None


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="grnbench-prep",
        description="Bulletproof preprocessing for GRN-bound scRNA-seq datasets.",
    )
    p.add_argument("data", nargs="?", help="input dataset (.h5ad/.csv/.tsv/.loom/10x dir)")
    p.add_argument("--out", help="output directory for the run")
    p.add_argument("--strategy", default="auto",
                   help="auto (default) or one of the registered strategies")
    p.add_argument("--goal", choices=GOALS, default=None,
                   help="scientific target: one pooled network (default) or one explicit cell-type context")
    p.add_argument("--tf-list", default=None,
                   help="TF symbol list (.txt/.csv/.tsv); enables TF-union reporting")
    p.add_argument("--n-hvg", type=n_hvg_value, default="auto", metavar="auto|all|N", help=N_HVG_HELP)
    p.add_argument("--group-key", default=None,
                   help="obs column used by pseudobulk and recommendations; cells with "
                        "a missing value are DROPPED (logged)")
    p.add_argument("--label-key", default=None,
                   help="obs column with class labels: hygiene + imbalance audit; cells "
                        "with a missing value are KEPT and excluded from stratification")
    p.add_argument("--label-mapping", default=None,
                   help="two-column file mapping raw -> clean labels")
    p.add_argument("--gene-mapping", default=None,
                   help="two-column id -> symbol table; its SHA256 and mapping outcome are recorded")
    p.add_argument("--stratify-key", default=None,
                   help="obs column for stratified subsampling (default: group/label key)")
    p.add_argument("--batch-key", default=None,
                   help="batch/donor column (auto-detected if omitted); required by "
                        "--strategy cpm_log1p_combat")
    p.add_argument("--min-group-cells", type=int, default=None,
                   help="pseudobulk: drop groups smaller than this (loudly)")
    p.add_argument("--no-downcast", action="store_true",
                   help="keep float64 matrices as-is")
    p.add_argument("--min-genes-per-cell", type=int, default=None)
    p.add_argument("--min-cells-per-gene", type=int, default=None)
    p.add_argument("--max-genes-per-cell", type=int, default=None,
                   help="drop cells with more detected genes (doublet-like outliers)")
    p.add_argument("--max-counts-per-cell", type=float, default=None,
                   help="drop cells with a larger library")
    p.add_argument("--mito-warn", type=float, default=None,
                   help="dataset gate: warn when the median %% mitochondrial exceeds this (default 10)")
    p.add_argument("--mito-fail", type=float, default=None,
                   help="dataset gate: refuse when the median %% mitochondrial exceeds this (default 25)")
    p.add_argument("--max-pct-mito", type=float, default=None,
                   help="drop cells whose mitochondrial fraction (%%) is higher")
    p.add_argument("--max-doublet-rate", type=float, default=None,
                   help="--drop-doublets refuses to drop when the call rate exceeds this "
                        "fraction (default 0.20): a failed threshold, not a doublet population")
    p.add_argument("--subsample-cells", type=int, default=None)
    p.add_argument("--subsample-mode", choices=["random", "stratified"], default=None,
                   help="how --subsample-cells selects cells; omitted keeps the historical "
                        "behaviour (stratified when a key is available, otherwise random)")
    p.add_argument("--orientation", default="auto",
                   choices=["auto", "genes_x_cells", "cells_x_genes"],
                   help="CSV/TSV layout. 'auto' detects it and refuses to "
                        "guess when ambiguous; declare it when told to "
                        "(genes_x_cells = genes as rows, the GEO layout)")
    p.add_argument("--drop-doublets", action="store_true",
                   help="call doublets with scrublet (per batch when a batch column "
                        "exists) and drop them; scores kept in obs; never on by default")
    p.add_argument("--force", action="store_true",
                   help="proceed past QC gate failures (recorded in manifest)")
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--subset-key", default=None,
                   help="obs column selecting one cellular context (with --subset-value)")
    p.add_argument("--subset-value", default=None, help="value of --subset-key to keep")
    p.add_argument("--cell-calling", default=None, choices=["knee"],
                   help="call cells in an unfiltered droplet matrix before QC")
    p.add_argument("--exclude-qc-genes", action="store_true",
                   help="drop mitochondrial/ribosomal genes from the features after QC")
    p.add_argument("--per-batch-bounds", default=None, metavar="JSON",
                   help="JSON file {batch: {min_genes_per_cell, max_genes_per_cell, "
                        "max_counts_per_cell, max_pct_mito_cell}} for per-batch cell QC")
    p.add_argument("--cells-per-metacell", type=int, default=None,
                   help="metacell size for --strategy metacells (default 20)")
    add_mixed_nomenclature_options(p)
    p.add_argument("--identifier-mapping", default="keep",
                   choices=["keep", "ensembl_to_symbol", "official_symbols"],
                   help="gene names: keep as loaded, map Ensembl IDs, or bring every name to the official "
                        "HGNC/MGI symbol (needs a registered snapshot and --species; D-030)")
    p.add_argument("--species", default=None, choices=["human", "mouse"],
                   help="organism of the official gene names for --identifier-mapping")
    p.add_argument("--nomenclature", default=None, metavar="DIR",
                   help="nomenclature snapshot folder (default: $GRNBENCH_NOMENCLATURE_DIR)")
    p.add_argument("--override-species-check", default=None, metavar="REASON",
                   help="map the names with --species although the data name another organism (gene IDs, "
                        "symbol casing, obs['organism']); REASON is recorded in the manifest")
    p.add_argument("--list-strategies", action="store_true")
    return p


def add_mixed_nomenclature_options(p) -> None:
    """The double lock of D-038, shared by ``grnbench prep`` and ``grnbench run``."""
    p.add_argument("--allow-mixed-nomenclature", action="store_true",
                   help="go on with a sample that mixes species (refused by default, "
                        "not advised); needs --mixed-nomenclature-reason too (D-038)")
    p.add_argument("--mixed-nomenclature-reason", default=None, metavar="TEXT",
                   help="why the mixed sample is still usable (at least 15 characters, not a placeholder); "
                        "recorded in manifest.json, report.md and the diagnostics; needs "
                        "--allow-mixed-nomenclature too (D-038)")


def print_override(manifest: dict) -> None:
    """The terminal lines of an accepted mixed-nomenclature override (D-038) and of a run forced past failed QC
    gates, on stderr; nothing otherwise."""
    from grnbench.context import override_warning
    from grnbench.report import forced_gates, forced_gates_sentence
    block = (manifest or {}).get("nomenclature_override")
    if block:
        print(f"\n[{override_warning(block)}]", file=sys.stderr)
    forced = forced_gates(manifest)
    if forced:
        print(f"\n[{forced_gates_sentence(forced)}]", file=sys.stderr)


def option_problems(args: argparse.Namespace) -> list[str]:
    """Options that would be ignored, or fail deep inside scanpy/sklearn in their words, not ours."""
    out = []
    if (args.subset_key is None) != (args.subset_value is None):
        given, missing = (("--subset-key", "--subset-value") if args.subset_value is None
                          else ("--subset-value", "--subset-key"))
        out.append(f"{given} needs {missing} as well (the obs column and the value to keep); on its own it "
                   "would process the whole dataset or look for the value None")
    if args.goal == "pooled" and args.subset_key is not None:
        out.append("--goal pooled cannot be combined with --subset-key/--subset-value; "
                   "use --goal per_cell_type for a context-specific network")
    if args.goal == "per_cell_type" and args.subset_key is None:
        out.append("--goal per_cell_type needs --subset-key and --subset-value in grnbench prep; "
                   "the planner/interface discovers and executes all eligible cell types")
    for flag, value in (("--n-hvg", args.n_hvg), ("--subsample-cells", args.subsample_cells),
                        ("--cells-per-metacell", args.cells_per_metacell)):
        if isinstance(value, int) and value < 1:
            out.append(f"{flag} must be at least 1 (got {value})")
    for flag, value in (("--min-genes-per-cell", args.min_genes_per_cell),
                        ("--min-cells-per-gene", args.min_cells_per_gene)):
        if value is not None and value < 0:
            out.append(f"{flag} cannot be negative (got {value})")
    if args.identifier_mapping != "keep" and args.species is None:
        out.append(f"--identifier-mapping {args.identifier_mapping} needs --species (human or mouse): the "
                   "official gene names come from HGNC for human and MGI for mouse")
    if args.identifier_mapping == "keep" and (args.species is not None or args.nomenclature is not None):
        out.append("--species and --nomenclature only apply with --identifier-mapping ensembl_to_symbol "
                   "or official_symbols; with 'keep' the names stay as loaded")
    if args.identifier_mapping == "keep" and args.override_species_check is not None:
        out.append("--override-species-check only applies with --identifier-mapping ensembl_to_symbol or "
                   "official_symbols; with 'keep' no name changes and no organism is checked")
    elif args.override_species_check is not None and not args.override_species_check.strip():
        out.append("--override-species-check needs the reason the requested --species is right")
    if args.max_doublet_rate is not None and not 0 <= args.max_doublet_rate <= 1:
        out.append(f"--max-doublet-rate is a fraction between 0 and 1 (0.2 = 20%); got {args.max_doublet_rate}")
    if args.subsample_mode is not None and args.subsample_cells is None:
        out.append("--subsample-mode needs --subsample-cells")
    if (args.subsample_mode == "stratified"
            and not (args.stratify_key or args.group_key or args.label_key)):
        out.append("--subsample-mode stratified needs --stratify-key, --group-key or --label-key")
    default = Thresholds()
    warn = default.mito_warn if args.mito_warn is None else args.mito_warn
    fail = default.mito_fail if args.mito_fail is None else args.mito_fail
    if warn > fail:
        out.append(f"--mito-warn ({warn:g}) is above --mito-fail ({fail:g}): the warning level must not "
                   "exceed the failure level")
    from grnbench.context import override_problem
    lock = override_problem(args.allow_mixed_nomenclature, args.mixed_nomenclature_reason)
    if lock:
        out.append(lock)
    return out


def resolve_cli_goal(args: argparse.Namespace) -> str:
    """Compatibility for old explicit-subset commands; every new run records the result."""
    if args.goal is not None:
        return args.goal
    return "per_cell_type" if args.subset_key is not None else "pooled"


def main(argv: list[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)

    if args.list_strategies:
        for s in list_strategies():
            status = "available" if s["available"] else f"UNAVAILABLE ({s['unavailable_reason']})"
            print(f"{s['name']:20s} {status:45s} {s['description']}")
        return 0

    if not args.data or not args.out:
        print("error: both DATA and --out are required (or use --list-strategies)",
              file=sys.stderr)
        return 1

    args.goal = resolve_cli_goal(args)
    problems = option_problems(args)
    if problems:
        for line in problems:
            print(f"error: {line}", file=sys.stderr)
        return 1

    # `x or default` would treat an explicit 0 as falsy and silently revert to
    # the default (200 / 3) - exactly the case a user passing 0 to disable a
    # filter needs honoured, not ignored. Only `None` means "not given".
    overrides = {k: v for k, v in {
        "min_genes_per_cell": args.min_genes_per_cell,
        "min_cells_per_gene": args.min_cells_per_gene,
        "doublet_rate_max": args.max_doublet_rate,
        "max_genes_per_cell": args.max_genes_per_cell,
        "max_counts_per_cell": args.max_counts_per_cell,
        "max_pct_mito_cell": args.max_pct_mito,
        "mito_warn": args.mito_warn,
        "mito_fail": args.mito_fail,
    }.items() if v is not None}
    thresholds = Thresholds(**overrides) if overrides else None

    output_claimed = False

    def write_failure(exc, category=None):
        """Write only into the empty directory created for this failed attempt."""
        if not output_claimed:
            return
        from grnbench.diagnostics import context_label, failed_prep_document, try_write_diagnostics
        try_write_diagnostics(
            Path(args.out) / "diagnostics.json",
            failed_prep_document,
            exc,
            choices=vars(args),
            context=context_label(subset_key=args.subset_key, subset_value=args.subset_value),
            category=category,
            sensitive_values=(args.data, args.out, args.tf_list, args.label_mapping,
                              args.gene_mapping, args.per_batch_bounds, args.nomenclature),
        )

    try:
        # Claim the output before any work.  This makes it explicit whether a
        # later failure belongs to this attempt; a pre-existing run must never
        # gain a diagnostic from a command that was refused at the boundary.
        require_empty_output(args.out)
        output_claimed = True
        res = run_prep(
            args.data, args.out,
            goal=args.goal,
            strategy=args.strategy,
            tf_list=(load_tf_list(args.tf_list) if args.tf_list else None),
            n_hvg=args.n_hvg,
            group_key=args.group_key,
            label_key=args.label_key,
            label_mapping=(load_label_mapping(args.label_mapping)
                           if args.label_mapping else None),
            gene_mapping_path=args.gene_mapping,
            stratify_key=args.stratify_key,
            batch_key=args.batch_key,
            min_group_cells=args.min_group_cells,
            downcast=not args.no_downcast,
            thresholds=thresholds,
            subsample_cells=args.subsample_cells,
            subsample_mode=args.subsample_mode,
            orientation=args.orientation,
            drop_doublets=args.drop_doublets,
            force=args.force,
            seed=args.seed,
            subset_key=args.subset_key,
            subset_value=args.subset_value,
            exclude_qc_genes=args.exclude_qc_genes,
            cell_calling=args.cell_calling,
            per_batch_bounds=(json.loads(Path(args.per_batch_bounds).read_text(encoding="utf-8"))
                              if args.per_batch_bounds else None),
            cells_per_metacell=args.cells_per_metacell,
            allow_mixed_nomenclature=args.allow_mixed_nomenclature,
            mixed_nomenclature_reason=args.mixed_nomenclature_reason,
            identifier_mapping=args.identifier_mapping,
            species=args.species,
            nomenclature_dir=args.nomenclature,
            override_species_check=args.override_species_check,
        )
    except PrepError as e:
        gate = str(e).startswith("QC gate failure")
        write_failure(e, "qc_gate" if gate else "prep_refused")
        print(f"[{'QC GATE FAILURE' if gate else 'PREP REFUSED'}] {e}", file=sys.stderr)
        if gate:
            print("(re-run with --force to proceed anyway)", file=sys.stderr)
        return 2 if gate else 1         # the module docstring's contract: 2 means a QC gate failed, nothing else
    except Exception as e:  # noqa: BLE001 - CLI boundary
        write_failure(f"{type(e).__name__}: {e}", "prep_error")
        print(f"[ERROR] {type(e).__name__}: {e}", file=sys.stderr)
        return 1

    print(f"\nGRN-Bench prep complete - strategy: {res.strategy}")
    auto = res.manifest.get("n_hvg_auto")
    if auto:            # what --n-hvg auto resolved to, and why (D-035); also a step in report.md
        print(auto["note"])
    print("\nQC gates:")
    for g in res.manifest["qc"]["gates"]:
        print(f"  [{g['status'].upper():4s}] {g['name']:24s} {g['detail']}")
    notes = res.manifest.get("warnings") or []
    if notes:      # low TF coverage, organism and identifier hints, merged duplicate genes ... were only in the files
        print("\nWarnings:")
        for w in notes:
            print(f"  ! {w}")
    print("\nRecommendations:")
    for r in res.manifest["recommendations"]:
        marker = "*" if r["strategy"] == res.strategy else " "
        print(f" {marker} {r['rank']}. {r['strategy']:18s} {r['reason']}")
    print(f"\nOutputs:\n  {res.processed_path}\n  {res.manifest_path}\n"
          f"  {res.diagnostics_path}\n  {res.report_path}")
    print_override(res.manifest)          # D-038: last, so it is the line a terminal still shows
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
