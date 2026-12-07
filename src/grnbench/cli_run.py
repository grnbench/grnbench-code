"""grnbench run — the whole loop in one command.

    grnbench run --data d.h5ad --out runs/2026-09-05 --tf-list tfs.txt \\
                 --methods genie3,grnboost2,my-model --plugin my_model.json \\
                 --gold dorotheaABC --n-hvg 3000

Stages, each writing into its own subdirectory of ``--out``:

    prep/   processed.h5ad, qc_metrics.json, manifest.json, report.md
    infer/  <method>.edges.tsv.gz, inference_manifest.json
    eval/   eval_report.{json,md,html}

Every stage is the *same code* the standalone CLIs run, so a one-command run and
three separate runs produce identical artifacts. Stages are skipped explicitly
(never silently): no ``--gold`` means no evaluation, and the reason is printed
and recorded in ``run_manifest.json``. When some methods fail and others finish, the
finished edge lists are still evaluated; the run is recorded as ``partial_failure``,
names the failed methods in its ``infer`` stage and exits non-zero.
"""
from __future__ import annotations

import argparse
import sys
from datetime import datetime, timezone
from pathlib import Path

from grnbench.report import thread_count


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="grnbench run",
        description="Preprocess, infer and evaluate in one command.")
    p.add_argument("--data", required=True,
                   help="input dataset (.h5ad/.csv/.tsv/.loom/10x dir/10x .h5)")
    p.add_argument("--out", required=True, help="run directory (created)")
    p.add_argument("--tf-list", default=None, help="TF symbol list (.txt/.csv/.tsv)")

    from grnbench.cli import N_HVG_HELP, n_hvg_value
    from grnbench.goals import GOALS

    prep = p.add_argument_group("preprocessing")
    prep.add_argument("--goal", choices=GOALS, default=None,
                      help="scientific target; per_cell_type requires one explicit subset in this low-level command")
    prep.add_argument("--strategy", default="auto")
    prep.add_argument("--n-hvg", type=n_hvg_value, default="auto", metavar="auto|all|N",
                      help=N_HVG_HELP + "; always passed to the prep stage explicitly")
    prep.add_argument("--group-key", default=None)
    prep.add_argument("--label-key", default=None)
    prep.add_argument("--label-mapping", default=None)
    prep.add_argument("--gene-mapping", default=None,
                      help="two-column id -> symbol table for preprocessing")
    prep.add_argument("--stratify-key", default=None)
    prep.add_argument("--batch-key", default=None)
    prep.add_argument("--subset-key", default=None)
    prep.add_argument("--subset-value", default=None)
    prep.add_argument("--min-group-cells", type=int, default=None)
    prep.add_argument("--subsample-cells", type=int, default=None)
    prep.add_argument("--subsample-mode", choices=["random", "stratified"], default=None)
    prep.add_argument("--orientation", default="auto",
                      choices=["auto", "genes_x_cells", "cells_x_genes"],
                      help="CSV/TSV layout; 'auto' refuses to guess "
                           "when the axes are ambiguous")
    prep.add_argument("--no-downcast", action="store_true")
    prep.add_argument("--drop-doublets", action="store_true")
    prep.add_argument("--max-doublet-rate", type=float, default=None)
    prep.add_argument("--min-genes-per-cell", type=int, default=None)
    prep.add_argument("--min-cells-per-gene", type=int, default=None)
    prep.add_argument("--max-genes-per-cell", type=int, default=None,
                      help="drop cells with more detected genes (as in prep)")
    prep.add_argument("--max-counts-per-cell", type=float, default=None, help="drop cells with a larger library")
    prep.add_argument("--max-pct-mito", type=float, default=None,
                      help="drop cells whose mitochondrial fraction (%%) is higher (as in prep)")
    prep.add_argument("--force", action="store_true",
                      help="proceed past QC gate failures (recorded in the manifest)")
    from grnbench.cli import add_mixed_nomenclature_options
    add_mixed_nomenclature_options(prep)
    prep.add_argument("--identifier-mapping", default=None,
                      choices=["keep", "ensembl_to_symbol", "official_symbols"],
                      help="gene names (D-030): keep, map Ensembl IDs, or official HGNC/MGI symbols "
                           "(the gold then takes them from the same snapshot)")
    prep.add_argument("--species", default=None, choices=["human", "mouse"])
    prep.add_argument("--nomenclature", default=None, metavar="DIR",
                      help="nomenclature snapshot folder (default: $GRNBENCH_NOMENCLATURE_DIR)")
    prep.add_argument("--override-species-check", default=None, metavar="REASON",
                      help="map the names with --species although the data name another organism; "
                           "REASON is recorded")

    inf = p.add_argument_group("inference")
    inf.add_argument("--methods", default="available",
                     help="comma-separated names, 'available' (default set) or 'all'")
    inf.add_argument("--plugin", action="append", default=None, metavar="SPEC",
                     help="custom model spec file or 'module:Attribute' (repeatable)")
    inf.add_argument("--threads", type=thread_count, default=4,
                     help="CPU budget (>= 1) for random_forest, extra_trees, GENIE3, GRNBoost2 and ARACNe3; default 4, not every core; also used by the stability re-runs")

    ev = p.add_argument_group("evaluation")
    ev.add_argument("--gold", default=None,
                    help="gold pairs file or dorothea<levels> spec; omit to skip eval")
    from grnbench.cli_eval import positive_int
    ev.add_argument("--top-k", type=positive_int, default=None)
    ev.add_argument("--n-nulls", type=int, default=50,
                    help="number of null rankings behind the null p-values (default: 50); "
                         "with --null-mode degree no p-value is reported, whatever this number is")
    ev.add_argument("--null-mode", choices=["degree", "random", "regulator"], default="random",
                    help="what the null keeps (default: random). random and regulator take milliseconds per draw. "
                         "'degree' keeps every gene's number of links: a diagnostic with no p-value, about 17 s per "
                         "draw on the small demo, and on a complete TF x gene list it can fail to produce any draw "
                         "(the report then shows n_nulls_used 0); give it a small --n-nulls, 1 to 5")
    ev.add_argument("--skip-nulls", action="store_true")
    ev.add_argument("--overlap-k", type=positive_int, default=1000)
    ev.add_argument("--stability", action="store_true",
                    help="re-run each method on cell subsamples (slow, worth it)")
    ev.add_argument("--stability-n", type=int, default=5)
    ev.add_argument("--stability-frac", type=float, default=0.8)
    ev.add_argument("--stability-top-k", type=int, default=100)
    ev.add_argument("--no-html", action="store_true")

    p.add_argument("--seed", type=int, default=42)
    return p


def _opt(flag: str, value) -> list[str]:
    return [] if value is None else [flag, str(value)]


_EVAL_ONLY = ["top_k", "n_nulls", "null_mode", "skip_nulls", "overlap_k", "stability", "stability_n",
              "stability_frac", "stability_top_k", "no_html"]
_STABILITY_ONLY = ["stability_n", "stability_frac", "stability_top_k"]


def _validate_cheap_options(args) -> str | None:
    """Everything that can be checked in milliseconds, before the prep stage starts; None when fine."""
    if args.stability:
        if not 0 < args.stability_frac <= 1:
            return "--stability-frac must be in (0, 1]"
        if args.stability_n < 2:
            return "--stability-n must be at least 2"
        if args.stability_top_k < 1:
            return "--stability-top-k must be at least 1"
    from grnbench.infer import MethodError, list_methods
    from grnbench.plugins import register_plugins
    try:
        register_plugins(args.plugin)     # idempotent: the infer and eval stages register the same files again
    except MethodError as e:
        return f"[PLUGIN ERROR] {e}"
    if args.methods not in ("available", "all"):
        known = {m["name"] for m in list_methods()}
        unknown = [m.strip() for m in args.methods.split(",") if m.strip() and m.strip() not in known]
        if unknown:
            return (f"--methods: {', '.join(unknown)} not registered "
                    f"(registered: {', '.join(sorted(known))}; add a custom model with --plugin)")
    return None


def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    from grnbench.cli_eval import ignored_flags
    raw = list(argv if argv is not None else sys.argv[1:])
    if not args.gold:
        names = _EVAL_ONLY
    elif not args.stability:
        names = _STABILITY_ONLY
    else:
        names = []
    ignored = ignored_flags(parser, args, raw, [(n, "--" + n.replace("_", "-")) for n in names])
    if ignored:
        why = "--gold was not given, so nothing is scored" if not args.gold else "--stability was not given"
        print(f"[IGNORED] {', '.join(ignored)}: {why}", file=sys.stderr)
    if (args.subset_key is None) != (args.subset_value is None):
        print("[GOAL ERROR] --subset-key and --subset-value must be given together", file=sys.stderr)
        return 1
    if args.goal is None:
        args.goal = "per_cell_type" if args.subset_key is not None else "pooled"
    if args.goal == "pooled" and args.subset_key is not None:
        print("[GOAL ERROR] --goal pooled cannot use a context subset", file=sys.stderr)
        return 1
    if args.goal == "per_cell_type" and args.subset_key is None:
        print("[GOAL ERROR] --goal per_cell_type requires --subset-key and --subset-value; "
              "the planner/interface discovers all eligible contexts", file=sys.stderr)
        return 1
    if args.gold and not Path(args.gold).exists() and not str(args.gold).lower().startswith("dorothea"):
        # the evaluation is the last stage: a typo here used to surface after hours of preprocessing and inference
        print(f"[GOLD ERROR] gold standard '{args.gold}': not a file and not a dorothea* spec "
              "(checked before any work starts)", file=sys.stderr)
        return 1
    from grnbench.context import override_problem
    lock = override_problem(args.allow_mixed_nomenclature, args.mixed_nomenclature_reason)
    if lock:                        # D-038: half a lock is refused before any work starts
        print(f"error: {lock}", file=sys.stderr)
        return 1
    problem = _validate_cheap_options(args)
    if problem:
        print(problem if problem.startswith("[") else f"[OPTION ERROR] {problem}", file=sys.stderr)
        return 1
    from grnbench.report import require_empty_output
    try:
        require_empty_output(args.out)
    except ValueError as e:
        print(str(e), file=sys.stderr)
        return 1
    except OSError as e:
        print(f"Output directory must be a folder: {args.out} ({e})", file=sys.stderr)
        return 1
    out = Path(args.out)
    prep_dir, infer_dir, eval_dir = out / "prep", out / "infer", out / "eval"
    started = datetime.now(timezone.utc).isoformat(timespec="seconds")
    stages: list[dict] = []

    # -- 1. preprocess ------------------------------------------------------- #
    print("=" * 62)
    print("[1/3] preprocessing")
    print("=" * 62)
    from grnbench.cli import main as prep_main
    prep_argv = [
        args.data, "--out", str(prep_dir), "--strategy", args.strategy,
        "--goal", args.goal,
        "--seed", str(args.seed),
        *_opt("--tf-list", args.tf_list), *_opt("--n-hvg", args.n_hvg),
        *_opt("--group-key", args.group_key), *_opt("--label-key", args.label_key),
        *_opt("--label-mapping", args.label_mapping),
        *_opt("--gene-mapping", args.gene_mapping),
        *_opt("--stratify-key", args.stratify_key),
        *_opt("--batch-key", args.batch_key),
        *_opt("--subset-key", args.subset_key),
        *_opt("--subset-value", args.subset_value),
        *_opt("--min-group-cells", args.min_group_cells),
        *_opt("--subsample-cells", args.subsample_cells),
        *_opt("--subsample-mode", args.subsample_mode),
        *_opt("--orientation", args.orientation),
        *_opt("--min-genes-per-cell", args.min_genes_per_cell),
        *_opt("--min-cells-per-gene", args.min_cells_per_gene),
        *_opt("--max-genes-per-cell", args.max_genes_per_cell),
        *_opt("--max-counts-per-cell", args.max_counts_per_cell),
        *_opt("--max-pct-mito", args.max_pct_mito),
        *_opt("--max-doublet-rate", args.max_doublet_rate),
        *(["--no-downcast"] if args.no_downcast else []),
        *(["--drop-doublets"] if args.drop_doublets else []),
        *(["--force"] if args.force else []),
        *(["--allow-mixed-nomenclature"] if args.allow_mixed_nomenclature else []),
        *_opt("--mixed-nomenclature-reason", args.mixed_nomenclature_reason),
        *_opt("--identifier-mapping", args.identifier_mapping),
        *_opt("--species", args.species), *_opt("--nomenclature", args.nomenclature),
        *_opt("--override-species-check", args.override_species_check),
    ]
    rc = prep_main(prep_argv)
    stages.append({"stage": "prep", "exit_code": rc, "out_dir": str(prep_dir)})
    if rc != 0:
        _write_manifest(out, args, started, stages, "prep failed")
        print("\n[ABORT] preprocessing failed; nothing downstream was run.",
              file=sys.stderr)
        return rc

    processed = prep_dir / "processed.h5ad"

    # -- 2. infer ------------------------------------------------------------ #
    print("\n" + "=" * 62)
    print("[2/3] inference")
    print("=" * 62)
    from grnbench.cli_infer import main as infer_main
    infer_argv = [
        str(processed), "--out", str(infer_dir), "--methods", args.methods,
        "--seed", str(args.seed), "--threads", str(args.threads),
        # deliberately NOT --assume-normalized: prepare_adata inspects the matrix,
        # so cpm_log1p/pearson_residuals output passes through untouched while a
        # raw_counts strategy still gets normalized before tree/correlation methods
        *_opt("--tf-list", args.tf_list),
    ]
    for spec in args.plugin or []:
        infer_argv += ["--plugin", spec]
    infer_rc = rc = infer_main(infer_argv)
    stages.append({"stage": "infer", "exit_code": rc, "out_dir": str(infer_dir)})
    finished, failed = _partial_inference(infer_dir) if rc != 0 else ([], {})
    if rc != 0 and not finished:
        _write_manifest(out, args, started, stages, "inference failed")
        print("\n[ABORT] inference failed; evaluation skipped.", file=sys.stderr)
        return rc
    if failed:      # issue 313: one failed method does not throw away the others' edge lists
        stages[-1]["failed_methods"] = failed
        print(f"\n[PARTIAL] {len(failed)} method(s) failed ({', '.join(sorted(failed))}); "
              f"continuing with the {len(finished)} that ran.", file=sys.stderr)

    edge_files = finished or sorted(str(p) for p in infer_dir.glob("*.edges.tsv.gz"))
    if not edge_files:
        stages.append({"stage": "eval", "skipped": "no edge lists were produced"})
        _write_manifest(out, args, started, stages, "no edges")
        print("\n[ABORT] no method produced an edge list.", file=sys.stderr)
        return 1

    # -- 3. evaluate --------------------------------------------------------- #
    print("\n" + "=" * 62)
    print("[3/3] evaluation")
    print("=" * 62)
    if not args.gold:
        reason = "no --gold given: inference artifacts written, scoring skipped"
        stages.append({"stage": "eval", "skipped": reason})
        print(reason)
        _write_manifest(out, args, started, stages, "partial_failure" if failed else "ok (eval skipped)")
        _summary(out, prep_dir, infer_dir, None, edge_files, failed)
        return infer_rc

    from grnbench.cli_eval import main as eval_main
    from grnbench.diagnostics import run_document, try_write_diagnostics
    diagnostic_path = try_write_diagnostics(
        out / "diagnostics.json", run_document, out, outcome="partial", stages=stages)
    eval_argv = [
        *edge_files, "--gold", args.gold, "--out", str(eval_dir),
        "--universe", str(infer_dir / 'candidate_universe.tsv.gz'),
        "--n-nulls", str(args.n_nulls), "--null-mode", args.null_mode,
        "--overlap-k", str(args.overlap_k), "--seed", str(args.seed),
        "--prep-manifest", str(prep_dir / "manifest.json"),
        *_opt("--nomenclature", args.nomenclature),
        "--defer-report-output",
        *(["--diagnostics", str(diagnostic_path)] if diagnostic_path else []),
        *_opt("--top-k", args.top_k),
        *(["--skip-nulls"] if args.skip_nulls else []),
        *(["--no-html"] if args.no_html else []),
    ]
    for spec in args.plugin or []:
        eval_argv += ["--plugin", spec]
    if args.stability:
        eval_argv += [
            "--stability-data", str(processed),
            "--stability-n", str(args.stability_n),
            "--stability-frac", str(args.stability_frac),
            "--stability-top-k", str(args.stability_top_k),
            "--threads", str(args.threads),
            *_opt("--stability-tf-list", args.tf_list),
        ]
    try:
        rc = eval_main(eval_argv)
    except Exception as e:  # noqa: BLE001 - CLI boundary: leave a failed manifest, not 'partial' forever
        print(f"[ERROR] evaluation crashed: {type(e).__name__}: {e}", file=sys.stderr)
        rc = 1
    stages.append({"stage": "eval", "exit_code": rc, "out_dir": str(eval_dir)})
    status = "eval failed" if rc != 0 else "partial_failure" if failed else "ok"
    _write_manifest(out, args, started, stages, status)
    outputs = _refresh_evaluation_reports(out, prep_dir, eval_dir, html=not args.no_html)
    if outputs:
        print((eval_dir / "eval_report.md").read_text(encoding="utf-8"))
        print("\noutputs: " + " , ".join(str(path) for path in outputs))
    if rc == 0:
        _summary(out, prep_dir, infer_dir, eval_dir, edge_files, failed)
    return rc or infer_rc


def _partial_inference(infer_dir: Path) -> tuple[list[str], dict[str, str]]:
    """The finished edge lists and the failed methods of an inference that ended ``partial_failure``;
    two empty values for any other outcome."""
    import json
    try:
        manifest = json.loads((infer_dir / "inference_manifest.json").read_text(encoding="utf-8"))
        if manifest["status"] != "partial_failure":
            return [], {}
        done = {Path(run["edges_file"]).name for run in manifest["runs"].values()}
        failed = dict(manifest["errors"])
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return [], {}
    return sorted(str(p) for p in infer_dir.glob("*.edges.tsv.gz") if p.name in done), failed


def _write_manifest(out: Path, args, started: str, stages: list[dict],
                    status: str) -> None:
    from grnbench.report import environment_block, write_json
    out.mkdir(parents=True, exist_ok=True)
    write_json(out / "run_manifest.json", {
        "grnbench_run": True,
        "started_utc": started,
        "finished_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "status": status,
        "args": vars(args),
        "stages": stages,
        "environment": environment_block(),
    })
    from grnbench.diagnostics import run_document, try_write_diagnostics
    try_write_diagnostics(out / "diagnostics.json", run_document,
                          out, outcome=status, stages=stages)


def _summary(out: Path, prep_dir: Path, infer_dir: Path,
             eval_dir: Path | None, edge_files: list[str], failed: dict | None = None) -> None:
    print("\n" + "=" * 62)
    print(f"run {'finished with failed methods' if failed else 'complete'} -> {out}")
    print("=" * 62)
    print(f"  prep    {prep_dir / 'report.md'}")
    print(f"  infer   {len(edge_files)} edge list(s) in {infer_dir}")
    if failed:
        print(f"  failed: {', '.join(sorted(failed))} (see {infer_dir / 'inference_manifest.json'})")
    if eval_dir is not None:
        html = eval_dir / "eval_report.html"
        print(f"  eval    {eval_dir / 'eval_report.md'}")
        if html.exists():
            print(f"  report  {html}")
    print(f"  manifest {out / 'run_manifest.json'}")
    import json
    from grnbench.cli import print_override
    manifest = prep_dir / "manifest.json"
    if manifest.exists():           # D-038: the override again at the end of the whole run
        print_override(json.loads(manifest.read_text(encoding="utf-8")))


def _refresh_evaluation_reports(out: Path, prep_dir: Path, eval_dir: Path,
                                *, html: bool) -> list[Path]:
    """Regenerate static reports after the final root diagnostic exists.

    ``grnbench-eval`` finishes before the one-shot run knows its terminal
    outcome.  The score JSON is unchanged; only Markdown/HTML are rendered
    again from that JSON and the final portable diagnostic.
    """
    import json

    report_path = eval_dir / "eval_report.json"
    if not report_path.exists():
        return []
    from grnbench.cli_eval import write_evaluation_reports
    from grnbench.diagnostics import read_diagnostics
    from grnbench.report import file_fingerprint

    report = json.loads(report_path.read_text(encoding="utf-8"))
    prep_path = prep_dir / "manifest.json"
    prep = json.loads(prep_path.read_text(encoding="utf-8")) if prep_path.exists() else None
    diagnostic_path = out / "diagnostics.json"
    diagnostics = read_diagnostics(diagnostic_path)
    if diagnostics is not None:
        diagnostic_fingerprint = file_fingerprint(diagnostic_path)
        diagnostic_fingerprint["path"] = diagnostic_path.name
        report.setdefault("provenance", {}).setdefault("additional_inputs", {})[
            "diagnostics"] = diagnostic_fingerprint
    return write_evaluation_reports(report, eval_dir, prep_manifest=prep,
                                    diagnostics=diagnostics, html=html)


if __name__ == "__main__":
    raise SystemExit(main())
