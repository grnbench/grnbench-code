"""D-030 name convergence on or off: the motif-prior lift of Pearson on C6's human datasets (exploratory).

EXP-20261031-LM-1 (issue #107). Condition 2 of LM's agreement to D-030: before any confirmatory run
turns convergence on, measure what it does to the motif lift, with everything else held fixed.

Reads the ``--keep-artifacts`` tree of EXP-20261002-LM-1 (C6) and never writes into it. Per human
dataset, both arms (auto, baseline) and every kept context, ``real_bench.score_models`` scores
``pearson_signed`` and ``pearson_motif`` on the kept ``processed.h5ad`` (the cells and the
evaluation edges of the run), through ``motif_sensitivity.registered_rescore``. One variable changes:

  off   no snapshot: names as the data, CollecTRI and cisTarget carry them (the registered matching).
  on    ``GRNBENCH_NOMENCLATURE_DIR`` set: the kept matrix renamed by ``Nomenclature.apply_to_adata``,
        the evaluation edges and the TF list renamed by the same snapshot (names the matrix kept
        stay as given), and cisTarget matched through it.
  null  the ``on`` harness (matrix copied and rewritten) with no snapshot: must equal ``off`` exactly.

Each arm runs in its own process (``run --arm``), so no cache crosses arms.

    python benchmarks/d030_onoff.py run --arm off --run RUN_DIR --committed RESULTS_DIR --out OUT
    python benchmarks/d030_onoff.py report --out OUT --committed RESULTS_DIR [--species mouse]
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import motif_sensitivity as ms  # noqa: E402

MODELS = ["pearson_signed", "pearson_motif"]
ARMS_D030 = ("off", "on", "null")
MARGIN = 0.01          # section 1: 5% of C6's Pearson lift (+0.20)


def tasks_of(committed: Path, species: str) -> list[str]:
    rows = pd.read_csv(committed / "all_rows_real.csv")
    return sorted(rows.loc[rows["got_organism"] == species, "task"])


def copy_tree(tdir: Path, dst: Path, nom) -> list[str]:
    """The kept contexts of both arms, rewritten to ``dst`` (renamed by ``nom`` unless None);
    returns the names a matrix kept although the snapshot would rename them."""
    import anndata as ad
    from grnbench import nomenclature as nm
    blocked: set[str] = set()
    for arm in ms.ARMS:
        for cdir in ms.ctx_dirs(tdir, arm):
            out = dst / arm / cdir.name
            out.mkdir(parents=True)
            if (cdir / "context.json").exists():
                shutil.copy2(cdir / "context.json", out / "context.json")
            adata = ad.read_h5ad(cdir / "processed.h5ad")
            if nom is not None:
                adata, audit = nom.apply_to_adata(adata)
                blocked.update(nm.blocked_names(audit))
            adata.write_h5ad(out / "processed.h5ad")
    return sorted(blocked)


def cis_coverage(tdir: Path, tfs: list[str], species: str) -> dict:
    """Genes of the auto arm's first context present in the cisTarget rankings (positive control)."""
    import anndata as ad
    from grnbench.infer.cistarget import motif_ranks
    ctx = ms.ctx_dirs(tdir, "auto")[0]
    genes = list(map(str, ad.read_h5ad(ctx / "processed.h5ad", backed="r").var_names))
    frame = motif_ranks(tfs[:1], genes, species)
    cov = frame.attrs["motif_coverage"]
    return {k: cov[k] for k in ("genes_total", "genes_in_db")}


def run_task(task: str, arm: str, run_dir: Path, species: str) -> dict:
    from grnbench import nomenclature as nm
    from grnbench.autoprep import resolve_strategy
    tdir = run_dir / "artifacts" / task
    sel, ev = ms.read_pairs(tdir / "reference_selection.tsv"), ms.read_pairs(tdir / "reference_evaluation.tsv")
    tfs = sorted(set(sel["source"]) | set(ev["source"]))
    eval_pairs = set(zip(ev["source"], ev["target"]))
    decisions = json.loads((tdir / "decisions.json").read_text(encoding="utf-8"))
    strategies = {a: resolve_strategy(decisions["chosen_plans"][a]["choices"])[0] for a in ms.ARMS}
    nom = nm.get(species) if arm == "on" else None
    if arm == "on" and nom is None:
        raise SystemExit(f"arm on needs {nm.ENV_DIR}")
    row = {"task": task, "arm": arm, "n_eval_in": len(eval_pairs), "n_tfs_in": len(tfs)}
    work = Path(tempfile.mkdtemp(prefix="d030_"))
    try:
        tree = tdir
        if arm != "off":
            tree = work / "tree"
            blocked = copy_tree(tdir, tree, nom)
            if nom is not None:
                eval_pairs, audit = nm.converge_pairs(eval_pairs, nom, keep=blocked)
                tfs, _ = nom.harmonize_list(tfs, keep=blocked)
                row.update(n_blocked=len(blocked), n_eval_renamed=audit["n_renamed"])
        row["n_eval"], row["n_tfs"] = len(eval_pairs), len(tfs)
        row.update(cis_coverage(tree, tfs, species))
        scores, _ = ms.registered_rescore(tree, MODELS, tfs, eval_pairs, strategies, work / "scored")
    finally:
        shutil.rmtree(work, ignore_errors=True)
    errors = {k: v for k, v in scores.items() if k.endswith("_error")}
    if errors:
        raise RuntimeError(f"{task}: {errors}")
    row.update({k: float(v) for k, v in scores.items() if k.endswith(("_auprc_ratio", "_epr"))})
    if nom is not None:
        row["snapshot_sha256"] = {k: v["sha256"] for k, v in nom.provenance["files"].items()}
    return row


def cmd_run(args) -> int:
    if args.arm != "on":
        os.environ.pop("GRNBENCH_NOMENCLATURE_DIR", None)
    out = Path(args.out) / "rows"
    out.mkdir(parents=True, exist_ok=True)
    tasks = tasks_of(Path(args.committed), args.species)
    if args.limit:
        tasks = tasks[:args.limit]
    commit = ms.code_commit()
    clean = commit != "unknown" and not commit.endswith("-dirty")
    for i, task in enumerate(tasks, 1):
        path = out / f"{args.arm}__{task}.json"
        if path.exists():   # a row is reused only when the same clean commit made it (GB's review of #205)
            made_by = json.loads(path.read_text(encoding="utf-8")).get("code_commit")
            if clean and made_by == commit:
                continue
            print(f"[{args.arm}] {task}: row made by {made_by or 'an unrecorded commit'}, rerun at {commit}", flush=True)
        row = run_task(task, args.arm, Path(args.run).expanduser(), args.species)
        row["code_commit"] = commit
        path.write_text(json.dumps(row, indent=1, sort_keys=True) + "\n", encoding="utf-8")
        print(f"[{args.arm}] {i}/{len(tasks)} {task}", flush=True)
    return 0


def lift(df: pd.DataFrame, arm: str, metric: str) -> pd.Series:
    return df[f"m_pearson_motif_{arm}_{metric}"] - df[f"m_pearson_signed_{arm}_{metric}"]


def cmd_report(args) -> int:
    from grnbench.eval.comparison import compare_units
    out = Path(args.out)
    rows = [json.loads(p.read_text(encoding="utf-8")) for p in sorted((out / "rows").glob("*.json"))]
    df = pd.DataFrame(rows)
    df = df[df["task"].isin(tasks_of(Path(args.committed), args.species))]
    by = {a: df[df["arm"] == a].set_index("task").sort_index() for a in ARMS_D030}
    tasks = sorted(set(by["off"].index) & set(by["on"].index))
    off, on = by["off"].loc[tasks], by["on"].loc[tasks]
    lines = [f"# EXP-20261031-LM-1: D-030 convergence on vs off, Pearson motif lift (n = {len(tasks)} {args.species} C6 datasets)",
             ""]
    score_cols = [c for c in off.columns if c.startswith("m_")]
    if len(by["null"]):
        null = by["null"].loc[tasks]
        diff = float(np.nanmax(np.abs(null[score_cols].to_numpy(float) - off[score_cols].to_numpy(float))))
        lines += [f"Null control (harness without snapshot) vs off, max |diff| over every score: {diff:.3g} "
                  f"({'PASS' if diff == 0 else 'FAIL: harness defect, numbers below are not valid'})", ""]
    lines += ["| endpoint | arm | mean off | mean on | on - off [95% CI] | p (on > off) | p (on < off) | "
              "datasets up / down | reading |", "|---|---|---|---|---|---|---|---|---|"]
    for metric in ("auprc_ratio", "epr"):
        for arm in ms.ARMS:
            for name, a, b in ((f"lift {metric}", lift(off, arm, metric), lift(on, arm, metric)),
                               (f"pearson_signed {metric}", off[f"m_pearson_signed_{arm}_{metric}"],
                                on[f"m_pearson_signed_{arm}_{metric}"])):
                ok = a.notna() & b.notna()
                d = (b - a)[ok]
                r = compare_units(pd.DataFrame({"on": b[ok], "off": a[ok]}))["pairs"][0]
                if r["status"] != "estimated":     # every dataset moved by the same amount (often 0)
                    lines.append(f"| {name} | {arm} | {a[ok].mean():+.4f} | {b[ok].mean():+.4f} | "
                                 f"{d.mean():+.4f} (no variance) | | | {int((d > 0).sum())} / "
                                 f"{int((d < 0).sum())} | {r['status']} |")
                    continue
                lo, hi = r["simultaneous_ci"]
                if name == "lift auprc_ratio":   # section 1 registered the margin for this endpoint only
                    reading = ("no change beyond the margin" if -MARGIN < lo and hi < MARGIN else
                               "changes beyond the margin" if (lo > 0 or hi < 0) and abs(d.mean()) >= MARGIN
                               else "inconclusive")
                else:
                    reading = "interval excludes 0" if lo > 0 or hi < 0 else "interval includes 0"
                lines.append(f"| {name} | {arm} | {a[ok].mean():+.4f} | {b[ok].mean():+.4f} | {d.mean():+.4f} "
                             f"[{lo:+.4f}, {hi:+.4f}] | {r['p_a_gt_b']:.3g} | {r['p_b_gt_a']:.3g} | "
                             f"{int((d > 0).sum())} / {int((d < 0).sum())} | {reading} |")
    lines += ["", "Per dataset (auto arm, AUPRC ratio):", "",
              "| dataset | genes in cisTarget off | on | lift off | lift on | on - off | eval edges off | on |",
              "|---|---|---|---|---|---|---|---|"]
    lo_, ln_ = lift(off, "auto", "auprc_ratio"), lift(on, "auto", "auprc_ratio")
    for t in tasks:
        lines.append(f"| {t.split('__', 3)[-1]} | {off.at[t, 'genes_in_db']} | {on.at[t, 'genes_in_db']} | "
                     f"{lo_[t]:+.4f} | {ln_[t]:+.4f} | {ln_[t] - lo_[t]:+.4f} | {off.at[t, 'n_eval']} | {on.at[t, 'n_eval']} |")
    gain = (on["genes_in_db"] - off["genes_in_db"]) / off["genes_in_db"]
    lines += ["", f"Positive control: genes newly in cisTarget, median {100 * gain.median():.1f}% "
              f"(range {100 * gain.min():.1f}-{100 * gain.max():.1f}%) of the genes already in it."]
    if args.committed:
        com = pd.read_csv(Path(args.committed) / "all_rows_real.csv").set_index("task").loc[tasks]
        cols = [c for c in score_cols if c in com.columns]
        gap = float(np.nanmax(np.abs(off[cols].to_numpy(float) - com[cols].to_numpy(float))))
        lines += [f"Context: off at this code vs the committed C6 rows, max |diff| {gap:.3g} (main's #86 changes "
                  "the correlation matrix; not a gate)."]
    (out / ("REPORT.md" if args.species == "human" else f"REPORT_{args.species}.md")).write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    return 0


def cmd_posthoc(args) -> int:
    """Post hoc, descriptive (not in section 1): how often the evaluation half has an edge into the genes that
    convergence brings into cisTarget, against the genes found with or without it. Auto arm, first context."""
    import anndata as ad
    from grnbench import nomenclature as nm
    from grnbench.infer.cistarget import load_rankings, resource_files
    nom = nm.get(args.species)
    if nom is None:
        raise SystemExit(f"posthoc needs {nm.ENV_DIR}")
    dbs, _ = resource_files(args.species)
    rows = []
    for task in tasks_of(Path(args.committed), args.species):
        tdir = Path(args.run).expanduser() / "artifacts" / task
        genes = list(map(str, ad.read_h5ad(ms.ctx_dirs(tdir, "auto")[0] / "processed.h5ad", backed="r").var_names))
        h = nom.harmonize(genes)
        new = dict(zip(genes, h.names))
        off = {new[g] for db in dbs for g in load_rankings(str(db), tuple(genes), None)[1]}
        on = {g for db in dbs for g in load_rankings(str(db), tuple(h.names), nom)[1]}
        ev = ms.read_pairs(tdir / "reference_evaluation.tsv")
        pairs, _ = nm.converge_pairs(set(zip(ev["source"], ev["target"])), nom, keep=nm.blocked_names(h.audit))
        tfs = {s for s, _ in pairs} & set(h.names)
        groups = {"gained": on - off, "both": on & off, "never": set(h.names) - on - off}
        row = {"task": task.split("__", 3)[-1]}
        for k, g in groups.items():
            n_pos = sum(1 for s, t in pairs if s in tfs and t in g)
            row[f"n_{k}"], row[f"rate_{k}"] = len(g), n_pos / max(len(tfs) * len(g), 1)
        rows.append(row)
    df = pd.DataFrame(rows)
    lines = [f"# EXP-20261031-LM-1 post hoc ({args.species}): evaluation edges into the genes convergence brings into "
             "cisTarget", "", "Descriptive, chosen after the result was read (not in section 1). Rate = evaluation "
             "edges into the group / (TFs x genes of the group), auto arm, first context.", "",
             "| dataset | genes gained | rate gained | genes in both | rate both | genes never | rate never |",
             "|---|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['task']} | {r['n_gained']} | {r['rate_gained']:.4f} | {r['n_both']} | {r['rate_both']:.4f} "
                     f"| {r['n_never']} | {r['rate_never']:.4f} |")
    lines += ["", f"Median rate: gained {df['rate_gained'].median():.4f}, both {df['rate_both'].median():.4f}, "
              f"never {df['rate_never'].median():.4f}; gained below both in "
              f"{int((df['rate_gained'] < df['rate_both']).sum())} of {len(df)} datasets."]
    (Path(args.out) / f"POSTHOC_{args.species}.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--arm", choices=ARMS_D030, required=True)
    r.add_argument("--run", required=True, help="kept-artifacts run folder of EXP-20261002-LM-1")
    r.add_argument("--committed", required=True, help="benchmarks/results/EXP-20261002-LM-1")
    r.add_argument("--out", required=True)
    r.add_argument("--limit", type=int, default=0, help="first n datasets only (canary)")
    r.add_argument("--species", choices=("human", "mouse"), default="human")
    c = sub.add_parser("report")
    c.add_argument("--out", required=True)
    c.add_argument("--committed", required=True, help="benchmarks/results/EXP-20261002-LM-1")
    c.add_argument("--species", choices=("human", "mouse"), default="human")
    h = sub.add_parser("posthoc")
    for flag in ("--run", "--committed", "--out"):
        h.add_argument(flag, required=True)
    h.add_argument("--species", choices=("human", "mouse"), default="human")
    args = p.parse_args(argv)
    return {"run": cmd_run, "report": cmd_report, "posthoc": cmd_posthoc}[args.cmd](args)


if __name__ == "__main__":
    raise SystemExit(main())
