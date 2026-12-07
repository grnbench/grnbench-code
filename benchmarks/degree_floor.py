"""EXP-20261105-LM-1: degree floor and per-TF AUPRC ratio on a registered run's kept artifacts.

For every dataset of a registered run kept with ``--keep-artifacts`` (C6 = EXP-20261002-LM-1), on both arms and
every kept context, this scores on the registered universe and evaluation half:

* the six mounted models, refit on the kept ``processed.h5ad`` with the registered code path
  (``run_method``, ``motif_rank_product``, ``evaluate_ranking``);
* the three pair-free degree baselines of ``grnbench.eval.degree`` built from the selection half, and the
  random negative control (D-037);

with the registered pooled AUPRC ratio and EPR, and the per-TF (macro) AUPRC ratio. Dataset values are the mean
over finite contexts, as ``real_bench.score_models``. Gates (record section 1): G1a, a run of this script on a copy
of the code with #86's two hunks reverted (``git show 486c140 -- src/grnbench/infer/classical.py
src/grnbench/infer/correlation.py | git apply -R``) must reproduce the committed Pearson rows within 1e-9; G1b, the main
run on unchanged code within 1e-3 (``--g1-tol``); a dataset failing either is excluded. G2, a refit model enters the
per-TF tests of a dataset only if its pooled AUPRC ratio is within 0.02 of the committed row.

    python benchmarks/degree_floor.py run    --run RUN_DIR --committed benchmarks/results/EXP-20261002-LM-1 --out OUT --jobs 8
    python benchmarks/degree_floor.py report --out OUT --committed benchmarks/results/EXP-20261002-LM-1 --g1a G1A_OUT

``run`` needs ``GRNBENCH_CISTARGET_DIR`` (the ``*_motif`` models). Finished datasets are skipped on a rerun.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from engine_bench import _atomic_json  # noqa: E402
from motif_sensitivity import ctx_dirs, read_pairs  # noqa: E402

EXPERIMENT = "EXP-20261105-LM-1"          # the default; a later record passes its own (--experiment)
ARMS = ("auto", "baseline")
MODELS = ("pearson_signed", "pearson_motif", "grnboost2", "grnboost2_motif", "regdiffusion", "regdiffusion_motif",
          "motif_prior")                                     # a run is scored on those its committed rows hold
CLOSED_FORM = ("pearson_signed", "pearson_motif", "motif_prior")   # G1: no fit, no seed
CONTROLS = ("tf_degree", "target_degree", "degree_product", "random_baseline")
COMPARATOR = "degree_product"                               # Q1: every model against this baseline
MOTIF_PAIRS = (("pearson_motif", "pearson_signed"), ("grnboost2_motif", "grnboost2"),
               ("regdiffusion_motif", "regdiffusion"))     # Q2: the registered motif pairs, on the macro metric
G1_TOL, G2_TOL = 1e-9, 0.02     # G1a exactness (with #86 reverted); the main run passes --g1-tol 1e-3 (G1b)
METRICS = ("auprc_ratio", "epr", "macro_auprc_ratio", "lab_auprc_ratio", "lab_macro_auprc_ratio")


def _mean(values) -> float:
    x = [float(v) for v in values if v is not None and np.isfinite(v)]
    return float(np.mean(x)) if x else float("nan")


def _scores(edges, gi, universe, labelled: set) -> dict:
    """Registered pooled AUPRC ratio and EPR, the per-TF ratio, and both again on the labelled targets only."""
    from grnbench.eval.degree import per_tf_auprc_ratio
    from grnbench.eval.metrics import evaluate_ranking
    r = evaluate_ranking(edges, gi, with_curve=False, universe=universe)
    m = per_tf_auprc_ratio(edges, gi, universe)
    lab_u = universe[universe["target"].str.upper().isin(labelled)]
    lab_e = edges[edges["target"].astype(str).str.upper().isin(labelled)]
    rl = evaluate_ranking(lab_e, gi, with_curve=False, universe=lab_u)
    ml = per_tf_auprc_ratio(lab_e, gi, lab_u)
    return {"auprc_ratio": float(r["auprc_ratio"]), "epr": float(r["epr"]),
            "macro_auprc_ratio": m["macro_auprc_ratio"], "n_tfs": m["n_tfs"],
            "lab_auprc_ratio": float(rl["auprc_ratio"]), "lab_macro_auprc_ratio": ml["macro_auprc_ratio"]}


def committed_models(row: dict) -> tuple[str, ...]:
    """The models a registered row scored (``m_<model>_auto_auprc_ratio``), in MODELS order."""
    return tuple(m for m in MODELS if f"m_{m}_auto_auprc_ratio" in row)


def run_task(task: str, run_dir: Path, committed_dir: Path, models=None, g1_tol: float = G1_TOL,
             experiment: str = EXPERIMENT) -> dict:
    """One dataset -> row: per arm, per method, the context means of every metric, and the gates."""
    import anndata as ad
    from grnbench.autoprep import resolve_strategy
    from grnbench.eval.degree import degree_baselines
    from grnbench.eval.metrics import GoldIndex
    from grnbench.infer import prepare_expression, run_method
    from grnbench.infer.cistarget import motif_rank_product
    from grnbench.infer.random_baseline import random_baseline
    from grnbench.screen import stable_subsample
    from grnbench.tfs import resolve_tf_names
    import real_bench

    committed = json.loads((committed_dir / "rows" / f"{task}.json").read_text(encoding="utf-8"))
    models = tuple(models) if models else committed_models(committed)
    tdir = run_dir / "artifacts" / task
    sel, ev = read_pairs(tdir / "reference_selection.tsv"), read_pairs(tdir / "reference_evaluation.tsv")
    tfs = sorted(set(sel["source"]) | set(ev["source"]))                  # = run_real_task's tfs
    sel_pairs = list(zip(sel["source"], sel["target"]))
    shared = set(sel_pairs) & set(zip(ev["source"], ev["target"]))
    if shared:   # a pair in both halves would let the floor see an evaluation edge (GB's review of #230)
        raise ValueError(f"{task}: {len(shared)} pairs in both reference halves, e.g. {sorted(shared)[:3]}")
    gi = GoldIndex.coerce(set(zip(ev["source"], ev["target"])))
    labelled = {str(t).upper() for t in pd.concat([sel["target"], ev["target"]])}   # targets of any TF, both halves
    decisions = json.loads((tdir / "decisions.json").read_text(encoding="utf-8"))
    row = {"task": task, "experiment": experiment, "status": "completed", "flags": [], "seconds": {},
           "auto_is_baseline": committed.get("auto_candidate") == committed.get("baseline_candidate")}
    for arm in ARMS:
        assume = resolve_strategy(decisions["chosen_plans"][arm]["choices"])[0] != "raw_counts"
        per_ctx: dict[str, list[dict]] = {}
        for cdir in ctx_dirs(tdir, arm):
            adata = ad.read_h5ad(cdir / "processed.h5ad")
            if adata.n_obs > real_bench.MAX_SCORE_CELLS:
                adata = adata[stable_subsample(adata.obs_names, real_bench.MAX_SCORE_CELLS, seed=0)].copy()
            genes = pd.Index(adata.var_names).astype(str)
            sources = resolve_tf_names(genes, tfs)
            universe = pd.DataFrame([(s, g) for s in sources for g in genes if s != g], columns=["source", "target"])
            expr, _ = prepare_expression(adata, assume_normalized=assume)
            cache = {}
            for m in models:
                t0 = time.time()
                base, combiner = real_bench._split_combined(m)
                try:
                    if base not in cache:
                        cache[base], _ = run_method(base, adata, tf_list=tfs, assume_normalized=assume)
                    edges = motif_rank_product(cache[base], expr) if combiner == "_motif" else cache[base]
                    per_ctx.setdefault(m, []).append(_scores(edges, gi, universe, labelled))
                except Exception as exc:  # noqa: BLE001 - recorded per method, as score_models
                    row["flags"].append(f"ERROR {arm}/{cdir.name}/{m}: {type(exc).__name__}: {exc}"[:300])
                row["seconds"][f"{arm}|{m}"] = row["seconds"].get(f"{arm}|{m}", 0.0) + time.time() - t0
            controls = degree_baselines(universe, sel_pairs)
            controls["random_baseline"] = random_baseline(expr, tf_names=tfs).query("source != target")
            for c, edges in controls.items():
                per_ctx.setdefault(c, []).append(_scores(edges, gi, universe, labelled))
        row[arm] = {name: {k: _mean(r[k] for r in recs) for k in METRICS + ("n_tfs",)}
                    for name, recs in per_ctx.items()}
        for m in models:
            for metric in ("auprc_ratio", "epr"):
                mine = row[arm].get(m, {}).get(metric, np.nan)
                theirs = float(committed.get(f"m_{m}_{arm}_{metric}", np.nan))
                d = abs(mine - theirs)
                row.setdefault("gate", {})[f"{m}|{arm}|{metric}"] = None if np.isnan(d) else d
                if m in CLOSED_FORM and not (d <= g1_tol or (np.isnan(mine) and np.isnan(theirs))):
                    row["flags"].append(f"G1 {m}/{arm}/{metric}: |recomputed - committed| = {d}")
            row[arm].setdefault(m, {})["committed_auprc_ratio"] = float(committed.get(f"m_{m}_{arm}_auprc_ratio", np.nan))
            row[arm][m]["committed_epr"] = float(committed.get(f"m_{m}_{arm}_epr", np.nan))
    if any(f.startswith("G1") for f in row["flags"]):
        row["status"] = "excluded"
    return row


def _run_one(args) -> str:
    task, run_dir, committed_dir, out, models, g1_tol, experiment = args
    try:
        row = run_task(task, run_dir, committed_dir, models, g1_tol, experiment)
    except Exception:  # noqa: BLE001 - a crashed dataset is a row, never a silent gap
        row = {"task": task, "experiment": experiment, "status": "error", "flags": [traceback.format_exc()[-2000:]]}
    _atomic_json(out / "rows" / f"{task}.json", row)
    return f"{task}: {row['status']} {row.get('flags', [])[:3]}"


def cmd_run(a) -> int:
    out, run_dir, committed_dir = Path(a.out), Path(a.run).expanduser(), Path(a.committed)
    (out / "rows").mkdir(parents=True, exist_ok=True)
    tasks = sorted(p.stem for p in (committed_dir / "rows").glob("*.json"))
    if a.tasks:
        tasks = [t for t in tasks if t in a.tasks.split(",")]
    todo = [t for t in tasks if not (out / "rows" / f"{t}.json").exists()]
    print(f"{len(tasks)} datasets, {len(todo)} to run", flush=True)
    with ProcessPoolExecutor(max_workers=a.jobs) as pool:
        for msg in pool.map(_run_one, [(t, run_dir, committed_dir, out, tuple(a.models.split(",")) if a.models else None, a.g1_tol, a.experiment)
                                       for t in todo]):
            print(msg, flush=True)
    return 0


# ----------------------------------------------------------------------------- report
def _matrix(rows, arm, metric, names, committed=False) -> pd.DataFrame:
    key = f"committed_{metric}" if committed else metric
    return pd.DataFrame({n: {r["task"]: r[arm].get(n, {}).get(key, np.nan) for r in rows} for n in names})


def _tests(pairs, mat) -> list[dict]:
    from grnbench.eval.comparison import compare_units, holm_adjust
    recs, raw = [], []
    for a, b in pairs:
        pair = mat[[a, b]].dropna()
        if len(pair) < 3:
            recs.append({"a": a, "b": b, "n": len(pair)})
            continue
        res = compare_units(pair)["pairs"][0]
        recs.append({"a": a, "b": b, "n": len(pair), "diff": res["difference"], "ci": res["simultaneous_ci"]})
        raw += [res["p_a_gt_b"], res["p_b_gt_a"]]
    adj, i = holm_adjust(raw) if raw else [], 0
    for r in recs:
        if "diff" in r:
            r["p_a_gt_b_holm"], r["p_b_gt_a_holm"] = adj[i], adj[i + 1]
            r["supported"] = r["a"] if adj[i] < .05 else r["b"] if adj[i + 1] < .05 else "unresolved"
            i += 2
    return recs


def _test_lines(title, recs, n_hyp) -> list[str]:
    lines = [f"#### {title} (paired t, Holm over {n_hyp} directed hypotheses; intervals per pair, not adjusted "
             "for multiplicity)", "", "| A | B | n | mean A-B | 95% interval | p(A>B) Holm | p(B>A) Holm | supported |",
             "|---|---|---|---|---|---|---|---|"]
    for r in recs:
        if "diff" not in r:
            lines.append(f"| {r['a']} | {r['b']} | {r['n']} | - | - | - | - | too few datasets |")
            continue
        lo, hi = r["ci"]
        ci = "unbounded" if lo is None else f"[{lo:+.3f}, {hi:+.3f}]"
        lines.append(f"| {r['a']} | {r['b']} | {r['n']} | {r['diff']:+.3f} | {ci} | {r['p_a_gt_b_holm']:.3g} | "
                     f"{r['p_b_gt_a_holm']:.3g} | {r['supported']} |")
    return lines + [""]


def cmd_report(a) -> int:
    out = Path(a.out)
    rows_all = [json.loads(p.read_text(encoding="utf-8")) for p in sorted((out / "rows").glob("*.json"))]
    n_committed = len(list((Path(a.committed) / "rows").glob("*.json")))
    g1a_bad = []
    if a.g1a:
        g1a = {p.stem: json.loads(p.read_text(encoding="utf-8")) for p in sorted((Path(a.g1a) / "rows").glob("*.json"))}
        g1a_bad = sorted(t for t in {r["task"] for r in rows_all} if g1a.get(t, {}).get("status") != "completed")
        for r in rows_all:
            if r["task"] in g1a_bad and r["status"] == "completed":
                r["status"] = "excluded"
                r.setdefault("flags", []).append("G1a: the exactness run did not reproduce the committed row: "
                                                 + "; ".join(map(str, g1a.get(r["task"], {}).get("flags", ["no row"]))))
    rows = [r for r in rows_all if r["status"] == "completed"]
    experiment = rows_all[0].get("experiment", EXPERIMENT) if rows_all else EXPERIMENT
    lines = [f"# {experiment}: degree floor and per-TF AUPRC ratio", "",
             f"Generated by `python benchmarks/degree_floor.py report`. Datasets: {len(rows_all)} rows for "
             f"{n_committed} committed datasets; {len(rows)} completed, "
             f"{sum(r['status'] == 'excluded' for r in rows_all)} excluded by G1a or G1b"
             f"{'' if a.g1a else ' (no G1a run given)'}, "
             f"{sum(r['status'] == 'error' for r in rows_all)} errors.", ""]
    for r in rows_all:
        if r["status"] != "completed" or r.get("flags"):
            lines.append(f"- {r['task']}: {r['status']}; " + "; ".join(str(f)[:240] for f in r.get("flags", [])))
    lines.append("")
    if len(rows) < 3:
        (out / "SUMMARY.md").write_text("\n".join(lines + ["Too few completed datasets for any test."]) + "\n",
                                        encoding="utf-8", newline="\n")
        return 1
    g = pd.DataFrame([{"task": r["task"], **r["gate"]} for r in rows]).set_index("task")
    lines += ["## Gates", "", "| model / arm / metric | max abs(recomputed - committed) | datasets within G2 (0.02) |",
              "|---|---|---|"]
    for c in g.columns:
        v = g[c].astype(float)
        lines.append(f"| {c} | {v.max():.3g} | {int((v <= G2_TOL).sum())}/{int(v.notna().sum())} |")
    lines.append("")
    models = tuple(m for m in MODELS if m in rows[0]["auto"])
    pairs = [p for p in MOTIF_PAIRS if set(p) <= set(models)]
    results = {"experiment": experiment, "n_completed": len(rows), "models": list(models), "arms": {}}
    for arm in ARMS:
        arm_res = {}
        lines += [f"## {arm} pipeline", ""]
        # table: every method, three metrics; models' pooled values are the committed ones
        tab = {}
        for name in models + CONTROLS:
            pooled = _matrix(rows, arm, "auprc_ratio", [name], committed=name in models)[name]
            epr = _matrix(rows, arm, "epr", [name], committed=name in models)[name]
            macro = _matrix(rows, arm, "macro_auprc_ratio", [name])[name]
            lab = _matrix(rows, arm, "lab_auprc_ratio", [name])[name]
            lab_macro = _matrix(rows, arm, "lab_macro_auprc_ratio", [name])[name]
            tab[name] = {"pooled_auprc_ratio": pooled.mean(), "epr": epr.mean(), "macro_auprc_ratio": macro.mean(),
                         "lab_auprc_ratio": lab.mean(), "lab_macro_auprc_ratio": lab_macro.mean(),
                         "n_pooled": int(pooled.notna().sum()), "n_macro": int(macro.notna().sum())}
        arm_res["table"] = tab
        lines += ["| method | kind | n | pooled AUPRC ratio | EPR | per-TF AUPRC ratio | n (per-TF) | "
                  "pooled, labelled targets | per-TF, labelled targets |", "|---|---|---|---|---|---|---|---|---|"]
        for name, t in tab.items():
            kind = "model (committed pooled)" if name in models else "control"
            lines.append(f"| {name} | {kind} | {t['n_pooled']} | {t['pooled_auprc_ratio']:.3f} | {t['epr']:.3f} | "
                         f"{t['macro_auprc_ratio']:.3f} | {t['n_macro']} | {t['lab_auprc_ratio']:.3f} | {t['lab_macro_auprc_ratio']:.3f} |")
        lines.append("")
        # Q1: committed pooled AUPRC ratio of each model against the degree_product floor
        mat = pd.concat([_matrix(rows, arm, "auprc_ratio", models, committed=True),
                         _matrix(rows, arm, "auprc_ratio", [COMPARATOR])], axis=1)
        q1 = _tests([(m, COMPARATOR) for m in models], mat)
        floor = mat[COMPARATOR].mean()
        share = {m: (floor - 1) / (mat[m].mean() - 1) if mat[m].mean() > 1 else float("nan") for m in models}
        arm_res["q1"], arm_res["floor_share"] = q1, share
        lines += _test_lines(f"Q1, pooled AUPRC ratio, model vs {COMPARATOR}", q1, 2 * len(q1))
        lines += ["Share of each model's pooled lift over random reached by the degree floor, "
                  f"(mean {COMPARATOR} - 1) / (mean model - 1):", "",
                  "| model | share |", "|---|---|"] + [f"| {m} | {s:.2f} |" for m, s in share.items()] + [""]
        # Q2: the motif pairs on the per-TF metric, with G2 applied to refit models
        macro = _matrix(rows, arm, "macro_auprc_ratio", models)
        for m in models:
            if m in CLOSED_FORM:
                continue
            gap = {r["task"]: r["gate"].get(f"{m}|{arm}|auprc_ratio") for r in rows}
            bad = [t for t, d in gap.items() if d is None or not d <= G2_TOL]
            macro.loc[bad, m] = np.nan
        q2 = _tests(pairs, macro)
        arm_res["q2"] = q2
        lines += _test_lines("Q2, per-TF AUPRC ratio, motif pairs (refit models: datasets within G2 only)", q2,
                             2 * sum("diff" in r for r in q2))
        order_pooled = mat[list(models)].mean().rank(ascending=False)
        order_macro = macro.mean().rank(ascending=False)
        rho = float(order_pooled.corr(order_macro, method="spearman"))
        arm_res["rank_spearman_pooled_vs_macro"] = rho
        lines += [f"Model order, pooled vs per-TF (Spearman over the {'zero one two three four five six seven'.split()[len(models)]} model means): {rho:.2f}", ""]
        # Q3: per-TF ratio on the labelled targets, each model against target popularity (G2 as in Q2)
        lab = pd.concat([_matrix(rows, arm, "lab_macro_auprc_ratio", models),
                         _matrix(rows, arm, "lab_macro_auprc_ratio", ["target_degree"])], axis=1)
        for m in models:
            lab.loc[macro.index[macro[m].isna()], m] = np.nan
        q3 = _tests([(m, "target_degree") for m in models], lab)
        arm_res["q3"] = q3
        lines += _test_lines("Q3, per-TF AUPRC ratio on labelled targets, model vs target_degree", q3,
                             2 * sum("diff" in r for r in q3))
        # Q2 on the labelled targets: promised in record section 1, added after the run (deviation 2026-11-06)
        q2lab = _tests(pairs, lab)
        arm_res["q2_labelled"] = q2lab
        lines += _test_lines("Q2 on labelled targets (added after the run, record deviation 2026-11-06), "
                             "per-TF AUPRC ratio, motif pairs", q2lab, 2 * sum("diff" in r for r in q2lab))
        results["arms"][arm] = arm_res
    a1 = results["arms"]["auto"]
    hit = [m for m in models if a1["floor_share"][m] >= .5] + \
          [r["a"] for r in a1["q1"] if r.get("supported") != r["a"]]
    results["decision"] = ("degree floor matters: " + ", ".join(sorted(set(hit)))) if hit else \
        "degree floor below half of every model's lift and every model resolved above it"
    lines += ["## Decision rule (record section 1, auto arm)", "", results["decision"], ""]
    (out / "SUMMARY.md").write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")   # LF on every OS
    _atomic_json(out / "RESULTS.json", results)
    _figure(results, models, out / "fig_degree_floor.png")
    print("\n".join(lines))
    return 0


def _figure(results, models, path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    tab = results["arms"]["auto"]["table"]
    names = list(models) + list(CONTROLS)
    x = np.arange(len(names))
    fig, ax = plt.subplots(figsize=(10, 4))
    ax.bar(x - .2, [tab[n]["pooled_auprc_ratio"] for n in names], .4, label="pooled AUPRC ratio")
    ax.bar(x + .2, [tab[n]["macro_auprc_ratio"] for n in names], .4, label="per-TF AUPRC ratio")
    ax.axhline(1, color="grey", lw=.8)
    ax.set_xticks(x, names, rotation=35, ha="right")
    ax.set_ylabel("ratio to random (mean over datasets)")
    ax.set_title(f"{results['experiment']}, auto pipeline, n = {results['n_completed']} datasets")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=150)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--run", required=True, help="registered run folder holding artifacts/<task>/")
    r.add_argument("--committed", required=True, help="committed results folder holding rows/<task>.json")
    r.add_argument("--out", required=True)
    r.add_argument("--jobs", type=int, default=1)
    r.add_argument("--models", default=None, help="comma-separated (default: the models of each committed row)")
    r.add_argument("--tasks", default=None, help="comma-separated task ids (default: every committed row)")
    r.add_argument("--experiment", default=EXPERIMENT)
    r.add_argument("--g1-tol", type=float, default=G1_TOL, help="G1 tolerance on the closed-form models")
    s = sub.add_parser("report")
    s.add_argument("--out", required=True)
    s.add_argument("--committed", required=True)
    s.add_argument("--g1a", default=None, help="rows folder of the exactness run (G1a); a dataset it did not "
                   "complete is excluded")
    a = p.parse_args(argv)
    return cmd_run(a) if a.cmd == "run" else cmd_report(a)


if __name__ == "__main__":
    sys.exit(main())
