"""benchmarks/tool_validation.py: the harness of EXP-20261120-GB-1.

The fixture is a tiny SERGIO-format dataset with a planted network, so every check has a known answer.
"""
from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "benchmarks" / "tool_validation.py"


def _load():
    spec = importlib.util.spec_from_file_location("tool_validation_tests", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


tv = _load()
EDGES = [(0, 3), (0, 4), (1, 5), (1, 6), (2, 7), (2, 8), (0, 9)]


def make_sergio(root: Path, ds="DS2", replicates=2, n_genes=12, n_cells=400, seed=0) -> Path:
    """genes x cells, first column = gene index, header = repeated cell-type id (as in the real files)."""
    rng = np.random.default_rng(seed)
    d = root / "sergio" / ds
    d.mkdir(parents=True)
    pd.DataFrame(EDGES).to_csv(d / "gt_GRN.csv", header=False, index=False)
    for r in range(replicates):
        z = rng.normal(size=(n_genes, n_cells))
        for s, t in EDGES:
            z[t] += 1.5 * z[s]
        x = np.log1p(np.exp(z))                                      # positive, continuous
        pd.DataFrame(x, index=range(n_genes), columns=[0] * n_cells).to_csv(d / f"simulated_noNoise_{r}.csv")
    return root


@pytest.fixture
def data(tmp_path):
    return make_sergio(tmp_path / "data")


def _task(data_root, repeat=False, mode="none"):
    tasks = tv.plan_tasks(data_root, sergio_networks=("DS2",), sergio_replicates=1, stability=False, beeline=False,
                          sergio_tf_modes=(mode,))
    tasks[0]["repeat"] = repeat
    return tasks[0]


def test_plan_lists_replicates_in_both_sergio_modes_with_input_hashes(data):
    tasks = tv.plan_tasks(data, sergio_networks=("DS2",), sergio_replicates=2, stability=False, beeline=False)
    assert [t["id"] for t in tasks] == ["sergio-DS2-r0", "sergiotf-DS2-r0", "sergio-DS2-r1", "sergiotf-DS2-r1"]
    assert [t["family"] for t in tasks[:2]] == ["sergio", "sergio_tflist"]
    assert [t["tf_mode"] for t in tasks[:2]] == ["none", "gold_regulators"]
    assert tasks[0]["n_genes"] == 12
    assert all(len(h) == 64 for h in tasks[0]["sha256"].values()) and len(tasks[0]["sha256"]) == 2


def test_plan_fails_loudly_when_a_registered_file_is_missing(data):
    with pytest.raises(FileNotFoundError):
        tv.plan_tasks(data, sergio_networks=("DS2",), sergio_replicates=3, stability=False, beeline=False)


def test_load_names_genes_and_keeps_cells_unique(data):
    adata, pairs, tfs = tv.load_task(_task(data), data)
    assert adata.shape == (400, 12) and list(adata.var_names)[:3] == ["G0", "G1", "G2"]
    assert adata.obs_names.is_unique                                # SERGIO headers repeat the cell-type id
    assert len(pairs) == len(EDGES) and ("G0", "G3") in pairs
    assert tfs == ["G0", "G1", "G2"]


def test_shuffled_gold_is_a_null_that_keeps_the_shape(data):
    _, pairs, _ = tv.load_task(_task(data), data)
    genes = [f"G{i}" for i in range(12)]
    a = tv.shuffled_gold(pairs, genes, seed=1)
    assert a == tv.shuffled_gold(pairs, genes, seed=1)               # seeded
    assert all(s != t for s, t in a) and len(a) <= len(pairs) and len(a) >= len(pairs) - 2
    assert {s for s, _ in a} <= {s for s, _ in pairs}                # sources stay TFs
    assert set(a) != set(pairs) or tv.shuffled_gold(pairs, genes, seed=2) != pairs


def test_a_real_method_recovers_the_planted_network_and_the_shuffled_truth_is_at_chance(data, tmp_path):
    task = _task(data, repeat=True)
    adata, pairs, tfs = tv.load_task(task, data)
    row = tv.process_method(task, adata, pairs, tfs, "pearson_signed", 0, 1, tmp_path / "out")
    assert row["status"] == "ok", row
    assert row["all"]["auprc_ratio"] > 3 and row["all"]["auroc"] > 0.9
    assert row["tf"]["auprc_ratio"] > 1.5
    assert row["shuffled"]["auprc_ratio"] < row["all"]["auprc_ratio"]
    assert row["repeat"]["deterministic"] is True and row["repeat"]["order_invariant"] is True
    assert (tmp_path / "out" / "edges" / task["id"] / "pearson_signed.edges.tsv.gz").exists()


def test_the_order_check_really_runs_on_shuffled_genes_and_a_changed_seed(data, tmp_path, monkeypatch):
    import grnbench.infer.base as base
    real, calls = base.run_method, []

    def spy(name, adata, tf_list=None, **kw):
        calls.append((list(adata.var_names), kw.get("seed")))
        return real(name, adata, tf_list=tf_list, **kw)

    monkeypatch.setattr(base, "run_method", spy)
    task = _task(data, repeat=True)
    adata, pairs, tfs = tv.load_task(task, data)
    tv.process_method(task, adata, pairs, tfs, "pearson_signed", 0, 1, tmp_path / "out")
    assert len(calls) == 4                                       # run, same-seed rerun, other seed, gene-order shuffle
    assert [c[1] for c in calls] == [0, 0, 1, 0]
    assert calls[0][0] == calls[1][0] == calls[2][0] == list(adata.var_names)
    assert calls[3][0] != list(adata.var_names) and sorted(calls[3][0]) == sorted(adata.var_names)


def test_random_baseline_is_deterministic_per_seed_and_changes_with_the_seed(data, tmp_path):
    task = _task(data, repeat=True)
    adata, pairs, tfs = tv.load_task(task, data)
    row = tv.process_method(task, adata, pairs, tfs, "random_baseline", 0, 1, tmp_path / "out")
    assert row["status"] == "ok" and row["repeat"]["deterministic"] is True and row["repeat"]["seed_differs"] is True


def test_a_random_ranking_is_at_chance_in_both_sergio_modes_and_only_the_wrong_universe_inflates_it(data, tmp_path):
    rows = {}
    for mode in ("none", "gold_regulators"):
        task = _task(data, mode=mode)
        adata, pairs, tfs = tv.load_task(task, data)
        rows[mode] = [tv.process_method(task, adata, pairs, tfs, "random_baseline", s, 1, tmp_path / mode) for s in range(12)]
    ratio = lambda mode: float(np.median([r["all"]["auprc_ratio"] for r in rows[mode]]))
    assert ratio("none") < 1.8 and ratio("gold_regulators") < 1.8
    assert rows["none"][0]["all"]["n_edges"] == 12 * 11                  # all ordered pairs
    assert rows["gold_regulators"][0]["all"]["n_edges"] == 3 * 11        # TF x genes: the candidate set the method got
    # the same edges scored on all pairs (the mistake of the first plan): about n_genes / n_TFs for free
    task = _task(data, mode="gold_regulators")
    adata, pairs, tfs = tv.load_task(task, data)
    from grnbench.infer.base import load_edges
    edges = load_edges(tmp_path / "gold_regulators" / "edges" / task["id"] / "random_baseline.edges.tsv.gz")
    wrong = tv.score(edges, pairs, tv.universe_all(list(adata.var_names)))
    assert wrong["auprc_ratio"] > 2.0
    assert rows["gold_regulators"][0]["tf"] is None and rows["none"][0]["tf"] is not None
    with pytest.raises(ValueError):
        tv.plan_tasks(data, sergio_networks=("DS2",), sergio_replicates=1, stability=False, beeline=False,
                      sergio_tf_modes=("all",))


def test_a_stalled_process_blames_only_the_method_it_was_running(tmp_path):
    task = {"id": "t", "family": "sergio", "network": "DS2", "replicate": 0, "size": None, "n_genes": 12}
    tv._marker(tmp_path, "t").parent.mkdir(parents=True)
    tv._marker(tmp_path, "t").write_text("m2")
    tv.write_json(tv._row_path(tmp_path, "t", "m1"), {"status": "ok"})
    rest, attempt = tv.resolve_failure(tmp_path, task, ["m1", "m2", "m3"], "timeout", "no progress", 0, 5.0)
    assert rest == ["m3"] and attempt == 0
    assert json.loads(tv._row_path(tmp_path, "t", "m2").read_text())["status"] == "timeout"
    assert not tv._row_path(tmp_path, "t", "m3").exists() and not tv._marker(tmp_path, "t").exists()


def test_a_crash_with_no_method_to_blame_is_retried_twice_then_recorded_for_every_missing_method(tmp_path):
    task = {"id": "t", "family": "sergio", "network": "DS2", "replicate": 0, "size": None, "n_genes": 12}
    rest, attempt = tv.resolve_failure(tmp_path, task, ["m1", "m2"], "crash", "exit 1", 0, 1.0)
    assert (rest, attempt) == (["m1", "m2"], 1)
    rest, attempt = tv.resolve_failure(tmp_path, task, rest, "crash", "exit 1", attempt, 1.0)
    assert (rest, attempt) == (["m1", "m2"], 2)
    rest, attempt = tv.resolve_failure(tmp_path, task, rest, "crash", "exit 1", attempt, 1.0)
    assert rest == []
    assert [json.loads(tv._row_path(tmp_path, "t", m).read_text())["status"] for m in ("m1", "m2")] == ["crash", "crash"]


def test_a_finished_row_is_final_and_a_failed_one_is_rerun_only_on_request(tmp_path):
    p = tmp_path / "r.json"
    assert tv._needs_run(p, False) is True
    tv.write_json(p, {"status": "ok"})
    assert tv._needs_run(p, True) is False
    tv.write_json(p, {"status": "refused"})
    assert tv._needs_run(p, True) is False
    tv.write_json(p, {"status": "skipped"})
    assert tv._needs_run(p, True) is False
    tv.write_json(p, {"status": "timeout"})
    assert tv._needs_run(p, False) is False and tv._needs_run(p, True) is True


def test_an_unknown_method_is_a_named_refusal_not_a_crash(data, tmp_path):
    task = _task(data)
    adata, pairs, tfs = tv.load_task(task, data)
    row = tv.process_method(task, adata, pairs, tfs, "no_such_method", 0, 1, tmp_path / "out")
    assert row["status"] == "refused" and "no_such_method" in row["error"]


def test_same_edges_catches_a_changed_weight_and_ignores_row_order():
    a = pd.DataFrame({"source": list("ab"), "target": list("cd"), "weight": [1.0, 2.0]})
    assert tv.same_edges(a, a.iloc[::-1].reset_index(drop=True))
    b = a.copy()
    b.loc[0, "weight"] = 1.1
    assert not tv.same_edges(a, b)
    assert not tv.same_edges(a, a.iloc[:1])


# --------------------------------------------------------------------------- #
# criteria on synthetic rows
# --------------------------------------------------------------------------- #
COLS = ["task", "family", "network", "replicate", "size", "n_genes", "method", "status", "error", "seconds", "n_edges",
        "all_auprc", "all_auprc_ratio", "all_epr", "all_auroc", "all_prevalence", "all_n", "all_k", "tf_auprc_ratio",
        "shuf_auprc", "shuf_auprc_ratio", "shuf_auroc", "shuf_n", "shuf_k", "deterministic", "seed_differs",
        "order_invariant", "order_auprc_diff"]
N_PAIRS, K_TRUE = 1000, 10
CHANCE_AP = tv.expected_random_ap(N_PAIRS, K_TRUE)


def rows_of(specs):
    recs = []
    for i, s in enumerate(specs):
        r = {c: None for c in COLS}
        r.update({"task": f"t{i}", "family": "sergio", "network": "DS2", "replicate": 0, "size": None, "n_genes": 100,
                  "status": "ok", "shuf_auprc": CHANCE_AP, "shuf_auroc": 0.5, "shuf_n": N_PAIRS, "shuf_k": K_TRUE,
                  "all_auprc": CHANCE_AP, "all_auroc": 0.9, "all_n": N_PAIRS, "all_k": K_TRUE})
        r.update(s)
        recs.append(r)
    return pd.DataFrame(recs)


def verdicts(df, methods, tasks=None):
    return {c["id"]: c["passed"] for c in tv.criteria(df, methods, tasks)}


def test_shuffled_gold_sources_all_leaves_no_trace_of_the_true_regulators():
    genes = [f"G{i}" for i in range(40)]
    pairs = [(f"G{s}", f"G{t}") for s in range(3) for t in range(10, 16)]            # 3 regulators, 6 targets each
    tf_only = [{s for s, _ in tv.shuffled_gold(pairs, genes, seed, sources="tf")} for seed in range(30)]
    assert all(k <= {"G0", "G1", "G2"} for k in tf_only)                            # the default keeps them
    allsrc = [{s for s, _ in tv.shuffled_gold(pairs, genes, seed, sources="all")} for seed in range(30)]
    assert any(k - {"G0", "G1", "G2"} for k in allsrc)


def test_expected_random_ap_matches_an_actual_random_ranking_and_exceeds_prevalence_on_tiny_networks():
    from grnbench.eval.metrics import average_precision
    rng = np.random.default_rng(3)
    y = np.zeros(42)
    y[:8] = 1                                                        # 8 true pairs among 42, a BEELINE-sized network
    def one_draw():
        w = rng.random(42)
        order = np.argsort(-w, kind="stable")                        # average_precision wants the labels in ranked order
        return average_precision(y[order], w[order])
    sim = np.mean([one_draw() for _ in range(4000)])
    assert abs(tv.expected_random_ap(42, 8) - sim) < 0.01
    assert tv.expected_random_ap(42, 8) > 1.15 * (8 / 42)            # chance is above the prevalence when N is small
    assert tv.expected_random_ap(100000, 100) < 1.01 * (100 / 100000) + 0.0005    # and equals it when N is large


def test_v1_and_v2_flag_a_leak():
    ok = rows_of([{"method": "random_baseline", "all_auroc": 0.5}] * 3)
    v = verdicts(ok, ["random_baseline"])
    assert v["V1"] is True and v["V2"] is True
    leak = rows_of([{"method": "random_baseline", "all_auprc": 3 * CHANCE_AP, "all_auroc": 0.9,
                     "shuf_auprc": 3 * CHANCE_AP, "shuf_auroc": 0.9}] * 3)
    v = verdicts(leak, ["random_baseline"])
    assert v["V1"] is False and v["V2"] is False


def test_v1_is_judged_family_by_family_not_pooled():
    good = [{"method": "random_baseline", "family": "beeline_synthetic", "all_auroc": 0.5}] * 9
    bad = [{"method": "random_baseline", "family": "sergio", "all_auprc": 4 * CHANCE_AP, "all_auroc": 0.9}] * 3
    assert verdicts(rows_of(good), ["random_baseline"])["V1"] is True
    assert verdicts(rows_of(good + bad), ["random_baseline"])["V1"] is False     # a pooled median would hide the SERGIO leak


@pytest.mark.parametrize("fam,cid", [("sergio", "V3a"), ("sergio_tflist", "V3b")])
def test_v3_needs_the_chance_normalised_ratio_on_enough_networks(fam, cid):
    floor = tv.V3_MIN_RATIO[fam]

    def build(n_low):
        specs = [{"method": m, "family": fam, "network": f"DS{k}",
                  "all_auprc": CHANCE_AP * (0.2 * floor if k <= n_low else 4 * floor)}
                 for m in tv.V3_METHODS for k in range(1, 7)]               # six networks, as registered
        return rows_of(specs)
    assert verdicts(build(0), list(tv.V3_METHODS))[cid] is True
    assert verdicts(build(1), list(tv.V3_METHODS))[cid] is True             # 5 of 6 is the registered minimum
    assert verdicts(build(2), list(tv.V3_METHODS))[cid] is False            # 4 of 6 is not


@pytest.mark.parametrize("fam,cid", [("sergio", "V3a"), ("sergio_tflist", "V3b")])
def test_v3_is_not_evaluable_on_a_partial_rerun_and_names_what_is_missing(fam, cid):
    """Review of the results PR: one method on one network printed PASS with the six others 'not run', and the floor of
    5 networks was lowered to the number of networks present. V3 is judged on every registered method and on all six
    registered networks; anything less is 'n/a' (None), never PASS, and the detail says what is missing."""
    floor = tv.V3_MIN_RATIO[fam]

    def build(methods, networks):
        return rows_of([{"method": m, "family": fam, "network": f"DS{k}", "all_auprc": CHANCE_AP * 4 * floor}
                        for m in methods for k in range(1, networks + 1)])

    def crit(df, methods):
        return {c["id"]: c for c in tv.criteria(df, list(methods))}[cid]
    assert crit(build(tv.V3_METHODS, len(tv.SERGIO_NETWORKS)), tv.V3_METHODS)["passed"] is True
    few_methods = crit(build(tv.V3_METHODS[:1], len(tv.SERGIO_NETWORKS)), tv.V3_METHODS)
    assert few_methods["passed"] is None and "missing" in few_methods["detail"] and tv.V3_METHODS[1] in few_methods["detail"]
    few_networks = crit(build(tv.V3_METHODS, len(tv.SERGIO_NETWORKS) - 1), tv.V3_METHODS)
    assert few_networks["passed"] is None and "missing" in few_networks["detail"] and "networks" in few_networks["detail"]
    one_cell = crit(build(tv.V3_METHODS[:1], 1), tv.V3_METHODS[:1])               # the reviewer's slice: 1 method, 1 network
    assert one_cell["passed"] is None


def _beeline(li, ll, tf):
    specs = []
    for net, val in (("dyn-LI", li), ("dyn-LL", ll), ("dyn-TF", tf)):
        for m in tv.V4_METHODS:
            for size in (2000, 5000):
                specs.append({"family": "beeline_synthetic", "network": net, "size": size, "method": m, "n_genes": 7,
                              "all_auprc_ratio": val})
    return rows_of(specs)


def test_v4_class_pattern_passes_and_fails_as_registered():
    assert verdicts(_beeline(3.0, 6.0, 1.2), tv.V4_METHODS)["V4"] is True
    assert verdicts(_beeline(1.5, 6.0, 1.2), tv.V4_METHODS)["V4"] is False      # LI not above 2
    assert verdicts(_beeline(3.0, 6.0, 2.5), tv.V4_METHODS)["V4"] is False      # TF too easy
    assert verdicts(_beeline(3.0, 4.0, 1.2), tv.V4_METHODS)["V4"] is False      # LL not above 5


def test_v4_ignores_the_500_cell_datasets():
    df = _beeline(3.0, 6.0, 1.2)
    bad = df.copy()
    bad.loc[bad["network"] == "dyn-TF", "size"] = 500                           # moved out of the judged sizes
    assert verdicts(bad, tv.V4_METHODS)["V4"] is None                           # nothing judged for TF: not a pass


def test_v5_curated_ranges():
    def build(vsc, hsc, mcad):
        specs = [{"family": "beeline_curated", "network": n, "size": 2000, "method": m, "n_genes": 8, "all_auprc_ratio": v}
                 for n, v in (("VSC", vsc), ("HSC", hsc), ("mCAD", mcad)) for m in ("genie3", "grnboost2")]
        return rows_of(specs)
    assert verdicts(build(3.0, 2.0, 1.0), ["genie3", "grnboost2"])["V5"] is True
    assert verdicts(build(2.0, 2.0, 1.0), ["genie3", "grnboost2"])["V5"] is False
    assert verdicts(build(3.0, 4.0, 1.0), ["genie3", "grnboost2"])["V5"] is False
    assert verdicts(build(3.0, 2.0, 2.0), ["genie3", "grnboost2"])["V5"] is False


def test_v6_v7_report_a_nondeterministic_method_and_an_order_dependent_one():
    base = {"method": "pearson_signed", "deterministic": True, "seed_differs": False, "order_invariant": True}
    assert verdicts(rows_of([base]), ["pearson_signed"])["V6"] is True
    assert verdicts(rows_of([base]), ["pearson_signed"])["V7"] is True
    assert verdicts(rows_of([{**base, "deterministic": False}]), ["pearson_signed"])["V6"] is False
    assert verdicts(rows_of([{**base, "order_invariant": False}]), ["pearson_signed"])["V7"] is False
    rb = {"method": "random_baseline", "deterministic": True, "seed_differs": False, "order_invariant": None}
    assert verdicts(rows_of([rb]), ["random_baseline"])["V6"] is False           # the seed must matter for the null model


def test_v8_counts_every_planned_pair_and_names_the_missing_ones():
    tasks = [{"id": "a", "n_genes": 50}, {"id": "b", "n_genes": 50}, {"id": "big", "n_genes": 400}]
    full = rows_of([{"task": t, "method": m} for t in ("a", "b") for m in ("m1", "m2")])
    assert verdicts(full, ["m1", "m2"], tasks)["V8"] is True
    short = full.iloc[:3]
    assert verdicts(short, ["m1", "m2"], tasks)["V8"] is False
    timed = full.copy()
    timed.loc[0, "status"] = "timeout"
    assert verdicts(timed, ["m1", "m2"], tasks)["V8"] is False
    refused = full.copy()
    refused.loc[0, "status"] = "refused"
    assert verdicts(refused, ["m1", "m2"], tasks)["V8"] is True                   # a named refusal counts as a result


# --------------------------------------------------------------------------- #
# the three commands, as a user runs them (spawn workers, timeouts, files)
# --------------------------------------------------------------------------- #
def _cli(*a):
    return subprocess.run([sys.executable, str(SCRIPT), *a], capture_output=True, text=True, timeout=900)


def test_plan_run_report_end_to_end(tmp_path):
    data = make_sergio(tmp_path / "data", replicates=2)
    out = tmp_path / "out"
    p = _cli("plan", "--data-root", str(data), "--out", str(out), "--sergio-networks", "DS2", "--sergio-replicates", "2",
             "--skip-stability", "--skip-beeline")
    assert p.returncode == 0, p.stderr
    args = ("run", "--tasks", str(out / "tasks.json"), "--data-root", str(data), "--out", str(out), "--jobs", "2",
            "--threads", "1", "--methods", "pearson_signed,spearman_signed,random_baseline", "--allow-dirty")
    r = _cli(*args)
    assert r.returncode == 0, r.stderr + r.stdout
    rows = sorted((out / "rows").glob("*/*.json"))
    assert len(rows) == 12                                                          # 2 replicates x 2 modes x 3 methods
    assert all(json.loads(p.read_text())["status"] == "ok" for p in rows)
    again = _cli(*args)
    assert "0 processes to run" in again.stdout                                    # resumable: nothing left to do
    rep = _cli("report", "--out", str(out))
    assert rep.returncode == 0, rep.stderr
    crit = {c["id"]: c for c in json.loads((out / "criteria.json").read_text())}
    # one network and three methods only: V3 cannot be judged on a partial rerun (review of the results PR)
    assert crit["V8"]["passed"] is True and crit["V3a"]["passed"] is None and crit["V3b"]["passed"] is None
    assert "missing" in crit["V3a"]["detail"] and "missing" in crit["V3b"]["detail"]
    text = (out / "REPORT.md").read_text(encoding="utf-8")
    assert "## Criteria" in text and "pearson_signed" in text and "random_baseline" in text
    # each table names its own universe: the old heading said "all ordered gene pairs" for every family, which is the
    # opposite of the scoring of sergio_tflist (TF x genes, the candidate set the methods were given)
    lines = text.splitlines()
    heading = next(l for l in lines if l.startswith("## Network medians"))
    assert "all ordered gene pairs" not in heading
    def universe_of(table):
        i = lines.index(f"### {table}")
        return next(l for l in lines[i + 1:] if l.strip())
    assert "TF x genes" in universe_of("sergio_tflist") and "all ordered gene pairs" not in universe_of("sergio_tflist")
    assert "all ordered gene pairs" in universe_of("sergio")
    flat = pd.read_csv(out / "rows.csv.gz")
    assert len(flat) == 12 and set(flat["status"]) == {"ok"} and {"all_auprc_ratio", "shuf_auroc"} <= set(flat.columns)
    cfg = json.loads((out / "RUN_CONFIG.json").read_text())
    assert cfg["methods_run"] == ["pearson_signed", "spearman_signed", "random_baseline"] and "finished" in cfg


def test_a_method_that_makes_no_progress_is_killed_and_named_and_retry_failed_completes_it(tmp_path):
    data = make_sergio(tmp_path / "data", replicates=1)
    out = tmp_path / "out"
    assert _cli("plan", "--data-root", str(data), "--out", str(out), "--sergio-networks", "DS2", "--sergio-replicates", "1",
                "--skip-stability", "--skip-beeline", "--sergio-tf-modes", "none").returncode == 0
    base = ("run", "--tasks", str(out / "tasks.json"), "--data-root", str(data), "--out", str(out), "--jobs", "1",
            "--threads", "1", "--methods", "pearson_signed,spearman_signed", "--allow-dirty")
    r = _cli(*base, "--method-cap-s", "0.2")                           # shorter than a process takes to start
    assert r.returncode == 0, r.stderr + r.stdout
    rows = {p.stem: json.loads(p.read_text()) for p in (out / "rows" / "sergio-DS2-r0").glob("*.json")}
    assert sorted(rows) == ["pearson_signed", "spearman_signed"]
    assert all(v["status"] == "timeout" and "no progress" in v["error"] for v in rows.values())
    assert not (out / "rows" / "sergio-DS2-r0" / ".running").exists()
    assert "0 processes to run" in _cli(*base).stdout                  # a timeout is final unless --retry-failed
    again = _cli(*base, "--retry-failed")
    assert again.returncode == 0, again.stderr + again.stdout
    assert all(json.loads(p.read_text())["status"] == "ok" for p in (out / "rows" / "sergio-DS2-r0").glob("*.json"))


def test_a_declared_costly_method_is_skipped_by_name_on_big_datasets_without_a_list_only(tmp_path):
    data = make_sergio(tmp_path / "data", replicates=1, n_genes=210, n_cells=80)       # >= 200 genes: the cost rule applies
    out = tmp_path / "out"
    assert _cli("plan", "--data-root", str(data), "--out", str(out), "--sergio-networks", "DS2", "--sergio-replicates", "1",
                "--skip-stability", "--skip-beeline").returncode == 0
    r = _cli("run", "--tasks", str(out / "tasks.json"), "--data-root", str(data), "--out", str(out), "--jobs", "2",
             "--threads", "1", "--methods", "pearson_signed,spearman_signed", "--skip-large-none", "pearson_signed",
             "--allow-dirty")
    assert r.returncode == 0, r.stderr + r.stdout
    st = {(p.parent.name, p.stem): json.loads(p.read_text()) for p in (out / "rows").glob("*/*.json")}
    assert st[("sergio-DS2-r0", "pearson_signed")]["status"] == "skipped"          # no list: skipped, with the reason
    assert "cost" in st[("sergio-DS2-r0", "pearson_signed")]["error"]
    assert st[("sergiotf-DS2-r0", "pearson_signed")]["status"] == "ok"             # with the list the cost is small: run
    assert st[("sergio-DS2-r0", "spearman_signed")]["status"] == "ok"
    assert tv._needs_run(tv._row_path(out, "sergio-DS2-r0", "pearson_signed"), True) is False   # final, even on retry


def test_null_check_redraws_with_independent_seeds_and_reports_each_family(tmp_path):
    data = make_sergio(tmp_path / "data", replicates=2)
    out = tmp_path / "out"
    assert _cli("plan", "--data-root", str(data), "--out", str(out), "--sergio-networks", "DS2", "--sergio-replicates", "2",
                "--skip-stability", "--skip-beeline").returncode == 0
    run = ("run", "--tasks", str(out / "tasks.json"), "--data-root", str(data), "--out", str(out), "--jobs", "2",
           "--threads", "1", "--methods", "pearson_signed,random_baseline", "--allow-dirty")
    assert _cli(*run).returncode == 0
    r = _cli("null-check", "--out", str(out), "--data-root", str(data), "--draws", "6", "--shuffles", "5",
             "--shuffle-methods", "pearson_signed")
    assert r.returncode == 0, r.stderr + r.stdout
    summary = json.loads((out / "null_check.json").read_text())
    assert {(s["check"], s["family"]) for s in summary} == {("V1", "sergio"), ("V1", "sergio_tflist"),
                                                             ("V2", "sergio"), ("V2", "sergio_tflist"), ("V2b", "sergio")}
    assert {s["draws"] for s in summary if s["check"] == "V1"} == {2 * 6}            # 2 replicates x 6 seeds, per family
    assert {s["draws"] for s in summary if s["check"] == "V2"} == {2 * 5}
    assert {(s["check"], s["family"]) for s in summary if s["check"] == "V2b"} == {("V2b", "sergio")}   # only without a list
    assert "post hoc" in (out / "NULL_CHECK.md").read_text(encoding="utf-8")


def test_run_refuses_a_method_that_is_not_available(tmp_path):
    data = make_sergio(tmp_path / "data", replicates=1)
    out = tmp_path / "out"
    assert _cli("plan", "--data-root", str(data), "--out", str(out), "--sergio-networks", "DS2", "--sergio-replicates", "1",
                "--skip-stability", "--skip-beeline").returncode == 0
    r = _cli("run", "--tasks", str(out / "tasks.json"), "--data-root", str(data), "--out", str(out),
             "--methods", "no_such_method", "--allow-dirty")
    assert r.returncode != 0 and "not available" in (r.stderr + r.stdout)
