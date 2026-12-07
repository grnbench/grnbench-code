"""EXP-20261202-GB-1, fourth amendment (R1 method summary, R2 exploratory checks), on synthetic rows only.

The scripts live next to the experiment's results (``benchmarks/results/EXP-20261202-GB-1/``) and reuse the
functions of ``build_tables.py``. No output of the experiment is read."""
from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import math
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "benchmarks" / "results" / "EXP-20261202-GB-1"

ARMS, METRICS = ("baseline", "auto"), ("auprc_ratio", "epr")


def load(name: str):
    spec = importlib.util.spec_from_file_location(f"gb1f_{name}", TOOLS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def read_rows(path: Path) -> list[dict]:
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def task_ids(n: int) -> list[str]:
    return [f"cxg__10x-3-v2__homo-sapiens__tissue{i % 3}__h{i:02d}" for i in range(n)]


def synth_run(tmp: Path, methods: list[str], n: int, bad: dict[str, set[int]] | None = None, seed: int = 0) -> Path:
    """A run folder: method k scores about 1 + 0.5 k plus noise; ``bad[m]`` = dataset indices with no finite score."""
    bad = bad or {}
    rng = np.random.default_rng(seed)
    run = tmp / "run"
    (run / "rows").mkdir(parents=True)
    ids = task_ids(n)
    (run / "real_tasks.json").write_text(json.dumps({"tasks": [{"id": i} for i in ids]}), encoding="utf-8")
    (run / "RUN_CONFIG.json").write_text(json.dumps({"scientific_config": {"models": methods + ["random_baseline"]}}),
                                         encoding="utf-8")
    for i, tid in enumerate(ids):
        row = {"task": tid, "status": "completed"}
        for k, m in enumerate(methods):
            for arm in ARMS:
                for metric in METRICS:
                    v = 1.0 + 0.5 * k + float(rng.normal(0, 0.1))
                    row[f"m_{m}_{arm}_{metric}"] = float("nan") if i in bad.get(m, set()) else v
        (run / "rows" / f"{tid}.json").write_text(json.dumps(row), encoding="utf-8")
    return run


def compare_dir_for(tables: Path, root: Path, names: list[str]) -> Path:
    """Run the real ``grnbench compare`` CLI on the written tables, into ``root/<name>/comparison.json``."""
    from grnbench import cli_compare
    for name in names:
        rc = cli_compare.main([str(tables / f"table_{name}.csv"), "--out", str(root / name),
                               "--unit-description", "one dataset", "--assume-independent-units"])
        assert rc == 0
    return root


def blank_column(run: Path, arm: str, metric: str, ids: list[str] | None = None) -> None:
    """Set every method's ``arm``/``metric`` score to NaN on ``ids`` (all datasets when None) in the run's rows."""
    for p in (run / "rows").glob("*.json"):
        row = json.loads(p.read_text(encoding="utf-8"))
        if ids is not None and row["task"] not in ids:
            continue
        for k in list(row):
            if k.startswith("m_") and k.endswith(f"_{arm}_{metric}"):
                row[k] = float("nan")
        p.write_text(json.dumps(row), encoding="utf-8")


def fake_comparison(methods: list[str], winners: dict[frozenset, str | None]) -> dict:
    """A comparison.json with only the fields the follow-up scripts read."""
    pairs = []
    for a, b in combinations(methods, 2):
        pairs.append({"a": a, "b": b, "winner": winners.get(frozenset((a, b))),
                      "status": "zero_variance_unresolved" if winners.get(frozenset((a, b))) is None else "estimated"})
    return {"methods": methods, "n_pairs": len(pairs), "alpha": 0.05, "pairs": pairs}


def write_family(tmp: Path, methods: list[str], comparison: dict, name="auprc_ratio_baseline", n_units=4):
    """Tables and listing, plus ``comparison`` bound to the table the way ``grnbench compare`` binds its output
    (``n_units`` and ``input.sha256`` are filled in unless the caller already set them)."""
    tables, cmp_root = tmp / "tables", tmp / "compare"
    tables.mkdir(exist_ok=True)
    (cmp_root / name).mkdir(parents=True, exist_ok=True)
    recs = [[f"u{u}", m, repr(1.0 + 0.1 * k + 0.01 * u * (k + 1))] for u in range(n_units) for k, m in enumerate(methods)]
    with open(tables / f"table_{name}.csv", "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["unit", "method", "score"])
        w.writerows(recs)
    (tables / f"listing_{name}.json").write_text(json.dumps(
        {"family": name, "n_scored": n_units, "unscored": [], "methods_dropped": [], "datasets_dropped": [],
         "kept_methods": sorted(methods), "kept_datasets": [f"u{u}" for u in range(n_units)], "tested": True}),
        encoding="utf-8")
    comparison = dict(comparison)
    comparison.setdefault("n_units", n_units)
    comparison.setdefault("input", {"sha256": hashlib.sha256((tables / f"table_{name}.csv").read_bytes()).hexdigest()})
    (cmp_root / name / "comparison.json").write_text(json.dumps(comparison), encoding="utf-8")
    return tables, cmp_root


# ------------------------------------------------------------------ R1: method_summary

def test_t_interval_matches_hand_value():
    ms = load("method_summary")
    mean, lo, hi = ms.mean_and_interval([1.0, 2.0, 3.0, 4.0])
    t975_df3 = 3.182446305284263                       # Student t, 0.975 quantile, 3 degrees of freedom (tables)
    half = t975_df3 * math.sqrt(5 / 3) / 2             # sd (ddof=1) = sqrt(5/3), n = 4
    assert mean == 2.5
    assert lo == pytest.approx(2.5 - half, rel=1e-12)
    assert hi == pytest.approx(2.5 + half, rel=1e-12)


def test_interval_empty_for_one_dataset():
    ms = load("method_summary")
    mean, lo, hi = ms.mean_and_interval([1.7])
    assert mean == 1.7 and lo is None and hi is None


def test_win_loss_unresolved_counts_with_zero_variance_pair():
    ms = load("method_summary")
    A, B, C, D = "A", "B", "C", "D"
    winners = {frozenset((A, B)): A, frozenset((A, C)): C, frozenset((B, C)): B, frozenset((C, D)): D}
    cmp = fake_comparison([A, B, C, D], winners)            # A-D and B-D have no winner, A-D is zero-variance
    counts = ms.pair_counts(cmp, [A, B, C, D])
    assert counts == {A: (1, 1, 1), B: (1, 1, 1), C: (1, 2, 0), D: (1, 0, 2)}


def test_sum_check_fails_loudly(tmp_path):
    ms = load("method_summary")
    methods = ["A", "B", "C"]
    cmp = fake_comparison(methods, {})
    cmp["pairs"] = cmp["pairs"][:-1]                         # a pair missing: counts sum to 1 for two methods
    with pytest.raises(ms.SummaryError, match="pairs"):
        ms.pair_counts(cmp, methods)
    tables, cmp_root = write_family(tmp_path, methods, cmp)
    rc = ms.main([str(tables), str(cmp_root), "--out", str(tmp_path / "out")])
    assert rc != 0
    assert not list((tmp_path / "out").glob("method_summary_*.csv"))          # nothing half-written


def test_comparison_methods_must_match_table(tmp_path):
    ms = load("method_summary")
    cmp = fake_comparison(["A", "B", "X"], {})
    tables, cmp_root = write_family(tmp_path, ["A", "B", "C"], cmp)
    assert ms.main([str(tables), str(cmp_root), "--out", str(tmp_path / "out")]) != 0


def test_family_left_out_by_rule_c_is_listed_with_its_failures(tmp_path, capsys):
    bt, ms = load("build_tables"), load("method_summary")
    methods = ["pearson_motif", "m_b", "m_c", "m_d", "m_e"]
    # m_e: no finite score on 3 of 12 datasets (> 10%): leaves the family. m_d: 1 dataset: kept, that dataset leaves.
    run = synth_run(tmp_path, methods, 12, bad={"m_e": {0, 1, 2}, "m_d": {5}})
    tables = tmp_path / "tables"
    bt.build(run, tables)
    cmp_root = compare_dir_for(tables, tmp_path / "compare", ["auprc_ratio_baseline"])
    out = tmp_path / "out"
    assert ms.main([str(tables), str(cmp_root), "--out", str(out)]) == 0
    assert [p.name for p in out.glob("*.csv")] == ["method_summary_auprc_ratio_baseline.csv"]
    rows = {r["method"]: r for r in read_rows(out / "method_summary_auprc_ratio_baseline.csv")}
    assert list(rows) == ["m_d", "m_c", "m_b", "pearson_motif", "m_e"]
    e = rows["m_e"]
    assert (e["in_family"], e["n_no_finite_score"], e["n_scored_datasets"]) == ("0", "3", "12")
    assert e["mean"] == e["ci95_low"] == e["ci95_high"] == e["holm_wins"] == e["holm_losses"] == e["unresolved"] == ""
    d = rows["m_d"]
    assert (d["in_family"], d["n_datasets"], d["n_no_finite_score"], d["n_scored_datasets"]) == ("1", "11", "1", "12")
    assert rows["pearson_motif"]["group"] == "motif" and rows["m_b"]["group"] == "expression"
    for m in ("m_d", "m_c", "m_b", "pearson_motif"):
        r = rows[m]
        assert int(r["holm_wins"]) + int(r["holm_losses"]) + int(r["unresolved"]) == 3
        assert float(r["ci95_low"]) < float(r["mean"]) < float(r["ci95_high"])
    means = [float(rows[m]["mean"]) for m in ("m_d", "m_c", "m_b", "pearson_motif")]
    assert means == sorted(means, reverse=True)                  # primary family order: mean, descending
    assert "supported pairs" in capsys.readouterr().out


def test_summary_skips_family_without_comparison_and_orders_all_files_alike(tmp_path):
    bt, ms = load("build_tables"), load("method_summary")
    methods = ["m_a", "m_b", "m_c", "m_d", "m_e"]
    run = synth_run(tmp_path, methods, 12, bad={"m_e": {0, 1, 2}})     # m_e leaves every family
    tables = tmp_path / "tables"
    bt.build(run, tables)
    cmp_root = compare_dir_for(tables, tmp_path / "compare", ["auprc_ratio_baseline", "epr_auto"])
    out = tmp_path / "out"
    assert ms.main([str(tables), str(cmp_root), "--out", str(out)]) == 0
    assert sorted(p.name for p in out.glob("*.csv")) == ["method_summary_auprc_ratio_baseline.csv",
                                                         "method_summary_epr_auto.csv"]
    a = [r["method"] for r in read_rows(out / "method_summary_auprc_ratio_baseline.csv")]
    b = [r["method"] for r in read_rows(out / "method_summary_epr_auto.csv")]
    assert a == b == ["m_d", "m_c", "m_b", "m_a", "m_e"]


# ------------------------------------------------------------------ R2: exploratory_checks, tables

def test_failure_as_random_restores_dataset_and_sets_one_only_in_failed_cells(tmp_path):
    bt, ec = load("build_tables"), load("exploratory_checks")
    methods = ["m_a", "m_b", "m_c", "m_d", "m_e"]
    run = synth_run(tmp_path, methods, 12, bad={"m_e": {0, 1, 2}, "m_d": {5}})
    tables = tmp_path / "tables"
    bt.build(run, tables)
    registered = pd.read_csv(tables / "table_auprc_ratio_baseline.csv")
    assert registered["unit"].nunique() == 11 and "m_e" not in set(registered["method"])
    out = tmp_path / "out"
    assert ec.main(["tables", str(run), "--tables", str(tables), "--out", str(out)]) == 0
    far = pd.read_csv(out / "exploratory_failure_as_random.csv", dtype={"unit": str, "method": str})
    assert list(far.columns) == ["unit", "method", "score"]
    assert far["unit"].nunique() == 12 and far["method"].nunique() == 5 and len(far) == 60
    ones = far[far["score"] == 1.0]
    assert len(ones) == 4
    bad_units = {(t[len("cxg__"):], m) for m, idx in {"m_e": {0, 1, 2}, "m_d": {5}}.items()
                 for t in [task_ids(12)[i] for i in idx]}
    assert set(zip(ones["unit"], ones["method"])) == bad_units
    notes = json.loads((out / "exploratory_notes.json").read_text(encoding="utf-8"))
    assert {tuple(c) for c in notes["failure_as_random"]["cells_set_to_one"]} == bad_units
    # the registered table is untouched in the cells both have
    merged = registered.merge(far, on=["unit", "method"], suffixes=("_r", "_f"))
    assert len(merged) == len(registered) and (merged["score_r"] == merged["score_f"]).all()
    assert sorted(p.name for p in out.iterdir()) == ["exploratory_failure_as_random.csv", "exploratory_log.csv",
                                                     "exploratory_notes.json", "exploratory_one_unit_per_group.csv"]


def test_group_by_organism_and_tissue_averages_the_datasets():
    ec = load("exploratory_checks")
    table = pd.DataFrame({
        "unit": ["10x-3-v2__homo-sapiens__liver__aa", "10x-3-v2__homo-sapiens__liver__bb", "10x-3-v3__mus-musculus__liver__cc"] * 2,
        "method": ["m1"] * 3 + ["m2"] * 3,
        "score": [1.0, 3.0, 5.0, 2.0, 4.0, 8.0]})
    grouped, groups = ec.group_table(table)
    got = {(r.unit, r.method): r.score for r in grouped.itertuples()}
    assert got == {("homo-sapiens__liver", "m1"): 2.0, ("homo-sapiens__liver", "m2"): 3.0,
                   ("mus-musculus__liver", "m1"): 5.0, ("mus-musculus__liver", "m2"): 8.0}
    assert groups == {"homo-sapiens__liver": ["10x-3-v2__homo-sapiens__liver__aa", "10x-3-v2__homo-sapiens__liver__bb"],
                      "mus-musculus__liver": ["10x-3-v3__mus-musculus__liver__cc"]}


@pytest.mark.parametrize("bad_unit", ["d00", "10x__homo-sapiens__liver", "10x__homo-sapiens____hash",
                                      "10x__homo-sapiens__liver__", "10x____liver__hash"])
def test_malformed_unit_id_is_refused(tmp_path, bad_unit):
    bt, ec = load("build_tables"), load("exploratory_checks")
    run = synth_run(tmp_path, ["m_a", "m_b", "m_c"], 6)
    tables = tmp_path / "tables"
    bt.build(run, tables)
    t = pd.read_csv(tables / "table_auprc_ratio_baseline.csv", dtype=str)
    first = t["unit"].iloc[0]
    t["unit"] = t["unit"].replace(first, bad_unit)
    t.to_csv(tables / "table_auprc_ratio_baseline.csv", index=False, lineterminator="\n")
    with pytest.raises(ec.ExploratoryError, match="unit id"):
        ec.group_table(pd.read_csv(tables / "table_auprc_ratio_baseline.csv", dtype={"unit": str, "method": str}))
    out = tmp_path / "out"
    assert ec.main(["tables", str(run), "--tables", str(tables), "--out", str(out)]) != 0
    assert not (out / "exploratory_one_unit_per_group.csv").exists()


def test_log_table_is_natural_log_of_registered_and_refuses_zero(tmp_path):
    bt, ec = load("build_tables"), load("exploratory_checks")
    run = synth_run(tmp_path, ["m_a", "m_b", "m_c"], 6)
    tables = tmp_path / "tables"
    bt.build(run, tables)
    out = tmp_path / "out"
    assert ec.main(["tables", str(run), "--tables", str(tables), "--out", str(out)]) == 0
    reg = pd.read_csv(tables / "table_auprc_ratio_baseline.csv", dtype={"unit": str, "method": str})
    log = pd.read_csv(out / "exploratory_log.csv", dtype={"unit": str, "method": str})
    assert list(log[["unit", "method"]].itertuples(index=False)) == list(reg[["unit", "method"]].itertuples(index=False))
    assert log["score"].tolist() == pytest.approx([math.log(v) for v in reg["score"]], rel=1e-12)
    notes = json.loads((out / "exploratory_notes.json").read_text(encoding="utf-8"))
    assert notes["log"]["written"] is True
    # a zero score: no log file, said in the notes and on the console
    reg.loc[0, "score"] = 0.0
    reg.to_csv(tables / "table_auprc_ratio_baseline.csv", index=False, lineterminator="\n")
    out2 = tmp_path / "out2"
    assert ec.main(["tables", str(run), "--tables", str(tables), "--out", str(out2)]) == 0
    assert not (out2 / "exploratory_log.csv").exists()
    notes2 = json.loads((out2 / "exploratory_notes.json").read_text(encoding="utf-8"))
    assert notes2["log"]["written"] is False and "zero or negative" in notes2["log"]["reason"]


def test_tables_notes_report_groups(tmp_path):
    bt, ec = load("build_tables"), load("exploratory_checks")
    run = synth_run(tmp_path, ["m_a", "m_b", "m_c"], 6)
    tables = tmp_path / "tables"
    bt.build(run, tables)
    out = tmp_path / "out"
    assert ec.main(["tables", str(run), "--tables", str(tables), "--out", str(out)]) == 0
    notes = json.loads((out / "exploratory_notes.json").read_text(encoding="utf-8"))
    g = notes["one_unit_per_group"]
    assert g["n_groups"] == 3 and sorted(g["groups"]) == ["homo-sapiens__tissue0", "homo-sapiens__tissue1",
                                                          "homo-sapiens__tissue2"]
    assert all(len(v) == 2 for v in g["groups"].values())
    grouped = pd.read_csv(out / "exploratory_one_unit_per_group.csv", dtype={"unit": str, "method": str})
    assert grouped["unit"].nunique() == 3 and len(grouped) == 9


# ------------------------------------------------------------------ R2: exploratory_checks, diff

def test_diff_flipped_lost_gained_and_not_in_registered(tmp_path):
    ec = load("exploratory_checks")
    reg_methods = ["A", "B", "C", "D"]
    reg = fake_comparison(reg_methods, {frozenset("AB"): "A", frozenset("AD"): "D", frozenset("BD"): "B",
                                        frozenset("CD"): "C"})
    exp = fake_comparison(reg_methods + ["E"], {frozenset("AC"): "A", frozenset("AD"): "A", frozenset("BD"): "B",
                                                frozenset("CD"): "C", frozenset("AE"): "A"})
    for p in exp["pairs"]:                                       # one pair stored in the other direction
        if (p["a"], p["b"]) == ("A", "B"):
            p["a"], p["b"] = "B", "A"
    rp, xp = tmp_path / "reg.json", tmp_path / "exp.json"
    rp.write_text(json.dumps(reg), encoding="utf-8")
    xp.write_text(json.dumps(exp), encoding="utf-8")
    out = tmp_path / "out"
    assert ec.main(["diff", str(rp), str(xp), "--name", "failure_as_random", "--out", str(out)]) == 0
    assert sorted(p.name for p in out.iterdir()) == ["exploratory_decisions_failure_as_random.csv",
                                                     "exploratory_decisions_failure_as_random.json"]
    counts = json.loads((out / "exploratory_decisions_failure_as_random.json").read_text(encoding="utf-8"))
    assert counts["pairs_registered"] == 6 and counts["pairs_exploratory"] == 10
    assert counts["supported_registered"] == 4 and counts["supported_exploratory"] == 5
    assert counts["changed"] == 3
    assert (counts["supported_to_unresolved"], counts["unresolved_to_supported"], counts["winner_flipped"]) == (1, 1, 1)
    assert counts["not_in_registered"] == 4 and counts["not_in_exploratory"] == 0
    rows = {frozenset((r["a"], r["b"])): r for r in read_rows(out / "exploratory_decisions_failure_as_random.csv")}
    assert len(rows) == 10
    assert list(read_rows(out / "exploratory_decisions_failure_as_random.csv")[0]) == \
        ["a", "b", "registered", "exploratory", "changed"]
    ab, ac, ad, bc, ae = (rows[frozenset(x)] for x in ("AB", "AC", "AD", "BC", "AE"))
    assert (ab["registered"], ab["exploratory"], ab["changed"]) == ("A", "unresolved", "1")
    assert (ac["registered"], ac["exploratory"], ac["changed"]) == ("unresolved", "A", "1")
    assert (ad["registered"], ad["exploratory"], ad["changed"]) == ("D", "A", "1")
    assert (bc["registered"], bc["exploratory"], bc["changed"]) == ("unresolved", "unresolved", "0")
    assert ae["registered"] == "" and ae["exploratory"] == "A"
    # a pair the registered comparison does not have is never "changed": the column is empty, not 0 or 1
    not_registered = [r for r in rows.values() if r["registered"] == ""]
    assert len(not_registered) == 4 and all(r["changed"] == "" for r in not_registered)
    assert sum(int(r["changed"]) for r in rows.values() if r["changed"] != "") == counts["changed"] == 3


@pytest.mark.parametrize("name", ["../x", "a/b", "a\\b", "..", "", "x y"])
def test_diff_refuses_unsafe_name(tmp_path, name):
    ec = load("exploratory_checks")
    cmp = tmp_path / "c.json"
    cmp.write_text(json.dumps(fake_comparison(["A", "B", "C"], {})), encoding="utf-8")
    out = tmp_path / "o"
    assert ec.main(["diff", str(cmp), str(cmp), "--name", name, "--out", str(out)]) != 0
    assert not out.exists() or not list(out.iterdir())
    assert not list(tmp_path.rglob("exploratory_decisions_*"))


def test_diff_refuses_missing_file(tmp_path):
    ec = load("exploratory_checks")
    cmp = tmp_path / "c.json"
    cmp.write_text(json.dumps(fake_comparison(["A", "B", "C"], {})), encoding="utf-8")
    assert ec.main(["diff", str(cmp), str(tmp_path / "nope.json"), "--name", "x", "--out", str(tmp_path / "o")]) != 0


# ------------------------------------------------------------------ R1 guards: the comparison must belong to the table

def test_stale_comparison_with_fewer_datasets_is_refused(tmp_path, capsys):
    bt, ms = load("build_tables"), load("method_summary")
    methods = ["m_a", "m_b", "m_c"]
    t1, t2 = tmp_path / "t1", tmp_path / "t2"
    bt.build(synth_run(tmp_path / "r1", methods, 12), t1)
    cmp_root = compare_dir_for(t1, tmp_path / "compare", ["auprc_ratio_baseline"])
    bt.build(synth_run(tmp_path / "r2", methods, 9), t2)                  # rebuilt from a smaller run, no new compare
    out = tmp_path / "out"
    assert ms.main([str(t2), str(cmp_root), "--out", str(out)]) == 2
    assert "units" in capsys.readouterr().err
    assert not list(out.glob("method_summary_*.csv"))


def test_stale_comparison_with_same_datasets_other_scores_is_refused(tmp_path, capsys):
    bt, ms = load("build_tables"), load("method_summary")
    methods = ["m_a", "m_b", "m_c"]
    t1, t2 = tmp_path / "t1", tmp_path / "t2"
    bt.build(synth_run(tmp_path / "r1", methods, 12, seed=0), t1)
    cmp_root = compare_dir_for(t1, tmp_path / "compare", ["auprc_ratio_baseline"])
    bt.build(synth_run(tmp_path / "r2", methods, 12, seed=1), t2)         # same 12 datasets, other scores
    assert pd.read_csv(t1 / "table_auprc_ratio_baseline.csv")["unit"].nunique() == 12
    out = tmp_path / "out"
    assert ms.main([str(t2), str(cmp_root), "--out", str(out)]) == 2
    assert "sha256" in capsys.readouterr().err
    assert not list(out.glob("method_summary_*.csv"))
    # the very same table with its own comparison passes
    assert ms.main([str(t1), str(cmp_root), "--out", str(out)]) == 0


def test_comparison_pair_count_must_be_k_choose_2(tmp_path, capsys):
    ms = load("method_summary")
    methods = ["A", "B", "C"]
    cmp = fake_comparison(methods, {})
    cmp["n_pairs"] = 2                                          # right units, right hash, wrong family size
    tables, cmp_root = write_family(tmp_path, methods, cmp)
    assert ms.main([str(tables), str(cmp_root), "--out", str(tmp_path / "out")]) == 2
    assert "n_pairs" in capsys.readouterr().err


def test_comparison_without_hash_or_unit_count_is_refused(tmp_path, capsys):
    ms = load("method_summary")
    methods = ["A", "B", "C"]
    for key in ("n_units", "input"):
        d = tmp_path / key
        d.mkdir()
        cmp = fake_comparison(methods, {})
        tables, cmp_root = write_family(d, methods, cmp)
        path = cmp_root / "auprc_ratio_baseline" / "comparison.json"
        body = json.loads(path.read_text(encoding="utf-8"))
        del body[key]
        path.write_text(json.dumps(body), encoding="utf-8")
        assert ms.main([str(tables), str(cmp_root), "--out", str(d / "out")]) == 2
        assert key in capsys.readouterr().err


# ------------------------------------------------------------------ R1: numbers, labels, order

def test_mean_and_interval_of_one_method_in_the_file_match_a_hand_computation(tmp_path):
    ms = load("method_summary")
    methods = ["A", "B", "C"]
    tables, cmp_root = write_family(tmp_path, methods, fake_comparison(methods, {}), n_units=4)
    out = tmp_path / "out"
    assert ms.main([str(tables), str(cmp_root), "--out", str(out)]) == 0
    rows = {r["method"]: r for r in read_rows(out / "method_summary_auprc_ratio_baseline.csv")}
    # write_family: method k on unit u scores 1 + 0.1 k + 0.01 u (k + 1), u = 0..3.
    # A (k = 0): 1.00, 1.01, 1.02, 1.03: mean 1.015, sd = 0.01 * sqrt(5/3); t(0.975, 3 df) = 3.182446305284263
    sd_a = 0.01 * math.sqrt(5 / 3)
    half_a = 3.182446305284263 * sd_a / 2
    assert float(rows["A"]["mean"]) == pytest.approx(1.015, rel=1e-12)
    assert float(rows["A"]["ci95_low"]) == pytest.approx(1.015 - half_a, rel=1e-9)
    assert float(rows["A"]["ci95_high"]) == pytest.approx(1.015 + half_a, rel=1e-9)
    assert half_a == pytest.approx(0.020543, abs=1e-6)          # 3.182446 * 0.0129099 / 2
    # C (k = 2): 1.2, 1.23, 1.26, 1.29: mean 1.245, sd = 0.03 * sqrt(5/3)
    half_c = 3.182446305284263 * 0.03 * math.sqrt(5 / 3) / 2
    assert float(rows["C"]["mean"]) == pytest.approx(1.245, rel=1e-12)
    assert float(rows["C"]["ci95_low"]) == pytest.approx(1.245 - half_c, rel=1e-9)
    assert float(rows["C"]["ci95_high"]) == pytest.approx(1.245 + half_c, rel=1e-9)
    assert [rows[m]["n_datasets"] for m in methods] == ["4", "4", "4"]
    assert [(rows[m]["holm_wins"], rows[m]["holm_losses"], rows[m]["unresolved"]) for m in methods] == [("0", "0", "2")] * 3


def test_two_kept_methods_failing_on_the_same_dataset_are_both_counted(tmp_path):
    bt, ms = load("build_tables"), load("method_summary")
    methods = ["m_a", "m_b", "m_c", "m_d", "m_e"]
    run = synth_run(tmp_path, methods, 12, bad={"m_c": {5}, "m_d": {5}})     # 1 of 12 each: kept, dataset 5 removed
    tables = tmp_path / "tables"
    bt.build(run, tables)
    listing = json.loads((tables / "listing_auprc_ratio_baseline.json").read_text(encoding="utf-8"))
    assert listing["datasets_dropped"] == [{"dataset": task_ids(12)[5][len("cxg__"):], "caused_by": ["m_c", "m_d"]}]
    cmp_root = compare_dir_for(tables, tmp_path / "compare", ["auprc_ratio_baseline"])
    out = tmp_path / "out"
    assert ms.main([str(tables), str(cmp_root), "--out", str(out)]) == 0
    rows = {r["method"]: r for r in read_rows(out / "method_summary_auprc_ratio_baseline.csv")}
    assert {m: rows[m]["n_no_finite_score"] for m in methods} == {"m_a": "0", "m_b": "0", "m_c": "1", "m_d": "1",
                                                                  "m_e": "0"}
    assert all(rows[m]["n_datasets"] == "11" and rows[m]["n_scored_datasets"] == "12" for m in methods)


def test_group_label_of_every_motif_method_and_of_expression_methods(tmp_path):
    bt, ms = load("build_tables"), load("method_summary")
    motif = ["motif_prior", "pearson_motif", "grnboost2_motif", "regdiffusion_motif", "pearson_cistarget",
             "grnboost2_cistarget"]
    expression = ["pearson", "grnboost2"]
    assert ms.MOTIF_METHODS == frozenset(motif)
    run = synth_run(tmp_path, motif + expression, 12)
    tables = tmp_path / "tables"
    bt.build(run, tables)
    cmp_root = compare_dir_for(tables, tmp_path / "compare", ["auprc_ratio_baseline"])
    out = tmp_path / "out"
    assert ms.main([str(tables), str(cmp_root), "--out", str(out)]) == 0
    rows = {r["method"]: r["group"] for r in read_rows(out / "method_summary_auprc_ratio_baseline.csv")}
    assert rows == {**{m: "motif" for m in motif}, **{m: "expression" for m in expression}}


def test_methods_outside_the_primary_family_come_last_in_alphabetical_order(tmp_path):
    bt, ms = load("build_tables"), load("method_summary")
    methods = ["zz_x", "m_a", "aa_y", "m_b", "m_c"]             # score rises with the position: m_c best, zz_x worst
    run = synth_run(tmp_path, methods, 12, bad={"zz_x": {0, 1, 2}, "aa_y": {0, 1, 2}})
    tables = tmp_path / "tables"
    bt.build(run, tables)
    cmp_root = compare_dir_for(tables, tmp_path / "compare", ["auprc_ratio_baseline"])
    out = tmp_path / "out"
    assert ms.main([str(tables), str(cmp_root), "--out", str(out)]) == 0
    got = [r["method"] for r in read_rows(out / "method_summary_auprc_ratio_baseline.csv")]
    assert got == ["m_c", "m_b", "m_a", "aa_y", "zz_x"]


def test_untested_primary_family_falls_back_to_alphabetical_and_says_so(tmp_path, capsys):
    bt, ms = load("build_tables"), load("method_summary")
    methods = ["m_c", "m_a", "m_b"]                              # mean order would be m_b, m_a, m_c
    run = synth_run(tmp_path, methods, 12)
    blank_column(run, "baseline", "auprc_ratio")                 # no score anywhere: the primary family is not tested
    tables = tmp_path / "tables"
    bt.build(run, tables)
    assert not (tables / "table_auprc_ratio_baseline.csv").exists()
    cmp_root = compare_dir_for(tables, tmp_path / "compare", ["epr_baseline"])
    out = tmp_path / "out"
    assert ms.main([str(tables), str(cmp_root), "--out", str(out)]) == 0
    assert [r["method"] for r in read_rows(out / "method_summary_epr_baseline.csv")] == ["m_a", "m_b", "m_c"]
    printed = capsys.readouterr().out
    assert printed.count("alphabetical") == 1 and "auprc_ratio_baseline" in printed


# ------------------------------------------------------------------ R2 guards

def test_failure_as_random_leaves_out_a_dataset_unscored_for_the_primary_family(tmp_path):
    bt, ec = load("build_tables"), load("exploratory_checks")
    methods = ["m_a", "m_b", "m_c"]
    run = synth_run(tmp_path, methods, 12)
    unscored = task_ids(12)[7]
    blank_column(run, "baseline", "auprc_ratio", [unscored])      # still scored on the other arm and metric
    tables = tmp_path / "tables"
    bt.build(run, tables)
    listing = json.loads((tables / "listing_auprc_ratio_baseline.json").read_text(encoding="utf-8"))
    assert listing["unscored"] == [unscored[len("cxg__"):]] and listing["n_scored"] == 11
    out = tmp_path / "out"
    assert ec.main(["tables", str(run), "--tables", str(tables), "--out", str(out)]) == 0
    far = pd.read_csv(out / "exploratory_failure_as_random.csv", dtype={"unit": str, "method": str})
    assert unscored[len("cxg__"):] not in set(far["unit"])
    assert far["unit"].nunique() == 11 and len(far) == 33 and (far["score"] != 1.0).all()


def test_one_unit_per_group_is_the_mean_not_the_median_of_three_datasets():
    ec = load("exploratory_checks")
    pre = "10x__homo-sapiens__liver__"
    table = pd.DataFrame({"unit": [pre + "aa", pre + "bb", pre + "cc"] * 2, "method": ["m1"] * 3 + ["m2"] * 3,
                          "score": [1.0, 2.0, 9.0, 3.0, 3.0, 6.0]})
    grouped, groups = ec.group_table(table)
    got = {(r.unit, r.method): r.score for r in grouped.itertuples()}
    assert got == {("homo-sapiens__liver", "m1"): 4.0, ("homo-sapiens__liver", "m2"): 4.0}     # medians would be 2 and 3
    assert groups == {"homo-sapiens__liver": [pre + "aa", pre + "bb", pre + "cc"]}


def test_tasks_subset_that_differs_from_the_registered_family_is_refused(tmp_path, capsys):
    bt, ec = load("build_tables"), load("exploratory_checks")
    run = synth_run(tmp_path, ["m_a", "m_b", "m_c"], 12)
    tables = tmp_path / "tables"
    bt.build(run, tables)
    subset = tmp_path / "subset.json"
    subset.write_text(json.dumps({"tasks": [{"id": i} for i in task_ids(12)[:9]]}), encoding="utf-8")
    out = tmp_path / "out"
    assert ec.main(["tables", str(run), "--tables", str(tables), "--out", str(out), "--tasks", str(subset)]) == 2
    err = capsys.readouterr().err
    assert "registered" in err and "listing" in err and "3 missing" in err
    assert not out.exists() or not list(out.iterdir())          # nothing half-written
    # the full task list passes
    full = tmp_path / "full.json"
    full.write_text(json.dumps({"tasks": [{"id": i} for i in task_ids(12)]}), encoding="utf-8")
    assert ec.main(["tables", str(run), "--tables", str(tables), "--out", str(out), "--tasks", str(full)]) == 0


def test_family_unit_set_counts_the_datasets_removed_by_complete_cases(tmp_path):
    bt, ec = load("build_tables"), load("exploratory_checks")
    run = synth_run(tmp_path, ["m_a", "m_b", "m_c", "m_d", "m_e"], 12, bad={"m_d": {5}})
    tables = tmp_path / "tables"
    bt.build(run, tables)
    assert ec.main(["tables", str(run), "--tables", str(tables), "--out", str(tmp_path / "out")]) == 0
    far = pd.read_csv(tmp_path / "out" / "exploratory_failure_as_random.csv", dtype={"unit": str})
    assert far["unit"].nunique() == 12                            # 11 kept + 1 removed by rule (c), all registered


def _break_log(tables: Path, value: float) -> None:
    reg = pd.read_csv(tables / "table_auprc_ratio_baseline.csv", dtype={"unit": str, "method": str})
    reg.loc[0, "score"] = value
    reg.to_csv(tables / "table_auprc_ratio_baseline.csv", index=False, lineterminator="\n")


def test_stale_log_file_is_removed_when_the_log_check_is_not_run(tmp_path):
    bt, ec = load("build_tables"), load("exploratory_checks")
    run = synth_run(tmp_path, ["m_a", "m_b", "m_c"], 6)
    tables = tmp_path / "tables"
    bt.build(run, tables)
    out = tmp_path / "out"
    assert ec.main(["tables", str(run), "--tables", str(tables), "--out", str(out)]) == 0
    assert (out / "exploratory_log.csv").exists()
    _break_log(tables, 0.0)
    assert ec.main(["tables", str(run), "--tables", str(tables), "--out", str(out)]) == 0   # same --out
    assert not (out / "exploratory_log.csv").exists()
    notes = json.loads((out / "exploratory_notes.json").read_text(encoding="utf-8"))
    assert notes["log"]["written"] is False


@pytest.mark.parametrize("value", [float("nan"), float("inf"), float("-inf")])
def test_non_finite_score_gives_no_log_table(tmp_path, capsys, value):
    bt, ec = load("build_tables"), load("exploratory_checks")
    run = synth_run(tmp_path, ["m_a", "m_b", "m_c"], 6)
    tables = tmp_path / "tables"
    bt.build(run, tables)
    _break_log(tables, value)
    out = tmp_path / "out"
    assert ec.main(["tables", str(run), "--tables", str(tables), "--out", str(out)]) == 0
    assert not (out / "exploratory_log.csv").exists()
    notes = json.loads((out / "exploratory_notes.json").read_text(encoding="utf-8"))
    assert notes["log"]["written"] is False and "not finite" in notes["log"]["reason"]
    assert "NOT written" in capsys.readouterr().out


# ------------------------------------------------------------------ blindness split (LM's review of 2026-12-04, B6-2)

def test_blindness_constants_are_the_registered_nine_plus_one():
    bs = load("blindness_split")
    nine = {"pearson_signed", "spearman_signed", "clr", "pearson_motif", "motif_prior", "regdiffusion",
            "regdiffusion_motif", "grnboost2", "grnboost2_motif"}
    assert bs.PRIOR_REGISTERED == frozenset(nine)
    assert bs.PRIOR_SCORED == frozenset(nine | {"grnboost2_cistarget"})


def test_blindness_split_counts_pairs_by_number_of_previously_scored_methods():
    bs = load("blindness_split")
    methods = ["P1", "P2", "N1", "N2", "N3"]                      # P = scored before, N = never scored
    winners = {frozenset(("P1", "P2")): "P1",                    # both prior, supported
               frozenset(("P1", "N1")): "N1", frozenset(("P2", "N2")): "P2",     # one prior, supported
               frozenset(("P2", "N1")): None,                    # one prior, unresolved
               frozenset(("N1", "N2")): "N2", frozenset(("N1", "N3")): "N1"}     # none prior, supported
    out = bs.split_pairs(fake_comparison(methods, winners), frozenset({"P1", "P2"}))
    assert out == {"both": {"pairs": 1, "supported": 1, "unresolved": 0},
                   "one": {"pairs": 6, "supported": 2, "unresolved": 4},
                   "none": {"pairs": 3, "supported": 2, "unresolved": 1}}
    assert sum(v["pairs"] for v in out.values()) == 10 == len(methods) * (len(methods) - 1) // 2


def test_blindness_split_refuses_unknown_method_and_malformed_pairs():
    bs = load("blindness_split")
    cmp = fake_comparison(["A", "B", "C"], {frozenset(("A", "B")): "A"})
    with pytest.raises(bs.SplitError, match="not in the family"):
        bs.split_pairs(cmp, frozenset({"A", "Z"}))
    bad = fake_comparison(["A", "B", "C"], {})
    bad["pairs"][0]["winner"] = "C"                                 # winner is neither of the pair
    with pytest.raises(bs.SplitError, match="neither"):
        bs.split_pairs(bad, frozenset({"A"}))
    short = fake_comparison(["A", "B", "C"], {})
    short["pairs"] = short["pairs"][:2]
    with pytest.raises(bs.SplitError, match="incomplete"):
        bs.split_pairs(short, frozenset({"A"}))


def test_blindness_split_main_writes_both_definitions(tmp_path, capsys):
    bs = load("blindness_split")
    nine = sorted(bs.PRIOR_REGISTERED)
    methods = nine + ["grnboost2_cistarget", "x1", "x2"]
    winners = {frozenset(("clr", "x1")): "x1", frozenset(("grnboost2_cistarget", "x2")): "x2",
               frozenset(("x1", "x2")): "x1", frozenset(("clr", "grnboost2")): "clr"}
    _, cmp_root = write_family(tmp_path, methods, fake_comparison(methods, winners))
    out = tmp_path / "summary"
    assert bs.main([str(cmp_root), "--out", str(out)]) == 0
    res = json.loads((out / "blindness_split_auprc_ratio_baseline.json").read_text(encoding="utf-8"))
    assert res["family"] == "auprc_ratio_baseline"
    assert res["registered_nine"]["methods"] == nine
    assert len(res["ten"]["methods"]) == 10 and "grnboost2_cistarget" in res["ten"]["methods"]
    # 12 methods: 66 pairs. Registered nine: 36 both, 27 one, 3 none. Ten: 45 both, 20 one, 1 none.
    assert [res["registered_nine"]["split"][k]["pairs"] for k in ("both", "one", "none")] == [36, 27, 3]
    assert [res["ten"]["split"][k]["pairs"] for k in ("both", "one", "none")] == [45, 20, 1]
    assert res["ten"]["split"]["none"]["supported"] == 1                       # x1 over x2
    assert res["ten"]["split"]["one"]["supported"] == 2                        # clr/x1 and grnboost2_cistarget/x2
    assert res["ten"]["split"]["both"]["supported"] == 1                       # clr over grnboost2
    assert res["registered_nine"]["split"]["one"]["supported"] == 1 and res["registered_nine"]["split"]["none"]["supported"] == 2
    assert "ten" in capsys.readouterr().out
    # a comparison folder without the family is refused, nothing written
    assert bs.main([str(tmp_path / "nowhere"), "--out", str(tmp_path / "o2")]) == 2
    assert not (tmp_path / "o2").exists()
