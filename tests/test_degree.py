"""Degree baselines and the per-TF AUPRC ratio on made-up data with known answers (EXP-20261105-LM-1)."""
import numpy as np
import pandas as pd
import pytest

from grnbench.eval.degree import degree_baselines, per_tf_auprc_ratio, random_average_precision
from grnbench.eval.metrics import evaluate_ranking, expected_average_precision


def _universe(tfs, genes):
    return pd.DataFrame([(s, g) for s in tfs for g in genes if s != g], columns=["source", "target"])


TFS = ["T1", "T2", "T3"]
GENES = TFS + [f"G{i}" for i in range(20)]
U = _universe(TFS, GENES)
# evaluation half: T1 has 8 targets, T2 has 6, T3 has 2 (below min_pos=5)
EVAL = {("T1", f"G{i}") for i in range(8)} | {("T2", f"G{i}") for i in range(10, 16)} | {("T3", "G0"), ("T3", "G1")}


def test_degree_baselines_use_reference_degrees():
    ref = {("t1", "g0"), ("T1", "G1"), ("T2", "G1")}          # names match case-insensitively
    b = degree_baselines(U, ref)
    tf = b["tf_degree"].set_index(["source", "target"]).weight
    tg = b["target_degree"].set_index(["source", "target"]).weight
    dp = b["degree_product"].set_index(["source", "target"]).weight
    assert tf[("T1", "G5")] == 2 and tf[("T2", "G5")] == 1 and tf[("T3", "G5")] == 0
    assert tg[("T3", "G1")] == 2 and tg[("T3", "G0")] == 1 and tg[("T3", "G9")] == 0
    assert dp[("T1", "G1")] == 3 * 3 and dp[("T3", "G9")] == 1
    assert all(len(v) == len(U) for v in b.values())


@pytest.mark.parametrize("n,r", [(1, 1), (10, 2), (50, 5), (5000, 5), (300, 300)])
def test_random_average_precision_is_the_all_tied_expectation(n, r):
    y = np.r_[np.ones(r), np.zeros(n - r)]
    assert random_average_precision(n, r) == pytest.approx(expected_average_precision(np.ones(n), y), rel=1e-12)


def test_random_average_precision_matches_simulation():
    rng = np.random.default_rng(1)
    n, r = 200, 4
    y = np.r_[np.ones(r), np.zeros(n - r)]
    sims = [expected_average_precision(np.arange(n, 0, -1.0), rng.permutation(y)) for _ in range(20000)]
    assert np.mean(sims) == pytest.approx(random_average_precision(n, r), rel=0.02)
    assert random_average_precision(n, r) / (r / n) > 2           # why prevalence is the wrong denominator


def test_tf_constant_score_has_per_tf_ratio_exactly_one():
    """Negative control: a score constant within each TF cannot rank targets, whatever its pooled value."""
    tf = degree_baselines(U, EVAL)["tf_degree"]               # the TF degrees are the evaluation degrees
    r = per_tf_auprc_ratio(tf, EVAL, U)
    assert r["n_tfs"] == 2 and set(r["per_tf"]) == {"T1", "T2"}
    assert r["macro_auprc_ratio"] == pytest.approx(1.0, abs=1e-12)
    assert evaluate_ranking(tf, EVAL, with_curve=False, universe=U)["auprc_ratio"] > 1.2


def test_random_scores_average_one():
    """A random score's per-TF ratio averages 1 over many TFs (prevalence would put it near 2)."""
    rng = np.random.default_rng(2)
    tfs, genes = [f"T{i}" for i in range(300)], [f"G{i}" for i in range(400)]
    u = _universe(tfs, genes)
    gold = {(t, genes[j]) for t in tfs for j in rng.choice(400, 5, replace=False)}
    r = per_tf_auprc_ratio(u.assign(weight=rng.random(len(u))), gold, u)
    assert r["n_tfs"] == 300 and r["macro_auprc_ratio"] == pytest.approx(1.0, abs=0.1)


def test_oracle_reaches_the_per_tf_maximum():
    """Positive control: positives first in every row gives AP 1, so each TF's ratio is 1 / E[AP of random]."""
    oracle = U.assign(weight=[1.0 if (s, t) in EVAL else 0.0 for s, t in zip(U.source, U.target)])
    r = per_tf_auprc_ratio(oracle, EVAL, U)
    n_row = len(GENES) - 1
    want = (1 / random_average_precision(n_row, 8) + 1 / random_average_precision(n_row, 6)) / 2
    assert r["macro_auprc_ratio"] == pytest.approx(want, rel=1e-12)


def test_untied_row_uses_plain_average_precision():
    rng = np.random.default_rng(0)
    u1 = _universe(["T1"], GENES)
    e = u1.assign(weight=rng.random(len(u1)))
    gold = {p for p in EVAL if p[0] == "T1"}
    ap = evaluate_ranking(e, gold, with_curve=False, universe=u1)["auprc"]
    got = per_tf_auprc_ratio(e, gold, u1, min_pos=1)
    assert got["macro_auprc_ratio"] == pytest.approx(ap / random_average_precision(len(u1), 8), rel=1e-12)


def test_missing_pairs_tie_at_the_bottom():
    u1 = _universe(["T1"], GENES)
    gold = {p for p in EVAL if p[0] == "T1"}
    part = pd.DataFrame(sorted(gold), columns=["source", "target"]).assign(weight=1.0)   # only the positives listed
    got = per_tf_auprc_ratio(part, gold, u1, min_pos=1)
    assert got["macro_auprc_ratio"] == pytest.approx(1 / random_average_precision(len(u1), 8), rel=1e-12)


def test_labelled_restricts_rows_to_reference_targets():
    """Knowing which genes are targets at all does not help once rows hold only labelled targets."""
    labelled = {t for _, t in EVAL}
    knows_targets = U.assign(weight=U.target.isin(labelled).astype(float))
    full = per_tf_auprc_ratio(knows_targets, EVAL, U)
    lab = per_tf_auprc_ratio(knows_targets, EVAL, U, labelled=labelled)
    assert full["macro_auprc_ratio"] > 1.2
    assert lab["macro_auprc_ratio"] == pytest.approx(1.0, abs=1e-12)


def test_no_qualifying_tf_gives_nan():
    r = per_tf_auprc_ratio(U.assign(weight=1.0), {("T3", "G0")}, U)
    assert r["n_tfs"] == 0 and np.isnan(r["macro_auprc_ratio"])


def _fake_rows(n, model_pooled, floor_pooled, seed=0):
    """Rows as degree_floor.run_task writes them, with known model and floor values."""
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
    import degree_floor as df
    rng = np.random.default_rng(seed)
    rows = []
    for i in range(n):
        row = {"task": f"d{i}", "status": "completed", "flags": [], "gate": {}}
        for arm in df.ARMS:
            row[arm] = {}
            for m in df.MODELS:
                v = model_pooled + rng.normal(0, .05)
                row[arm][m] = {k: v for k in df.METRICS} | {"committed_auprc_ratio": v, "committed_epr": v}
                row["gate"][f"{m}|{arm}|auprc_ratio"] = 0.0
            for c in df.CONTROLS:
                v = floor_pooled + rng.normal(0, .05) if c == "degree_product" else 1.0 + rng.normal(0, .05)
                row[arm][c] = {k: v for k in df.METRICS}
        rows.append(row)
    return df, rows


@pytest.mark.parametrize("model,floor,fires", [(3.0, 1.5, False), (3.0, 2.2, True), (1.5, 2.5, True)])
def test_report_decision_on_made_up_rows(tmp_path, model, floor, fires):
    """Known answers: share = (floor - 1) / (model - 1) is 0.25, 0.6 and above 1; the rule fires at >= 0.5."""
    import json
    df, rows = _fake_rows(12, model, floor)
    (tmp_path / "out" / "rows").mkdir(parents=True)
    (tmp_path / "committed" / "rows").mkdir(parents=True)
    for r in rows:
        (tmp_path / "out" / "rows" / f"{r['task']}.json").write_text(json.dumps(r), encoding="utf-8")
        (tmp_path / "committed" / "rows" / f"{r['task']}.json").write_text("{}", encoding="utf-8")
    assert df.main(["report", "--out", str(tmp_path / "out"), "--committed", str(tmp_path / "committed")]) == 0
    res = json.loads((tmp_path / "out" / "RESULTS.json").read_text(encoding="utf-8"))
    share = res["arms"]["auto"]["floor_share"]["pearson_signed"]
    assert share == pytest.approx((floor - 1) / (model - 1), abs=.05)
    assert res["decision"].startswith("degree floor matters") is fires
    winner = {r["a"]: r["supported"] for r in res["arms"]["auto"]["q1"]}["pearson_signed"]
    assert winner == ("pearson_signed" if model > floor else "degree_product")
    q3 = {r["a"]: r["supported"] for r in res["arms"]["auto"]["q3"]}       # target_degree is ~1 in the made-up rows
    assert q3["pearson_signed"] == "pearson_signed"
    assert b"\r" not in (tmp_path / "out" / "SUMMARY.md").read_bytes()   # results are stored byte for byte


def test_run_task_refuses_a_pair_in_both_reference_halves(tmp_path):
    """The floor reads the selection half only; a pair in both halves would leak an evaluation edge into it."""
    df, _ = _fake_rows(1, 2.0, 1.5)
    (tmp_path / "committed" / "rows").mkdir(parents=True)
    (tmp_path / "committed" / "rows" / "d0.json").write_text("{}", encoding="utf-8")
    tdir = tmp_path / "run" / "artifacts" / "d0"
    tdir.mkdir(parents=True)
    (tdir / "reference_selection.tsv").write_text("source\ttarget\nTF1\tG1\nTF1\tG2\n", encoding="utf-8")
    (tdir / "reference_evaluation.tsv").write_text("source\ttarget\nTF1\tG2\nTF1\tG3\n", encoding="utf-8")
    with pytest.raises(ValueError, match="1 pairs in both reference halves"):
        df.run_task("d0", tmp_path / "run", tmp_path / "committed", models=["pearson_signed"])
