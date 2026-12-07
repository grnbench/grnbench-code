"""Screening: a failing proxy leaves a trace, the rule says so, candidate folders cannot collide (release lane B, B4)."""
from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from grnbench import screen
from grnbench.demo import write_demo
from grnbench.infer import MethodSpec, register_method


# --------------------------------------------------------------------------- #
# a proxy that cannot run
# --------------------------------------------------------------------------- #

@pytest.fixture()
def processed(tmp_path):
    rng = np.random.default_rng(0)
    genes = [f"TF{i}" for i in range(3)] + [f"G{i}" for i in range(9)]
    X = rng.gamma(3.0, 1.0, size=(120, len(genes))).astype("float32")      # non-negative, like expression
    X[:, 4] += 1.5 * X[:, 0]
    X[:, 6] += 1.2 * X[:, 1]
    path = tmp_path / "processed.h5ad"
    ad.AnnData(X, obs=pd.DataFrame(index=[f"c{i}" for i in range(120)]), var=pd.DataFrame(index=genes)).write_h5ad(path)
    return path


REFERENCE = {("TF0", "G1"), ("TF1", "G3"), ("TF0", "G5"), ("TF2", "G7")}


def _register_failing_proxy(name="boom_proxy"):
    def boom(expr, tf_names=None, **params):
        raise RuntimeError("the proxy blew up")
    register_method(MethodSpec(name, "always fails", boom, default=False))
    return name


def test_a_failing_proxy_leaves_its_error_text_in_the_row(processed):
    boom = _register_failing_proxy()
    row = screen.screen_processed(processed, ["TF0", "TF1", "TF2"], reference_pairs=REFERENCE,
                                  proxy_methods=["pearson_signed", boom])
    assert np.isfinite(row["reference_auprc_ratio__pearson_signed"])
    assert np.isnan(row[f"reference_auprc_ratio__{boom}"])
    assert "the proxy blew up" in row[f"reference_error__{boom}"] and "RuntimeError" in row[f"reference_error__{boom}"]
    assert "reference_error__pearson_signed" not in row
    # one proxy still scored: the context itself did not fail
    assert not row.get("error")
    assert row["reference_auprc_ratio"] == pytest.approx(row["reference_auprc_ratio__pearson_signed"])


def test_when_every_proxy_fails_the_row_says_so_but_the_context_does_not_fail(processed):
    """Not ``row["error"]``: that would drop every candidate and flip the winner from the baseline to none."""
    boom = _register_failing_proxy()
    row = screen.screen_processed(processed, ["TF0", "TF1", "TF2"], reference_pairs=REFERENCE, proxy_methods=[boom])
    assert "the proxy blew up" in row["reference_error"] and boom in row["reference_error"]
    assert not row.get("error")
    assert np.isnan(row["reference_auprc_ratio"])


def test_a_working_proxy_adds_no_error_columns(processed):
    row = screen.screen_processed(processed, ["TF0", "TF1", "TF2"], reference_pairs=REFERENCE,
                                  proxy_methods=["pearson_signed"])
    assert not [k for k in row if k.startswith("reference_error")] and "error" not in row


# --------------------------------------------------------------------------- #
# the rule text
# --------------------------------------------------------------------------- #

def _rows(**extra):
    base = {"candidate": ["baseline", "recommended"], "context": ["all", "all"], "error": [None, None],
            "edge_stability": [0.2, 0.9], "depth_leakage": [0.0, 0.0], "batch_leakage": [0.0, 0.0],
            "reference_auprc_ratio": [np.nan, np.nan]}
    base.update(extra)
    return pd.DataFrame(base)


def test_a_reference_that_no_proxy_could_score_is_called_unusable_not_absent():
    rows = _rows(reference_contexts=[1, 1], **{"reference_error__pearson_signed": ["ValueError: boom"] * 2})
    ranking, rule = screen.rank_candidates(rows)
    assert rule.startswith("reference unusable (a proxy failed: ")
    assert "pearson_signed" in rule and "ValueError: boom" in rule
    assert "no reference" not in rule
    assert list(ranking.index) == ["baseline", "recommended"]          # the ordering itself is unchanged


def test_a_reference_with_only_non_finite_scores_and_no_error_is_still_unusable():
    ranking, rule = screen.rank_candidates(_rows(reference_contexts=[1, 1]))
    assert rule.startswith("reference unusable (no candidate has a finite reference score")
    assert "D-021" in rule


def test_without_a_reference_the_rule_is_the_old_one():
    _, rule = screen.rank_candidates(_rows())
    assert rule.startswith("no reference: the fixed baseline pipeline (D-021)")


def test_when_every_candidate_failed_the_rule_names_the_first_error():
    rows = _rows().assign(error=["reference scoring failed: x: RuntimeError: the proxy blew up", "other"])
    _, rule = screen.rank_candidates(rows)
    assert rule.startswith("every candidate pipeline failed on at least one context")
    assert "the proxy blew up" in rule


def test_a_proxy_that_failed_for_one_method_is_named_when_ranking_by_that_method():
    rows = _rows(reference_contexts=[1, 1], reference_auprc_ratio__pearson_signed=[1.0, 2.0],
                 reference_auprc_ratio__boom=[np.nan, np.nan],
                 reference_error__boom=["RuntimeError: the proxy blew up"] * 2)
    _, ok_rule = screen.rank_candidates(rows, "pearson_signed")
    assert ok_rule.startswith("AUPRC ratio of pearson_signed")
    _, bad_rule = screen.rank_candidates(rows, "boom")
    assert bad_rule.startswith("reference unusable (a proxy failed: ") and "the proxy blew up" in bad_rule


# --------------------------------------------------------------------------- #
# candidate folders
# --------------------------------------------------------------------------- #

@pytest.fixture(scope="module")
def demo(tmp_path_factory):
    from grnbench.autoprep import diagnose
    d = tmp_path_factory.mktemp("demo_b4")
    paths = write_demo(d, n_cells=600, n_genes=500, n_tfs=10, targets_per_tf=8)
    return paths, paths["tfs"].read_text().split(), diagnose(paths["counts"])


def test_candidates_whose_names_differ_only_in_punctuation_get_their_own_folder(demo, tmp_path, monkeypatch):
    from grnbench import autoprep
    paths, tfs, diag = demo

    def fake_execute(plan, input_path, out_dir, **kwargs):
        return [{"context": c["name"], "out_dir": str(out_dir), "processed": None, "error": "stub", "cli": []}
                for c in plan.contexts]

    monkeypatch.setattr(autoprep, "execute_plan", fake_execute)
    result = screen.screen_candidates(
        diag, paths["counts"], tmp_path / "scr", tf_list=tfs, max_candidates=1,
        extra=[{"name": "my pipe: a", "choices": {}}, {"name": "my pipe| a", "choices": {}}])
    out_dirs = {rec["out_dir"] for recs in result["records"].values() for rec in recs}
    assert len(out_dirs) == len(result["records"]), sorted(out_dirs)       # one folder per candidate
    assert {"my pipe: a", "my pipe| a"} <= set(result["records"])
    assert {"my pipe: a", "my pipe| a"} <= set(result["rows"]["candidate"])
    # the names that never collided keep the folder they always had
    names = {Path(d).name for d in out_dirs}
    assert {"recommended", "baseline"} <= names



def test_screening_with_a_reference_whose_proxy_fails_keeps_the_baseline_and_says_why(demo, tmp_path, monkeypatch):
    """The real path: a reference was supplied, the only proxy cannot run. Before, the rule said "no reference";
    now it says the reference was unusable and why, and the winner is still the fixed baseline (no selection change)."""
    import anndata as ad
    from grnbench import autoprep

    paths, tfs, diag = demo
    boom = _register_failing_proxy()
    genes = tfs[:3] + [f"GENE{i:04d}" for i in range(1, 10)]
    X = np.random.default_rng(0).gamma(3.0, 1.0, size=(120, len(genes))).astype("float32")
    X[:, 4] += 1.5 * X[:, 0]
    processed = tmp_path / "processed.h5ad"
    ad.AnnData(X, obs=pd.DataFrame(index=[f"c{i}" for i in range(120)]), var=pd.DataFrame(index=genes)).write_h5ad(processed)

    def fake_execute(plan, input_path, out_dir, **kwargs):
        return [{"context": c["name"], "out_dir": str(out_dir), "processed": str(processed), "error": None, "cli": []}
                for c in plan.contexts]

    monkeypatch.setattr(autoprep, "execute_plan", fake_execute)
    reference = {(tfs[0], "GENE0002"), (tfs[1], "GENE0003"), (tfs[0], "GENE0005"), (tfs[2], "GENE0007")}
    result = screen.screen_candidates(diag, paths["counts"], tmp_path / "scr", tf_list=tfs[:3],
                                      reference_pairs=reference, proxy_methods=[boom], max_candidates=1)
    assert result["best"] == "baseline"
    assert result["rule"].startswith("reference unusable (a proxy failed: ") and "the proxy blew up" in result["rule"]
    assert "no reference" not in result["rule"]
    assert result["rows"]["error"].isna().all()
    assert result["rows"][f"reference_error__{boom}"].str.contains("the proxy blew up").all()
