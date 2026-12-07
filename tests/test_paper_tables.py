"""paper/make_figures.py: digit-free templates, tables equal the committed reports, reruns are stable."""
import importlib.util
import re
import subprocess
import sys
from pathlib import Path

import pytest
from conftest import requires_paths

ROOT = Path(__file__).resolve().parents[1]
if not (ROOT / "paper" / "make_figures.py").is_file():
    pytest.skip("paper/make_figures.py is not in this tree (a publication export may leave paper/ out); "
                "run these tests in the full private repository", allow_module_level=True)
spec = importlib.util.spec_from_file_location("make_figures", ROOT / "paper" / "make_figures.py")
mf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mf)

pytestmark = pytest.mark.skipif(not (mf.RESULTS / mf.CLEANING_EXP / "rows").exists(), reason="results not checked out")


def test_templates_contain_no_literal_numbers():
    for t in (mf.GEN, mf.MOTIF_CAPTION, mf.SELECTION_CAPTION, mf.CLEANING_CAPTION,
              mf.DATASET_SETS_CAPTION, mf.ALL_COMPARISONS_CAPTION, *mf.MOTIF_STATUS.values(),
              mf.NOT_ADJUSTED, mf.BONF_CAPTION, mf.BONF_FOOTNOTE, mf.ARM_MEANS_CAPTION, mf.STUDY_CAPTION, *mf.ALLM_TEMPLATES):
        assert re.search(r"\d", t) is None, t


# ---- issue #178 option C (D-039) ----

@pytest.mark.parametrize("fn", ["models_real_test12", "motif_lift_auprc", "motif_lift_epr",
                                "selection_reference_free"])
def test_main_tables_label_intervals_as_not_adjusted(fn):
    text = getattr(mf, fn)()
    header = next(l for l in text.splitlines() if l.startswith("| ") and "interval" in l)
    assert "per pair, not adjusted for multiplicity" in header, fn
    assert text.count("not adjusted for multiplicity") >= 2, fn  # caption (or heading) and header


def test_bonferroni_supplement_covers_c4_to_c7_with_the_declared_family_size():
    import json
    from scipy import stats
    recs = mf.bonferroni_records()
    assert {r["claim"] for r in recs} == {"C4", "C5", "C6", "C7"}
    assert {r["claim"]: r["m"] for r in recs if r["claim"] != "C7"} == {"C4": 4, "C5": 4, "C6": 10}
    confirm = json.loads((mf.RESULTS / mf.SELECTION_EXP / "CONFIRM.json").read_text(encoding="utf-8"))
    assert sum(r["claim"] == "C7" for r in recs) == sum(len(v) for v in confirm.values())
    motif = {(r["exp"], r["a"], r["b"]): r for r in mf.motif_lift_records("auprc_ratio")}
    for r in recs:
        if r["claim"] == "C7":
            reg = next(x for x in confirm[r["condition"]] if (x["a"], x["b"]) == (r["a"], r["b"]))
            assert r["m"] == 2 * len(confirm[r["condition"]])
            assert (r["p_holm"], r["supported"]) == (reg["p_a_gt_b"], reg["supported"])
        else:
            reg = motif[(r["exp"], r["a"], r["b"])]
            assert (r["p_holm"], r["supported"]) == (reg["p_a_gt_b"], reg["supported"])
        # the registered numbers are carried, not recomputed differently
        assert (r["n"], r["diff"], r["ci"]) == (reg["n"], reg["diff"], reg["ci"])
        d = r["points"]
        assert len(d) == r["n"] and abs(d.mean() - r["diff"]) < 1e-9
        ref = stats.t.interval(1 - 2 * .05 / r["m"], len(d) - 1, loc=d.mean(), scale=stats.sem(d))
        assert r["bonf_ci"] == pytest.approx(ref, rel=1e-12)
        assert r["bonf_ci"][0] <= r["ci"][0] and r["bonf_ci"][1] >= r["ci"][1]


def test_bonferroni_supplement_table_is_labelled_and_registered():
    text = mf.bonferroni_supplement()
    assert "computed after registration" in text
    assert "Holm" in text and "contains" in text
    assert mf.OUTPUTS["tables/T_S_bonferroni_intervals.md"] is mf.bonferroni_supplement
    body = [l for l in text.splitlines() if l.startswith("| C")]
    assert len(body) == len(mf.bonferroni_records())


def _report_rows(exp: str, label: str, arm: str = "auto") -> dict:
    """(A, B) -> (n, diff, interval, p) from the declared-comparison table of REPORT_REAL.md."""
    text = (mf.RESULTS / exp / "REPORT_REAL.md").read_text(encoding="utf-8")
    block = text.split(f"#### Declared comparisons, {label}, {arm} pipeline")[1].split("####")[0].split("###")[0]
    fam = int(re.search(r"Holm over (\d+) directed", block).group(1))
    out = {}
    for line in block.splitlines():
        cells = [c.strip() for c in line.strip("|").split("|")]
        if len(cells) == 8 and cells[0] not in ("A", "---"):
            out[(cells[0], cells[1])] = (int(cells[2]), cells[3], cells[4], cells[5], fam)
    return out


@pytest.mark.parametrize("metric,label", [("auprc_ratio", "AUPRC ratio"), ("epr", "EPR")])
def test_motif_rows_equal_committed_report(metric, label):
    recs = mf.motif_lift_records(metric)
    assert len(recs) == 6  # C4: 1 pair, C5: 2, C6: 3
    for r in recs:
        rep = _report_rows(r["exp"], label)[(r["a"], r["b"])]
        got = (r["n"], f"{r['diff']:+.3f}", mf._interval(r["ci"]), f"{r['p_a_gt_b']:.3g}", r["family"])
        assert got == rep, (r["exp"], r["a"], r["b"])


def test_all_comparisons_equal_committed_reports():
    rows = mf.all_comparisons_rows()
    assert len(rows) == 36  # (C4: 2 pairs, C5: 2, C6: 5) x 2 metrics x 2 arms
    for claim_exp, label, arm, pair, n, diff, ci, p, supported, fam in rows:
        exp = claim_exp.split("(")[1].rstrip(")")
        a, b = pair.split(" - ")
        rep = _report_rows(exp, label, arm)[(a, b)]
        assert (n, diff, ci, fam) == (rep[0], rep[1], rep[2], rep[4]), (exp, label, arm, pair)
        # the report prints both directions; the table keeps the p of the direction of the estimate
        text = (mf.RESULTS / exp / "REPORT_REAL.md").read_text(encoding="utf-8")
        block = text.split(f"#### Declared comparisons, {label}, {arm} pipeline")[1].split("####")[0].split("###")[0]
        cells = next([c.strip() for c in ln.strip("|").split("|")] for ln in block.splitlines()
                     if ln.startswith(f"| {a} | {b} |"))
        assert p == (cells[5] if diff.startswith("+") or diff == "-0.000" else cells[6]), (exp, label, arm, pair)


def test_dataset_sets_equal_tsv_counts():
    import csv
    from collections import Counter

    for name, claims, exp, n, orgs, n_assays, assays, n_tissues in mf.dataset_sets_rows():
        with open(ROOT / "experiments" / f"{exp}.datasets.tsv", encoding="utf-8", newline="") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        assert n == len(rows) == 20
        assert sum(Counter(r["organism"] for r in rows).values()) == n
        assert orgs == ", ".join(f"{c} {k}" for k, c in sorted(Counter(r["organism"] for r in rows).items(),
                                                              key=lambda kv: (-kv[1], kv[0])))
        assert n_assays == len({r["assay"] for r in rows}) and n_tissues == len({r["tissue"] for r in rows})
    # hand counts from the gap list: a check, not a source
    got = {r[0]: (r[4], r[5], r[7]) for r in mf.dataset_sets_rows()}
    assert got == {"A": ("13 Homo sapiens, 7 Mus musculus", 7, 17), "B": ("15 Homo sapiens, 5 Mus musculus", 4, 18)}


def test_cleaning_rows_equal_committed_summary():
    text = (mf.RESULTS / mf.CLEANING_EXP / "SUMMARY.md").read_text(encoding="utf-8")
    sections = text.split("## Variants")
    own = {m[0]: m[1:] for m in re.findall(r"\| (base\+\S+) \| ([+-][\d.]+) \[(\d+)\] \|", sections[1])}
    shared = {m[0]: m[1:] for m in re.findall(r"\| (base\+\S+) \| ([+-][\d.]+) \[(\d+)\] \|", sections[2])}
    assert own and shared
    for cond, name, n_own, d_own, n_sh, d_sh in mf.cleaning_variants_rows():
        assert (d_own, str(n_own)) == own[name] and (d_sh, str(n_sh)) == shared[name], name


def test_selection_table_matches_json_row_count():
    import json
    data = json.loads((mf.RESULTS / mf.SELECTION_EXP / "CONFIRM.json").read_text(encoding="utf-8"))
    body = mf.selection_reference_free().split("\n\n", 1)[1].strip().splitlines()[2:]
    assert len(body) == sum(len(v) for v in data.values())


def _run_into(out: Path):
    subprocess.run([sys.executable, str(ROOT / "paper" / "make_figures.py"), "--out", str(out)], cwd=ROOT,
                   check=True, capture_output=True)
    return {p.relative_to(out).as_posix(): p.read_bytes() for p in sorted(out.rglob("*")) if p.is_file()}


def test_running_twice_gives_no_diff(tmp_path):
    """Tables and PDF figures are byte-identical across reruns; writes go to tmp, not paper/.

    The PDFs are the byte-compared artifact. PNG bytes are not reproducible across builds
    (library and font versions change the encoding), so the PNGs are only checked to exist.
    """
    first = _run_into(tmp_path / "a")
    assert {"figures/fig1_workflow.pdf", "figures/fig1_workflow.svg", "figures/fig_motif_lift.pdf", "figures/fig_motif_lift.png", "figures/fig_reference_free.pdf",
            "figures/fig_reference_free.png", "figures/fig_methods_overview.pdf",
            "figures/fig_methods_overview.png"} <= set(first)
    second = _run_into(tmp_path / "b")
    assert set(first) == set(second)
    assert {k: v for k, v in first.items() if not k.endswith(".png")} ==         {k: v for k, v in second.items() if not k.endswith(".png")}


def test_motif_figure_data_equals_table():
    for metric in ("auprc_ratio", "epr"):
        items = mf.motif_lift_points(metric)
        assert [(r["claim"], r["a"], r["b"], r["n"], r["diff"], r["ci"]) for r in items] ==                [(r["claim"], r["a"], r["b"], r["n"], r["diff"], r["ci"]) for r in mf.motif_lift_records(metric)]
        for r in items:
            assert len(r["points"]) == r["n"] and abs(r["points"].mean() - r["diff"]) < 1e-9


def test_reference_free_figure_data_equals_confirm_json():
    import json
    data = json.loads((mf.RESULTS / mf.SELECTION_EXP / "CONFIRM.json").read_text(encoding="utf-8"))
    items = mf.selection_points()
    assert [i["condition"] for i in items] == list(data)
    for i in items:
        rec = next(r for r in data[i["condition"]] if (r["a"], r["b"]) == ("baseline", "noref_shipped"))
        assert (i["n"], i["diff"], i["ci"]) == (rec["n"], rec["diff"], rec["ci"])
        assert len(i["points"]) == rec["n"] and abs(i["points"].mean() - rec["diff"]) < 1e-9


def test_study_level_c7_units_come_from_the_committed_collection_table(monkeypatch, tmp_path):
    """The C7 study-level n is the number of CELLxGENE collections in the committed table; a dataset missing from the
    table stops the build instead of silently counting as a study of its own."""
    import pandas as pd
    coll = pd.read_csv(mf.ROOT / mf.COLLECTIONS_B, sep="\t", dtype=str)
    study = [l.split("|") for l in mf.study_level_c7().splitlines() if l.startswith("| study ")]
    assert study and all(int(c[4]) == coll["collection_id"].nunique() for c in study)
    short = tmp_path / "collections.tsv"
    coll.iloc[1:].to_csv(short, sep="\t", index=False)
    monkeypatch.setattr(mf, "COLLECTIONS_B", str(short))
    with pytest.raises(RuntimeError, match="without a row"):
        mf.study_level_c7()


def test_collection_ids_maps_manifest_rows_and_refuses_a_dataset_not_in_the_listing(tmp_path):
    import json
    script = ROOT / "benchmarks" / "collection_ids.py"
    manifest = tmp_path / "m.tsv"
    manifest.write_text("folder\tdataset_id\turl\na/x__d1\td1\thttps://h/v1.h5ad\nb/y__d2\td2\thttps://h/old.h5ad\n",
                        encoding="utf-8")
    listing = tmp_path / "l.json"
    listing.write_text(json.dumps([{"dataset_id": "d1", "dataset_version_id": "v1", "collection_id": "c1",
                                    "collection_name": "one"},
                                   {"dataset_id": "d2", "dataset_version_id": "v2", "collection_id": "c1"}]),
                       encoding="utf-8")
    out = tmp_path / "c.tsv"
    run = subprocess.run([sys.executable, str(script), str(manifest), "--out", str(out), "--listing", str(listing)],
                         capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    rows = [l.split("\t") for l in out.read_text(encoding="utf-8").splitlines()]
    assert [(r[0], r[3], r[4]) for r in rows[1:]] == [("a/x__d1", "yes", "c1"), ("b/y__d2", "no", "c1")]
    assert "2 datasets, 1 collections" in run.stdout
    listing.write_text(json.dumps([{"dataset_id": "d1", "collection_id": "c1"}]), encoding="utf-8")
    run = subprocess.run([sys.executable, str(script), str(manifest), "--out", str(out), "--listing", str(listing)],
                         capture_output=True, text=True)
    assert run.returncode == 2 and "b/y__d2" in run.stderr


# ---- EXP-20261202-GB-1 (all 28 methods): every number below is recomputed here from the raw files, not from
# the summary CSVs or from digest.py, which the generators read or which have no tests of their own ----

ALLM = mf.RESULTS / "EXP-20261202-GB-1"
MOTIF6 = {"motif_prior", "pearson_motif", "grnboost2_motif", "regdiffusion_motif", "pearson_cistarget",
          "grnboost2_cistarget"}
FAM4 = [("auprc_ratio", "baseline"), ("auprc_ratio", "auto"), ("epr", "baseline"), ("epr", "auto")]


def _allm_raw(metric="auprc_ratio", arm="baseline"):
    """(scores of the kept methods x kept datasets, comparison.json) straight from tables/ and compare/."""
    import json

    import pandas as pd
    fam = f"{metric}_{arm}"
    listing = json.loads((ALLM / "tables" / f"listing_{fam}.json").read_text(encoding="utf-8"))
    long = pd.read_csv(ALLM / "tables" / f"table_{fam}.csv")
    wide = long.pivot(index="unit", columns="method", values="score").loc[listing["kept_datasets"],
                                                                         listing["kept_methods"]]
    cmp_ = json.loads((ALLM / "compare" / fam / "comparison.json").read_text(encoding="utf-8"))
    return wide, cmp_, listing


def _table_lines(text):
    return [l for l in text.splitlines() if l.startswith("| ")][1:]  # without the header row


def _cells(line):
    return [c.strip() for c in line.strip().strip("|").split("|")]


@pytest.mark.skipif(not ALLM.exists(), reason="EXP-20261202-GB-1 results not checked out")
def test_allmethods_primary_table_equals_a_recomputation_from_tables_and_comparison_json():
    from scipy import stats
    wide, cmp_, listing = _allm_raw()
    assert wide.shape == (39, 28) and cmp_["n_pairs"] == 378 and cmp_["n_directed_hypotheses"] == 756
    wins = {m: 0 for m in wide.columns}
    losses = dict(wins)
    for p in cmp_["pairs"]:
        if p["winner"] is not None:
            loser = p["b"] if p["winner"] == p["a"] else p["a"]
            wins[p["winner"]] += 1
            losses[loser] += 1
    vs = pd_read(ALLM / "tables" / "vs_control.csv")
    vs = vs[(vs.arm == "baseline") & (vs.metric == "auprc_ratio") & vs.unit.isin(wide.index)]
    rows = {r["method"]: r for r in mf.allm_primary_rows()}
    assert set(rows) == set(wide.columns) and len(rows) == 28
    for m in wide.columns:
        v = wide[m].to_numpy(float)
        lo, hi = stats.t.interval(0.95, len(v) - 1, loc=v.mean(), scale=stats.sem(v))
        r = rows[m]
        assert r["group"] == ("motif prior" if m in MOTIF6 else "expression only"), m
        assert (r["n"], r["wins"], r["losses"], r["unresolved"]) == (39, wins[m], losses[m], 27 - wins[m] - losses[m]), m
        assert (r["mean"], r["lo"], r["hi"]) == pytest.approx((v.mean(), lo, hi), rel=1e-12), m
        g = vs[vs.method == m]
        assert r["above_control"] == int((g.score > g.control_score).sum()), m
        assert r["n_no_score"] == 0 if m != "aracne3" else r["n_no_score"] == 1, m
    # the committed table prints exactly these rows, ordered by the mean (descending)
    text = mf.allm_summary()
    body = _table_lines(text)
    assert len(body) == 28
    assert [_cells(l)[0] for l in body] == [m for m, _ in sorted(((m, rows[m]["mean"]) for m in rows),
                                                                  key=lambda kv: (-kv[1], kv[0]))]
    first = _cells(body[0])
    assert first[0] == "regdiffusion_motif" and first[3] == f"{rows['regdiffusion_motif']['mean']:.3f}"
    # the random control is described under the table, from the control column, never inside a family
    ctl = vs.drop_duplicates("unit").control_score.to_numpy(float)
    assert f"{ctl.mean():.3f}" in text and "no family" in text.lower()


def pd_read(path):
    import pandas as pd
    return pd.read_csv(path)


@pytest.mark.skipif(not ALLM.exists(), reason="EXP-20261202-GB-1 results not checked out")
def test_allmethods_pair_overview_counts_every_family_from_comparison_json():
    text = mf.allm_pairs()
    body = _table_lines(text)
    assert len(body) == 4
    for line, (metric, arm) in zip(body, FAM4):
        wide, cmp_, listing = _allm_raw(metric, arm)
        sup = [p for p in cmp_["pairs"] if p["winner"] is not None]
        c = _cells(line)
        grp = lambda m: "motif" if m in MOTIF6 else "expr"  # noqa: E731
        within_e = [p for p in sup if grp(p["a"]) == grp(p["b"]) == "expr"]
        within_m = [p for p in sup if grp(p["a"]) == grp(p["b"]) == "motif"]
        across = [p for p in sup if grp(p["a"]) != grp(p["b"])]
        assert len(within_e) + len(within_m) + len(across) == len(sup)
        want = [str(len(listing["kept_datasets"])), str(listing["n_scored"]), str(len(listing["kept_methods"])),
                str(cmp_["n_pairs"]), str(cmp_["n_directed_hypotheses"]), str(len(sup)),
                str(cmp_["n_pairs"] - len(sup))]
        assert c[1:8] == want, (metric, arm)
        assert c[8:11] == [str(len(within_e)), str(len(within_m)), str(len(across))]
        assert c[11] == str(sum(grp(p["winner"]) == "motif" for p in across))
    assert [_cells(l)[6] for l in body] == ["269", "271", "251", "245"]  # as the record prints (section 3)


@pytest.mark.skipif(not ALLM.exists(), reason="EXP-20261202-GB-1 results not checked out")
def test_allmethods_pair_list_has_every_pair_once_with_the_registered_decision():
    _, cmp_, _ = _allm_raw()
    body = _table_lines(mf.allm_pair_list())
    assert len(body) == 378
    by_pair = {(p["a"], p["b"]): p for p in cmp_["pairs"]}
    seen = set()
    for l in body:
        a, b, diff, ci, p_ab, p_ba, decision = _cells(l)
        pr = by_pair[(a, b)]
        seen.add((a, b))
        assert diff == f"{pr['difference']:+.3f}"
        assert ci == f"[{pr['simultaneous_ci'][0]:+.3f}, {pr['simultaneous_ci'][1]:+.3f}]"
        assert decision == (pr["winner"] if pr["winner"] else "unresolved")
    assert seen == set(by_pair)


@pytest.mark.skipif(not ALLM.exists(), reason="EXP-20261202-GB-1 results not checked out")
def test_allmethods_secondary_table_matches_the_three_secondary_families():
    body = _table_lines(mf.allm_secondary())
    assert len(body) == 28
    cols = {}
    for k, (metric, arm) in enumerate(FAM4[1:]):
        wide, cmp_, _ = _allm_raw(metric, arm)
        w, lo = {m: 0 for m in wide.columns}, {m: 0 for m in wide.columns}
        for p in cmp_["pairs"]:
            if p["winner"]:
                w[p["winner"]] += 1
                lo[p["b"] if p["winner"] == p["a"] else p["a"]] += 1
        cols[k] = (wide.mean(), w, lo)
    for l in body:
        c = _cells(l)
        for k in range(3):
            mean, w, lo = cols[k]
            got = c[1 + 4 * k: 5 + 4 * k]
            assert got == [f"{mean[c[0]]:.3f}", str(w[c[0]]), str(lo[c[0]]), str(27 - w[c[0]] - lo[c[0]])], (c[0], k)


@pytest.mark.skipif(not ALLM.exists(), reason="EXP-20261202-GB-1 results not checked out")
def test_allmethods_runtime_table_from_the_sizing_and_main_rows():
    import json
    import math
    import statistics
    body = _table_lines(mf.allm_runtime())
    assert len(body) == 28
    for l in body:
        c = _cells(l)
        m = c[0]
        sizing = []
        for ds in ("ds0", "ds1"):
            f = next((ALLM / "sizing" / m / ds / "rows").glob("*.json"))
            r = json.loads(f.read_text(encoding="utf-8"))
            sizing.append(r[f"m_{m}_baseline_seconds"] + r[f"m_{m}_auto_seconds"])
        main = []
        for f in sorted((ALLM / "rows").glob("*.json")):
            r = json.loads(f.read_text(encoding="utf-8"))
            a, b = r.get(f"m_{m}_baseline_seconds"), r.get(f"m_{m}_auto_seconds")
            if a is not None and b is not None and not r.get(f"m_{m}_baseline_error") and not r.get(f"m_{m}_auto_error"):
                if math.isfinite(a) and math.isfinite(b):
                    main.append(a + b)
        assert c[2:4] == [f"{x:,.1f}" for x in sizing], m
        assert c[4] == f"{math.sqrt(sizing[0] * sizing[1]):,.1f}", m
        assert c[5] == f"{statistics.median(main):,.1f}" and c[6] == str(len(main)), m
    assert _cells(body[0])[0] == "propr_rho" and _cells(body[-1])[0] == "genie3"  # shortest and longest, step 1


@pytest.mark.skipif(not ALLM.exists(), reason="EXP-20261202-GB-1 results not checked out")
def test_allmethods_jaccard_table_and_notes_equal_the_files():
    import json

    import pandas as pd
    j = pd.read_csv(ALLM / "jaccard" / "jaccard_summary.csv")
    j = j[j.arm == "baseline"]
    assert len(j) == 378
    notes = json.loads((ALLM / "jaccard" / "jaccard_notes.json").read_text(encoding="utf-8"))["counts"]
    text = mf.allm_jaccard()
    per_method = {}
    for a, b, v in zip(j.method_a, j.method_b, j["mean"]):
        per_method.setdefault(a, []).append(v)
        per_method.setdefault(b, []).append(v)
    rows = {_cells(l)[0]: _cells(l) for l in _table_lines(text) if len(_cells(l)) == 2}
    assert len(rows) == 28
    for m, v in per_method.items():
        assert rows[m][1] == f"{sum(v) / len(v):.3f}", m
    top = j.sort_values("mean", ascending=False).iloc[0]
    assert (top.method_a, top.method_b) == ("bicor", "pearson_signed") and f"{top['mean']:.3f}" in text
    for k in ("missing_lists", "short_lists", "tie_lists", "empty_pairs"):
        assert f"{k.replace('_', ' ')}: {notes[k]}" in text, k
    assert f"{j['mean'].median():.3f}" in text


@pytest.mark.skipif(not ALLM.exists(), reason="EXP-20261202-GB-1 results not checked out")
def test_allmethods_exploratory_table_is_labelled_and_equals_the_decision_files():
    import json
    text = mf.allm_exploratory()
    assert "exploratory" in text.lower() and "never a registered decision" in text
    body = _table_lines(text)
    assert len(body) == 3
    for l in body:
        c = _cells(l)
        d = json.loads((ALLM / "exploratory" / f"exploratory_decisions_{c[0]}.json").read_text(encoding="utf-8"))
        assert c[2:7] == [str(d["supported_exploratory"]), str(d["supported_registered"]),
                          str(d["supported_to_unresolved"]), str(d["unresolved_to_supported"]),
                          str(d["winner_flipped"])], c[0]
    assert [_cells(l)[0] for l in body] == ["failure_as_random", "one_unit_per_group", "log"]


@pytest.mark.skipif(not ALLM.exists(), reason="EXP-20261202-GB-1 results not checked out")
def test_allmethods_new_outputs_equal_the_committed_files_and_are_registered():
    names = {"tables/T_allmethods_summary.md": mf.allm_summary, "tables/T_allmethods_pairs.md": mf.allm_pairs,
             "tables/T_S_allmethods_secondary.md": mf.allm_secondary,
             "tables/T_S_allmethods_pair_list.md": mf.allm_pair_list,
             "tables/T_S_allmethods_runtime.md": mf.allm_runtime, "tables/T_S_allmethods_jaccard.md": mf.allm_jaccard,
             "tables/T_S_allmethods_exploratory.md": mf.allm_exploratory}
    for rel, fn in names.items():
        assert mf.OUTPUTS[rel] is fn, rel
        committed = (ROOT / "paper" / rel).read_bytes().replace(b"\r\n", b"\n")
        assert fn().encode("utf-8") == committed, rel
    assert "figures/fig_methods_overview" in mf.FIGURES


@pytest.mark.skipif(not ALLM.exists(), reason="EXP-20261202-GB-1 results not checked out")
def test_allmethods_overview_figure_inputs_equal_the_primary_table_and_the_figure_script_is_untouched():
    import hashlib
    inp = mf.allm_overview_inputs()
    wide, _, _ = _allm_raw()
    assert inp["methods"] and set(inp["methods"]) == set(wide.columns)
    for m in wide.columns:
        assert inp["mean"][m] == pytest.approx(wide[m].mean(), rel=1e-12)
    # the registered draft figure code is reused, not edited: its sha256 is the one of the record (deviation 11)
    src = (ALLM / "figures_allmethods.py").read_bytes()
    digests = {hashlib.sha256(src).hexdigest(), hashlib.sha256(src.replace(b"\r\n", b"\n")).hexdigest()}
    assert "e3904a794002ad76a5dfc11bf4a37cb91dc131d396debe25c5fe23fef2d0877f" in digests


def test_c9_ledger_row_names_the_experiment_and_a_true_status():
    row = next(l for l in (ROOT / "paper" / "CLAIMS.md").read_text(encoding="utf-8").splitlines()
               if l.startswith("| C9 |"))
    cells = [c.strip() for c in row.strip("|").split("|")]
    assert "EXP-20261202-GB-1" in cells[2]
    assert cells[4] in ("confirmed", "reproduced-computational", "reproduced")  # never draft once confirmatory ran
    for token in re.findall(r"`([^`]+)`", cells[3]):
        assert (ROOT / token).exists() or (ALLM / token).exists(), token


@requires_paths("paper/manuscript/sections/03_methods.md")  # the manuscript sections are not in a publication export
def test_c9_blindness_count_and_split_follow_the_committed_split_file():
    """Items 13 and 14 of the record (2026-12-04): ten methods, not nine, had a score on sets A or B before the run, and
    the supported pairs split 32 of 45 / 130 of 180 / 107 of 153 by how many of the pair's methods those are. The ledger
    row and the manuscript text must say ten and never repeat the registered nine."""
    import json
    split = json.loads((ALLM / "summary" / "blindness_split_auprc_ratio_baseline.json").read_text(encoding="utf-8"))["ten"]
    assert len(split["methods"]) == 10
    row = next(l for l in (ROOT / "paper" / "CLAIMS.md").read_text(encoding="utf-8").splitlines() if l.startswith("| C9 |"))
    assert "ten of the 28 methods" in row and "other 18" in row
    for cls in ("both", "one", "none"):
        assert re.search(rf"\b{split['split'][cls]['supported']}\b", row), cls
        assert re.search(rf"\(of {split['split'][cls]['pairs']}\b", row), cls
    visible = " ".join(re.sub(r"<!--.*?-->", " ", (ROOT / "paper" / "manuscript" / "sections" / n).read_text(encoding="utf-8"),
                              flags=re.S) for n in C9_FILES)
    assert not re.search(r"\b(nine|9) of the 28\b|\bother 19\b|\b19 were not\b", row + " " + visible, flags=re.I)


C9_FILES =("03_methods.md", "04_results.md", "05_discussion_availability.md")
C9_TABLES = ("T_allmethods_summary.md", "T_allmethods_pairs.md", "T_S_allmethods_secondary.md",
             "T_S_allmethods_pair_list.md", "T_S_allmethods_runtime.md", "T_S_allmethods_jaccard.md",
             "T_S_allmethods_exploratory.md")
# numbers that are not results: section references, the registered 10% rule, issue numbers, the 1,000-edge cut, and the
# record's group sizes (17 default and 11 extra methods; 22 expression-only methods). The blindness split is a generated
# summary with supported-pair denominators 45, 180 and 153, so those denominators are allowed alongside its numerators.
C9_NOT_RESULTS = {"3.1", "3.2", "3.3", "3.5", "3.6", "3.8", "3.9", "4.1", "4.2", "4.3", "4.4", "10", "345", "342",
                  "1,000", "1000", "17", "22", "45", "130", "180", "153"}


def _c9_block(name: str) -> str:
    text = (ROOT / "paper" / "manuscript" / "sections" / name).read_text(encoding="utf-8")
    found = re.findall(r"<!-- c9:begin -->(.*?)<!-- c9:end -->", text, flags=re.S)
    return "\n".join(found)


def _c9_numbers(text: str) -> list[str]:
    text = re.sub(r"<!--.*?-->", " ", text, flags=re.S)  # visible text only: a source comment is not a claim
    text = re.sub(r"\d{4}-\d{2}-\d{2}", " ", text)  # dates
    text = re.sub(r"EXP-\d{8}-[A-Z]{2}-\d", " ", text)  # experiment ids
    text = re.sub(r"`[^`]*`", " ", text)  # method and dataset ids in code spans
    out = []
    for tok in re.findall(r"[+\-−]?\d[\d,]*(?:\.\d+)?(?:e[+\-]\d+)?", text):
        tok = tok.lstrip("+-−").rstrip(",")
        if len(tok) > 1:  # a single digit is a count of words ("one dataset", "n = 2"), not a result
            out.append(tok)
    return out


@requires_paths("paper/manuscript/sections/03_methods.md")  # the manuscript sections are not in a publication export
def test_c9_manuscript_numbers_come_from_the_generated_tables_and_the_text_states_the_status():
    # The C9 text sits in the manuscript only between <!-- c9:begin --> and <!-- c9:end --> markers, and only until the team
    # decides on D-010 and on the D-063 V1 scope. While the ledger said `confirmed`, rule 3 of paper/README.md made `--submission`
    # fail while it was there; since the ledger says `reproduced` only that decision keeps it out of a submission. With no
    # marker anywhere the test has nothing to check; with a marker in one section file, all three must carry their part.
    present = {name: bool(_c9_block(name)) for name in C9_FILES}
    if not any(present.values()):
        pytest.skip("no C9 text in the manuscript (it waits for a decision on D-063 and D-010)")
    assert all(present.values()), f"the C9 text must sit between c9:begin and c9:end in every one of {C9_FILES}: {present}"
    tables = "\n".join((ROOT / "paper" / "tables" / t).read_text(encoding="utf-8") for t in C9_TABLES)
    known = {t.lstrip("+-−").rstrip(",") for t in re.findall(r"[+\-−]?\d[\d,]*(?:\.\d+)?(?:e[+\-]\d+)?", tables)}
    stray = {}
    for name in C9_FILES:
        for tok in _c9_numbers(_c9_block(name)):
            if tok not in known and tok not in C9_NOT_RESULTS:
                stray.setdefault(name, set()).add(tok)
    assert not stray, f"numbers of the C9 text that no generated table holds: {stray}"
    results = _c9_block("04_results.md")
    c9_row = next(l for l in (ROOT / "paper" / "CLAIMS.md").read_text(encoding="utf-8").splitlines() if l.startswith("| C9 |"))
    status = [c.strip() for c in c9_row.strip("|").split("|")][4]
    everything = "\n".join(_c9_block(n) for n in C9_FILES)
    if status == "confirmed":  # today: the text must say it is confirmed and that no second person has rerun it
        assert "confirmed" in results and "no second person" in results
    else:  # promoted in the ledger: the wording of today must have been rewritten in the same commit
        stale = [w for w in ("confirmed", "no second person", "pending (#345)") if w in everything]
        assert not stale, f"C9 is {status} in the ledger but the manuscript text still says: {stale}"
    # Table 2 of the manuscript is a verbatim copy of the generated table: header, separator and the 28 method rows
    generated = (ROOT / "paper" / "tables" / "T_allmethods_summary.md").read_text(encoding="utf-8").split("\n")
    in_text = {ln.strip() for ln in results.split("\n")}
    missing = [ln for ln in generated if ln.startswith("|") and ln.strip() not in in_text]
    assert not missing, f"rows of T_allmethods_summary.md that the Results text does not hold: {missing[:2]}"
    if status != "reproduced":  # until the ledger says so, no sentence of the C9 text may say the claim is reproduced
        for name in C9_FILES:
            assert not re.search(r"C9[^.]*[ ](is|was) reproduced", _c9_block(name)), name
