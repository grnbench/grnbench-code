"""Mixed gene nomenclature: refused by default, a double lock to go on anyway, everything recorded (D-038).

"Mixed nomenclature" is a sample that mixes species (human and mouse gene ids, symbols or a curated organism
column; ``test_mixed_species.py``). Ensembl ids next to symbols within one species are normal (CELLxGENE files
keep the Ensembl id of every gene without a symbol) and are not refused (real-data scan of 2026-10-29: an
identifier-type rule would have refused 129 of 232 single-species datasets). Proceeding takes both ``--allow-mixed-nomenclature`` and ``--mixed-nomenclature-reason TEXT``
(``allow_mixed_nomenclature`` / ``mixed_nomenclature_reason`` in Python, a checkbox and a text box in the
interface); either one alone refuses, and a placeholder reason is refused. An override is recorded in
``manifest['args']``, a ``nomenclature_override`` block, the plan and its replayed command, the report, the
portable diagnostics and the terminal. Pure samples are unchanged.
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import anndata as ad
import pytest

from grnbench import context
from grnbench.autoprep import diagnose, execute_plan, plan_preprocessing
from grnbench.cli import main as prep_main
from grnbench.demo import write_demo
from grnbench.diagnostics import read_diagnostics
from grnbench.pipeline import PrepError, run_prep

ROOT = Path(__file__).resolve().parents[1]
APP = ROOT / "src" / "grnbench" / "ui" / "app.py"
REASON = "barnyard control: only the species-mixing rate is read, no network is scored"
ALLOW = "--allow-mixed-nomenclature"
WHY = "--mixed-nomenclature-reason"
BANNER = "MIXED NOMENCLATURE OVERRIDE"


def _variant(src: dict, folder: Path, *, rename=None, organism=None) -> Path:
    """The demo with renamed genes or an organism column, next to the same README and TF list."""
    adata = ad.read_h5ad(src["counts"])
    if rename is not None:
        adata.var_names = [rename(i, g) for i, g in enumerate(adata.var_names)]
    if organism is not None:
        n = adata.n_obs
        k = int(round(n * organism))
        adata.obs["organism"] = ["Homo sapiens"] * (n - k) + ["Mus musculus"] * k
    folder.mkdir(parents=True)
    for f in src["counts"].parent.iterdir():
        if f.name != "counts.h5ad":
            shutil.copy(f, folder / f.name)
    adata.write_h5ad(folder / "counts.h5ad")
    return folder / "counts.h5ad"


@pytest.fixture(scope="module")
def demo(tmp_path_factory):
    d = tmp_path_factory.mktemp("mixednom")
    paths = write_demo(d / "demo", n_cells=900, n_genes=700, n_tfs=12, targets_per_tf=10)
    tfs = paths["tfs"].read_text().split()
    keep = set(tfs)              # the TFs keep their names, so a TF list still matches (as a barnyard's human TFs)
    to_ids = lambda i, g: g if g in keep else (f"ENSG{i:011d}" if i % 2 else f"ENSMUSG{i:011d}")  # noqa: E731
    mixed = _variant(paths, d / "mixed", rename=to_ids)                    # ~49% human, ~49% mouse Ensembl ids
    species = _variant(paths, d / "species", organism=0.4)                 # 40% mouse cells in obs['organism']
    # the same ids with a symbol source (D-028): var['feature_name'] in the file, and the same as a table. A
    # mixed sample goes on under both locks only when it also passes D-028.
    mapped = _variant(paths, d / "mapped", rename=to_ids)
    adata = ad.read_h5ad(mapped)
    adata.var["feature_name"] = [n if n in keep else (f"GENE{i}" if n.startswith("ENSG") else f"Gene{i}")
                                 for i, n in enumerate(adata.var_names)]
    adata.write_h5ad(mapped)
    table = d / "id_to_symbol.tsv"
    table.write_text("id\tsymbol\n" + "".join(f"{n}\t{s}\n" for n, s in zip(adata.var_names, adata.var["feature_name"])),
                     encoding="utf-8")
    return {"pure": paths["counts"], "mixed": mixed, "species": species, "mapped": mapped, "table": table,
            "tfs": tfs, "dir": d, "paths": paths}


def _manifest(out: Path) -> dict:
    return json.loads((out / "manifest.json").read_text(encoding="utf-8"))


# -- the rule's constants ------------------------------------------------------------------------------------ #

def test_reason_rules_are_named_constants_and_no_identifier_type_rule_is_left():
    assert not hasattr(context, "MIXED_ID_TYPE_MIN_SHARE")      # dropped after the real-data scan of 2026-10-29
    assert context.MIN_OVERRIDE_REASON_CHARS == 15
    assert {"ok", "yes", "test"} <= context.PLACEHOLDER_REASON_WORDS
    from grnbench import diagnostics
    assert diagnostics.OVERRIDE_TITLE == context.OVERRIDE_BANNER


def test_human_and_mouse_ensembl_ids_are_refused_by_default(demo):
    with pytest.raises(context.MixedNomenclatureError) as err:
        diagnose(demo["mixed"])
    msg = str(err.value)
    assert "ENSG" in msg and "ENSMUSG" in msg and "49%" in msg and "split the file by species" in msg, msg
    assert ALLOW in msg and WHY in msg, "the refusal says how to go on anyway"
    with pytest.raises(PrepError, match="mixed-species"):
        run_prep(demo["mixed"], demo["dir"] / "mixed_default", force=True)


@pytest.mark.parametrize("share", [0.25, 0.30, 0.50])
def test_a_single_species_matrix_with_unnamed_ensembl_genes_runs_without_refusal(demo, tmp_path, share):
    """CELLxGENE-style: every gene without a symbol keeps its Ensembl id (20-30% of the features in the
    registered human datasets). One species, so no refusal, no lock needed; the hygiene warning stays."""
    import numpy as np
    step = round(1 / share)
    keep = {g for g in ad.read_h5ad(demo["paths"]["counts"]).var_names if g.upper().startswith("MT-")}
    path = _variant(demo["paths"], tmp_path / "unnamed",
                    rename=lambda i, g: g if g in keep or i % step else f"ENSG{i:011d}")
    names = ad.read_h5ad(path).var_names
    assert abs(np.mean([n.startswith("ENSG") for n in names]) - share) < 0.06
    assert context.mixed_nomenclature_evidence(ad.read_h5ad(path)) == []
    diag = diagnose(path)
    assert diag.nomenclature_override is None
    assert diag.id_verdict["verdict"] == "mixed"
    gate = next(g for g in diag.qc.gates if g.name == "gene_id_type")
    assert gate.status == "warn" and "MIXED" in gate.detail, "the hygiene warning for mixed identifiers stays"
    plan = plan_preprocessing(diag, tf_list=demo["tfs"], choices={"context_scope": "pooled"})
    assert "allow_mixed_nomenclature" not in plan.decisions and not any(BANNER in w for w in plan.warnings)
    res = run_prep(path, tmp_path / "run", force=True)
    assert "nomenclature_override" not in res.manifest and "allow_mixed_nomenclature" not in res.manifest["args"]


# -- D-038 reads the raw names before D-028 (LD's decision on #187) ------------------------------------------ #

def test_the_mixed_species_refusal_comes_before_the_identifier_policy(demo):
    """Raw human+mouse Ensembl ids: D-028 alone refuses them too (no symbol source), D-038 is named first."""
    from grnbench.ingest import IdentifierPolicyError, load_any
    with pytest.raises(IdentifierPolicyError):
        load_any(demo["mixed"])                                # D-028 on its own is unchanged
    with pytest.raises(context.MixedNomenclatureError, match="Refusing a mixed-species"):
        diagnose(demo["mixed"])
    with pytest.raises(PrepError, match="Refusing a mixed-species"):
        run_prep(demo["mixed"], demo["dir"] / "order_default", force=True)


def test_one_species_with_unmapped_ensembl_ids_is_not_called_mixed(demo, tmp_path):
    """Pure mouse Ensembl ids: no mixed-species evidence, so D-028 stands alone and says what it always said."""
    from grnbench.ingest import IdentifierPolicyError
    keep = set(demo["tfs"])
    path = _variant(demo["paths"], tmp_path / "mouse", rename=lambda i, g: g if g in keep else f"ENSMUSG{i:011d}")
    assert context.mixed_nomenclature_evidence(ad.read_h5ad(path)) == []
    with pytest.raises(IdentifierPolicyError, match="more than 90%"):
        diagnose(path)
    with pytest.raises(IdentifierPolicyError, match="more than 90%"):
        run_prep(path, tmp_path / "out", force=True)


def test_both_locks_do_not_lift_d028(demo, tmp_path):
    """A complete override does not make an input without a symbol source acceptable: D-028 refuses it."""
    from grnbench.ingest import IdentifierPolicyError
    with pytest.raises(IdentifierPolicyError, match="more than 90%"):
        diagnose(demo["mixed"], allow_mixed_nomenclature=True, mixed_nomenclature_reason=REASON)
    with pytest.raises(IdentifierPolicyError, match="more than 90%"):
        run_prep(demo["mixed"], tmp_path / "out", force=True, allow_mixed_nomenclature=True,
                 mixed_nomenclature_reason=REASON)
    with pytest.raises(context.MixedNomenclatureError, match="needs"):       # an incomplete override is named first
        diagnose(demo["mixed"], allow_mixed_nomenclature=True)


@pytest.mark.parametrize("lock, other", [({"allow_mixed_nomenclature": True}, "mixed_nomenclature_reason"),
                                         ({"mixed_nomenclature_reason": REASON}, "allow_mixed_nomenclature")])
def test_one_lock_alone_is_named_first_even_when_d028_refuses_a_single_species_input(demo, tmp_path, lock, other):
    """LD's review of #187: an incomplete lock is refused whatever the data (before other work), also when the input
    is a pure mouse file D-028 refuses and D-038 has no evidence on. Both entry points name the missing lock."""
    keep = set(demo["tfs"])
    path = _variant(demo["paths"], tmp_path / "mouse", rename=lambda i, g: g if g in keep else f"ENSMUSG{i:011d}")
    assert context.mixed_nomenclature_evidence(ad.read_h5ad(path)) == []
    with pytest.raises(context.MixedNomenclatureError, match=other):
        diagnose(path, **lock)
    with pytest.raises(PrepError, match=other):
        run_prep(path, tmp_path / "out", force=True, **lock)


def test_both_locks_on_a_single_species_d028_refusal_leave_d028_alone(demo, tmp_path):
    """The complete pair overrides nothing here: D-028 still refuses the pure mouse file, with its own message."""
    from grnbench.ingest import IdentifierPolicyError
    keep = set(demo["tfs"])
    path = _variant(demo["paths"], tmp_path / "mouse", rename=lambda i, g: g if g in keep else f"ENSMUSG{i:011d}")
    with pytest.raises(IdentifierPolicyError, match="more than 90%"):
        diagnose(path, allow_mixed_nomenclature=True, mixed_nomenclature_reason=REASON)


def test_both_locks_with_a_valid_mapping_go_on_with_two_distinct_records(demo, tmp_path):
    """The same ids with a two-column table: D-028 maps them, D-038 records its override, each in its own block."""
    diag = diagnose(demo["mixed"], gene_mapping_path=demo["table"], allow_mixed_nomenclature=True,
                    mixed_nomenclature_reason=REASON)
    assert diag.nomenclature_override["accepted"] is True and diag.nomenclature_override["reason"] == REASON
    man = run_prep(demo["mixed"], tmp_path / "run", force=True, gene_mapping_path=demo["table"],
                   allow_mixed_nomenclature=True, mixed_nomenclature_reason=REASON).manifest
    assert man["nomenclature_override"]["accepted"] is True and man["nomenclature_override"]["reason"] == REASON
    provenance = man["ingest"]["identifier_provenance"]
    assert provenance["policy"] == "D-028" and provenance["mapping_source"]["sha256"]
    assert "reason" not in provenance and "nomenclature_override" not in provenance


# -- each lock alone refuses --------------------------------------------------------------------------------- #

def test_the_allow_flag_alone_refuses_and_names_the_reason_flag(demo, tmp_path, capsys):
    assert prep_main([str(demo["mixed"]), "--out", str(tmp_path / "a"), ALLOW, "--force"]) == 1
    err = capsys.readouterr().err
    assert WHY in err and "both" in err, err
    with pytest.raises(context.MixedNomenclatureError, match="mixed_nomenclature_reason"):
        diagnose(demo["mixed"], allow_mixed_nomenclature=True)
    with pytest.raises(PrepError, match="mixed_nomenclature_reason"):
        run_prep(demo["mixed"], tmp_path / "b", force=True, allow_mixed_nomenclature=True)


def test_the_reason_alone_refuses_and_names_the_allow_flag(demo, tmp_path, capsys):
    assert prep_main([str(demo["mixed"]), "--out", str(tmp_path / "a"), WHY, REASON, "--force"]) == 1
    err = capsys.readouterr().err
    assert ALLOW in err and "both" in err, err
    with pytest.raises(context.MixedNomenclatureError, match="allow_mixed_nomenclature"):
        diagnose(demo["mixed"], mixed_nomenclature_reason=REASON)
    with pytest.raises(PrepError, match="allow_mixed_nomenclature"):
        run_prep(demo["mixed"], tmp_path / "b", force=True, mixed_nomenclature_reason=REASON)


def test_grnbench_run_refuses_one_lock_too(demo, tmp_path, capsys):
    from grnbench.cli_run import main as run_main
    assert run_main(["--data", str(demo["mixed"]), "--out", str(tmp_path / "run"), "--methods", "pearson_signed",
                     ALLOW, "--force"]) != 0
    assert WHY in capsys.readouterr().err


# -- a trivial reason is refused ----------------------------------------------------------------------------- #

@pytest.mark.parametrize("reason", ["", "   ", "ok", "yes", "test", "short reason", "ok ok ok ok ok ok ok",
                                    "testtesttesttest", "yes, test, ok, n/a, todo", "xxxxxxxxxxxxxxxxxxxx",
                                    "aaaa bbbb aaaa bbbb"])
def test_a_trivial_reason_is_refused(reason):
    assert context.override_reason_problem(reason) is not None, reason


@pytest.mark.parametrize("reason", [REASON, "mouse PDX stroma kept on purpose", "barnyard control"])
def test_a_real_reason_is_accepted(reason):
    assert context.override_reason_problem(reason) is None, context.override_reason_problem(reason)


def test_a_trivial_reason_is_refused_everywhere(demo, tmp_path, capsys):
    assert prep_main([str(demo["mixed"]), "--out", str(tmp_path / "a"), ALLOW, WHY, "ok", "--force"]) == 1
    assert "at least 15 characters" in capsys.readouterr().err
    with pytest.raises(context.MixedNomenclatureError, match="placeholder"):
        diagnose(demo["mixed"], allow_mixed_nomenclature=True, mixed_nomenclature_reason="test test test test")
    with pytest.raises(PrepError, match="at least 15 characters"):
        run_prep(demo["mixed"], tmp_path / "b", force=True, allow_mixed_nomenclature=True,
                 mixed_nomenclature_reason="yes")


# -- both locks proceed and record everything ---------------------------------------------------------------- #

@pytest.mark.parametrize("which, shares", [("mapped", {"human": 0.5, "mouse": 0.5}),
                                           ("species", {"human": 0.6, "mouse": 0.4})])
def test_both_locks_proceed_and_record_everything(demo, tmp_path, capsys, which, shares):
    out = tmp_path / "run"
    assert prep_main([str(demo[which]), "--out", str(out), ALLOW, WHY, REASON, "--force"]) == 0
    printed = capsys.readouterr()
    assert BANNER in printed.err and REASON in printed.err, "the terminal prints the override"
    man = _manifest(out)
    assert man["args"]["allow_mixed_nomenclature"] is True and man["args"]["mixed_nomenclature_reason"] == REASON
    block = man["nomenclature_override"]
    assert block["accepted"] is True and block["reason"] == REASON and block["evidence"]
    got = {k: v for row in block["shares"] for k, v in row.items() if k in shares}
    assert got == pytest.approx(shares, abs=0.02), block["shares"]
    assert any(BANNER in w for w in man["warnings"])
    report = (out / "report.md").read_text(encoding="utf-8")
    head = report.split("## Ingest", 1)[0]
    assert BANNER in head and REASON in head, "the warning is at the top of the report"
    diag = read_diagnostics(out / "diagnostics.json")
    entry = diag["prep"]["default"]["all_cells"]
    assert entry["nomenclature_override"]["accepted"] is True
    assert entry["nomenclature_override"]["reason"] == REASON
    assert entry["nomenclature_override"]["shares"] == block["shares"]
    assert BANNER in report.split("## Pipeline diagnostics", 1)[1], "the diagnostics section shows it too"


def test_the_python_api_and_the_plan_carry_both_locks(demo, tmp_path):
    diag = diagnose(demo["mapped"], allow_mixed_nomenclature=True, mixed_nomenclature_reason=REASON)
    assert diag.nomenclature_override["accepted"] is True and diag.nomenclature_override["reason"] == REASON
    plan = plan_preprocessing(diag, tf_list=demo["tfs"], choices={"context_scope": "pooled"})
    assert plan.value("allow_mixed_nomenclature") is True and plan.value("mixed_nomenclature_reason") == REASON
    assert any(BANNER in w for w in plan.warnings)
    again = type(plan).from_dict(json.loads(json.dumps(plan.to_dict(), default=str)))
    assert again.value("mixed_nomenclature_reason") == REASON, "plan.json keeps the override"
    argv = plan.cli_args("in.h5ad", "out", seed=0)
    assert argv[argv.index(WHY) + 1] == REASON and ALLOW in argv
    assert argv[argv.index(ALLOW) + 1].startswith("--"), "the allow flag is a bare flag, not a value"


def test_grnbench_run_proceeds_with_both_locks_and_prints_the_warning_at_the_end(demo, tmp_path, capsys):
    from grnbench.cli_run import main as run_main
    out = tmp_path / "run"
    assert run_main(["--data", str(demo["mapped"]), "--out", str(out), "--methods", "pearson_signed", "--tf-list",
                     str(Path(demo["pure"]).parent / "tfs.txt"), ALLOW, WHY, REASON, "--force"]) == 0
    text = capsys.readouterr()
    both = text.out + text.err
    assert both.count(BANNER) >= 2, "printed by the prep stage and again in the run summary"
    assert _manifest(out / "prep")["nomenclature_override"]["reason"] == REASON
    entry = read_diagnostics(out / "diagnostics.json")["prep"]["default"]["all_cells"]
    assert entry["nomenclature_override"]["reason"] == REASON


# -- replaying cli_args gives the same manifest and warnings ------------------------------------------------- #

def test_replaying_the_recorded_command_gives_the_same_manifest_and_warnings(demo, tmp_path, capsys):
    diag = diagnose(demo["mapped"], allow_mixed_nomenclature=True, mixed_nomenclature_reason=REASON)
    plan = plan_preprocessing(diag, tf_list=demo["tfs"], choices={"context_scope": "pooled"})
    rec = execute_plan(plan, demo["mapped"], tmp_path / "run", tf_list=demo["tfs"], seed=0, force=True)[0]
    assert rec["error"] is None, rec["error"]
    assert ALLOW in rec["cli"] and rec["cli"][rec["cli"].index(WHY) + 1] == REASON
    replay = tmp_path / "replay"
    assert prep_main([str(replay) if a == rec["out_dir"] else a for a in rec["cli"][2:]]) == 0
    ran, again = _manifest(Path(rec["out_dir"])), _manifest(replay)
    assert again["args"] == ran["args"]
    assert again["warnings"] == ran["warnings"]
    assert again["nomenclature_override"] == ran["nomenclature_override"]
    assert again["steps"] == ran["steps"]


# -- pure samples are unchanged ------------------------------------------------------------------------------ #

def test_pure_samples_are_unchanged(demo, tmp_path):
    diag = diagnose(demo["pure"])
    assert diag.nomenclature_override is None
    plan = plan_preprocessing(diag, tf_list=demo["tfs"], choices={"context_scope": "pooled"})
    assert "allow_mixed_nomenclature" not in plan.decisions and "mixed_nomenclature_reason" not in plan.decisions
    assert not any(BANNER in w for w in plan.warnings)
    argv = plan.cli_args("in.h5ad", "out", seed=0)
    assert ALLOW not in argv and WHY not in argv
    assert "nomenclature_override" not in json.dumps(plan.to_dict(), default=str)
    res = run_prep(demo["pure"], tmp_path / "run", force=True)
    man = res.manifest
    assert "allow_mixed_nomenclature" not in man["args"] and "mixed_nomenclature_reason" not in man["args"]
    assert "nomenclature_override" not in man
    assert BANNER not in (tmp_path / "run" / "report.md").read_text(encoding="utf-8")
    entry = read_diagnostics(tmp_path / "run" / "diagnostics.json")["prep"]["default"]["all_cells"]
    assert "nomenclature_override" not in entry


def test_both_locks_on_a_pure_sample_override_nothing_and_say_so(demo, tmp_path):
    res = run_prep(demo["pure"], tmp_path / "run", force=True, allow_mixed_nomenclature=True,
                   mixed_nomenclature_reason=REASON)
    assert "nomenclature_override" not in res.manifest
    assert any("nothing was overridden" in w for w in res.manifest["warnings"]), res.manifest["warnings"]
    assert diagnose(demo["pure"], allow_mixed_nomenclature=True,
                    mixed_nomenclature_reason=REASON).nomenclature_override is None


def test_the_simulator_presets_have_no_mixed_nomenclature():
    """Their golden plans are pinned by tests/test_option_availability.py (unchanged by this rule)."""
    from grnbench.simulate import PRESETS, simulate
    for name, scn in PRESETS.items():
        out = simulate(scn.with_seed(0))
        adata = out[0] if isinstance(out, tuple) else out
        assert context.mixed_nomenclature_evidence(adata) == [], name


# -- the interface: a checkbox and a reason, the button disabled until both are filled ------------------------- #

def _at():
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest
    return AppTest.from_file(str(APP), default_timeout=180)


def _button(at, label):
    return next(b for b in at.button if b.label == label)


def test_the_interface_gates_the_analysis_on_both_locks(demo):
    at = _at()
    at.run()
    at.session_state["step"] = "1 · Data"
    at.run()
    next(r for r in at.radio if r.label == "Dataset").set_value("File or folder path").run()
    next(t for t in at.text_input if t.label.startswith("Path to")).set_value(str(demo["mixed"])).run()
    assert not _button(at, "Analyse dataset").disabled, "no lock touched: the default refusal decides"
    _button(at, "Analyse dataset").click().run()
    assert not at.exception, [e.value for e in at.exception]
    assert any("Refusing a mixed-species" in e.value and "ENSMUSG" in e.value for e in at.error), \
        [e.value for e in at.error]
    assert "plan" not in at.session_state or at.session_state["plan"] is None

    at.checkbox(key="data_allow_mixed").check().run()
    assert _button(at, "Analyse dataset").disabled, "the checkbox alone does not unlock"
    at.text_input(key="data_mixed_reason").set_value("ok").run()
    assert _button(at, "Analyse dataset").disabled, "a placeholder reason does not unlock"
    at.checkbox(key="data_allow_mixed").uncheck().run()
    at.text_input(key="data_mixed_reason").set_value(REASON).run()
    assert _button(at, "Analyse dataset").disabled, "the reason alone does not unlock"
    at.checkbox(key="data_allow_mixed").check().run()
    assert not _button(at, "Analyse dataset").disabled, "both locks unlock"
    # D-038 does not lift D-028: the ids need a symbol source to go on (``test_both_locks_do_not_lift_d028``)
    next(t for t in at.text_input if t.label.startswith("Path to")).set_value(str(demo["mapped"])).run()
    _button(at, "Analyse dataset").click().run()
    assert not at.exception, [e.value for e in at.exception]
    plan = at.session_state["plan"]
    assert plan.value("allow_mixed_nomenclature") is True and plan.value("mixed_nomenclature_reason") == REASON


def test_the_quick_run_button_waits_for_both_locks(demo):
    at = _at()
    at.run()
    next(r for r in at.radio if r.label == "Dataset").set_value("File or folder path").run()
    next(t for t in at.text_input if t.label.startswith("Path to")).set_value(str(demo["mixed"])).run()
    run = lambda: at.button(key="quick_run")       # noqa: E731
    assert not run().disabled, "a dataset and the default model preset: ready, the default refusal decides"
    at.checkbox(key="quick_allow_mixed").check().run()
    assert run().disabled, "the checkbox alone does not unlock"
    at.text_input(key="quick_mixed_reason").set_value("yes").run()
    assert run().disabled, "a placeholder reason does not unlock"
    at.text_input(key="quick_mixed_reason").set_value(REASON).run()
    assert not run().disabled, "both locks unlock"
    at.checkbox(key="quick_allow_mixed").uncheck().run()
    assert run().disabled, "the reason alone does not unlock"
