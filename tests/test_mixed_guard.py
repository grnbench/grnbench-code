"""A sample that mixes species takes no species-specific prior (D-036, D-038; GB's order of 2026-11-06).

D-038 refuses a human and mouse sample by default; with its double lock, or for a pair it does not read (D-036 reads
every species of its table in a curated ``uns``/``obs`` field), the sample reaches the planner. The planner must then
choose neither a curated TF list (DoRothEA, CollecTRI) nor a reference network built for one species: every gene is a
candidate regulator, or the user's own TF list, which always wins (D-033), and the reason is written in the plan, its
warnings, the run manifest and the report. A single-species sample is planned exactly as before.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent / "golden"))
import pure_species_plans as pure  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
GOLDEN_PURE = json.loads((ROOT / "tests" / "golden" / "pure_species_plans_pr187.json").read_text(encoding="utf-8"))["plans"]


def _mismatch(a, b, path="$"):
    """First difference (floats to 1e-6 relative: reductions differ slightly by OS), or None."""
    if isinstance(a, float) or isinstance(b, float):
        ok = isinstance(a, (int, float)) and isinstance(b, (int, float)) and (
            a == b or math.isclose(a, b, rel_tol=1e-6, abs_tol=1e-12))
        return None if ok else f"{path}: {a!r} != {b!r}"
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            return f"{path}: keys {sorted(set(a) ^ set(b))}"
        return next((m for k in a if (m := _mismatch(a[k], b[k], f"{path}.{k}"))), None)
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return f"{path}: length {len(a)} != {len(b)}"
        return next((m for i, (x, y) in enumerate(zip(a, b)) if (m := _mismatch(x, y, f"{path}[{i}]"))), None)
    return None if a == b else f"{path}: {a!r} != {b!r}"


# -- single-species samples are planned exactly as before --------------------------------------------------------- #

@pytest.fixture(scope="module")
def pure_plans(tmp_path_factory):
    return pure.plans(tmp_path_factory.mktemp("pure"))


def test_the_plans_of_single_species_samples_are_those_of_the_pr_187_head(pure_plans):
    """D-038 leaves pure plans unchanged apart from D-058's explicit pooled default.

    Pure human, mouse, zebrafish, an unverifiable organism field, a 1% stray label and metadata that contradict
    each other (no field names several species): context, profile, warnings, ``tf_source`` and the selector's
    regulator and gene-name scores remain equal to what 4f33ea8 wrote. D-058 intentionally changes the old
    selector-inferred ``per_cell_type`` scope to the schema-v1 default ``pooled``; assert that one difference,
    then compare the rest against the pre-guard golden.
    """
    assert set(pure_plans) == set(GOLDEN_PURE)
    comparable = json.loads(json.dumps(pure_plans))
    for plan in comparable.values():
        assert plan["choices"]["context_scope"] == "pooled"
        plan["choices"]["context_scope"] = "per_cell_type"
    bad = {name: m for name in GOLDEN_PURE if (m := _mismatch(comparable[name], GOLDEN_PURE[name]))}
    assert not bad, bad


# -- helpers: the demo with metadata added, as tests/test_silent_defaults.py builds it ----------------------------- #

LOCK = {"allow_mixed_nomenclature": True,
        "mixed_nomenclature_reason": "mixed on purpose: the guard keeps the test sample for its planner reading"}


@pytest.fixture(scope="module")
def demo(tmp_path_factory):
    from grnbench.demo import write_demo
    paths = write_demo(tmp_path_factory.mktemp("demo"), n_cells=1200, n_genes=900, n_tfs=15, targets_per_tf=10)
    return paths, paths["tfs"].read_text(encoding="utf-8").split()


def _column(*parts):
    return pure._column(*parts)


def _build(paths, folder, *, uns=None, obs=None, rename=None, lock=False):
    """The demo with ``uns`` entries and ``obs`` columns added and its gene names renamed by ``rename`` (a function
    of the whole name list), diagnosed; with D-038's double lock when ``lock``."""
    import shutil

    import anndata as ad
    import pandas as pd

    from grnbench.autoprep import diagnose
    adata = ad.read_h5ad(paths["counts"])
    if rename is not None:
        adata.var_names = rename(list(adata.var_names))
    adata.uns.update(uns or {})
    for col, value in (obs or {}).items():
        adata.obs[col] = pd.Categorical(value if isinstance(value, list) else [value] * adata.n_obs)
    folder.mkdir()
    for f in paths["counts"].parent.iterdir():
        if f.name != "counts.h5ad":
            shutil.copy(f, folder / f.name)
    adata.write_h5ad(folder / "counts.h5ad")
    return diagnose(folder / "counts.h5ad", **(LOCK if lock else {}))


def _barnyard(names):
    """Half of the genes with a human genome prefix, half with a mouse one (a CellRanger barnyard export)."""
    half = len(names) // 2
    return [f"GRCh38_{g}" for g in names[:half]] + [f"mm10___{g}" for g in names[half:]]


def _plan(diag, tf_list=None, **kw):
    from grnbench.autoprep import plan_preprocessing
    return plan_preprocessing(diag, tf_list=tf_list, methods=[], **kw)


# -- one organism_several fact per source -------------------------------------------------------------------------- #

def test_a_two_species_obs_column_is_one_organism_several_fact(demo, tmp_path):
    """D-036 reads the column and D-038 refuses it; with the lock both used to add a fact for the same source, and
    D-036's warning started with D-038's evidence sentence. D-036's reading is the one kept."""
    paths, _ = demo
    diag = _build(paths, tmp_path / "a", obs={"organism": _column(("Homo sapiens", 600), ("Mus musculus", 600))},
                  lock=True)
    facts = diag.context.evidence("organism_several")
    assert [(f.source, f.value, f.weight) for f in facts] == [("metadata:obs['organism']", "human|mouse", 0)], facts
    assert facts[0].snippet == "labelled values of obs['organism']: Homo sapiens; Mus musculus"


def test_the_d038_fact_stays_when_d036_reads_the_column_as_sparse(demo, tmp_path):
    """120 human and 120 mouse cells among 1,200 are 10% each of all the cells: D-038 refuses. The labelled cells are
    20% of the cells, below D-036's half, so D-036 calls the column sparse and records no several-species fact: the
    D-038 fact is the only one, and it is kept."""
    paths, _ = demo
    obs = {"organism": _column(("Homo sapiens", 120), ("Mus musculus", 120), (None, 960))}
    diag = _build(paths, tmp_path / "a", obs=obs, lock=True)
    facts = diag.context.evidence("organism_several")
    assert [(f.source, f.value) for f in facts] == [("metadata:obs['organism']", "human|mouse")], facts
    assert facts[0].snippet == "obs['organism'] labels 10% of the cells human and 10% mouse, each at least 5%"
    assert diag.context.evidence("organism_sparse")


def test_gene_id_evidence_is_not_an_organism_field(demo, tmp_path):
    """Genome-prefixed names of both species, with the lock: the fact is recorded (source 'matrix'), and the plan
    does not say that "the organism field names several species": there is no field."""
    paths, _ = demo
    diag = _build(paths, tmp_path / "a", rename=_barnyard, lock=True)
    assert [f.source for f in diag.context.evidence("organism_several")] == ["matrix"]
    assert not [w for w in _plan(diag).warnings if w.startswith("The organism field")]


# -- the guard: a mixed sample takes no species-specific curated list ----------------------------------------------- #

def _mixes(species, evidence):
    """The reason the plan gives (``Profile.organism_mixed``)."""
    return f"the sample mixes species ({species}: {evidence})"


def _guard_warning(reason):
    return (f"{reason[0].upper()}{reason[1:]}: no species-specific curated list (DoRothEA, CollecTRI) or reference "
            "network is applied, and every gene is a candidate regulator. Give a TF list to restrict them, or split "
            "the file by species to use one organism's list (D-036, D-038).")


def _casing_mix(names):
    """Half of the genes upper case (human), half capitalised (mouse)."""
    half = len(names) // 2
    return names[:half] + [g[:1] + g[1:].lower() for g in names[half:]]


def _cross_form_ids(names):
    """45% of the genes with a human genome prefix, 45% as mouse Ensembl ids: LM's B1 (D-038 reads both together)."""
    k = int(len(names) * 0.45)
    return ([f"GRCh38_{g}" for g in names[:k]] + [f"ENSMUSG{i:011d}" for i in range(k)] + list(names[2 * k:]))


def _ensembl_both(names):
    """40% of the genes as human Ensembl ids, 40% as mouse ones (D-028 refuses more than 90% Ensembl ids)."""
    k = int(len(names) * 0.40)
    return [f"ENSG{i:011d}" for i in range(k)] + [f"ENSMUSG{i:011d}" for i in range(k)] + list(names[2 * k:])


# (label, how the sample is built, the reason the plan gives)
BARNYARD = ("50% of the gene ids carry a human genome prefix (GRCh38_, hg19_, ...) and 50% a mouse one (mm10_, "
            "GRCm39_, ...), each at least 10%")
MIXED_SAMPLES = {
    "human+zebrafish in obs, no lock": (
        dict(obs={"organism": _column(("Homo sapiens", 700), ("Danio rerio", 500))}, lock=False),
        _mixes("human and danio rerio", "labelled values of obs['organism']: Homo sapiens; Danio rerio")),
    "human+zebrafish in obs, with the lock": (
        dict(obs={"organism": _column(("Homo sapiens", 700), ("Danio rerio", 500))}, lock=True),
        _mixes("human and danio rerio", "labelled values of obs['organism']: Homo sapiens; Danio rerio")),
    "human+mouse in obs, with the lock": (
        dict(obs={"organism": _column(("Homo sapiens", 700), ("Mus musculus", 500))}, lock=True),
        _mixes("human and mouse", "labelled values of obs['organism']: Homo sapiens; Mus musculus")),
    "two species in uns": (
        dict(uns={"organism": "Homo sapiens; Mus musculus"}, lock=False),
        _mixes("human and mouse", "uns['organism']: Homo sapiens; Mus musculus")),
    "two other species in uns": (
        dict(uns={"organism": "Danio rerio and Gallus gallus"}, lock=False),
        _mixes("danio rerio and gallus gallus", "uns['organism']: Danio rerio and Gallus gallus")),
    "two NCBITaxon ids in an obs column": (
        dict(obs={"organism_ontology_term_id": _column(("NCBITaxon:9606", 700), ("NCBITaxon:7955", 500))},
             lock=False),
        _mixes("human and danio rerio", "labelled values of obs['organism_ontology_term_id']: NCBITaxon:9606; "
                                        "NCBITaxon:7955")),
    "a curated uns species next to a two-species obs column": (
        dict(uns={"organism": "Homo sapiens"},
             obs={"organism": _column(("Homo sapiens", 600), ("Mus musculus", 600))}, lock=True),
        _mixes("human and mouse", "labelled values of obs['organism']: Homo sapiens; Mus musculus")),
    "genome prefixes of both species": (dict(rename=_barnyard, lock=True), _mixes("human and mouse", BARNYARD)),
    "a human genome prefix next to mouse Ensembl ids": (
        dict(rename=_cross_form_ids, lock=True),
        _mixes("human and mouse", "45% of the gene ids are human and 45% mouse, each at least 10% "
                                  "(human: genome prefix; mouse: Ensembl id)")),
    "Ensembl ids of both species": (
        dict(rename=_ensembl_both, lock=True),
        _mixes("human and mouse", "40% of the gene ids are human Ensembl ids (ENSG*) and 40% mouse ones (ENSMUSG*), "
                                  "each at least 10%")),
    "symbol casing of both species": (
        dict(rename=_casing_mix, lock=True),
        _mixes("human and mouse", "of the 900 gene symbols read by casing, 50% look human (all upper case) and 50% "
                                  "mouse (capitalised), each at least 20%")),
    "a column that labels few cells (D-038's reading only)": (
        dict(obs={"organism": _column(("Homo sapiens", 120), ("Mus musculus", 120), (None, 960))}, lock=True),
        _mixes("human and mouse", "obs['organism'] labels 10% of the cells human and 10% mouse, each at least 5%")),
}


@pytest.mark.parametrize("label", list(MIXED_SAMPLES))
def test_a_mixed_sample_takes_all_genes_whatever_the_pair_the_evidence_and_the_lock(demo, tmp_path, label):
    """GB's order of 2026-11-06: every case D-036 or D-038 reads as mixed, whichever species pair, whichever
    evidence, with or without D-038's lock: the planner chooses no curated TF list. Before the guard the rows that
    record an organism got ``dorothea:<organism>`` (human plus zebrafish: ``dorothea:human``, which PR 145 fetches and
    applies), the rows that leave it unresolved got ``file``, a plan ``execute_plan`` cannot run without a list."""
    paths, _ = demo
    build, reason = MIXED_SAMPLES[label]
    diag = _build(paths, tmp_path / "a", **build)
    plan = _plan(diag)
    assert plan.profile["organism_mixed"] == reason
    assert plan.choices["regulators"] == "all_genes" and plan.value("tf_source") == "none"
    assert plan.decisions["tf_source"].reason == (
        f"[regulators = all_genes] no TF list, and {reason}: no species-specific curated list")
    assert plan.decisions["tf_source"].source == "knowledge base"
    assert [w for w in plan.warnings if w.startswith("The sample mixes species")] == [_guard_warning(reason)]
    assert "organism_unverified" not in plan.profile                # one flag says why: the sample is mixed


def test_the_reason_names_every_species_and_every_kind_of_evidence_once():
    from grnbench.context import DatasetContext, mixed_prior_block
    assert mixed_prior_block(DatasetContext()) is None                    # no fact: not mixed
    ctx = DatasetContext()
    ctx.add("organism_several", "human|mouse|danio rerio", "metadata:uns['organism']",
            "uns['organism']: Homo sapiens; Mus musculus; Danio rerio", 0)
    assert mixed_prior_block(ctx) == ("the sample mixes species (human, mouse and danio rerio: uns['organism']: "
                                      "Homo sapiens; Mus musculus; Danio rerio)")
    ctx.add("organism_several", "human|mouse", "matrix", "50% of the gene ids ...", 0)
    ctx.add("organism_several", "human|mouse", "matrix", "50% of the gene ids ...", 0)       # the same words twice
    assert mixed_prior_block(ctx) == ("the sample mixes species (human, mouse and danio rerio: uns['organism']: "
                                      "Homo sapiens; Mus musculus; Danio rerio; 50% of the gene ids ...)")


def test_human_plus_zebrafish_keeps_the_organism_it_records_but_applies_no_list(demo, tmp_path):
    """The probe of 2026-11-06: D-038 reads human and mouse only, so human plus zebrafish passes ``diagnose``; the
    organism recorded is the gene names' (human), and the plan used to fetch DoRothEA for it."""
    paths, _ = demo
    diag = _build(paths, tmp_path / "a", obs={"organism": _column(("Homo sapiens", 700), ("Danio rerio", 500))})
    assert diag.nomenclature_override is None and diag.context.evidence("organism_several")
    plan = _plan(diag)
    assert plan.profile["organism"] == "human"
    assert plan.value("tf_source") == "none" and not plan.value("tf_source").startswith("dorothea")
    assert [w for w in plan.warnings if w.startswith("The organism field names several species")] == [
        "The organism field names several species (labelled values of obs['organism']: Homo sapiens; Danio rerio); "
        "the gene identifiers name 'human', one of them, which is recorded as the organism: the sample is mixed "
        "(D-036)."]


def test_a_curated_species_next_to_a_two_species_field_is_still_a_mixed_sample(demo, tmp_path):
    """uns says 'Homo sapiens' (curated, never outvoted) but an obs column names two species: D-036's warning used to
    call it a sample that may be mixed and still gave it the human list (``dorothea:human``); it takes none now."""
    paths, _ = demo
    diag = _build(paths, tmp_path / "a", uns={"organism": "Homo sapiens"},
                  obs={"organism": _column(("Homo sapiens", 600), ("Mus musculus", 600))}, lock=True)
    plan = _plan(diag)
    assert plan.profile["organism"] == "human"
    assert plan.value("tf_source") == "none"
    assert [w for w in plan.warnings if w.startswith("The organism field names several species")] == [
        "The organism field names several species (labelled values of obs['organism']: Homo sapiens; Mus musculus); "
        "the curated field (uns['organism']: Homo sapiens) names 'human', one of them, which is recorded as the "
        "organism: the sample is mixed (D-036)."]


def test_a_curated_disagreement_with_the_gene_names_adds_no_list_note_to_a_mixed_sample(demo, tmp_path):
    """The note "TF lists and reference networks ... may not match these genes" is about a list that is applied: a
    mixed sample applies none, so it does not carry the note."""
    paths, _ = demo
    diag = _build(paths, tmp_path / "a", uns={"organism": "Homo sapiens"},
                  obs={"organism": _column(("Homo sapiens", 600), ("Mus musculus", 600))},
                  rename=lambda names: [g[:1] + g[1:].lower() for g in names], lock=True)       # mouse-cased genes
    plan = _plan(diag)
    assert plan.value("tf_source") == "none"
    assert "curated metadata" not in plan.decisions["tf_source"].reason
    assert not [w for w in plan.warnings if "comes from the curated metadata" in w]


# -- the user's own TF list always wins (D-033); an explicit request for a curated source is not changed --------------- #

def test_a_tf_list_given_for_a_mixed_sample_defines_the_regulators(demo, tmp_path):
    paths, tfs = demo
    diag = _build(paths, tmp_path / "a", obs={"organism": _column(("Homo sapiens", 700), ("Danio rerio", 500))})
    plan = _plan(diag, tf_list=tfs)
    assert plan.choices["regulators"] == "user_file" and plan.value("tf_source") == "file"
    assert "organism_mixed" in plan.profile                          # the sample is still read as mixed
    assert not [w for w in plan.warnings if w.startswith("The sample mixes species")]    # nothing was blocked


def test_an_explicit_curated_request_for_a_mixed_sample_is_not_changed_by_the_guard(demo, tmp_path, monkeypatch):
    """Open question for GB (PR 187): the guard changes the planner's automatic choice only. A request for DoRothEA
    through ``choices`` (the interface's regulator choice, the Python API; there is no ``--tf-source`` flag) is the
    person's own: it plans, and runs, exactly as before the guard. The plan keeps the engine's own value next to it."""
    from grnbench import kb
    monkeypatch.setattr(kb, "_have", lambda req: req in {"py:scanpy", "py:decoupler"})     # the registered runs' packages
    paths, _ = demo
    diag = _build(paths, tmp_path / "a", obs={"organism": _column(("Homo sapiens", 700), ("Danio rerio", 500))})
    plan = _plan(diag, choices={"regulators": "dorothea"})
    d = plan.decisions["tf_source"]
    assert plan.choices["regulators"] == "dorothea" and d.value == "dorothea:human" and d.source == "user"
    assert d.auto_value == "none" and "the sample mixes species" in d.auto_reason       # what the engine would have used
    assert not [w for w in plan.warnings if w.startswith("The sample mixes species")]


# -- no curated alternative is generated either ----------------------------------------------------------------------- #

def test_no_candidate_pipeline_swaps_in_a_curated_list(demo, tmp_path):
    """The screening runs ``selection.candidates()``: an uncertain regulator choice would run DoRothEA as a one-change
    alternative. The mixed branch scores the curated lists far below all genes, so the decision is certain."""
    from grnbench.profile import Profile
    from grnbench.selector import select
    paths, _ = demo
    diag = _build(paths, tmp_path / "a", obs={"organism": _column(("Homo sapiens", 700), ("Danio rerio", 500))})
    selection = select(Profile(**_plan(diag).profile))               # the interface and the benchmarks rebuild it so
    result = selection.results["regulators"]
    assert result.chosen == "all_genes" and not result.uncertain
    scores = {o.option: o.score for o in result.options}
    assert scores["dorothea"] < scores["all_genes"] - 1 and scores["collectri"] < scores["all_genes"] - 1
    assert {c["choices"]["regulators"] for c in selection.candidates(max_candidates=8, always=("context_scope",))} == {
        "all_genes"}


def test_the_interface_baseline_plan_takes_all_genes_too(demo, tmp_path):
    from grnbench.ui import logic
    paths, _ = demo
    diag = _build(paths, tmp_path / "a", obs={"organism": _column(("Homo sapiens", 700), ("Danio rerio", 500))})
    assert logic.baseline_plan(diag).value("tf_source") == "none"


# -- the executed auto path ---------------------------------------------------------------------------------------- #

def test_the_executed_plan_fetches_no_list_and_says_why_in_the_manifest_and_the_report(demo, tmp_path, monkeypatch):
    from grnbench import tfs
    from grnbench.autoprep import execute_plan

    def fetched(*args, **kwargs):
        raise AssertionError("a curated list was fetched for a mixed sample")
    monkeypatch.setattr(tfs, "fetch_regulator_sources", fetched)
    paths, _ = demo
    diag = _build(paths, tmp_path / "a", obs={"organism": _column(("Homo sapiens", 700), ("Danio rerio", 500))})
    plan = _plan(diag, choices={"context_scope": "pooled"})
    out = tmp_path / "run"
    rec = execute_plan(plan, tmp_path / "a" / "counts.h5ad", out, seed=0, force=True)[0]
    assert rec["error"] is None, rec["error"]
    regulators = json.loads((out / "regulators.json").read_text(encoding="utf-8"))
    assert regulators["source"] == "all_genes" and regulators["resolved_list"] is None
    assert "fallback_from" not in regulators and not (out / "tf_list.txt").exists()
    reason = _mixes("human and danio rerio", "labelled values of obs['organism']: Homo sapiens; Danio rerio")
    assert _guard_warning(reason) in regulators["warnings"]
    manifest = json.loads(Path(rec["manifest"]).read_text(encoding="utf-8"))
    assert _guard_warning(reason) in manifest["warnings"]
    assert manifest["args"]["tf_provenance"]["source"] == "all_genes"
    report = (Path(rec["out_dir"]) / "report.md").read_text(encoding="utf-8")
    assert f"- **{_guard_warning(reason)}**" in report


# -- a single-species sample never gets the guard ------------------------------------------------------------------- #

def test_single_species_samples_carry_no_trace_of_the_guard(pure_plans):
    for name, plan in pure_plans.items():
        assert "organism_mixed" not in plan["profile"], name
        text = json.dumps([plan["warnings"], plan["tf_source"], plan["regulators"]])
        assert "mixes species" not in text and "sample is mixed" not in text, name


def test_metadata_that_contradict_each_other_are_not_a_mixed_sample(demo, tmp_path):
    """uns says human and obs says mouse (all cells): D-036's contradiction, resolved by the gene names. No field names
    several species, so nothing is mixed and the species' list is chosen as before."""
    paths, _ = demo
    diag = _build(paths, tmp_path / "a", uns={"organism": "Homo sapiens"}, obs={"organism": "Mus musculus"})
    assert not diag.context.evidence("organism_several")
    plan = _plan(diag)
    assert "organism_mixed" not in plan.profile and plan.value("tf_source") == "dorothea:human"
