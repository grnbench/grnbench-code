"""Three planner defaults that #162 only explained, now changed (issue #149 items 3 and 5, comment item 6).

* D-034: a missing-label group ("unknown", "NA", "?", ... as ``hygiene.missing_label_mask`` reads them) is not a
  cell type: it is treated exactly as NaN labels are (type counts, the selector's per-cell-type rule, the
  per-cell-type and selected-type contexts, the unlabelled-cells warning); the pooled context keeps it.
* D-035: one HVG default for every entry point: ``grnbench prep``/``grnbench run`` without ``--n-hvg`` mean
  ``--n-hvg auto``, the planner's own rule through ``autoprep.default_n_hvg``; ``--n-hvg all`` keeps every gene;
  a recorded command always names ``--n-hvg``. (The every-preset check is in ``test_option_availability.py``,
  next to the golden plans it shares the datasets with.)
* D-036: the organism comes from the curated metadata fields (``uns``/``obs`` ``organism`` and
  ``organism_ontology_term_id``, CELLxGENE) when they name a species, above gene-name casing and free text;
  free text still votes human/mouse only.
"""
from __future__ import annotations

import copy
import json
from dataclasses import asdict

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from grnbench.autoprep import PrepPlan, diagnose, execute_plan, plan_preprocessing
from grnbench.cli import main as prep_main
from grnbench.demo import write_demo
from grnbench.pipeline import run_prep


@pytest.fixture(scope="module")
def demo(tmp_path_factory):
    paths = write_demo(tmp_path_factory.mktemp("demo"), n_cells=1200, n_genes=900, n_tfs=15, targets_per_tf=10)
    return paths, paths["tfs"].read_text().split(), diagnose(paths["counts"])


def _relabel(diag, mapping: dict):
    """A copy of ``diag`` whose cell_type labels are replaced by ``mapping`` (a value of None means NaN)."""
    out = copy.copy(diag)
    out.adata = diag.adata.copy()
    labels = out.adata.obs["cell_type"].astype(object).copy()
    for old, new in mapping.items():
        labels[labels == old] = np.nan if new is None else new
    out.adata.obs["cell_type"] = labels
    out.context = copy.deepcopy(diag.context)
    return out


def _sizes(diag) -> pd.Series:
    return diag.adata.obs["cell_type"].astype(str).value_counts()


TYPE_FIELDS = ("n_cell_types", "n_cell_types_with_enough_cells", "min_cells_per_type")


# -- D-034: missing-label groups are not cell types ------------------------------------------------------- #

@pytest.mark.parametrize("token", ["unknown", "Unknown", "NA", "?", "none", " null "])
def test_a_missing_label_group_counts_as_no_cell_type_like_nan(demo, token):
    _, tfs, diag = demo
    sizes = _sizes(diag)
    assert sizes["beta"] >= 200 and sizes["gamma"] >= 200
    plan = plan_preprocessing(_relabel(diag, {"beta": token}), tf_list=tfs, methods=[])
    nan = plan_preprocessing(_relabel(diag, {"beta": None}), tf_list=tfs, methods=[])
    assert {k: plan.profile[k] for k in TYPE_FIELDS} == {k: nan.profile[k] for k in TYPE_FIELDS} == {
        "n_cell_types": 2, "n_cell_types_with_enough_cells": 2,
        "min_cells_per_type": int(min(sizes["alpha"], sizes["gamma"]))}
    assert plan.choices == nan.choices and plan.contexts == nan.contexts


def test_a_missing_label_group_is_left_out_of_per_cell_type_contexts_and_named(demo):
    _, tfs, diag = demo
    unk = _relabel(diag, {"beta": "unknown"})
    n = int((unk.adata.obs["cell_type"] == "unknown").sum())
    plan = plan_preprocessing(unk, tf_list=tfs, methods=[], choices={"context_scope": "per_cell_type"})
    nan = plan_preprocessing(_relabel(diag, {"beta": None}), tf_list=tfs, methods=[],
                             choices={"context_scope": "per_cell_type"})
    names = [c["name"] for c in plan.contexts]
    assert names == [c["name"] for c in nan.contexts] == ["cell_type=alpha", "cell_type=gamma"], names
    reason = plan.decisions["context_scope"].reason
    assert (f"the group 'unknown' ({n:,} cells) is a missing-label value: it is not a cell type, so it gets no "
            "per-cell-type context (the pooled context keeps it)") in reason, reason
    assert "inferred like a cell type" not in reason
    warned = [w for w in plan.warnings if "have no label in 'cell_type'" in w]
    assert warned == [f"{n:,} cells have no label in 'cell_type' (missing-label values: 'unknown' {n:,}): they are "
                      "in no per-cell-type context (the pooled context keeps them)"], plan.warnings
    nan_warned = [w for w in nan.warnings if "have no label in 'cell_type'" in w]
    assert nan_warned == [f"{n:,} cells have no label in 'cell_type': they are in no per-cell-type context "
                          "(the pooled context keeps them)"], "NaN-only labels keep the warning text of main"
    pooled = plan_preprocessing(unk, tf_list=tfs, methods=[], choices={"context_scope": "pooled"})
    assert pooled.contexts == [{"name": "all_cells", "subset_key": None, "subset_value": None}]


def test_a_missing_label_group_is_never_the_selected_type(demo):
    _, tfs, diag = demo
    sizes = _sizes(diag)
    assert sizes.index[0] == "alpha"
    with pytest.raises(ValueError, match="selected_type"):
        plan_preprocessing(_relabel(diag, {"alpha": "unknown"}), tf_list=tfs, methods=[],
                           choices={"context_scope": "selected_type"})


def test_one_real_type_next_to_a_big_missing_label_group_is_counted_like_nan(demo):
    """D-034 excludes "unknown" from eligible types; D-058 still defaults the scientific goal to pooled."""
    _, tfs, diag = demo
    plain = plan_preprocessing(diag, tf_list=tfs, methods=[])
    assert plain.choices["context_scope"] == "pooled"
    unk = _relabel(diag, {"beta": "unknown", "gamma": "unknown"})
    plan = plan_preprocessing(unk, tf_list=tfs, methods=[])
    nan = plan_preprocessing(_relabel(diag, {"beta": None, "gamma": None}), tf_list=tfs, methods=[])
    assert plan.profile["n_cell_types_with_enough_cells"] == nan.profile["n_cell_types_with_enough_cells"] == 1
    assert plan.choices["context_scope"] == nan.choices["context_scope"] == "pooled"
    assert plan.contexts == nan.contexts == [{"name": "all_cells", "subset_key": None, "subset_value": None}]
    per_type = plan_preprocessing(unk, tf_list=tfs, methods=[], goal="per_cell_type")
    per_type_nan = plan_preprocessing(_relabel(diag, {"beta": None, "gamma": None}), tf_list=tfs, methods=[],
                                      goal="per_cell_type")
    assert per_type.contexts == per_type_nan.contexts == [
        {"name": "cell_type=alpha", "subset_key": "cell_type", "subset_value": "alpha"}
    ]
    n = int((unk.adata.obs["cell_type"] == "unknown").sum())
    assert (f"the group 'unknown' ({n:,} cells) is a missing-label value: it is not a cell type"
            in per_type.decisions["context_scope"].reason)


def test_only_missing_labels_give_no_cell_type_and_no_crash(demo):
    _, tfs, diag = demo
    every = {k: "unknown" for k in _sizes(diag).index}
    with pytest.raises(ValueError, match="no cell type has at least 200 cells"):
        plan_preprocessing(_relabel(diag, every), tf_list=tfs, methods=[], goal="per_cell_type")


# -- D-035: one HVG default for every entry point ---------------------------------------------------------- #

def _profile(**kw):
    from grnbench.profile import Profile
    base = dict(n_cells=3000, n_genes=15000, sparsity=0.9, median_genes_per_cell=1500,
                median_counts_per_cell=4000, library_cv=0.5, median_pct_mito=3.0, n_mito_genes=13,
                frac_ones_among_nonzero=0.5, max_count=500, data_technology_hint="umi",
                raw_droplets_suspected=False, organism="human", technology="umi",
                platform="10x Chromium", time_course=False, id_verdict="symbols")
    base.update(kw)
    return Profile(**base)


@pytest.mark.parametrize("n_cells", [50, 499, 500, 1999, 2000, 25_000])
@pytest.mark.parametrize("n_genes", [100, 749, 1499, 1500, 1501, 2999, 3000, 20_000])
def test_the_auto_rule_is_the_selector_hvg_choice_and_the_planner_count(n_cells, n_genes):
    from grnbench.autoprep import _N_HVG, default_n_hvg
    from grnbench.selector import select, select_hvg
    full = select(_profile(n_cells=n_cells, n_genes=n_genes)).results["hvg"]
    assert asdict(select_hvg(n_cells, n_genes)) == asdict(full)
    want = _N_HVG[full.chosen]
    if want is not None and n_genes <= 1.5 * want:
        want = None
    n, reason = default_n_hvg(n_cells, n_genes)
    assert n == want and reason.startswith(f"[hvg = {full.chosen}] "), (n, reason)


def test_select_hvg_reads_only_the_matrix_size():
    """If the hvg rule ever reads another profile field, the CLI's auto rule fails loudly instead of drifting."""
    from grnbench import selector
    assert set(selector._SizeOnly.__slots__) == {"n_cells", "n_genes"}
    with pytest.raises(AttributeError):
        selector._SizeOnly(10, 10).organism


def _same_matrix(a_path, b_path):
    a, b = ad.read_h5ad(a_path), ad.read_h5ad(b_path)
    assert list(a.obs_names) == list(b.obs_names) and list(a.var_names) == list(b.var_names)
    dense = [m.toarray() if sp.issparse(m) else np.asarray(m) for m in (a.X, b.X)]
    np.testing.assert_array_equal(*dense)
    return a


def test_prep_with_the_default_n_hvg_writes_the_plan_matrix(tmp_path):
    """The recorded command without its --n-hvg (so --n-hvg auto) writes execute_plan's matrix: the demo at its
    default size (1,500 cells x 2,000 genes), where the planner keeps 1,000 HVGs plus the TFs."""
    paths = write_demo(tmp_path / "data")
    tfs = paths["tfs"].read_text().split()
    plan = plan_preprocessing(diagnose(paths["counts"]), tf_list=tfs, methods=[],
                              choices={"context_scope": "pooled"})
    assert plan.value("n_hvg") == 1000
    rec = execute_plan(plan, paths["counts"], tmp_path / "plan", tf_list=tfs)[0]
    argv = rec["cli"][2:]
    i = argv.index("--n-hvg")
    assert argv[i + 1] == "1000"
    out = tmp_path / "cli"
    default = [str(out) if a == rec["out_dir"] else a for a in argv[:i] + argv[i + 2:]]
    assert prep_main(default) == 0
    processed = _same_matrix(rec["processed"], out / "processed.h5ad")
    assert processed.n_vars < 2000
    man = json.loads((out / "manifest.json").read_text(encoding="utf-8"))
    assert man["args"]["n_hvg"] == 1000
    auto = man["n_hvg_auto"]
    assert (auto["requested"], auto["resolved"], auto["n_cells"], auto["n_genes"]) == ("auto", 1000, 1500, 2000)
    assert auto["reason"] == plan.decisions["n_hvg"].reason
    assert "n_hvg_auto" not in json.loads(open(rec["manifest"], encoding="utf-8").read())
    assert not any("--n-hvg" in w for w in man["warnings"])


def test_prep_auto_keeps_every_gene_where_the_planner_does(demo, tmp_path, capsys):
    paths, _, diag = demo
    plan = plan_preprocessing(diag, methods=[])
    assert plan.value("n_hvg") is None          # 900 genes: all genes
    out = tmp_path / "auto"
    assert prep_main([str(paths["counts"]), "--out", str(out), "--force"]) == 0
    printed = capsys.readouterr()
    man = json.loads((out / "manifest.json").read_text(encoding="utf-8"))
    every = run_prep(paths["counts"], tmp_path / "all", force=True)
    _same_matrix(every.processed_path, out / "processed.h5ad")
    assert man["args"]["n_hvg"] is None and man["n_hvg_auto"]["resolved"] is None
    note = man["n_hvg_auto"]["note"]
    assert note == ("--n-hvg auto: every gene (the planner's default for 1,200 cells x 900 genes: "
                    "[hvg = all_genes] only 900 genes)"), note
    assert note in printed.out and "--n-hvg" not in printed.err
    assert not any("no --n-hvg" in w for w in man["warnings"])
    assert any(s["step"] == "n_hvg_auto" and s["detail"] == note for s in man["steps"])


def test_n_hvg_all_an_integer_and_bad_values(demo, tmp_path, capsys):
    paths, _, _ = demo
    every = tmp_path / "all"
    assert prep_main([str(paths["counts"]), "--out", str(every), "--force", "--n-hvg", "all"]) == 0
    man = json.loads((every / "manifest.json").read_text(encoding="utf-8"))
    assert man["args"]["n_hvg"] is None and "n_hvg_auto" not in man
    _same_matrix(run_prep(paths["counts"], tmp_path / "direct", force=True).processed_path,
                 every / "processed.h5ad")
    some = tmp_path / "some"
    assert prep_main([str(paths["counts"]), "--out", str(some), "--force", "--n-hvg", "100"]) == 0
    man = json.loads((some / "manifest.json").read_text(encoding="utf-8"))
    assert man["args"]["n_hvg"] == 100 and man["feature_selection"]["n_hvg_requested"] == 100
    capsys.readouterr()
    for bad in ("0", "-5"):
        assert prep_main([str(paths["counts"]), "--out", str(tmp_path / f"bad{bad}"), "--n-hvg", bad]) == 1
        assert "--n-hvg must be at least 1" in capsys.readouterr().err
    with pytest.raises(SystemExit):
        prep_main([str(paths["counts"]), "--out", str(tmp_path / "word"), "--n-hvg", "many"])
    assert "auto, all or a number of genes" in capsys.readouterr().err
    from grnbench.pipeline import PrepError
    with pytest.raises(PrepError, match="n_hvg"):
        run_prep(paths["counts"], tmp_path / "api", n_hvg="most")


def test_a_recorded_command_always_names_n_hvg():
    plan = PrepPlan()
    assert plan.cli_args("in.h5ad", "out", seed=0) == [
        "in.h5ad", "--out", "out", "--goal", "pooled", "--n-hvg", "all", "--seed", "0"
    ]
    plan.add("n_hvg", "HVG", None, "all genes")
    assert plan.cli_args("in.h5ad", "out", seed=0)[5:7] == ["--n-hvg", "all"]
    plan.add("n_hvg", "HVG", 1000, "BEELINE")
    assert plan.cli_args("in.h5ad", "out", seed=0)[5:7] == ["--n-hvg", "1000"]


def test_grnbench_run_passes_n_hvg_to_prep_explicitly(monkeypatch, tmp_path):
    import grnbench.cli
    from grnbench.cli_run import _build_parser, main as run_main
    assert _build_parser().parse_args(["--data", "d", "--out", "o"]).n_hvg == "auto"
    assert grnbench.cli._build_parser().parse_args([]).n_hvg == "auto"
    seen = []
    monkeypatch.setattr(grnbench.cli, "main", lambda argv: seen.append(list(argv)) or 1)
    (tmp_path / "d.h5ad").write_bytes(b"not read: prep is replaced here")   # run now checks that --data exists
    for given, passed in ((None, "auto"), ("all", "all"), ("120", "120")):
        extra = [] if given is None else ["--n-hvg", given]
        assert run_main(["--data", str(tmp_path / "d.h5ad"), "--out", str(tmp_path / f"r{len(seen)}"), *extra]) == 1
        argv = seen[-1]
        assert argv[argv.index("--n-hvg") + 1] == passed


def test_auto_on_an_unfiltered_matrix_without_cell_calling_counts_the_knee_cells(tmp_path):
    """Stress test: `grnbench prep RAW --force` resolved auto on all 22,400 barcodes (1,000 HVGs) while the planner,
    which knee-calls the matrix at diagnosis, keeps 500 (401 cells). Auto now counts the knee's cells, and run_prep
    says that the matrix looks unfiltered and to use --cell-calling knee."""
    from grnbench.simulate import Scenario, write_scenario
    write_scenario(tmp_path / "raw", Scenario("raw400", n_cells=400, n_genes=2000, raw_droplets=22000))
    counts = tmp_path / "raw" / "counts.h5ad"
    diag = diagnose(counts)
    assert diag.raw_droplets and diag.cell_calling is not None
    n_barcodes, n_cells = diag.cell_calling["n_barcodes"], diag.adata.n_obs
    assert n_cells == diag.cell_calling["n_called"] < 500 < n_barcodes
    plan = plan_preprocessing(diag, methods=[])
    assert plan.value("cell_calling") == "knee" and plan.value("n_hvg") == 500
    out = tmp_path / "cli"
    assert prep_main([str(counts), "--out", str(out), "--force"]) == 0
    man = json.loads((out / "manifest.json").read_text(encoding="utf-8"))
    assert man["args"]["n_hvg"] == plan.value("n_hvg")
    auto = man["n_hvg_auto"]
    assert (auto["n_cells"], auto["n_genes"], auto["n_barcodes"]) == (n_cells, 2000, n_barcodes)
    assert auto["reason"] == plan.decisions["n_hvg"].reason
    assert [w for w in man["warnings"] if "looks unfiltered" in w] == [
        f"the matrix looks unfiltered ({n_barcodes:,} barcodes, most with < 100 counts; the barcode-rank knee calls "
        f"{n_cells:,} of them) and no cell calling was requested, so QC and the processed matrix count empty droplets "
        "as cells: use --cell-calling knee, as the planner does"], man["warnings"]
    knee = tmp_path / "knee"
    assert prep_main([str(counts), "--out", str(knee), "--force", "--cell-calling", "knee"]) == 0
    man = json.loads((knee / "manifest.json").read_text(encoding="utf-8"))
    assert man["args"]["n_hvg"] == plan.value("n_hvg") and "n_barcodes" not in man["n_hvg_auto"]
    assert not any("looks unfiltered" in w for w in man["warnings"])


# -- D-036: the organism from curated metadata --------------------------------------------------------------- #

# The reason of D-038's double lock for the tests that read D-036 on a sample whose organism column names two
# species: D-038 refuses such a sample by default, so these tests go on with the lock and check how D-036 reads it.
MIXED_REASON = "D-036 reading of a two-species organism column, kept on purpose by the test (D-038 lock)"


def _with_meta(paths, tmp_path, *, uns=None, obs=None, rename=None, name="meta", readme_extra="", lock=False):
    """The demo with ``uns`` entries / ``obs`` columns (a constant, or a list of per-cell values) added and genes
    renamed, next to the same README (plus ``readme_extra``) and TF list (the same text sources), diagnosed.
    ``lock`` gives D-038's double lock, for a sample that is mixed on purpose."""
    import shutil
    adata = ad.read_h5ad(paths["counts"])
    if rename is not None:
        adata.var_names = [rename(g) for g in adata.var_names]
    adata.uns.update(uns or {})
    for col, value in (obs or {}).items():
        adata.obs[col] = pd.Categorical(value if isinstance(value, list) else [value] * adata.n_obs)
    folder = tmp_path / name
    folder.mkdir()
    for f in paths["counts"].parent.iterdir():
        if f.name != "counts.h5ad":
            shutil.copy(f, folder / f.name)
    if readme_extra:
        readme = folder / "README.md"
        readme.write_text(readme.read_text(encoding="utf-8") + "\n" + readme_extra + "\n", encoding="utf-8")
    adata.write_h5ad(folder / "counts.h5ad")
    if lock:
        return diagnose(folder / "counts.h5ad", allow_mixed_nomenclature=True, mixed_nomenclature_reason=MIXED_REASON)
    return diagnose(folder / "counts.h5ad")


def _mouse_case(gene: str) -> str:
    """'TF01' -> 'Tf01': the casing that reads as mouse (zebrafish's lowercase genes did, EXP-20261001-LD-1)."""
    return gene[:1] + gene[1:].lower()


NO_TF_LIST = "no curated TF list or reference network for this species ships with grnbench"


@pytest.mark.parametrize("uns, species", [
    ({"organism": "Danio rerio", "organism_ontology_term_id": "NCBITaxon:7955"}, "danio rerio"),
    ({"organism_ontology_term_id": "NCBITaxon:7955"}, "danio rerio"),
    ({"organism": "Macaca mulatta", "organism_ontology_term_id": "NCBITaxon:9544"}, "macaca mulatta"),
    ({"organism": "Callithrix jacchus"}, "callithrix jacchus")])
def test_a_curated_uns_species_beats_mouse_like_casing(demo, tmp_path, uns, species):
    paths, tfs, _ = demo
    diag = _with_meta(paths, tmp_path, uns=uns, rename=_mouse_case)
    casing = _with_meta(paths, tmp_path, rename=_mouse_case, name="casing")
    assert casing.context.get("organism") == "mouse"          # what the casing alone says (main's answer)
    assert diag.context.get("organism") == species
    curated = [f for f in diag.context.evidence("organism") if f.source.startswith("metadata:uns")]
    assert [(f.value, f.weight) for f in curated] == [(species, 12)], curated
    for tf_list in (tfs, None):
        plan = plan_preprocessing(diag, tf_list=tf_list, methods=[])
        assert plan.profile["organism"] == species
        assert plan.choices["regulators"] != "dorothea" and not plan.value("tf_source").startswith("dorothea")
        assert any(w.startswith(f"Organism is {species}: {NO_TF_LIST}") for w in plan.warnings), plan.warnings
        assert any(w.startswith("Sources disagree on organism:") and w.endswith(f"using '{species}'.")
                   for w in plan.warnings), plan.warnings
        reason = plan.decisions["tf_source"].reason
        assert f"the organism '{species}' is the curated metadata (uns['" in reason, reason
        assert "gene-name casing says 'mouse': not followed" in reason, reason


@pytest.mark.parametrize("obs, species", [
    ({"organism_ontology_term_id": "NCBITaxon:9483"}, "callithrix jacchus"),
    ({"organism": "Microcebus murinus", "organism_ontology_term_id": "NCBITaxon:30608"}, "microcebus murinus")])
def test_a_curated_obs_species_is_read_from_the_label_or_the_term_id(demo, tmp_path, obs, species):
    paths, tfs, _ = demo
    diag = _with_meta(paths, tmp_path, obs=obs)                # human-like casing
    assert diag.context.get("organism") == species
    plan = plan_preprocessing(diag, tf_list=tfs, methods=[])
    assert plan.profile["organism"] == species and any(NO_TF_LIST in w for w in plan.warnings)
    assert "gene-name casing says 'human': not followed" in plan.decisions["tf_source"].reason


def test_a_curated_species_is_used_when_nothing_else_names_one(demo, tmp_path):
    paths, _, _ = demo
    diag = _with_meta(paths, tmp_path, uns={"organism": "Macaca mulatta"}, rename=lambda g: "g" + g.lower())
    assert [f.value for f in diag.context.evidence("organism")] == ["macaca mulatta"]
    plan = plan_preprocessing(diag, tf_list=None, methods=[])
    assert plan.profile["organism"] == "macaca mulatta" and any(NO_TF_LIST in w for w in plan.warnings)
    assert not any(w.startswith("Sources disagree on organism") for w in plan.warnings)
    assert "curated metadata" not in plan.decisions["tf_source"].reason     # nothing disagrees: no note


def test_a_curated_human_or_mouse_label_beats_casing_and_an_unknown_term_id_stays_an_id(demo, tmp_path):
    paths, tfs, diag = demo
    assert diag.context.get("organism") == "human"             # human-like casing
    mouse = _with_meta(paths, tmp_path, uns={"organism": "Mus musculus"}, name="mouse")
    assert mouse.context.get("organism") == "mouse"            # main: 'Mus musculus' in uns voted 3 < casing 4
    other = _with_meta(paths, tmp_path, uns={"organism_ontology_term_id": "NCBITaxon:8090"}, name="medaka")
    assert other.context.get("organism") == "ncbitaxon:8090"     # an id the table does not map (round 3: 8364 is)


def test_text_and_non_species_values_vote_as_before(demo, tmp_path):
    """Free text names human/mouse only; a uns 'organism' that is not a verified species does not vote (not even as
    text: "mouse and human cells" used to add one vote each). Round 3: "unknown" is a placeholder (ignored),
    "mouse and human cells" is unverifiable (the organism still comes from the casing, but no curated list)."""
    paths, tfs, diag = demo
    for i, uns in enumerate(({"title": "zebrafish pancreas atlas"}, {"organism": "unknown"},
                             {"organism": "mouse and human cells"})):
        other = _with_meta(paths, tmp_path, uns=uns, name=f"text{i}")
        assert not any(f.weight >= 12 for f in other.context.evidence("organism")), other.context.evidence("organism")
        assert other.context.get("organism") == "human", uns


def test_the_note_is_for_gene_identifier_evidence_only_not_for_free_text(demo, tmp_path):
    """A README naming another species is reported by the "Sources disagree" warning alone; the regulators note
    is for the case it exists for: the curated field overriding gene-name casing (or an Ensembl prefix)."""
    paths, tfs, _ = demo
    mouse = _with_meta(paths, tmp_path, uns={"organism": "Mus musculus"}, rename=_mouse_case, name="mouse_readme",
                       readme_extra="Mouse cortex; compared with human brain in the companion paper.")
    assert {f.value for f in mouse.context.evidence("organism") if f.source.startswith("readme:")} >= {"human"}
    zebrafish = _with_meta(paths, tmp_path, uns={"organism": "Danio rerio"}, rename=_mouse_case, name="fish")
    for tf_list in (tfs, None):
        plan = plan_preprocessing(mouse, tf_list=tf_list, methods=[])
        assert plan.profile["organism"] == "mouse"
        assert any(w.startswith("Sources disagree on organism:") for w in plan.warnings), plan.warnings
        assert "curated metadata" not in plan.decisions["tf_source"].reason, plan.decisions["tf_source"].reason
        fish = plan_preprocessing(zebrafish, tf_list=tf_list, methods=[])
        assert ("the organism 'danio rerio' is the curated metadata (uns['organism']: Danio rerio); gene-name casing "
                "says 'mouse': not followed") in fish.decisions["tf_source"].reason


@pytest.mark.parametrize("value", [np.nan, "unknown"])
def test_an_obs_organism_that_names_no_species_is_not_the_organism(value):
    """main took any obs['organism'] majority as the organism at weight 12, even 'nan' or 'unknown'."""
    from grnbench.context import build_context
    obs = pd.DataFrame({"organism": pd.Categorical([value] * 4)}, index=[f"c{i}" for i in range(4)])
    a = ad.AnnData(X=np.ones((4, 3), dtype=np.float32), obs=obs,
                   var=pd.DataFrame(index=["CD3E", "MS4A1", "MT-CO1"]))      # human-like casing
    ctx = build_context(adata=a, discover=False)
    assert ctx.get("organism") == "human"
    assert [f.source for f in ctx.evidence("organism")] == ["matrix"]


def test_human_and_mouse_data_with_agreeing_curated_fields_keep_their_plan(demo, tmp_path):
    paths, tfs, diag = demo
    same = _with_meta(paths, tmp_path, uns={"organism": "Homo sapiens", "organism_ontology_term_id": "NCBITaxon:9606"})
    for tf_list in (tfs, None):
        a = plan_preprocessing(diag, tf_list=tf_list, methods=[])
        b = plan_preprocessing(same, tf_list=tf_list, methods=[])
        assert a.profile["organism"] == b.profile["organism"] == "human"
        assert a.choices == b.choices and a.warnings == b.warnings
        assert {k: (d.value, d.reason) for k, d in a.decisions.items()} == \
            {k: (d.value, d.reason) for k, d in b.decisions.items()}


def test_dorothea_for_a_species_it_does_not_cover_is_a_clear_error():
    from grnbench.autoprep import resolve_tf_list
    with pytest.raises(ValueError, match="DoRothEA covers human and mouse only"):
        resolve_tf_list("dorothea:danio rerio")


# -- D-036 stress test: a positive rule for curated fields, and a curated organism is never outvoted ------------- #

# Round 3: the first three are placeholders (ignored); the others are not verifiable species (no curated list).
PLACEHOLDERS = ["Not available", "Not specified", "Not applicable", "Unknown species", "Multiple organisms",
                "See metadata", "Mixed sample"]
IGNORED = {"Not available", "Not specified", "Not applicable", "Unknown species", "See metadata"}    # round 4
NO_LIST = ("no species-specific curated list (DoRothEA, CollecTRI) or reference network is applied; set "
           "organism_ontology_term_id (or a recognised species name) or pass --tf-list")


@pytest.mark.parametrize("value, species", [
    *[(p, None) for p in PLACEHOLDERS],
    ("Homo sapiens", "human"), ("homo sapiens", "human"), ("HOMO SAPIENS", "human"), (" Homo  sapiens ", "human"),
    ("Mus musculus", "mouse"), ("mus musculus", "mouse"), ("MUS MUSCULUS", "mouse"), ("human", "human"),
    ("Mouse", "mouse"), ("NCBITaxon:9606", "human"), ("ncbitaxon:10090", "mouse"),
    ("Danio rerio", "danio rerio"), ("DANIO RERIO", "danio rerio"), ("NCBITaxon:7955", "danio rerio"),
    ("Sus scrofa domesticus", "sus scrofa domesticus"), ("NCBITaxon:9825", "sus scrofa domesticus"),
    ("NCBITaxon:8090", "ncbitaxon:8090"), ("NCBITAXON:8090", "ncbitaxon:8090"),
    ("NCBITaxon:", None), ("NCBITaxon:0", None), ("NCBITaxon:09606", None), ("NCBITaxon:abc", None),
    ("NCBITaxon:9606x", None), ("Homo sapiens sapiens x", "human"), ("Mus musculus domesticus", "mouse"),
    ("Homo", None), ("Xenopus laevis", "xenopus laevis"), ("unknown", None), ("", None), ("   ", None),
    ("nan", None), (9606, None), (b"Homo sapiens", None), (["Mus musculus"], None), (None, None)])
def test_a_curated_field_is_read_by_a_positive_rule(value, species):
    """A verified species only: a name of the species table (any case and spacing, a subspecies or strain after a
    scientific name included) or a valid NCBITaxon id (round 3: 8364 is Xenopus tropicalis, in the table now, so
    the unmapped-id rows use 8090). Placeholders, word-shaped phrases and non-strings name none."""
    from grnbench.context import curated_species
    assert curated_species(value) == species


def _bare(obs=None, uns=None, genes=("CD3E", "MS4A1", "MT-CO1")):
    obs = pd.DataFrame(obs or {}, index=[f"c{i}" for i in range(4)])
    a = ad.AnnData(X=np.ones((4, len(genes)), dtype=np.float32), obs=obs, var=pd.DataFrame(index=list(genes)))
    a.uns.update(uns or {})
    return a


@pytest.mark.parametrize("value", PLACEHOLDERS)
@pytest.mark.parametrize("where", ["uns", "obs", "uns_term", "obs_term"])
def test_a_placeholder_organism_field_does_not_vote_and_is_named(where, value):
    from grnbench.context import build_context
    place, field = where.split("_")[0], "organism_ontology_term_id" if where.endswith("term") else "organism"
    a = _bare(uns={field: value}) if place == "uns" else _bare(obs={field: pd.Categorical([value] * 4)})
    ctx = build_context(adata=a, discover=False)
    assert ctx.get("organism") == "human"                         # human-like casing decides, as without the field
    assert [f.source for f in ctx.evidence("organism")] == ["matrix"], ctx.evidence("organism")
    odd = ctx.evidence("organism_placeholder" if value in IGNORED else "organism_unverifiable")
    assert [(f.value, f.weight) for f in odd] == [(f"{place}['{field}']", 0)], odd
    assert value in odd[0].snippet


@pytest.mark.parametrize("value", PLACEHOLDERS)
def test_the_plan_names_an_unrecognised_organism_field_once(demo, tmp_path, value):
    paths, tfs, diag = demo
    meta = _with_meta(paths, tmp_path, uns={"organism": value}, rename=_mouse_case, name="placeholder")
    casing = _with_meta(paths, tmp_path, rename=_mouse_case, name="casing")
    assert meta.context.get("organism") == casing.context.get("organism") == "mouse"
    assert meta.context.votes("organism") == casing.context.votes("organism")
    plan = plan_preprocessing(meta, tf_list=tfs, methods=[])
    base = plan_preprocessing(casing, tf_list=tfs, methods=[])
    if value in IGNORED:
        named = [w for w in plan.warnings if "placeholder" in w]
        assert named == [f"Organism field holds a missing-value placeholder, so it is not used (D-036): "
                         f"uns['organism']: {value}"], plan.warnings
    else:
        named = [w for w in plan.warnings if "cannot verify" in w]
        assert named == [f"The organism field uns['organism'] says '{value}': grnbench cannot verify it as a species, "
                         f"so {NO_LIST} (the organism 'mouse' comes from the other evidence) (D-036)."], plan.warnings
    assert not any("not a species name" in w or "as a species name" in w for w in plan.warnings)
    assert [w for w in plan.warnings if w not in named] == base.warnings
    assert plan.choices == base.choices and plan.profile["organism"] == "mouse"


@pytest.mark.parametrize("value", ["homo sapiens", "HOMO SAPIENS", "Homo  sapiens"])
def test_a_lower_or_upper_case_binomial_is_curated(demo, tmp_path, value):
    paths, tfs, _ = demo
    diag = _with_meta(paths, tmp_path, uns={"organism": value}, rename=_mouse_case)
    assert diag.context.get("organism") == "human"                # the curated field beats mouse-like casing
    assert [(f.value, f.weight) for f in diag.context.evidence("organism")
            if f.source.startswith("metadata:uns")] == [("human", 12)]


def test_a_known_non_human_species_and_an_unknown_taxon_id_from_obs(demo, tmp_path):
    from grnbench.context import build_context
    fish = build_context(adata=_bare(obs={"organism": pd.Categorical(["DANIO RERIO"] * 4)}), discover=False)
    assert fish.get("organism") == "danio rerio" and not fish.evidence("organism_unverifiable")
    medaka = build_context(adata=_bare(obs={"organism_ontology_term_id": pd.Categorical(["NCBITaxon:8090"] * 4)}),
                           discover=False)
    assert medaka.get("organism") == "ncbitaxon:8090" and not medaka.evidence("organism_unverifiable")
    junk = build_context(adata=_bare(uns={"organism": "Healthy donor",
                                          "organism_ontology_term_id": "NCBITaxon:9606"}), discover=False)
    assert junk.get("organism") == "human"                         # the term id, the label is not verifiable
    assert [f.value for f in junk.evidence("organism_unverifiable")] == ["uns['organism']"]


def _ensembl(paths, share=0.85):
    """Rename ``share`` of the demo genes to fake Ensembl ids; the rest keep their symbols. D-028 (#98) refuses an
    input of more than 90% Ensembl ids without a symbol source before a plan exists, so a fully Ensembl matrix never
    reaches the planner. A mixed one does, and ``extract_from_adata`` still reads its ENSG prefix (more than 50% of the
    genes) as human evidence, which is what these D-036 tests are about."""
    names = list(ad.read_h5ad(paths["counts"], backed="r").var_names)
    cut = int(len(names) * share)
    ids = {g: (f"ENSG{i:011d}" if i < cut else g) for i, g in enumerate(names)}
    return ids.__getitem__


D036_WARNING = "is never outvoted"


def test_a_curated_species_is_not_outvoted_by_ensembl_ids_and_free_text(demo, tmp_path):
    """Stress test: Ensembl ids (10) + one README "Homo sapiens" (3) = 13 outvoted the curated 'Danio rerio' (12),
    so the organism depended on whether free text named human. Now the curated field is the organism either way."""
    paths, tfs, _ = demo
    rename = _ensembl(paths)
    with_readme = _with_meta(paths, tmp_path, uns={"organism": "Danio rerio"}, rename=rename, name="ensg_readme",
                             readme_extra="Homo sapiens")
    without = _with_meta(paths, tmp_path, uns={"organism": "Danio rerio"}, rename=rename, name="ensg")
    votes = with_readme.context.votes("organism")
    assert votes["human"] > votes["danio rerio"] == 12, votes     # the old vote would pick human
    for diag in (with_readme, without):
        assert diag.context.get("organism") == "danio rerio"
        for tf_list in (tfs, None):
            plan = plan_preprocessing(diag, tf_list=tf_list, methods=[])
            assert plan.profile["organism"] == "danio rerio"
            assert not plan.value("tf_source").startswith("dorothea")
            reason = plan.decisions["tf_source"].reason
            assert ("the organism 'danio rerio' is the curated metadata (uns['organism']: Danio rerio); the Ensembl "
                    "gene-ID prefix says 'human': not followed") in reason, reason
            assert "gene ids says" not in reason
            warned = [w for w in plan.warnings if D036_WARNING in w]
            assert len(warned) == 1, plan.warnings
            assert "uns['organism']: Danio rerio" in warned[0] and "'human'" in warned[0]
            assert any(w.startswith("Sources disagree on organism:") and w.endswith("using 'danio rerio'.")
                       for w in plan.warnings), plan.warnings


# -- D-036 stress test round 2: separators, subspecies, several species, curated fields that disagree ------------ #

@pytest.mark.parametrize("value, read", [
    ("Drosophila melanogaster", ("species", "drosophila melanogaster")),
    ("drosophila melanogaster", ("species", "drosophila melanogaster")),
    ("Gallus gallus", ("species", "gallus gallus")), ("GALLUS GALLUS", ("species", "gallus gallus")),
    ("Xenopus laevis", ("species", "xenopus laevis")),
    ("Homo_sapiens", ("species", "human")), ("Homo sapiens (human)", ("species", "human")),
    ("Mus musculus domesticus", ("species", "mouse")), ("Homo sapiens sapiens", ("species", "human")),
    ("H. sapiens", ("species", "human")), ("M. musculus", ("species", "mouse")),
    # round 3: abbreviations come from the table, and names are matched in any case
    ("D. melanogaster", ("species", "drosophila melanogaster")),
    ("Drosophila Melanogaster", ("species", "drosophila melanogaster")),
    # round 3: anything that is not a verified species is unverifiable, a missing-value token a placeholder
    ("mouse and human cells", ("unverifiable", None)), ("human cells", ("unverifiable", None)),
    ("Other species", ("unverifiable", None)), ("Various organisms", ("unverifiable", None)),
    ("Unknown organism", ("placeholder", None)), ("Not specified", ("placeholder", None)),
    ("N/A", ("placeholder", None)), ("NCBITaxon_10090", ("species", "mouse")),         # round 5: the OBO form
    ("NCBITaxon: 10090", ("unverifiable", None)),
    ("Homo sapiens; Mus musculus", ("several", ("human", "mouse"))),
    ("Homo sapiens, Mus musculus", ("several", ("human", "mouse"))),
    ("Homo sapiens and Mus musculus", ("several", ("human", "mouse"))),
    ("Homo sapiens / Danio rerio", ("several", ("human", "danio rerio"))),
    ("Homo sapiens; Homo sapiens", ("species", "human")), ("Homo sapiens; unknown", ("species", "human"))])
def test_a_curated_value_is_normalised_then_read_as_one_species_several_or_none(value, read):
    from grnbench.context import organism_value
    assert organism_value(value) == read


def _no_tfs(diag):
    return plan_preprocessing(diag, tf_list=None, methods=[])


def test_a_species_outside_the_table_is_the_organism_o2_unsorg_dmel(demo, tmp_path):
    """Round 2 (L2new/o2_unsorg_dmel): uns 'Drosophila melanogaster' on human-like genes fell back to the casing and
    got human DoRothEA. Round 3: the fruit fly is in the species table."""
    paths, _, _ = demo
    diag = _with_meta(paths, tmp_path, uns={"organism": "Drosophila melanogaster"})
    assert diag.context.get("organism") == "drosophila melanogaster"
    plan = _no_tfs(diag)
    assert plan.profile["organism"] == "drosophila melanogaster"
    assert not plan.value("tf_source").startswith("dorothea"), plan.value("tf_source")
    assert any(w.startswith(f"Organism is drosophila melanogaster: {NO_TF_LIST}") for w in plan.warnings)
    assert not any("cannot verify" in w for w in plan.warnings), plan.warnings
    assert "gene-name casing says 'human': not followed" in plan.decisions["tf_source"].reason


def test_a_species_outside_the_table_beats_mouse_casing_o2_mousecase_dmel_name(demo, tmp_path):
    """Round 2 (L2new/o2_mousecase_dmel_name): mouse-like casing gave mouse DoRothEA to a Drosophila dataset."""
    paths, _, _ = demo
    diag = _with_meta(paths, tmp_path, uns={"organism": "Drosophila melanogaster"}, rename=_mouse_case)
    plan = _no_tfs(diag)
    assert plan.profile["organism"] == "drosophila melanogaster" and plan.value("tf_source") != "dorothea:mouse"
    warned = [w for w in plan.warnings if D036_WARNING in w]
    assert len(warned) == 1 and "gene-name casing says 'mouse'" in warned[0], plan.warnings


def test_a_subspecies_is_its_species_o2_obsorg_mm_sub(demo, tmp_path):
    """Round 2 (L2new/o2_obsorg_mm_sub): obs 'Mus musculus domesticus' was not read; main took it as mouse."""
    paths, _, _ = demo
    diag = _with_meta(paths, tmp_path, obs={"organism": "Mus musculus domesticus"})
    assert diag.context.get("organism") == "mouse"
    plan = _no_tfs(diag)
    assert plan.profile["organism"] == "mouse" and plan.value("tf_source") == "dorothea:mouse"
    assert not any("cannot verify" in w for w in plan.warnings), plan.warnings
    assert "(majority value of obs['organism']: Mus musculus domesticus); gene-name casing says 'human'" in \
        plan.decisions["tf_source"].reason


def test_a_field_naming_two_species_does_not_decide_d036_uns_two_species(demo, tmp_path):
    """Round 2 (d036_uns_two_species): 'Homo sapiens; Mus musculus' is not one curated species. Round 3: a mixed
    sample: the gene identifiers name human, one of the two, which is recorded as the organism, with one warning; the
    field adds no text votes. 2026-11-06 (GB's guard): the sample takes no curated list, human's included: every
    gene is a candidate regulator (before, ``dorothea:human``; tests/test_mixed_guard.py)."""
    paths, _, _ = demo
    diag = _with_meta(paths, tmp_path, uns={"organism": "Homo sapiens; Mus musculus"})
    facts = diag.context.evidence("organism")
    assert not any(f.weight >= 12 for f in facts) and not [f for f in facts if f.source == "metadata:uns"], facts
    assert diag.context.get("organism") == "human"
    plan = _no_tfs(diag)
    assert plan.profile["organism"] == "human"
    assert plan.value("tf_source") == "none" and plan.choices["regulators"] == "all_genes"
    assert [w for w in plan.warnings if w.startswith("The organism field names several species")] == [
        "The organism field names several species (uns['organism']: Homo sapiens; Mus musculus); the gene identifiers "
        "name 'human', one of them, which is recorded as the organism: the sample is mixed (D-036)."], plan.warnings
    assert not any("cannot verify" in w for w in plan.warnings)
    assert "curated metadata" not in plan.decisions["tf_source"].reason


CONTRADICT = "Curated organism fields contradict each other: "


@pytest.mark.parametrize("casing", ["human", "mouse"])
def test_curated_fields_that_disagree_decide_nothing_o3_uns_hs_obs_mm(demo, tmp_path, casing):
    """Round 2 (L2new/o3_uns_hs_obs_mm_mousecase): uns 'Homo sapiens' and obs 'Mus musculus' tied at 12 and the
    field order picked uns. Round 3: the metadata contradicts itself, none is used, the gene identifiers decide."""
    paths, _, _ = demo
    diag = _with_meta(paths, tmp_path, uns={"organism": "Homo sapiens"}, obs={"organism": "Mus musculus"},
                      rename=_mouse_case if casing == "mouse" else None)
    assert diag.context.get("organism") == casing
    plan = _no_tfs(diag)
    assert plan.profile["organism"] == casing
    warned = [w for w in plan.warnings if w.startswith(CONTRADICT)]
    assert warned == [f"{CONTRADICT}uns['organism']: Homo sapiens ('human'); majority value of obs['organism']: Mus "
                      f"musculus ('mouse'). None is used (D-036): the organism comes from the gene identifiers, "
                      f"'{casing}'."], plan.warnings
    assert not any(D036_WARNING in w for w in plan.warnings)
    assert "curated metadata" not in plan.decisions["tf_source"].reason


def test_a_label_and_a_term_id_that_disagree_in_one_place_decide_nothing():
    from grnbench.context import build_context, organism_field_warnings, resolve_organism
    ctx = build_context(adata=_bare(uns={"organism": "Homo sapiens", "organism_ontology_term_id": "NCBITaxon:10090"}),
                        discover=False)
    assert [(f.value, f.weight) for f in ctx.evidence("organism") if f.weight == 12] == [("human", 12), ("mouse", 12)]
    assert resolve_organism(ctx) == ("human", "contradiction", "gene")      # human-like casing decides
    note = organism_field_warnings(ctx)[0]
    assert "uns['organism']: Homo sapiens ('human')" in note and "uns['organism_ontology_term_id']: NCBITaxon:10090" \
        " ('mouse')" in note
    agree = build_context(adata=_bare(uns={"organism": "Homo sapiens", "organism_ontology_term_id": "NCBITaxon:9606"}),
                          discover=False)
    assert [f.value for f in agree.evidence("organism") if f.weight == 12] == ["human"]      # one fact, as before
    assert organism_field_warnings(agree) == []


def _no_cliff_matrix(path):
    """30,000 barcodes, 120 with 150 counts, the rest with 1-40: unfiltered, but the knee finds no cliff."""
    rng = np.random.default_rng(0)
    n, n_genes = 30_000, 40
    totals = np.concatenate([np.full(120, 150), rng.integers(1, 41, n - 120)])
    X = np.stack([rng.multinomial(t, np.full(n_genes, 1 / n_genes)) for t in totals]).astype(np.float32)
    ad.AnnData(X=sp.csr_matrix(X), obs=pd.DataFrame(index=[f"bc{i}" for i in range(n)]),
               var=pd.DataFrame(index=[f"G{i}" for i in range(n_genes)])).write_h5ad(path)


def test_no_cliff_the_unfiltered_warning_does_not_advise_the_knee_raw_nocliff_knee_force(tmp_path, capsys):
    """Round 2 (raw_nocliff_2000g:knee_force): the warning said "use --cell-calling knee", which is then refused."""
    src = tmp_path / "raw.h5ad"
    _no_cliff_matrix(src)
    out = tmp_path / "cli"
    floor = ["--min-genes-per-cell", "5"]           # 40 genes: the default floor of 200 would empty the matrix
    assert prep_main([str(src), "--out", str(out), "--force", *floor]) == 0
    man = json.loads((out / "manifest.json").read_text(encoding="utf-8"))
    assert [w for w in man["warnings"] if "looks unfiltered" in w] == [
        "the matrix looks unfiltered (30,000 barcodes, most with < 100 counts) and the barcode-rank knee finds no "
        "clear cell/empty-droplet cliff, so --cell-calling knee would stop: QC and the processed matrix count empty "
        "droplets as cells; use a filtered matrix (such as Cell Ranger's filtered_feature_bc_matrix) or call cells "
        "with another tool first"], man["warnings"]
    assert man["n_hvg_auto"]["n_cells"] == 30_000 and "n_barcodes" not in man["n_hvg_auto"]
    capsys.readouterr()
    assert prep_main([str(src), "--out", str(tmp_path / "knee"), "--force", *floor, "--cell-calling", "knee"]) != 0
    assert "no clear cell/empty-droplet cliff" in capsys.readouterr().err


# -- D-036 stress test round 3: a curated value decides only when it can be verified -------------------------- #

# The round-3 attack set: two-word phrases that the round-2 binomial shape read as species (the first 19 among
# them removed the curated TF list), and the ones it already rejected. All but TBD (a placeholder) are unverifiable.
ATTACK_VALUES = [
    "Pending annotation", "pending annotation", "PENDING ANNOTATION", "Healthy donor", "healthy donor", "Healthy Donor",
    "Primary tissue", "Cell culture", "Wild type", "wild type", "Control group", "Patient derived", "Patient-derived",
    "Single cell", "Batch effect", "Not determined", "not determined", "Undetermined", "To be confirmed",
    "To be determined", "TBD", "Lab strain", "Normal sample", "Pooled donors", "Germ free", "Knockout mice",
    "Human donor", "Mouse model", "Male adult", "Tumor biopsy", "Healthy control", "Donor one", "Peripheral blood",
    "Bone marrow", "In vitro", "Ex vivo"]
# Round 4: the explicit "not known" phrases behave like a missing field (ignored, as D2).
ATTACK_PLACEHOLDERS = {"Not determined", "not determined", "Undetermined", "To be confirmed", "To be determined", "TBD"}
FIELDS = [("uns", "organism"), ("uns", "organism_ontology_term_id"), ("obs", "organism"),
          ("obs", "organism_ontology_term_id")]


def _context(place, field, value, genes=("CD3E", "MS4A1", "MT-CO1")):
    from grnbench.context import build_context
    a = _bare(uns={field: value}, genes=genes) if place == "uns" else \
        _bare(obs={field: pd.Categorical([value] * 4)}, genes=genes)
    return build_context(adata=a, discover=False)


@pytest.mark.parametrize("place, field", FIELDS)
@pytest.mark.parametrize("value", ATTACK_VALUES)
def test_a_phrase_that_is_not_a_verifiable_species_never_becomes_the_organism(place, field, value):
    """Round 3 (NEW-1): "Pending annotation", "Healthy donor", "Bone marrow"... were read as species by word shape
    and removed the curated TF list. Now they are unverifiable: the organism comes from the other evidence (here
    human-like casing), and no species-specific curated list may be used for it. The "not known" phrases ("TBD",
    "Not determined", "To be confirmed", ...; round 4) are placeholders: ignored."""
    from grnbench.context import curated_prior_block, organism_value
    ctx = _context(place, field, value)
    kind = organism_value(value)[0]
    assert ctx.get("organism") == "human"
    assert [f.source for f in ctx.evidence("organism")] == ["matrix"], ctx.evidence("organism")
    if value in ATTACK_PLACEHOLDERS:
        assert kind == "placeholder" and curated_prior_block(ctx) is None
        assert [f.value for f in ctx.evidence("organism_placeholder")] == [f"{place}['{field}']"]
    else:
        assert kind == "unverifiable"
        assert [f.value for f in ctx.evidence("organism_unverifiable")] == [f"{place}['{field}']"]
        assert "cannot be verified as a species" in curated_prior_block(ctx)


@pytest.mark.parametrize("value", ["Pending annotation", "Healthy donor", "Bone marrow", "Mouse model", "Human donor",
                                   "Multiple organisms", "Mixed sample"])
def test_an_unverifiable_organism_field_blocks_the_curated_list_with_one_warning(demo, tmp_path, value):
    paths, tfs, diag = demo
    meta = _with_meta(paths, tmp_path, uns={"organism": value})
    plain = plan_preprocessing(diag, tf_list=None, methods=[])
    plan = _no_tfs(meta)
    assert plain.value("tf_source") == "dorothea:human"                  # without the field: human DoRothEA
    assert plan.profile["organism"] == "human"                           # from the other evidence, as on main
    assert plan.value("tf_source") == "none" and plan.choices["regulators"] == "all_genes"    # D-036 (2026-11-23): all genes, as for a mixed sample
    assert "cannot be verified as a species" in plan.decisions["tf_source"].reason
    assert "cannot be verified as a species" in plan.profile["organism_unverified"]
    warned = [w for w in plan.warnings if "cannot verify" in w]
    assert warned == [f"The organism field uns['organism'] says '{value}': grnbench cannot verify it as a species, so "
                      f"{NO_LIST} (the organism 'human' comes from the other evidence) (D-036)."], plan.warnings
    assert plan.profile["organism"] != value.lower()
    with_tfs = plan_preprocessing(meta, tf_list=tfs, methods=[])
    assert with_tfs.value("tf_source") == "file" and len([w for w in with_tfs.warnings if "cannot verify" in w]) == 1


def test_a_plan_for_an_unverified_organism_without_a_tf_list_runs(demo, tmp_path):
    """#245: the plan said tf_source "file" with no file, and execute_plan stopped with "no TF list file was given".
    It now says what it does (all genes, tf_source none) and runs."""
    from grnbench.autoprep import execute_plan
    paths, _, _ = demo
    meta = _with_meta(paths, tmp_path, uns={"organism": "Healthy donor"})
    plan = _no_tfs(meta)
    assert plan.value("tf_source") == "none"
    assert execute_plan(plan, paths["counts"], tmp_path / "run")


def test_the_unverified_flag_travels_with_the_profile(demo, tmp_path):
    """The interface re-selects from ``plan.profile``: the block must survive that, and plans without it keep their
    profile keys (the golden plans)."""
    from grnbench.profile import Profile
    from grnbench.selector import select
    paths, _, diag = demo
    plan = _no_tfs(_with_meta(paths, tmp_path, uns={"organism": "Healthy donor"}))
    assert select(Profile(**plan.profile)).chosen()["regulators"] == "all_genes"
    plain = _no_tfs(diag)
    assert "organism_unverified" not in plain.profile
    assert select(Profile(**plain.profile)).chosen()["regulators"] == "dorothea"


def test_a_placeholder_is_ignored_and_keeps_the_curated_list(demo, tmp_path):
    paths, _, _ = demo
    plan = _no_tfs(_with_meta(paths, tmp_path, uns={"organism": "TBD"}))
    assert plan.value("tf_source") == "dorothea:human" and "organism_unverified" not in plan.profile
    assert [w for w in plan.warnings if "placeholder" in w] == [
        "Organism field holds a missing-value placeholder, so it is not used (D-036): uns['organism']: TBD"]


S_VALUES = [
    ("D. melanogaster", ("species", "drosophila melanogaster")), ("M. musculus", ("species", "mouse")),
    ("MUS MUSCULUS", ("species", "mouse")), ("mus_musculus", ("species", "mouse")),
    ("Mus musculus (C57BL/6J)", ("species", "mouse")), ("Mus musculus (house mouse)", ("species", "mouse")),
    ("Mus musculus C57BL/6", ("species", "mouse")), ("Mus musculus castaneus", ("species", "mouse")),
    ("Mus musculus domesticus", ("species", "mouse")), ("Homo Sapiens Sapiens", ("species", "human")),
    ("Homo sapiens sapiens", ("species", "human")), ("Homo sapiens neanderthalensis", ("species", "human")),
    ("Homo sapiens; Homo sapiens", ("species", "human")),
    ("Homo sapiens / Mus musculus", ("several", ("human", "mouse"))),
    ("Homo sapiens and Mus musculus", ("several", ("human", "mouse"))),
    ("Homo sapiens,Mus musculus", ("several", ("human", "mouse"))),
    ("Homo sapiens & Mus musculus", ("several", ("human", "mouse"))),
    ("Homo sapiens + Mus musculus", ("several", ("human", "mouse"))),
    ("Homo sapiens | Mus musculus", ("several", ("human", "mouse"))),
    ("Homo sapiens x Mus musculus", ("several", ("human", "mouse"))),
    ("Homo sapiens/Mus musculus", ("several", ("human", "mouse"))),
    ("human/mouse", ("several", ("human", "mouse"))), ("human and mouse", ("several", ("human", "mouse"))),
    ("Danio rerio; Mus musculus", ("several", ("danio rerio", "mouse"))),
    ("Gallus gallus and Homo sapiens", ("several", ("gallus gallus", "human"))),
    ("Homo sapiens; Not available", ("species", "human")), ("Homo sapiens and", ("species", "human")),
    # the widened table, ids and abbreviations
    ("Caenorhabditis elegans", ("species", "caenorhabditis elegans")), ("C. elegans", ("species", "caenorhabditis elegans")),
    ("Xenopus tropicalis", ("species", "xenopus tropicalis")), ("NCBITaxon:8364", ("species", "xenopus tropicalis")),
    ("NCBITaxon:7227", ("species", "drosophila melanogaster")), ("NCBITaxon:9031", ("species", "gallus gallus")),
    ("Macaca fascicularis", ("species", "macaca fascicularis")), ("dog", ("species", "canis lupus familiaris")),
    ("Canis familiaris", ("species", "canis lupus familiaris")), ("Bos taurus", ("species", "bos taurus")),
    ("Saccharomyces cerevisiae", ("species", "saccharomyces cerevisiae")), ("NCBITaxon:3702", ("species", "arabidopsis thaliana")),
    ("NCBITaxon:8090", ("species", "ncbitaxon:8090")),
    ("NCBITaxon:009606", ("unverifiable", None)), ("NCBITaxon:0", ("unverifiable", None)),
    ("Gallus domesticus", ("unverifiable", None)), ("Oryzias latipes", ("unverifiable", None)),
    ("Mus musculus C57BL/6 x 129", ("unverifiable", None))]


@pytest.mark.parametrize("value, read", S_VALUES)
def test_separators_subspecies_and_abbreviations_round_three(value, read):
    from grnbench.context import organism_value
    assert organism_value(value) == read


@pytest.mark.parametrize("value, casing, organism", [
    ("D. melanogaster", "human", "drosophila melanogaster"), ("Mus musculus C57BL/6", "human", "mouse"),
    ("Homo Sapiens Sapiens", "mouse", "human"), ("Homo sapiens x Mus musculus", "human", "human"),
    ("Homo sapiens x Mus musculus", "mouse", "mouse"), ("Danio rerio; Mus musculus", "mouse", "mouse"),
    ("Danio rerio; Mus musculus", "human", None), ("Gallus gallus and Homo sapiens", "mouse", None)])
def test_the_n2_residuals_as_plans(demo, tmp_path, value, casing, organism):
    """Round 3: abbreviations from the table, strains, subspecies; a field naming several species records the gene
    identifiers' species when it is one of them, else the organism is not resolved. 2026-11-06 (GB's guard): either
    way a sample that mixes species takes no curated list, every gene is a candidate regulator."""
    paths, _, _ = demo
    plan = _no_tfs(_with_meta(paths, tmp_path, uns={"organism": value},
                              rename=_mouse_case if casing == "mouse" else None))
    assert plan.profile["organism"] == organism
    mixed = [w for w in plan.warnings if w.startswith("The organism field names several species")]
    several = " x " in value or ";" in value or " and " in value
    if several:
        assert len(mixed) == 1, plan.warnings
        assert plan.value("tf_source") == "none" and plan.choices["regulators"] == "all_genes"
        assert "organism_mixed" in plan.profile
    if organism is None:
        assert "organism_unverified" not in plan.profile        # `organism_mixed` says why no list; organism stays None
        assert "the gene identifiers name none of them, so the organism is not resolved" in mixed[0]
        assert not any(w.startswith("Sources disagree") and "using 'None'" in w for w in plan.warnings)
    elif organism in ("human", "mouse"):
        assert plan.value("tf_source") == ("none" if several else f"dorothea:{organism}")
    else:
        # D-033: without an explicit TF file, a verified unsupported organism runs the
        # truthful all-gene fallback; it must not claim that a nonexistent user file runs.
        assert plan.value("tf_source") == "none" and "organism_unverified" not in plan.profile


@pytest.mark.parametrize("label, term, casing, organism, kind", [
    ("Healthy donor", "NCBITaxon:10090", "human", "mouse", "id"),           # NEW-3: the label was the organism
    ("Pending annotation", "NCBITaxon:9031", "human", "gallus gallus", "id"),
    ("Not available", "NCBITaxon:10090", "human", "mouse", "id"),
    # NEW-2: the unlisted name agreed with 7227. Round 5: the gene identifiers name neither field's species, so
    # they do not decide either: the organism is not resolved and no curated list is used.
    ("Gallus gallus", "NCBITaxon:7227", "human", None, "outside"),
    ("Homo sapiens", "NCBITaxon:7227", "mouse", None, "outside"),
    ("Danio rerio", "NCBITaxon:9606", "mouse", None, "outside"),
    ("Homo sapiens", "NCBITaxon:10090", "human", "human", "contradiction"),
    ("Gallus gallus", "NCBITaxon:9031", "mouse", "gallus gallus", "agree"),
    ("Homo sapiens", "NCBITaxon:9606", "mouse", "human", "agree")])
def test_label_and_term_id_combinations_round_three(demo, tmp_path, label, term, casing, organism, kind):
    paths, _, _ = demo
    diag = _with_meta(paths, tmp_path, uns={"organism": label, "organism_ontology_term_id": term},
                      rename=_mouse_case if casing == "mouse" else None)
    plan = _no_tfs(diag)
    assert plan.profile["organism"] == organism, plan.warnings
    contradiction = [w for w in plan.warnings if w.startswith(CONTRADICT)]
    if kind == "contradiction":
        assert contradiction and contradiction[0].endswith(f"the organism comes from the gene identifiers, '{organism}'.")
        assert "curated metadata" not in plan.decisions["tf_source"].reason
    elif kind == "outside":
        assert len(contradiction) == 1 and contradiction[0].endswith(
            f"the gene identifiers name '{casing}', which no field names, so the organism is not resolved and "
            f"{NO_LIST}."), plan.warnings
        assert plan.value("tf_source") == "none" and plan.choices["regulators"] == "all_genes"
        assert "the gene identifiers name another species" in plan.profile["organism_unverified"]
    else:
        assert not contradiction, plan.warnings
    if kind == "id" and label != "Not available":
        assert [w for w in plan.warnings if "cannot verify" in w] == [
            f"The organism field uns['organism'] says '{label}': grnbench cannot verify it as a species, so it is "
            "not used (D-036)."]
        assert "organism_unverified" not in plan.profile                  # the verified id decided
    if organism in ("human", "mouse"):
        assert plan.value("tf_source") == f"dorothea:{organism}"


@pytest.mark.parametrize("casing", ["human", "mouse"])
def test_cross_place_contradictions_round_three(demo, tmp_path, casing):
    """x_*: uns 'Drosophila melanogaster' with obs NCBITaxon:9031, and uns 'Homo sapiens' with obs NCBITaxon:10090:
    the metadata contradicts itself, so none is used and the gene identifiers decide among the species the fields
    name (round 5): human or mouse for the second pair, nothing for the first."""
    paths, _, _ = demo
    rename = _mouse_case if casing == "mouse" else None
    for uns, term, name in (("Drosophila melanogaster", "NCBITaxon:9031", "dmel"), ("Homo sapiens", "NCBITaxon:10090", "hs")):
        diag = _with_meta(paths, tmp_path, uns={"organism": uns}, obs={"organism_ontology_term_id": term},
                          rename=rename, name=name)
        plan = _no_tfs(diag)
        assert plan.profile["organism"] == (None if name == "dmel" else casing)
        warned = [w for w in plan.warnings if w.startswith(CONTRADICT)]
        assert len(warned) == 1 and f"uns['organism']: {uns}" in warned[0] and term in warned[0], plan.warnings


def test_a_contradiction_with_no_other_evidence_leaves_the_organism_unresolved(demo, tmp_path):
    """No gene-identifier evidence and no text: neither the field order nor anything else decides."""
    paths, _, _ = demo
    diag = _with_meta(paths, tmp_path, uns={"organism": "Danio rerio"}, obs={"organism": "Callithrix jacchus"},
                      rename=lambda g: "g" + g.lower())
    assert not [f for f in diag.context.evidence("organism") if f.source == "matrix"]
    plan = _no_tfs(diag)
    assert plan.profile["organism"] is None and plan.value("tf_source") == "none"
    assert "organism_unverified" in plan.profile
    warned = [w for w in plan.warnings if w.startswith(CONTRADICT)]
    assert len(warned) == 1 and "the other evidence does not decide, so the organism is not resolved" in warned[0]
    assert any(w.startswith("Sources disagree on organism:") and w.endswith("not resolved.") for w in plan.warnings)


# -- D-036 round 4: the "not known" phrases are placeholders; a placeholder or empty part does not poison a field -- #

NOT_KNOWN = ["not determined", "undetermined", "to be determined", "to be confirmed", "tbc", "unknown species",
             "unknown organism", "not reported", "not recorded", "missing", "see metadata", "n.a.", "n.d."]


@pytest.mark.parametrize("phrase", NOT_KNOWN)
def test_a_not_known_phrase_is_a_placeholder_in_any_case_and_spacing(phrase):
    from grnbench.context import organism_value
    for value in (phrase, phrase.upper(), phrase.title(), f"  {phrase.replace(' ', '   ')} ", phrase.replace(" ", "_")):
        assert organism_value(value) == ("placeholder", None), value


@pytest.mark.parametrize("value", ["Not determined", "Unknown species", "See metadata", "N.A.", "Missing"])
def test_a_not_known_phrase_keeps_the_curated_list(demo, tmp_path, value):
    paths, _, _ = demo
    plan = _no_tfs(_with_meta(paths, tmp_path, uns={"organism": value}))
    assert plan.value("tf_source") == "dorothea:human" and "organism_unverified" not in plan.profile
    assert [w for w in plan.warnings if "placeholder" in w] == [
        f"Organism field holds a missing-value placeholder, so it is not used (D-036): uns['organism']: {value}"]
    assert not any("cannot verify" in w for w in plan.warnings)


@pytest.mark.parametrize("value", ["Multiple organisms", "Mixed sample", "Human donor", "Mouse model"])
def test_a_phrase_that_asserts_something_unverifiable_still_blocks_the_curated_list(value):
    from grnbench.context import organism_value
    ctx = _context("uns", "organism", value)
    assert organism_value(value) == ("unverifiable", None)
    from grnbench.context import curated_prior_block
    assert "cannot be verified as a species" in curated_prior_block(ctx)


@pytest.mark.parametrize("value, read", [
    ("Homo sapiens; Not available", ("species", "human")), ("Homo sapiens and", ("species", "human")),
    ("Homo sapiens; n.d.", ("species", "human")), ("Homo sapiens / unknown species", ("species", "human")),
    ("Homo sapiens; ; Mus musculus", ("several", ("human", "mouse"))), ("Mus musculus, TBD", ("species", "mouse")),
    ("NA; unknown", ("placeholder", None)), ("Homo sapiens; Healthy donor", ("unverifiable", None)),
    ("Homo sapiens; Mixed sample", ("unverifiable", None))])
def test_a_placeholder_or_empty_part_is_ignored_in_a_multi_part_field(value, read):
    """Round 4 (rule 4): only a part that is neither verifiable nor a placeholder makes the field unverifiable."""
    from grnbench.context import organism_value
    assert organism_value(value) == read


def test_homo_sapiens_with_a_placeholder_part_is_curated_human(demo, tmp_path):
    paths, _, _ = demo
    plan = _no_tfs(_with_meta(paths, tmp_path, uns={"organism": "Homo sapiens; Not available"}, rename=_mouse_case))
    assert plan.profile["organism"] == "human" and plan.value("tf_source") == "dorothea:human"
    assert "organism_unverified" not in plan.profile
    assert len([w for w in plan.warnings if D036_WARNING in w]) == 1           # curated human vs mouse-like casing


# -- D-036 round 5: an obs column is read without its unlabelled cells; contradicting fields bound the choice -- #

UNLABELLED = "Organism field obs['organism'] is unlabelled (NaN, empty or a placeholder) in "
SEVERAL = "The organism field names several species"


def _column(*parts):
    """Per-cell values from (value, n_cells) pairs, in order; a value of None is NaN."""
    return [np.nan if v is None else v for v, n in parts for _ in range(n)]


def _cells(columns, *, uns=None, genes=("CD3E", "MS4A1", "MT-CO1"), categories=None):
    """The context of a small AnnData whose obs columns hold the given per-cell values (human-like casing)."""
    from grnbench.context import build_context
    n = len(next(iter(columns.values())))
    obs = pd.DataFrame({k: pd.Categorical(v, categories=categories) for k, v in columns.items()},
                       index=[f"c{i}" for i in range(n)])
    a = ad.AnnData(X=np.ones((n, len(genes)), dtype=np.float32), obs=obs, var=pd.DataFrame(index=list(genes)))
    a.uns.update(uns or {})
    return build_context(adata=a, discover=False)


SPARSE = "too few labelled cells to decide (at least 50% needed"
OBS_NOTES = ("The organism field", "Organism field obs", CONTRADICT)


@pytest.mark.parametrize("filler, labelled, value, casing, outcome", [
    (None, 600, "Danio rerio", "mouse", "decides"),               # 50% labelled: decides, with the share warning
    (None, 612, "Danio rerio", "mouse", "decides"),               # 51%
    (None, 588, "Danio rerio", "mouse", "blocks"),                # 49%: sparse, names another species than the genes
    # Round 4's obsmaj cases (40% or 10% labelled) are sparse now:
    (None, 480, "Danio rerio", "mouse", "blocks"),                # obsmaj_*_nan60_dr
    ("nan", 480, "Danio rerio", "human", "blocks"),               # nanstr60_dr: the string 'nan'
    ("", 480, "Danio rerio", "mouse", "blocks"),                  # empty60_dr
    ("Not available", 480, "Mus musculus", "human", "blocks"),    # na60_mm on human casing
    ("Not available", 480, "Mus musculus", "mouse", "agrees"),    # na60_mm on mouse casing
    (None, 120, "Homo sapiens", "mouse", "blocks"),               # nan90_hs on mouse casing
    (None, 120, "Homo sapiens", "human", "agrees")])              # nan90_hs on human casing
def test_an_obs_column_decides_only_when_it_labels_at_least_half_of_the_cells(demo, tmp_path, filler, labelled,
                                                                             value, casing, outcome):
    """Round 5 dropped NaN, '' and placeholder cells before reading an obs column, but ignored how many were left, so
    one labelled cell among thousands decided (round 6). A column decides only when its labelled cells cover at
    least ``OBS_ORGANISM_MIN_SHARE`` (half) of the cells. Below that it is sparse: it neither decides nor
    contradicts; when it names the gene identifiers' species, they decide as on main (curated list allowed), else
    the dataset is unverifiable (organism from the other evidence, no curated list). One warning each."""
    from grnbench.context import curated_species
    paths, _, _ = demo
    n = 1200
    diag = _with_meta(paths, tmp_path, obs={"organism": _column((filler, n - labelled), (value, labelled))},
                      rename=_mouse_case if casing == "mouse" else None)
    species = curated_species(value)
    plan = _no_tfs(diag)
    warned = [w for w in plan.warnings if w.startswith(OBS_NOTES)]
    share = f"{100 * labelled / n:.1f}%"
    if outcome == "decides":
        unlabelled = n - labelled
        assert plan.profile["organism"] == species and "organism_unverified" not in plan.profile
        assert warned == [f"{UNLABELLED}{unlabelled:,} of {n:,} cells ({100 * unlabelled / n:.1f}%): its labelled "
                          f"cells name '{species}', which is used for the whole dataset (D-036)."], plan.warnings
    elif outcome == "agrees":
        assert plan.profile["organism"] == casing == species and plan.value("tf_source") == f"dorothea:{casing}"
        assert "organism_unverified" not in plan.profile
        assert warned == [f"Organism field obs['organism'] names {value} in only {labelled:,} of {n:,} cells "
                          f"({share}): {SPARSE}); it agrees with the gene identifiers ('{casing}'), so the organism "
                          f"comes from the other evidence, '{casing}' (D-036)."], plan.warnings
    else:
        assert plan.profile["organism"] == casing and plan.value("tf_source") == "none"
        assert "labels too few cells to decide" in plan.profile["organism_unverified"]
        assert "no species-specific curated list" in plan.decisions["tf_source"].reason
        assert warned == [f"The organism field obs['organism'] names {value} in only {labelled:,} of {n:,} cells "
                          f"({share}): {SPARSE}), and the gene identifiers say '{casing}', so {NO_LIST} (the organism "
                          f"'{casing}' comes from the other evidence) (D-036)."], plan.warnings
    assert not any(D036_WARNING in w for w in plan.warnings) or outcome == "decides"


@pytest.mark.parametrize("hs, casing, organism", [
    (600, "mouse", "mouse"), (600, "human", "human"),               # obsmaj_*_split50: a barnyard or a xenograft
    (660, "mouse", "mouse"),                                        # split55_hs_mm: never the majority's 'human'
    (600, "none", None)])                                           # no gene evidence: not resolved
def test_a_column_naming_two_species_is_a_mixed_sample_never_its_majority(demo, tmp_path, hs, casing, organism):
    """2026-11-06 (GB's guard): the organism recorded is still the gene identifiers' species, or none; but a mixed
    sample takes no curated list, not even that species' (before: ``dorothea:<organism>``, or ``file`` with none)."""
    paths, _, _ = demo
    rename = {"mouse": _mouse_case, "human": None, "none": lambda g: "g" + g.lower()}[casing]
    diag = _with_meta(paths, tmp_path, obs={"organism": _column(("Homo sapiens", hs), ("Mus musculus", 1200 - hs))},
                      rename=rename, lock=True)          # D-038 refuses this sample by default; D-036 reads it with the lock
    plan = _no_tfs(diag)
    assert plan.profile["organism"] == organism
    # one fact per column: D-036's reading, not D-038's shares in front of it (they are in the override warning)
    fields = "labelled values of obs['organism']: Homo sapiens; Mus musculus"
    warned = [w for w in plan.warnings if w.startswith(("The organism field", CONTRADICT))]
    if organism is None:
        assert warned == [f"{SEVERAL} ({fields}) and the gene identifiers name none of them, so the organism is not "
                          "resolved: the sample is mixed (D-036)."], plan.warnings
        assert "organism_unverified" not in plan.profile        # `organism_mixed` says why no list; organism stays None
    else:
        assert warned == [f"{SEVERAL} ({fields}); the gene identifiers name '{organism}', one of them, which is "
                          "recorded as the organism: the sample is mixed (D-036)."], plan.warnings
    assert plan.value("tf_source") == "none" and plan.choices["regulators"] == "all_genes"
    assert "organism_mixed" in plan.profile
    assert not any(D036_WARNING in w for w in plan.warnings), plan.warnings


@pytest.mark.parametrize("casing", ["human", "mouse"])
def test_gene_identifiers_naming_neither_contradicting_species_decide_nothing_contra_dr_9031(demo, tmp_path, casing):
    """Round 5 (R4 contra_human_dr_9031): uns 'Danio rerio' with NCBITaxon:9031 (chicken) on human-like casing gave
    human DoRothEA. The gene identifiers may only choose among the species the fields name."""
    paths, tfs, _ = demo
    diag = _with_meta(paths, tmp_path, uns={"organism": "Danio rerio", "organism_ontology_term_id": "NCBITaxon:9031"},
                      rename=_mouse_case if casing == "mouse" else None)
    assert diag.context.get("organism") is None
    for tf_list in (None, tfs):
        plan = plan_preprocessing(diag, tf_list=tf_list, methods=[])
        assert plan.profile["organism"] is None
        assert not plan.value("tf_source").startswith("dorothea")
        assert plan.choices["regulators"] not in ("dorothea", "collectri")
        assert [w for w in plan.warnings if w.startswith((CONTRADICT, "The organism field"))] == [
            f"{CONTRADICT}uns['organism']: Danio rerio ('danio rerio'); uns['organism_ontology_term_id']: "
            f"NCBITaxon:9031 ('gallus gallus'). None is used (D-036): the gene identifiers name '{casing}', which no "
            f"field names, so the organism is not resolved and {NO_LIST}."], plan.warnings
        reason = plan.decisions["tf_source"].reason
        assert ("the curated organism fields contradict each other and the gene identifiers name another species: no "
                "species-specific curated list") in reason, reason


def test_without_gene_evidence_only_text_naming_a_field_species_decides(demo, tmp_path):
    paths, _, _ = demo
    contra = {"organism": "Homo sapiens", "organism_ontology_term_id": "NCBITaxon:10090"}
    no_genes = lambda g: "g" + g.lower()                                       # noqa: E731
    named = _with_meta(paths, tmp_path, uns=contra, rename=no_genes, name="named", readme_extra="Mus musculus cortex.")
    assert named.context.get("organism") == "mouse"                            # mouse: one of the two fields
    fish = {"organism": "Danio rerio", "organism_ontology_term_id": "NCBITaxon:9031"}
    other = _with_meta(paths, tmp_path, uns=fish, rename=no_genes, name="other", readme_extra="Mus musculus cortex.")
    assert other.context.get("organism") is None                              # mouse: neither field
    plan = _no_tfs(other)
    assert plan.profile["organism"] is None and plan.value("tf_source") == "none"
    assert any(w.startswith(CONTRADICT) and "the other evidence does not decide" in w for w in plan.warnings)


@pytest.mark.parametrize("uns, obs, organism, warned", [
    ("Homo sapiens", "Homo sapiens; Mus musculus", "human",           # R4 cross_*_unshs_obsseveral: no warning
     f"{SEVERAL} (majority value of obs['organism']: Homo sapiens; Mus musculus); the curated field "
     "(uns['organism']: Homo sapiens) names 'human', one of them, which is recorded as the organism: the sample is "
     "mixed (D-036)."),
    ("Danio rerio", "Homo sapiens; Mus musculus", "mouse",            # the uns species is not one of them
     f"{CONTRADICT}uns['organism']: Danio rerio ('danio rerio'); majority value of obs['organism']: Homo sapiens; Mus "
     "musculus ('human', 'mouse'). None is used (D-036): the organism comes from the gene identifiers, 'mouse'."),
    ("Danio rerio", "Homo sapiens; Gallus gallus", None,
     f"{CONTRADICT}uns['organism']: Danio rerio ('danio rerio'); majority value of obs['organism']: Homo sapiens; "
     "Gallus gallus ('human', 'gallus gallus'). None is used (D-036): the gene identifiers name 'mouse', which no "
     f"field names, so the organism is not resolved and {NO_LIST}.")])
def test_a_several_species_obs_field_next_to_a_curated_uns_field_is_named(demo, tmp_path, uns, obs, organism, warned):
    """2026-11-06 (GB's guard): a field naming several species makes the sample mixed whatever the other fields say
    and whatever organism is recorded, so no curated list (before: ``dorothea:<organism>``, or ``file`` with none)."""
    paths, _, _ = demo
    plan = _no_tfs(_with_meta(paths, tmp_path, uns={"organism": uns}, obs={"organism": obs}, rename=_mouse_case))
    assert plan.profile["organism"] == organism
    assert [w for w in plan.warnings if w.startswith(("The organism field", CONTRADICT))] == [warned], plan.warnings
    assert plan.value("tf_source") == "none" and plan.choices["regulators"] == "all_genes"


def test_the_obs_reading_drops_unlabelled_cells_and_reads_every_remaining_value():
    from grnbench.context import curated_prior_block, resolve_organism
    fish = _cells({"organism": ["Danio rerio"] * 6}, categories=["Danio rerio", "Mus musculus"])    # unused category
    assert resolve_organism(fish)[:2] == ("danio rerio", "curated") and not fish.evidence("organism_several")
    mice = _cells({"organism": _column(("Mus musculus C57BL/6", 3), ("Mus musculus BALB/c", 3))})    # two strains
    assert resolve_organism(mice)[:2] == ("mouse", "curated")
    junk = _cells({"organism": _column((None, 6), ("Danio rerio", 3), ("Healthy donor", 1))})
    assert resolve_organism(junk)[:2] == ("human", "unverifiable")       # an unverifiable value, whatever the majority
    assert "cannot be verified as a species" in curated_prior_block(junk)
    empty = _cells({"organism": _column((None, 4), ("unk", 2))})
    assert resolve_organism(empty)[:2] == ("human", "evidence") and empty.evidence("organism_placeholder")
    both = _cells({"organism": ["Danio rerio"] * 8,
                   "organism_ontology_term_id": _column((None, 6), ("NCBITaxon:7955", 2))})
    assert [f.snippet for f in both.evidence("organism") if f.weight == 12] == [
        "majority value of obs['organism']: Danio rerio"]                  # the label names every cell
    assert not both.evidence("organism_unlabelled") and not both.evidence("organism_placeholder")
    assert [f.value for f in both.evidence("organism_sparse")] == ["danio rerio"]       # round 6: 2 of 8, sparse
    term = _cells({"organism": _column((None, 6), ("Danio rerio", 2)),
                   "organism_ontology_term_id": ["NCBITaxon:7955"] * 8})
    assert [f.source for f in term.evidence("organism") if f.weight == 12] == [
        "metadata:obs['organism_ontology_term_id']"]                       # the term id names every cell
    assert not term.evidence("organism_unlabelled")
    assert [f.source for f in term.evidence("organism_sparse")] == ["metadata:obs['organism']"]


def test_every_d034_missing_label_token_is_an_organism_placeholder():
    from grnbench.context import organism_value
    from grnbench.hygiene import _LABEL_MISSING_TOKENS
    for token in _LABEL_MISSING_TOKENS:
        for value in (token, token.upper(), f" {token} "):
            assert organism_value(value) == ("placeholder", None), value


@pytest.mark.parametrize("value, read", [
    ("?", ("placeholder", None)), ("unk", ("placeholder", None)), ("UNK", ("placeholder", None)),
    # trailing punctuation is dropped before matching
    ("Homo sapiens.", ("species", "human")), ("Mus musculus.", ("species", "mouse")), ("None.", ("placeholder", None)),
    ("n.a", ("placeholder", None)), ("N.A.", ("placeholder", None)), ("N.A", ("placeholder", None)),
    ("n.d", ("placeholder", None)), ("NCBITaxon:9606.", ("species", "human")),
    ("Homo sapiens.; Mus musculus.", ("several", ("human", "mouse"))), ("Homo sapiens; n.a", ("species", "human")),
    # plural common names of the table
    ("mice", ("species", "mouse")), ("Mice", ("species", "mouse")), ("humans", ("species", "human")),
    ("rats", ("species", "rattus norvegicus")), ("chickens", ("species", "gallus gallus")),
    ("house mice", ("species", "mouse")), ("fruit flies", ("species", "drosophila melanogaster")),
    ("pigs", ("species", "sus scrofa")), ("dogs", ("species", "canis lupus familiaris")),
    ("zebrafish", ("species", "danio rerio")), ("mice and humans", ("several", ("mouse", "human"))),
    # the OBO and PURL forms of an NCBITaxon id
    ("NCBITaxon_9606", ("species", "human")), ("obo:NCBITaxon_9606", ("species", "human")),
    ("http://purl.obolibrary.org/obo/NCBITaxon_9606", ("species", "human")),
    ("https://purl.obolibrary.org/obo/NCBITaxon_10090", ("species", "mouse")),
    ("obo:NCBITaxon_8090", ("species", "ncbitaxon:8090")), ("NCBITaxon_09606", ("unverifiable", None)),
    ("http://purl.obolibrary.org/obo/NCBITaxon_9606; NCBITaxon_10090", ("several", ("human", "mouse"))),
    # a taxonomic authority after the binomial reads the same with and without a comma
    ("Mus musculus Linnaeus, 1758", ("species", "mouse")), ("Mus musculus Linnaeus 1758", ("species", "mouse")),
    ("Homo sapiens L.", ("species", "human")), ("Homo sapiens L", ("species", "human")),
    ("Homo sapiens Linnaeus, 1758; Mus musculus Linnaeus, 1758", ("several", ("human", "mouse"))),
    # still not verifiable
    ("Homo sapiens?", ("unverifiable", None)), ("worm", ("unverifiable", None)), ("yeast", ("unverifiable", None)),
    ("Homo", ("unverifiable", None)), ("mouses", ("unverifiable", None)), ("Knockout mice", ("unverifiable", None))])
def test_round_five_value_forms(value, read):
    from grnbench.context import organism_value
    assert organism_value(value) == read


# -- D-036, LD's review of #163: text after a scientific name decides only in a fixed form ----------------------- #

TRAILING = [
    # free text after a valid binomial: the whole value is unverifiable (LD's four examples, then more)
    ("Homo sapiens healthy donor", ("unverifiable", None)), ("Mus musculus bone marrow", ("unverifiable", None)),
    ("Danio rerio pending annotation", ("unverifiable", None)), ("Homo sapiens sample", ("unverifiable", None)),
    ("Homo sapiens Sample", ("unverifiable", None)), ("Homo sapiens Healthy Donor", ("unverifiable", None)),
    ("Mus musculus bone", ("unverifiable", None)), ("Homo sapiens plasma", ("unverifiable", None)),
    ("Homo sapiens 2", ("unverifiable", None)), ("Homo sapiens 2024", ("unverifiable", None)),
    ("Homo sapiens Donor 1", ("unverifiable", None)), ("Mus musculus domesticus bone", ("unverifiable", None)),
    ("Mus musculus C57BL/6 mice", ("unverifiable", None)), ("Homo sapiens subsp. sample", ("unverifiable", None)),
    # the fixed forms: a listed subspecies, a strain designation, a taxonomic authority
    ("Mus musculus C57BL/6", ("species", "mouse")), ("Mus musculus C57BL/6J", ("species", "mouse")),
    ("Mus musculus BALB/c", ("species", "mouse")), ("Mus musculus 129S1/SvImJ", ("species", "mouse")),
    ("Mus musculus domesticus", ("species", "mouse")), ("Mus musculus subsp. domesticus", ("species", "mouse")),
    ("Mus musculus ssp. castaneus", ("species", "mouse")), ("Gallus gallus domesticus", ("species", "gallus gallus")),
    ("Homo sapiens L.", ("species", "human")), ("Mus musculus Linnaeus, 1758", ("species", "mouse")),
    ("Mus musculus (Linnaeus, 1758)", ("species", "mouse")), ("Homo sapiens sapiens Linnaeus, 1758", ("species", "human")),
    ("Danio rerio Hamilton, 1822", ("species", "danio rerio")), ("Microcebus murinus J. F. Miller, 1777",
                                                                  ("species", "microcebus murinus")),
    # LM's review of #163 (B1): a token that only has the shape of a strain, or a capitalised word with a year, is free
    # text too ("no shape separates PBMC10k from C57BL6"): strains are a closed list per species, authorities are the
    # species' own
    ("Homo sapiens donor1", ("unverifiable", None)), ("Homo sapiens sample1", ("unverifiable", None)),
    ("Homo sapiens batch2", ("unverifiable", None)), ("Homo sapiens PBMC10k", ("unverifiable", None)),
    ("Homo sapiens 10x", ("unverifiable", None)), ("Homo sapiens S1", ("unverifiable", None)),
    ("Homo sapiens Smith 2019", ("unverifiable", None)), ("Homo sapiens Patient 2021", ("unverifiable", None)),
    ("Homo sapiens C57BL/6", ("unverifiable", None)),                     # a mouse strain on a human value
    ("Mus musculus donor1", ("unverifiable", None)), ("Mus musculus PBMC10k", ("unverifiable", None)),
    ("Mus musculus Smith 2019", ("unverifiable", None)), ("Mus musculus C57BL/6donor", ("unverifiable", None)),
    ("Mus musculus C57BL", ("unverifiable", None)), ("Mus musculus S1", ("unverifiable", None)),
    ("Rattus norvegicus C57BL/6", ("unverifiable", None)),                # no strain list for the rat yet
    ("Danio rerio Linnaeus 1758", ("unverifiable", None)), ("Homo sapiens Hamilton 1822", ("unverifiable", None)),
    ("Mus musculus Linnaeus 1759", ("unverifiable", None)), ("Danio rerio L", ("unverifiable", None)),
    # the closed strain list reads in any case; the species' own authority, with or without initials
    ("Mus musculus c57bl/6j", ("species", "mouse")), ("Mus musculus BALB/cJ", ("species", "mouse")),
    ("Mus musculus FVB/N", ("species", "mouse")), ("Mus musculus NOD/ShiLtJ", ("species", "mouse")),
    ("Mus musculus CD-1", ("species", "mouse")), ("Mus musculus DBA/2J", ("species", "mouse")),
    ("Mus musculus 129/Sv", ("species", "mouse")), ("Mus musculus C57BL/6N", ("species", "mouse")),
    ("Danio rerio A. Hamilton 1822", ("species", "danio rerio")),
    ("Microcebus murinus Miller 1777", ("species", "microcebus murinus"))]


@pytest.mark.parametrize("value, read", TRAILING)
def test_text_after_a_scientific_name_decides_only_as_a_subspecies_strain_or_authority(value, read):
    """LD's review of #163: any text after a table scientific name was read as a subspecies or strain, so "Homo
    sapiens healthy donor" was verified human. Now only a listed subspecies epithet, a strain designation or a
    taxonomic authority may follow; anything else makes the value unverifiable."""
    from grnbench.context import organism_value
    assert organism_value(value) == read


@pytest.mark.parametrize("value", ["Homo sapiens healthy donor",
                                   "Homo sapiens donor1", "Homo sapiens PBMC10k", "Homo sapiens Patient 2021"])
@pytest.mark.parametrize("place", ["uns", "obs"])
def test_a_binomial_followed_by_free_text_blocks_the_curated_list(demo, tmp_path, place, value):
    """LD's review of #163, as a plan: the human binomial in front of a free-text phrase no longer verifies it, so
    the species-specific curated list stays blocked, with the one unverifiable warning. LM's review of #163 (B1):
    the same for a token shaped like a strain ("donor1", "PBMC10k") or like an author with a year ("Patient 2021")."""
    paths, _, _ = demo
    plan = _no_tfs(_with_meta(paths, tmp_path, **{place: {"organism": value}}))
    assert plan.profile["organism"] == "human"                           # from the other evidence, as on main
    assert plan.value("tf_source") == "none" and plan.choices["regulators"] == "all_genes"
    assert "cannot be verified as a species" in plan.profile["organism_unverified"]
    warned = [w for w in plan.warnings if "cannot verify" in w]
    assert len(warned) == 1 and f"{place}['organism']" in warned[0] and f"says '{value}'" in warned[0], plan.warnings
    assert warned[0].endswith(f"so {NO_LIST} (the organism 'human' comes from the other evidence) (D-036).")


# -- D-036 round 6: an obs column decides only when it labels at least half of the cells ------------------------ #

GENES = {"ensg": ("ENSG00000000001", "ENSG00000000002", "ENSG00000000003"), "human": ("CD3E", "MS4A1", "MT-CO1"),
         "mouse": ("Cd3e", "Ms4a1", "mt-Co1")}


@pytest.mark.parametrize("genes, value, organism, blocks", [
    ("ensg", "Mus musculus", "human", True),          # R5 one_ensg_mus: mouse DoRothEA on human ENSG data
    ("human", "Mus musculus", "human", True),         # one_human_mus
    ("mouse", "Danio rerio", "mouse", True),          # one_mouse_danio
    ("human", "Homo sapiens", "human", False)])       # one_human_homo: agrees with the casing
def test_one_labelled_cell_among_ten_thousand_does_not_decide(genes, value, organism, blocks):
    from grnbench.context import curated_prior_block, organism_field_warnings, resolve_organism
    ctx = _cells({"organism": _column((None, 10_000), (value, 1))}, genes=GENES[genes])
    assert resolve_organism(ctx)[:2] == (organism, "unverifiable" if blocks else "evidence")
    assert not [f for f in ctx.evidence("organism") if f.weight >= 12], ctx.evidence("organism")
    lead = f"obs['organism'] names {value} in only 1 of 10,001 cells (<0.1%): {SPARSE})"
    if blocks:
        assert organism_field_warnings(ctx) == [
            f"The organism field {lead}, and the gene identifiers say '{organism}', so {NO_LIST} (the organism "
            f"'{organism}' comes from the other evidence) (D-036)."]
        assert "labels too few cells to decide and the gene identifiers do not confirm it" in curated_prior_block(ctx)
    else:
        assert organism_field_warnings(ctx) == [
            f"Organism field {lead}; it agrees with the gene identifiers ('{organism}'), so the organism comes from "
            f"the other evidence, '{organism}' (D-036)."]
        assert curated_prior_block(ctx) is None


def test_one_mouse_cell_on_ensembl_ids_gets_no_mouse_dorothea_one_ensg_mus(demo, tmp_path):
    paths, tfs, _ = demo
    diag = _with_meta(paths, tmp_path, obs={"organism": _column(("Mus musculus", 1), (None, 1199))},
                      rename=_ensembl(paths))
    for tf_list in (None, tfs):
        plan = plan_preprocessing(diag, tf_list=tf_list, methods=[])
        assert plan.profile["organism"] == "human" and plan.value("tf_source") == ("file" if tf_list else "none")
        assert plan.choices["regulators"] not in ("dorothea", "collectri")
        assert len([w for w in plan.warnings if w.startswith(("The organism field", CONTRADICT))]) == 1
        assert not any(D036_WARNING in w for w in plan.warnings)


def test_one_labelled_term_id_cell_does_not_veto_a_fully_labelled_label_cellwise_none_onecell(demo, tmp_path):
    """R5 cellwise_none_onecell: label 'Homo sapiens' in every cell, the term id NCBITaxon:10090 in one cell and NaN
    elsewhere, no gene evidence: the one cell contradicted the label and nothing was resolved."""
    paths, _, _ = demo
    diag = _with_meta(paths, tmp_path, obs={"organism": "Homo sapiens",
                                            "organism_ontology_term_id": _column(("NCBITaxon:10090", 1), (None, 1199))},
                      rename=lambda g: "g" + g.lower())
    plan = _no_tfs(diag)
    assert plan.profile["organism"] == "human" and plan.value("tf_source") == "dorothea:human"
    assert "organism_unverified" not in plan.profile
    assert [w for w in plan.warnings if w.startswith(OBS_NOTES)] == [
        f"Organism field obs['organism_ontology_term_id'] names NCBITaxon:10090 in only 1 of 1,200 cells (0.1%): "
        f"{SPARSE}), so it is not used (D-036)."], plan.warnings


def test_a_sparse_column_next_to_a_deciding_uns_field_is_ignored_with_one_note():
    from grnbench.context import organism_field_warnings, resolve_organism
    ctx = _cells({"organism": _column((None, 9), ("Mus musculus", 1))}, uns={"organism": "Danio rerio"})
    assert resolve_organism(ctx)[:2] == ("danio rerio", "curated")
    assert organism_field_warnings(ctx) == [
        f"Organism field obs['organism'] names Mus musculus in only 1 of 10 cells (10.0%): {SPARSE}), so it is not "
        "used (D-036)."]


@pytest.mark.parametrize("n, total, text", [
    (10_000, 10_001, ">99.9%"), (1, 10_001, "<0.1%"), (240, 400, "60.0%"), (400, 400, "100%"), (0, 400, "0%"),
    (1, 1200, "0.1%"), (999, 1000, "99.9%"), (1, 3, "33.3%")])
def test_a_share_is_never_rounded_to_all_or_none(n, total, text):
    from grnbench.context import OBS_ORGANISM_MIN_SHARE, _share
    assert OBS_ORGANISM_MIN_SHARE == 0.5
    assert _share(n, total) == text


# -- D-036 round 7: in a column, a value counts only when it labels at least 5% of the labelled cells ----------- #

STRAY = "too few to count (at least 5% of the labelled cells), ignored (D-036)."


@pytest.mark.parametrize("minor, n_minor, casing, organism, outcome", [
    ("Mus musculus", 1, "mouse", "human", "stray"),            # R6 stray1mm_mouse: mixed, then mouse DoRothEA
    ("Mus musculus", 1, "none", "human", "stray"),             # stray1mm_none: mixed-unresolved, no curated list
    ("Healthy donor", 1, "human", "human", "stray"),           # stray1junk: a 99.9% human column unverifiable
    ("Mus musculus", 120, "mouse", "mouse", "mixed"),          # stray10pct_mm: 10% is a real minority
    ("Mus musculus", 120, "none", None, "mixed"),
    ("Mus musculus", 48, "mouse", "human", "stray"),           # 4%: stray
    ("Mus musculus", 72, "mouse", "mouse", "mixed"),           # 6%: counts
    ("Healthy donor", 72, "human", "human", "unverifiable")])  # 6% of junk: counts, so the column is unverifiable
def test_a_value_below_5_percent_of_the_labelled_cells_does_not_count(demo, tmp_path, minor, n_minor, casing,
                                                                      organism, outcome):
    """Round 7 (R6 stray*): in a column with enough labelled cells, one cell of another species made a mixed sample
    (and gene casing then picked that species) and one junk cell made the column unverifiable. A value counts only
    when it labels at least ``OBS_ORGANISM_MIN_VALUE_SHARE`` (5%) of the labelled cells; the others are stray:
    ignored, with one note giving their counts."""
    from grnbench.context import OBS_ORGANISM_MIN_VALUE_SHARE
    assert OBS_ORGANISM_MIN_VALUE_SHARE == 0.05
    paths, _, _ = demo
    rename = {"mouse": _mouse_case, "human": None, "none": lambda g: "g" + g.lower()}[casing]
    diag = _with_meta(paths, tmp_path, obs={"organism": _column(("Homo sapiens", 1200 - n_minor), (minor, n_minor))},
                      rename=rename, lock=(outcome == "mixed"))   # a real minority is a mixed sample: D-038 needs the lock
    plan = _no_tfs(diag)
    assert plan.profile["organism"] == organism, plan.warnings
    warned = [w for w in plan.warnings if w.startswith(OBS_NOTES)]
    if outcome == "stray":
        assert plan.value("tf_source") == "dorothea:human" and "organism_unverified" not in plan.profile
        assert warned == [f"Organism field obs['organism']: {n_minor:,} of 1,200 labelled cells say '{minor}': "
                          f"{STRAY}"], plan.warnings
    elif outcome == "mixed":
        fields = "labelled values of obs['organism']: Homo sapiens; Mus musculus"      # one fact per column (D-036's)
        if organism is None:
            assert warned == [f"{SEVERAL} ({fields}) and the gene identifiers name none of them, so the organism is "
                              "not resolved: the sample is mixed (D-036)."], plan.warnings
        else:
            assert warned == [f"{SEVERAL} ({fields}); the gene identifiers name '{organism}', one of them, which is "
                              "recorded as the organism: the sample is mixed (D-036)."], plan.warnings
        # 2026-11-06 (GB's guard): a real minority makes the sample mixed, so no curated list (before: dorothea or file)
        assert plan.value("tf_source") == "none" and plan.choices["regulators"] == "all_genes"
        assert "organism_mixed" in plan.profile
    else:
        assert plan.value("tf_source") == "none" and "organism_unverified" in plan.profile
        assert warned == [f"The organism field the labelled cells of obs['organism'] say 'Homo sapiens; {minor}': "
                          f"grnbench cannot verify it as a species, so {NO_LIST} (the organism 'human' comes from the "
                          "other evidence) (D-036)."], plan.warnings


TABLE_OTHERS = ["Mus musculus", "Rattus norvegicus", "Danio rerio", "Drosophila melanogaster", "Caenorhabditis elegans",
                "Gallus gallus", "Xenopus laevis", "Xenopus tropicalis", "Macaca mulatta", "Macaca fascicularis",
                "Callithrix jacchus", "Microcebus murinus", "Pan troglodytes", "Gorilla gorilla", "Sus scrofa",
                "Bos taurus", "Canis familiaris", "Ovis aries", "Saccharomyces cerevisiae", "Arabidopsis thaliana"]


@pytest.mark.parametrize("casing, organism", [("human", "human"), ("none", None)])
def test_counted_values_must_cover_half_of_the_cells_rare_species21(demo, tmp_path, casing, organism):
    """Round 8 (R7 rare_*_species21): 21 species in about 5% of the cells each. Only 'Homo sapiens' reached 5% of
    the labelled cells, the rest were stray, and 5% of the cells decided curated human, even without gene evidence.
    The counted values must cover half of the cells; otherwise the column is sparse (round 6), read on all its
    values: 21 species, which the gene identifiers do not confirm, so no curated list."""
    paths, _, _ = demo
    rename = {"human": None, "none": lambda g: "g" + g.lower()}[casing]
    cells = _column(("Homo sapiens", 60), *[(o, 57) for o in TABLE_OTHERS])
    plan = _no_tfs(_with_meta(paths, tmp_path, obs={"organism": cells}, rename=rename))
    assert plan.profile["organism"] == organism and plan.value("tf_source") == "none"
    assert "labels too few cells to decide" in plan.profile["organism_unverified"]
    warned = [w for w in plan.warnings if w.startswith(OBS_NOTES)]
    assert len(warned) == 1, plan.warnings
    assert warned[0].startswith("The organism field obs['organism'] names Homo sapiens; Arabidopsis thaliana; ")
    assert ("but the values that label at least 5% of its labelled cells cover only 60 of 1,200 cells (5.0%): "
            f"{SPARSE})") in warned[0], warned[0]
    assert not any("too few to count" in w for w in plan.warnings)            # sparse: no stray filter


def test_no_one_cell_cliff_between_no_value_counting_and_one_value_counting_cliff7():
    """R7 scripts/cliff7.py: 19 vs 20 'Homo sapiens' cells next to 20 other values of 19 cells each (some not in the
    table) read 'unverifiable' and then 'curated human': one cell flipped the column."""
    from grnbench.context import resolve_organism
    others = ["Arabidopsis thaliana", "Bos taurus", "Caenorhabditis elegans", "Callithrix jacchus", "Canis familiaris",
              "Danio rerio", "Drosophila melanogaster", "Gallus gallus", "Macaca mulatta", "Mus musculus",
              "Rattus norvegicus", "Sus scrofa", "Xenopus laevis", "Saccharomyces cerevisiae", "Oryctolagus cuniculus",
              "Ovis aries", "Equus caballus", "Pan troglodytes", "Felis catus", "Macaca fascicularis"]
    reads = [resolve_organism(_cells({"organism": _column(("Homo sapiens", n), *[(o, 19) for o in others])}))[:2]
             for n in (19, 20)]
    assert reads == [("human", "unverifiable"), ("human", "unverifiable")]


@pytest.mark.parametrize("genes, unlabelled, mouse, junk", [
    ("human", 480, 60, 660),            # R7 thinjunk_human_mm5nan: 5% mouse + junk + NaN gave mouse DoRothEA
    ("ensg", 0, 72, 1128)])             # thinjunk_ensg_mm6: 6% mouse + junk on ENSG ids
def test_thin_counted_values_among_junk_do_not_decide_thinjunk(demo, tmp_path, genes, unlabelled, mouse, junk):
    paths, _, _ = demo
    cells = _column((None, unlabelled), ("Mus musculus", mouse), *[(f"donor_{i:03d}", 1) for i in range(junk)])
    plan = _no_tfs(_with_meta(paths, tmp_path, obs={"organism": cells},
                              rename=_ensembl(paths) if genes == "ensg" else None))
    assert plan.profile["organism"] == "human"
    assert plan.value("tf_source") == "none" and plan.choices["regulators"] not in ("dorothea", "collectri")
    assert "organism_unverified" in plan.profile
    assert len([w for w in plan.warnings if w.startswith(("The organism field", CONTRADICT))]) == 1, plan.warnings
    assert not any(D036_WARNING in w for w in plan.warnings)


def test_counted_cells_at_half_of_the_cells_still_decide():
    from grnbench.context import resolve_organism
    junk = [(f"sample_{i:03d}", 1) for i in range(200)]
    half = _cells({"organism": _column(("Homo sapiens", 200), *junk)})
    assert resolve_organism(half)[:2] == ("human", "curated")
    below = _cells({"organism": _column(("Homo sapiens", 199), *junk[:201], ("sample_200", 1))})
    assert resolve_organism(below)[:2] == ("human", "unverifiable")


def test_the_unlabelled_note_gives_the_counted_cells_when_some_labelled_cells_are_stray():
    from grnbench.context import organism_field_warnings, resolve_organism
    ctx = _cells({"organism": _column((None, 360), ("Homo sapiens", 810), ("Mus musculus", 30))})
    assert resolve_organism(ctx)[:2] == ("human", "curated")
    assert organism_field_warnings(ctx) == [
        f"Organism field obs['organism']: 30 of 840 labelled cells say 'Mus musculus': {STRAY}",
        "Organism field obs['organism'] is unlabelled (NaN, empty or a placeholder) in 360 of 1,200 cells (30.0%): "
        "810 of its 840 labelled cells (96.4%) name 'human', which is used for the whole dataset; the other 30 are "
        "stray (D-036)."]


def test_spellings_of_one_species_count_together_and_stray_values_are_listed():
    from grnbench.context import organism_field_warnings, resolve_organism
    ctx = _cells({"organism": _column(("Homo sapiens", 380), ("human", 15), ("Mus musculus", 3), ("Healthy donor", 2))})
    assert resolve_organism(ctx)[:2] == ("human", "curated")         # 'human' (3.75%) counts with 'Homo sapiens'
    assert organism_field_warnings(ctx) == [
        f"Organism field obs['organism']: 3 of 400 labelled cells say 'Mus musculus', 2 of 400 labelled cells say "
        f"'Healthy donor': {STRAY}"]
