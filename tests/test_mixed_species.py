"""Mixed-species samples are refused with the evidence named (D-038).

Evidence: gene identifiers of two species (human ENSG and mouse ENSMUSG ids, genome-prefixed barnyard features,
or human and mouse symbol casing), each above its share threshold, or a curated organism column naming two
species in substantial shares of the cells. A pure sample, a stray minority and the simulator's presets are
unaffected (their golden plans are pinned by tests/test_option_availability.py).
"""
import anndata as ad
import numpy as np
import pandas as pd
import pytest

from grnbench import context
from grnbench.autoprep import diagnose
from grnbench.context import MixedSpeciesError, mixed_species_evidence


def _counts(genes, n_cells=300, seed=0, obs=None):
    rng = np.random.default_rng(seed)
    X = rng.poisson(1.5, size=(n_cells, len(genes))).astype(np.float32)
    X[:, :5] += rng.poisson(20, size=(n_cells, 5))          # depth varies between cells
    obs = obs if obs is not None else pd.DataFrame(index=[f"c{i}" for i in range(n_cells)])
    return ad.AnnData(X, obs=obs, var=pd.DataFrame(index=genes))


def _human_symbols(n):
    return [f"HG{i}A" for i in range(n)] + ["MT-CO1", "MT-ND1"]


def _mouse_symbols(n):
    return [f"Mg{i}a" for i in range(n)] + ["mt-Co1", "mt-Nd1"]


def _write(tmp_path, adata):
    path = tmp_path / "sample.h5ad"
    adata.write_h5ad(path)
    return path


def test_thresholds_are_named_constants_and_the_fact_key_matches_pr_163():
    assert context.MIXED_ID_MIN_SHARE == 0.10
    assert context.MIXED_SYMBOL_MIN_SHARE == 0.20
    assert context.MIXED_METADATA_MIN_SHARE == 0.05
    assert context.SEVERAL_ORGANISMS == "organism_several"     # PR #163 (D-036) uses the same key and "a|b"


def test_human_and_mouse_ensembl_ids_are_refused(tmp_path):
    genes = [f"ENSG{i:011d}" for i in range(150)] + [f"ENSMUSG{i:011d}" for i in range(150)]
    with pytest.raises(MixedSpeciesError) as err:
        diagnose(_write(tmp_path, _counts(genes)))
    msg = str(err.value)
    assert "ENSG" in msg and "ENSMUSG" in msg and "50%" in msg and "split" in msg.lower()


def test_barnyard_genome_prefixes_are_refused(tmp_path):
    genes = [f"GRCh38_GENE{i}" for i in range(150)] + [f"mm10___Gene{i}" for i in range(150)]
    with pytest.raises(MixedSpeciesError, match="GRCh38"):
        diagnose(_write(tmp_path, _counts(genes)))


def test_human_and_mouse_symbols_are_refused(tmp_path):
    genes = _human_symbols(140) + _mouse_symbols(140)
    with pytest.raises(MixedSpeciesError) as err:
        diagnose(_write(tmp_path, _counts(genes)))
    assert "symbol" in str(err.value) and "split" in str(err.value).lower()


def test_mixed_organism_metadata_is_refused(tmp_path):
    n = 300
    obs = pd.DataFrame({"organism": ["Homo sapiens"] * 180 + ["Mus musculus"] * 120},
                       index=[f"c{i}" for i in range(n)])
    with pytest.raises(MixedSpeciesError) as err:
        diagnose(_write(tmp_path, _counts(_human_symbols(200), n_cells=n, obs=obs)))
    msg = str(err.value)
    assert "obs['organism']" in msg and "human" in msg and "mouse" in msg and "40%" in msg


def test_mixed_ontology_term_ids_are_refused():
    n = 300
    obs = pd.DataFrame({"organism_ontology_term_id": ["NCBITaxon:9606"] * 200 + ["NCBITaxon:10090"] * 100},
                       index=[f"c{i}" for i in range(n)])
    ev = mixed_species_evidence(_counts(_human_symbols(200), n_cells=n, obs=obs))
    assert [e[1] for e in ev] == [("human", "mouse")]


def test_run_prep_refuses_too(tmp_path):
    from grnbench.pipeline import PrepError, run_prep
    genes = [f"ENSG{i:011d}" for i in range(150)] + [f"ENSMUSG{i:011d}" for i in range(150)]
    with pytest.raises(PrepError, match="mixed-species"):
        run_prep(_write(tmp_path, _counts(genes)), tmp_path / "out")


def test_pure_samples_and_stray_minorities_are_unaffected(tmp_path):
    # human symbols with C1orf-style names and 3% mouse-cased stragglers; mouse with 4% upper-case clone names
    human = _human_symbols(280) + [f"C{i}orf{i + 10}" for i in range(1, 11)] + [f"Mx{i}b" for i in range(9)]
    mouse = _mouse_symbols(280) + [f"AY0{i:05d}" for i in range(12)]
    ens = [f"ENSG{i:011d}" for i in range(290)] + [f"ENSMUSG{i:011d}" for i in range(10)]     # 3% mouse ids
    obs = pd.DataFrame({"organism": ["Homo sapiens"] * 294 + ["Mus musculus"] * 6},           # 2% of cells
                       index=[f"c{i}" for i in range(300)])
    for adata in (_counts(human), _counts(mouse), _counts(ens), _counts(_human_symbols(200), obs=obs)):
        assert mixed_species_evidence(adata) == []
    diag = diagnose(_write(tmp_path, _counts(human)))
    assert not diag.context.evidence(context.SEVERAL_ORGANISMS)
    assert diag.context.get("organism") == "human"


def test_the_simulator_presets_are_pure():
    from grnbench.simulate import PRESETS, simulate
    for name, scn in PRESETS.items():
        out = simulate(scn.with_seed(0))
        adata = out[0] if isinstance(out, tuple) else out
        assert mixed_species_evidence(adata) == [], name


def _upper(n):           # human-cased symbols, exactly n
    return [f"HG{i}A" for i in range(n)]


def _capitalised(n):     # mouse-cased symbols, exactly n
    return [f"Mg{i}a" for i in range(n)]


def _symbol_rows(adata):
    return [e for e in context.mixed_nomenclature_evidence(adata) if e["source"] == "gene symbols"]


def test_mouse_symbols_with_unmapped_mouse_ensembl_ids_are_not_refused(tmp_path):
    # LM review of #187: ENSMUSG ids matched the human (upper-case) casing class, so a pure mouse sample with
    # 25% unmapped Ensembl ids was refused as a human/mouse mix
    adata = _counts(_capitalised(750) + [f"ENSMUSG{i:011d}" for i in range(250)])
    assert context.mixed_nomenclature_evidence(adata) == []
    diag = diagnose(_write(tmp_path, adata))
    assert not diag.context.evidence(context.SEVERAL_ORGANISMS)


def test_ensembl_ids_of_another_species_do_not_feed_the_casing_rule():
    adata = _counts(_capitalised(750) + [f"ENSRNOG{i:011d}" for i in range(250)])     # rat ids, 25%
    assert _symbol_rows(adata) == []
    assert context.mixed_nomenclature_evidence(adata) == []


def test_human_symbols_with_human_ensembl_ids_still_pass():
    # regression guard: passes before and after the fix
    adata = _counts(_upper(550) + [f"ENSG{i:011d}" for i in range(450)])
    assert context.mixed_nomenclature_evidence(adata) == []


def test_a_real_casing_mix_is_still_refused_with_ensembl_ids_left_out_of_the_shares():
    adata = _counts(_upper(400) + _capitalised(400) + [f"ENSMUSG{i:011d}" for i in range(200)])
    rows = context.mixed_nomenclature_evidence(adata)
    assert len(rows) == 1 and rows[0]["source"] == "gene symbols"
    assert rows[0]["human"] == 0.5 and rows[0]["mouse"] == 0.5            # over the 800 symbols, not 1,000 names
    assert "of the 800 gene symbols" in rows[0]["detail"]


# Threshold boundaries, as the code reads them (each side must reach the share: >=). 1,000 features or 100 cells,
# so each share is the exact literal.
@pytest.mark.parametrize("mouse, refused", [(90, False), (100, True)])
def test_ensembl_id_boundary(mouse, refused):
    adata = _counts([f"ENSG{i:011d}" for i in range(1000 - mouse)] + [f"ENSMUSG{i:011d}" for i in range(mouse)])
    rows = context.mixed_nomenclature_evidence(adata)
    assert [r["source"] for r in rows] == (["gene ids"] if refused else [])
    if refused:
        assert rows[0]["mouse"] == context.MIXED_ID_MIN_SHARE


@pytest.mark.parametrize("mouse, refused", [(90, False), (100, True)])
def test_genome_prefix_boundary(mouse, refused):
    adata = _counts([f"GRCh38_GENE{i}" for i in range(1000 - mouse)] + [f"mm10___Gene{i}" for i in range(mouse)])
    rows = context.mixed_nomenclature_evidence(adata)
    assert [r["source"] for r in rows] == (["gene ids"] if refused else [])
    if refused:
        assert rows[0]["mouse"] == context.MIXED_ID_MIN_SHARE and "genome prefix" in rows[0]["detail"]


# B1 (LM's review of #187 at 4f33ea8): a species' gene ids are one piece of evidence whatever form they take. The genome
# prefix and the Ensembl id were read as alternatives (the Ensembl test ran only when the prefix test failed, and each
# needed both species in its own form), so human genes with a GRCh38_ prefix next to mouse genes with Ensembl ids (a
# CellRanger multi-genome export concatenated with a mouse file) passed without the double lock. The thresholds do not
# move: each species' share is its prefixed plus its Ensembl ids, over all features, and must reach MIXED_ID_MIN_SHARE.
def _ids(species, form, n):
    if form == "prefix":
        return [f"GRCh38_GENE{i}" if species == "human" else f"mm10___Gene{i}" for i in range(n)]
    return [f"ENSG{i:011d}" if species == "human" else f"ENSMUSG{i:011d}" for i in range(n)]


@pytest.mark.parametrize("human_form, mouse_form, detail", [
    ("prefix", "ensembl", "20% of the gene ids are human and 20% mouse, each at least 10% "
                          "(human: genome prefix; mouse: Ensembl id)"),
    ("ensembl", "prefix", "20% of the gene ids are human and 20% mouse, each at least 10% "
                          "(human: Ensembl id; mouse: genome prefix)"),
    ("ensembl", "ensembl", "20% of the gene ids are human Ensembl ids (ENSG*) and 20% mouse ones (ENSMUSG*), each at "
                           "least 10%"),
    ("prefix", "prefix", "20% of the gene ids carry a human genome prefix (GRCh38_, hg19_, ...) and 20% a mouse one "
                         "(mm10_, GRCm39_, ...), each at least 10%")])
def test_two_species_are_two_species_whatever_form_their_gene_ids_take(human_form, mouse_form, detail):
    # LM's script: 40 + 40 ids among 200 features, so 20% and 20% (the filler is human-cased symbols: no id evidence)
    adata = _counts(_ids("human", human_form, 40) + _ids("mouse", mouse_form, 40) + _upper(120))
    rows = context.mixed_nomenclature_evidence(adata)
    assert [e["source"] for e in rows] == ["gene ids"], rows
    assert rows[0]["human"] == rows[0]["mouse"] == 0.2 and rows[0]["min_share"] == context.MIXED_ID_MIN_SHARE
    assert rows[0]["detail"] == detail
    with pytest.raises(MixedSpeciesError, match="20%"):
        context.refuse_mixed_nomenclature(adata)
    record = context.refuse_mixed_nomenclature(adata, allow=True,
                                               reason="a concatenated barnyard control, kept on purpose")
    assert record["shares"] == [{"kind": "species", "source": "gene ids", "min_share": 0.1, "human": 0.2,
                                 "mouse": 0.2}]


@pytest.mark.parametrize("genes", [
    _ids("human", "prefix", 100) + _upper(100),                                # a human-only export with genome prefixes
    _ids("mouse", "ensembl", 100) + _capitalised(100),
    _ids("human", "prefix", 60) + _ids("human", "ensembl", 60) + _upper(80),   # one species, both forms
    _ids("mouse", "prefix", 60) + _ids("mouse", "ensembl", 60) + _capitalised(80),
    _ids("human", "prefix", 120) + _ids("mouse", "ensembl", 4) + _upper(76)])  # a 2% stray of the other species
def test_one_species_in_any_form_is_not_refused(genes):
    assert context.mixed_nomenclature_evidence(_counts(genes)) == []


# 1,000 features, human 300 Ensembl ids; the mouse ids are split between the two forms, so each share is exact.
@pytest.mark.parametrize("prefix, ensembl, refused", [(50, 40, False), (40, 50, False), (50, 50, True),
                                                      (100, 0, True), (0, 100, True), (99, 0, False)])
def test_a_species_ids_in_two_forms_are_added_before_the_threshold(prefix, ensembl, refused):
    adata = _counts(_ids("human", "ensembl", 300) + _ids("mouse", "prefix", prefix) + _ids("mouse", "ensembl", ensembl)
                    + _upper(700 - prefix - ensembl))
    rows = context.mixed_nomenclature_evidence(adata)
    assert [e["source"] for e in rows] == (["gene ids"] if refused else [])
    if refused:
        assert rows[0]["human"] == 0.3 and rows[0]["mouse"] == context.MIXED_ID_MIN_SHARE


def test_a_species_with_ids_in_both_forms_is_described_by_each_form():
    adata = _counts(_ids("human", "prefix", 70) + _ids("human", "ensembl", 50) + _ids("mouse", "ensembl", 200)
                    + _upper(680))
    rows = context.mixed_nomenclature_evidence(adata)
    assert rows[0]["detail"] == ("12% of the gene ids are human and 20% mouse, each at least 10% "
                                 "(human: 7% genome prefix and 5% Ensembl id; mouse: Ensembl id)")


@pytest.mark.parametrize("filler", [
    pytest.param(["HG" + str(i) + "A" for i in range(120)], id="LM: human-cased symbols"),
    pytest.param(["sym" + str(i) for i in range(120)], id="LD: symbols that read as neither species")])
def test_lm_and_ld_reproduction_of_b1_40_prefixed_40_ensmusg_120_symbols(filler):
    """The two independent reproductions of B1 on 4f33ea8 (LM's review of 2026-11-05, LD's check of 2026-11-06): 40
    ``GRCh38_`` names, 40 ``ENSMUSG`` ids and 120 symbols gave ``mixed_nomenclature_evidence() == []`` and
    ``refuse_mixed_nomenclature() is None``. The data are LM's script: a 2 x 200 matrix of ones."""
    genes = ["GRCh38_GENE" + str(i) for i in range(40)] + ["ENSMUSG" + str(i).zfill(11) for i in range(40)] + filler
    adata = ad.AnnData(np.ones((2, len(genes))), var=pd.DataFrame(index=genes))
    rows = context.mixed_nomenclature_evidence(adata)
    assert [(e["source"], e["human"], e["mouse"]) for e in rows] == [("gene ids", 0.2, 0.2)], rows
    with pytest.raises(MixedSpeciesError):
        context.refuse_mixed_nomenclature(adata)


def test_a_human_prefix_next_to_mouse_ensembl_ids_is_refused_by_diagnose_and_run_prep(tmp_path):
    from grnbench.pipeline import PrepError, run_prep
    path = _write(tmp_path, _counts(_ids("human", "prefix", 40) + _ids("mouse", "ensembl", 40) + _upper(120)))
    with pytest.raises(MixedSpeciesError, match="human and 20% mouse"):
        diagnose(path)
    with pytest.raises(PrepError, match="mixed-species"):
        run_prep(path, tmp_path / "out")


@pytest.mark.parametrize("mouse, refused", [(190, False), (200, True)])
def test_symbol_casing_boundary(mouse, refused):
    rows = _symbol_rows(_counts(_upper(1000 - mouse) + _capitalised(mouse)))
    assert len(rows) == int(refused)
    if refused:
        assert rows[0]["mouse"] == context.MIXED_SYMBOL_MIN_SHARE


@pytest.mark.parametrize("mouse, refused", [(4, False), (5, True)])
def test_organism_column_boundary(mouse, refused):
    obs = pd.DataFrame({"organism": ["Homo sapiens"] * (100 - mouse) + ["Mus musculus"] * mouse},
                       index=[f"c{i}" for i in range(100)])
    rows = context.mixed_nomenclature_evidence(_counts(_upper(200), n_cells=100, obs=obs))
    assert [r["source"] for r in rows] == (["obs['organism']"] if refused else [])
    if refused:
        assert rows[0]["mouse"] == context.MIXED_METADATA_MIN_SHARE


def test_the_fact_is_recorded_on_the_context():
    genes = _human_symbols(140) + _mouse_symbols(140)
    ctx = context.extract_from_adata(_counts(genes))
    facts = ctx.evidence(context.SEVERAL_ORGANISMS)
    assert [f.value for f in facts] == ["human|mouse"] and facts[0].source == "matrix"
    assert facts[0].weight == 0                                  # it never votes for an organism
