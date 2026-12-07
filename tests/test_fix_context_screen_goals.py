"""Regressions for five bugs of the public-release bug hunt: context.py, screen.py and goals.py."""
import numpy as np
import pandas as pd
import pytest

anndata = pytest.importorskip("anndata")

from grnbench import autoprep
from grnbench.context import (DatasetContext, MixedNomenclatureError, extract_from_adata, extract_from_text,
                              mixed_nomenclature_evidence, override_reason_problem, refuse_mixed_nomenclature)
from grnbench.goals import validate_truth_for_goal


def _adata(organism=None, tissue=None, n=100):
    rng = np.random.default_rng(0)
    obs = pd.DataFrame(index=[f"c{i}" for i in range(n)])
    if organism is not None:
        obs["organism"] = organism
    if tissue is not None:
        obs["tissue"] = tissue
    var = pd.DataFrame(index=[f"G{i}" for i in range(50)])
    return anndata.AnnData(X=rng.poisson(1.0, (n, 50)).astype("float32"), obs=obs, var=var)


# 1. organism column read with D-036's reader in D-038's refusal -------------------------------------------------
MIXED_PAIRS = [("Homo sapiens", "Mus musculus"), ("H. sapiens", "M. musculus"), ("humans", "mice"),
               ("NCBITaxon_9606", "NCBITaxon_10090"), ("Human", "Mouse (C57BL/6)"),
               ("Homo sapiens", "mus_musculus")]


@pytest.mark.parametrize("a,b", MIXED_PAIRS)
def test_mixed_organism_column_spellings_are_refused(a, b):
    ad = _adata(organism=[a] * 50 + [b] * 50)
    assert mixed_nomenclature_evidence(ad), (a, b)
    with pytest.raises(MixedNomenclatureError):
        refuse_mixed_nomenclature(ad)


@pytest.mark.parametrize("a", ["Homo sapiens", "H. sapiens", "humans", "NCBITaxon_9606", "Mouse (C57BL/6)"])
def test_single_species_organism_column_is_not_refused(a):
    ad = _adata(organism=[a] * 100)
    assert refuse_mixed_nomenclature(ad) is None


# 2. placeholders and NaN never vote for a text column ------------------------------------------------------------
@pytest.mark.parametrize("filler", [None, "unknown", "not available", "NA", "N/A"])
def test_placeholder_tissue_column_does_not_outvote_readme(filler):
    ctx = extract_from_text("tissue: heart", "readme")
    ad = _adata(tissue=[filler] * 100)
    ctx = extract_from_adata(ad, ctx)
    assert ctx.get("tissue") == "heart"
    assert autoprep.is_high_mito_tissue(ctx.get("tissue"))


def test_real_tissue_column_still_counts_and_placeholders_are_dropped_before_voting():
    ad = _adata(tissue=["liver"] * 20 + [None] * 40 + ["unknown"] * 40)
    ctx = extract_from_adata(ad, DatasetContext())
    assert ctx.get("tissue") == "liver"


# 3. an extra candidate cannot take an automatic candidate's name -------------------------------------------------
def test_screen_candidates_refuses_duplicate_candidate_names(tmp_path):
    with pytest.raises(ValueError, match="recommended"):
        _run_screen_with_extra(tmp_path, [{"name": "recommended", "choices": {}}])
    with pytest.raises(ValueError, match="mine"):
        _run_screen_with_extra(tmp_path, [{"name": "mine", "choices": {}}, {"name": "mine", "choices": {}}])


def _run_screen_with_extra(tmp_path, extra):
    from types import SimpleNamespace
    from grnbench.screen import screen_candidates

    class Sel:
        def chosen(self):
            return {"context_scope": "pooled"}

        def candidates(self, max_candidates=4, always=(), goal="pooled"):
            return [{"name": "recommended", "choices": {"context_scope": "pooled"}}]

    diag = SimpleNamespace(adata=None)
    return screen_candidates(diag, tmp_path / "x.h5ad", tmp_path / "out", selection=Sel(), extra=extra)


# 4. override reason in a non-Latin script is a sentence, not a placeholder -----------------------------------------
@pytest.mark.parametrize("reason", ["барнярд образец человек мышь", "混合 样本 人类 小鼠 实验 对照 数据"])
def test_non_latin_reason_is_not_called_a_placeholder(reason):
    assert override_reason_problem(reason) is None


def test_latin_placeholder_reasons_still_refused():
    assert override_reason_problem("okokokokokokokokokok") is not None
    assert override_reason_problem("test test test test test") is not None


# 5. an empty pooled reference is not a pooled truth -----------------------------------------------------------------
def test_empty_pooled_reference_does_not_clash_with_per_cell_type():
    assert validate_truth_for_goal("per_cell_type", reference_pairs=set(),
                                   reference_pairs_by_context={"a": {("A", "B")}}) == "per_cell_type"
    with pytest.raises(ValueError):
        validate_truth_for_goal("per_cell_type", reference_pairs={("A", "B")})
