"""Official gene nomenclature (D-030): HGNC for human, MGI for mouse.

The fixtures copy the real file layouts (header names, quoting, pipe-separated lists, MGI's
withdrawn rows, MRK_ENSEMBL without a header) with a handful of real and synthetic genes.
"""
import hashlib
import io
import json

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sparse

from conftest import requires_paths
from grnbench import kb
from grnbench import nomenclature as nm
from grnbench.profile import Profile
from grnbench.selector import select

HGNC = "\t".join(["hgnc_id", "symbol", "name", "locus_group", "status", "alias_symbol",
                  "prev_symbol", "ensembl_gene_id", "mgd_id"]) + "\n" + "\n".join([
    "HGNC:5\tA1BG\talpha-1-B glycoprotein\tprotein-coding gene\tApproved\t\t\tENSG00000121410\t",
    'HGNC:11998\tTP53\ttumor protein p53\tprotein-coding gene\tApproved\t"p53|LFS1"\t\tENSG00000141510\tMGI:98834',
    "HGNC:26077\tMARCHF1\tmembrane associated ring-CH-type finger 1\tprotein-coding gene\tApproved\tRNF171\tMARCH1\tENSG00000145416\t",
    'HGNC:1717\tSEPTIN7\tseptin 7\tprotein-coding gene\tApproved\t"CDC10|NBLA02942"\tSEPT7\tENSG00000122545\t',
    "HGNC:25565\tFIRRM\tFIGNL1 interacting regulator of recombination and mitosis\tprotein-coding gene\tApproved\t\tC1orf112\tENSG00000000460\t",
    # synthetic: GENEB is an approved symbol and also a previous symbol of GENEA; AMB1 is an alias of both
    "HGNC:90001\tGENEA\tsynthetic a\tprotein-coding gene\tApproved\tAMB1\tGENEB\tENSG00000900001\t",
    "HGNC:90002\tGENEB\tsynthetic b\tprotein-coding gene\tApproved\tAMB1\t\tENSG00000900002\t",
    # synthetic: one Ensembl gene listed on two approved genes
    "HGNC:90004\tSHARED1\tsynthetic shared 1\tnon-coding RNA\tApproved\t\t\tENSG00000900009\t",
    "HGNC:90005\tSHARED2\tsynthetic shared 2\tnon-coding RNA\tApproved\t\t\tENSG00000900009\t",
    # a withdrawn entry must never be a target
    "HGNC:90003\tOLDX\twithdrawn entry\tother\tEntry Withdrawn\tOLDALIAS\t\t\t",
]) + "\n"

MGI_HEADER = ["MGI Accession ID", "Chr", "cM Position", "genome coordinate start",
              "genome coordinate end", "strand", "Marker Symbol", "Status", "Marker Name",
              "Marker Type", "Feature Type", "Marker Synonyms (pipe-separated)",
              "Current MGI Accession ID (if withdrawn)", "Current Marker Symbol (if withdrawn)"]


def _mgi_row(acc, symbol, status, name, mtype, ftype, synonyms="", cur_acc="", cur_symbol=""):
    return "\t".join([acc, "11", "  42.21", "1", "2", "+", symbol, status, name, mtype, ftype,
                      synonyms, cur_acc, cur_symbol])


MRK_LIST1 = "\t".join(MGI_HEADER) + "\n" + "\n".join([
    _mgi_row("MGI:98834", "Trp53", "O", "transformation related protein 53", "Gene",
             "protein coding gene", "p53|bbl"),
    _mgi_row("MGI:1335094", "Septin7", "O", "septin 7", "Gene", "protein coding gene", "Cdc10"),
    _mgi_row("MGI:9000001", "Sept7", "W", "withdrawn, = Septin7", "Gene", "protein coding gene",
             "", "MGI:1335094", "Septin7"),
    _mgi_row("MGI:1913300", "0610005C13Rik", "O", "RIKEN cDNA 0610005C13 gene", "Gene", "lncRNA gene"),
    _mgi_row("MGI:102504", "mt-Co1", "O", "mitochondrially encoded cytochrome c oxidase I", "Gene",
             "protein coding gene", "COI|Cox1"),
    _mgi_row("MGI:5000002", "Gm12345", "O", "predicted gene 12345", "Pseudogene", "pseudogene"),
    _mgi_row("MGI:5000001", "Abc1q", "O", "a quantitative trait locus", "QTL", "QTL", "Trp53q"),
    _mgi_row("MGI:5000010", "Geneu", "O", "synthetic u", "Gene", "protein coding gene", "Amb1"),
    _mgi_row("MGI:5000011", "Genev", "O", "synthetic v", "Gene", "protein coding gene", "Amb1"),
]) + "\n"

MRK_ENSEMBL = "\n".join([
    "MGI:98834\tTrp53\ttransformation related protein 53\t42.21\t11\tENSMUSG00000059552\tENSMUST1\tENSMUSP1\tprotein coding gene\t1\t2\t+\tprotein_coding",
    "MGI:1335094\tSeptin7\tseptin 7\t3.0\t9\tENSMUSG00000001833\t\t\tprotein coding gene\t1\t2\t+\tprotein_coding",
]) + "\n"

FILES = {"hgnc_complete_set.txt": HGNC, "MRK_List1.rpt": MRK_LIST1, "MRK_ENSEMBL.rpt": MRK_ENSEMBL}


def _fake_opener(files):
    """A urlopen stand-in that serves the fixture text by file name."""
    class Resp(io.BytesIO):
        headers = {"Last-Modified": "Fri, 16 Oct 2026 13:36:15 GMT"}

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            self.close()

    def opener(url, timeout=None):
        return Resp(files[url.rsplit("/", 1)[-1]].encode("utf-8"))
    return opener


@pytest.fixture
def snapshot(tmp_path):
    out = nm.fetch(tmp_path / "nomenclature", opener=_fake_opener(FILES))
    return out


@pytest.fixture
def human(snapshot):
    return nm.load(snapshot, "human")


@pytest.fixture
def mouse(snapshot):
    return nm.load(snapshot, "mouse")


# ---------------------------------------------------------------- snapshot

def test_fetch_writes_every_file_and_a_fingerprinted_manifest(snapshot):
    meta = json.loads((snapshot / nm.SNAPSHOT_FILE).read_text(encoding="utf-8"))
    assert set(meta["files"]) == set(FILES)
    for name, text in FILES.items():
        rec = meta["files"][name]
        assert rec["sha256"] == hashlib.sha256(text.encode("utf-8")).hexdigest()
        assert rec["bytes"] == len(text.encode("utf-8"))
        assert rec["url"].endswith(name) and rec["species"] in ("human", "mouse")
        assert rec["last_modified"] == "Fri, 16 Oct 2026 13:36:15 GMT"
    assert meta["licences"]["human"].startswith("CC0") and meta["licences"]["mouse"].startswith("CC BY 4.0")


def test_register_fingerprints_files_copied_without_network(tmp_path):
    for name, text in FILES.items():
        (tmp_path / name).write_text(text, encoding="utf-8")
    nm.register(tmp_path)
    # genes and pseudogenes with status O; the withdrawn row and the QTL are not approved symbols
    assert nm.load(tmp_path, "mouse").approved_count == 7


def test_a_changed_file_is_refused(snapshot):
    (snapshot / "hgnc_complete_set.txt").write_text(HGNC.replace("A1BG", "A1BX"), encoding="utf-8")
    nm.load.cache_clear()
    with pytest.raises(nm.NomenclatureError, match="changed since it was registered"):
        nm.load(snapshot, "human")


def test_unknown_species_and_missing_snapshot_are_refused(tmp_path, snapshot):
    with pytest.raises(nm.NomenclatureError, match="human or mouse"):
        nm.load(snapshot, "zebrafish")
    with pytest.raises(nm.NomenclatureError, match="grnbench nomenclature fetch"):
        nm.load(tmp_path / "empty", "human")


def test_snapshot_directory_comes_from_the_flag_then_the_environment(tmp_path, monkeypatch):
    monkeypatch.delenv(nm.ENV_DIR, raising=False)
    assert nm.resolve_dir(None) is None
    monkeypatch.setenv(nm.ENV_DIR, str(tmp_path / "env"))
    assert nm.resolve_dir(None) == tmp_path / "env"
    assert nm.resolve_dir(tmp_path / "flag") == tmp_path / "flag"


def test_provenance_names_the_authority_and_hashes_without_paths(human, snapshot):
    prov = human.provenance
    assert prov["authority"] == "HGNC" and prov["species"] == "human"
    assert set(prov["files"]) == {"hgnc_complete_set.txt"}
    assert str(snapshot) not in json.dumps(prov)


# ---------------------------------------------------------------- one name, human

@pytest.mark.parametrize("name,target,rule", [
    ("TP53", "TP53", "approved"),
    ("tp53", "TP53", "case"),
    ("c1orf112", "FIRRM", "previous"),
    ("C1orf112", "FIRRM", "previous"),
    ("MARCH1", "MARCHF1", "previous"),
    ("SEPT7", "SEPTIN7", "previous"),
    ("RNF171", "MARCHF1", "alias"),
    ("p53", "TP53", "alias"),
    ("ENSG00000141510", "TP53", "ensembl"),
    ("ENSG00000141510.17", "TP53", "ensembl"),
    ("ENSG00000141510.17_PAR_Y", "TP53", "ensembl"),
])
def test_human_names_resolve_to_the_approved_symbol(human, name, target, rule):
    r = human.resolve(name)
    assert (r.target, r.rule) == (target, rule)


def test_an_approved_symbol_wins_over_another_genes_previous_symbol(human):
    r = human.resolve("GENEB")
    assert (r.target, r.rule) == ("GENEB", "approved")


@pytest.mark.parametrize("name,candidates", [
    ("AMB1", ("GENEA", "GENEB")),
    ("ENSG00000900009", ("SHARED1", "SHARED2")),
])
def test_names_with_more_than_one_candidate_stay_ambiguous(human, name, candidates):
    r = human.resolve(name)
    assert r.target is None and r.rule == "ambiguous" and r.candidates == candidates


@pytest.mark.parametrize("name", ["LOC105377145", "OLDX", "OLDALIAS", "ENSG00000999999", "Trp53", ""])
def test_unknown_withdrawn_and_other_species_names_are_unmapped(human, name):
    r = human.resolve(name)
    assert r.target is None and r.rule == "unmapped"


# ---------------------------------------------------------------- one name, mouse

@pytest.mark.parametrize("name,target,rule", [
    ("Trp53", "Trp53", "approved"),
    ("TRP53", "Trp53", "case"),
    ("Sept7", "Septin7", "previous"),
    ("Cdc10", "Septin7", "alias"),
    ("cox1", "mt-Co1", "alias"),
    ("MT-CO1", "mt-Co1", "case"),
    ("0610005c13rik", "0610005C13Rik", "case"),
    ("Gm12345", "Gm12345", "approved"),
    ("ENSMUSG00000059552.9", "Trp53", "ensembl"),
])
def test_mouse_names_resolve_to_the_mgi_symbol(mouse, name, target, rule):
    r = mouse.resolve(name)
    assert (r.target, r.rule) == (target, rule)


def test_mouse_ignores_non_gene_markers_and_keeps_ambiguous_synonyms(mouse):
    assert mouse.resolve("Abc1q").rule == "unmapped"
    assert mouse.resolve("Trp53q").rule == "unmapped"
    r = mouse.resolve("Amb1")
    assert r.rule == "ambiguous" and r.candidates == ("Geneu", "Genev")
    assert mouse.provenance["authority"] == "MGI"


# ---------------------------------------------------------------- many names

def test_harmonize_renames_counts_and_never_lands_on_a_name_already_present(human):
    names = ["TP53", "MARCH1", "MARCHF1", "SEPT7", "RNF171", "AMB1", "LOC1", "tp53x", "CDC10"]
    out = human.harmonize(names)
    # MARCH1 would become MARCHF1, which is already present: not applied
    # SEPT7 and CDC10 both point at SEPTIN7: neither is applied
    assert out.names == ["TP53", "MARCH1", "MARCHF1", "SEPT7", "RNF171", "AMB1", "LOC1", "tp53x", "CDC10"]
    a = out.audit
    assert a["counts"] == {"approved": 2, "case": 0, "ensembl": 0, "previous": 2, "alias": 2,
                           "ambiguous": 1, "unmapped": 2}
    assert a["n_renamed"] == 0 and a["n_blocked"] == 4
    reasons = {b["from"]: b["reason"] for b in a["blocked"]}
    assert reasons == {"MARCH1": "target already present", "RNF171": "target already present",
                       "SEPT7": "several names share this target", "CDC10": "several names share this target"}
    assert a["ambiguous"] == [{"name": "AMB1", "candidates": ["GENEA", "GENEB"]}]


def test_harmonize_applies_unique_renames(human):
    out = human.harmonize(["MARCH1", "SEPT7", "c1orf112", "A1BG"])
    assert out.names == ["MARCHF1", "SEPTIN7", "FIRRM", "A1BG"]
    assert out.audit["n_renamed"] == 3
    assert {(r["from"], r["to"], r["rule"]) for r in out.audit["renamed"]} == {
        ("MARCH1", "MARCHF1", "previous"), ("SEPT7", "SEPTIN7", "previous"), ("c1orf112", "FIRRM", "previous")}


def test_ensembl_ids_of_one_gene_are_grouped_for_summing(human):
    out = human.harmonize(["ENSG00000141510.17", "ENSG00000141510.17_PAR_Y", "ENSG00000121410", "ENSG00000999999"])
    assert out.names == ["TP53", "TP53", "A1BG", "ENSG00000999999"]
    assert out.groups == {"TP53": [0, 1]}
    assert out.audit["merged"] == [{"to": "TP53", "from": ["ENSG00000141510.17", "ENSG00000141510.17_PAR_Y"]}]


def test_an_ensembl_id_is_not_merged_into_a_symbol_already_present(human):
    out = human.harmonize(["TP53", "ENSG00000141510"])
    assert out.names == ["TP53", "ENSG00000141510"] and out.groups == {}
    assert out.audit["blocked"][0]["reason"] == "target already present"


def test_apply_to_adata_renames_and_sums_ensembl_duplicates_as_integers(human):
    X = np.array([[1, 2, 3, 4], [5, 6, 7, 8]], dtype=np.int64)
    adata = ad.AnnData(X=X, var=pd.DataFrame(index=["ENSG00000141510.1", "ENSG00000141510.2", "MARCH1", "LOC1"]))
    out, audit = human.apply_to_adata(adata)
    assert list(out.var_names) == ["TP53", "MARCHF1", "LOC1"]
    assert out.X.tolist() == [[3, 3, 4], [11, 7, 8]] and out.X.dtype.kind == "i"
    assert list(adata.var_names)[0] == "ENSG00000141510.1"        # the input is not modified
    assert out.var["nomenclature_source"].tolist() == ["ENSG00000141510.1|ENSG00000141510.2", "MARCH1", "LOC1"]
    assert audit["n_names"] == 4 and audit["n_renamed"] == 3


def test_apply_to_adata_keeps_sparse_matrices_sparse(human):
    import scipy.sparse as sp
    adata = ad.AnnData(X=sp.csr_matrix(np.array([[1, 0, 2], [0, 3, 0]])),
                       var=pd.DataFrame(index=["ENSG00000141510", "ENSG00000141510.5", "A1BG"]))
    out, _ = human.apply_to_adata(adata)
    assert sp.issparse(out.X) and out.X.toarray().tolist() == [[1, 2], [3, 0]]


def test_lists_are_renamed_and_deduplicated_in_order(human):
    names, audit = human.harmonize_list(["MARCH1", "TP53", "tp53", "AMB1", "SEPT7"])
    assert names == ["MARCHF1", "TP53", "AMB1", "SEPTIN7"]
    assert audit["n_duplicates_dropped"] == 1


def test_edges_are_renamed_on_both_sides_and_duplicates_dropped(human):
    edges = pd.DataFrame({"source": ["TP53", "tp53", "SEPT7", "AMB1"],
                          "target": ["MARCH1", "MARCHF1", "C1orf112", "TP53"],
                          "weight": [1, 1, -1, 1]})
    out, audit = human.harmonize_edges(edges)
    assert out[["source", "target"]].values.tolist() == [
        ["TP53", "MARCHF1"], ["SEPTIN7", "FIRRM"], ["AMB1", "TP53"]]
    assert audit["n_edges_in"] == 4 and audit["n_edges_out"] == 3 and audit["n_duplicate_edges_dropped"] == 1


def test_the_official_id_table_lists_only_unique_mappings(human, mouse):
    table = human.id_symbol_table()
    assert list(table.columns) == ["id", "symbol"]
    assert ("ENSG00000141510", "TP53") in set(map(tuple, table.values.tolist()))
    assert "ENSG00000900009" not in set(table["id"])
    assert set(mouse.id_symbol_table()["symbol"]) == {"Trp53", "Septin7"}


# ---------------------------------------------------------------- knowledge base and selector

def _profile(**kw) -> Profile:
    base = dict(n_cells=3000, n_genes=15000, sparsity=0.9, median_genes_per_cell=1500,
                median_counts_per_cell=4000, library_cv=0.5, median_pct_mito=3.0, n_mito_genes=13,
                frac_ones_among_nonzero=0.5, max_count=500, data_technology_hint="umi",
                raw_droplets_suspected=False, organism="human", technology="umi",
                platform="10x Chromium", time_course=False, id_verdict="symbols")
    base.update(kw)
    return Profile(**base)


def test_official_options_need_a_registered_snapshot(snapshot, monkeypatch):
    decision = kb.DECISION_INDEX["identifier_mapping"]
    assert decision.option("official_symbols").availability() == (False, "missing: data:nomenclature")
    monkeypatch.setenv(nm.ENV_DIR, str(snapshot))
    assert decision.option("official_symbols").availability() == (True, "")
    assert decision.option("ensembl_to_symbol").availability() == (True, "")
    assert decision.default == "keep"


@pytest.mark.parametrize("verdict", ["symbols", "ensembl_only", "mixed"])
@pytest.mark.parametrize("organism", ["human", "mouse"])
def test_with_a_snapshot_human_and_mouse_names_converge(snapshot, monkeypatch, verdict, organism):
    monkeypatch.setenv(nm.ENV_DIR, str(snapshot))
    r = select(_profile(id_verdict=verdict, organism=organism)).results["identifier_mapping"]
    assert r.chosen == "official_symbols" and r.best_overall == "official_symbols" and not r.uncertain


@pytest.mark.parametrize("verdict", ["symbols", "ensembl_only"])
@pytest.mark.parametrize("organism", [None, "zebrafish"])
def test_without_an_official_list_for_the_organism_names_are_kept(snapshot, monkeypatch, verdict, organism):
    monkeypatch.setenv(nm.ENV_DIR, str(snapshot))
    r = select(_profile(id_verdict=verdict, organism=organism)).results["identifier_mapping"]
    assert r.chosen == "keep" and r.best_overall == "keep" and not r.uncertain


def test_rules_can_limit_renaming_to_ensembl_ids(human):
    out = human.harmonize(["ENSG00000141510", "MARCH1"], rules={"ensembl"})
    assert out.names == ["TP53", "MARCH1"]
    assert out.audit["counts"]["previous"] == 1 and out.audit["rules_applied"] == ["ensembl"]


def test_the_manifest_audit_keeps_counts_and_meaningful_renames_only(human):
    names = [f"ENSG00000{i:06d}" for i in range(30)] + ["ENSG00000141510", "MARCH1"]
    audit = human.harmonize(names).audit
    small = nm.compact(audit, examples=5)
    assert small["counts"] == audit["counts"]
    assert small["renamed"] == [{"from": "MARCH1", "to": "MARCHF1", "rule": "previous"}]
    assert small["n_renamed_from_ensembl"] == 1 and len(small["unmapped_examples"]) == 5
    assert nm.summary(audit) == "HGNC: 2 renamed (ensembl 1, previous 1); 30 not in the official list, kept"


# ---------------------------------------------------------------- preprocessing

GENES = [f"G{i}" for i in range(396)] + ["MARCH1", "SEPT7", "ENSG00000141510.17", "A1BG"]


def _write_counts(path, names=GENES, organism=None):
    rng = np.random.default_rng(0)
    X = rng.poisson(3.0, size=(100, len(names))).astype(np.float32)
    obs = pd.DataFrame({"organism": [organism] * 100}) if organism else None
    ad.AnnData(X=sparse.csr_matrix(X), obs=obs, var=pd.DataFrame(index=names)).write_h5ad(path)
    return path


def test_prep_brings_names_and_tf_list_to_the_official_symbols(tmp_path, snapshot):
    from grnbench.pipeline import run_prep
    src = _write_counts(tmp_path / "in.h5ad")
    res = run_prep(src, tmp_path / "run", identifier_mapping="official_symbols", species="human",
                   nomenclature_dir=snapshot, tf_list=["MARCH1", "TP53", "SEPT7"])
    out = ad.read_h5ad(res.processed_path)
    assert {"MARCHF1", "SEPTIN7", "TP53", "A1BG"} <= set(out.var_names)
    assert not {"MARCH1", "SEPT7", "ENSG00000141510.17"} & set(out.var_names)
    rec = res.manifest["nomenclature"]
    assert rec["choice"] == "official_symbols" and rec["snapshot"]["authority"] == "HGNC"
    assert rec["matrix"]["counts"]["previous"] == 2 and rec["matrix"]["n_renamed_from_ensembl"] == 1
    assert rec["input_gene_id_type"]["verdict"] == "symbols"
    assert rec["tf_list"]["n_renamed"] == 2
    assert res.manifest["tf_coverage"] == {"requested": 3, "matched_in_final_matrix": 3}
    assert res.manifest["args"]["identifier_mapping"] == "official_symbols"
    assert any(s["step"] == "identifier_mapping" for s in res.manifest["steps"])
    full = json.loads((tmp_path / "run" / "nomenclature.json").read_text(encoding="utf-8"))
    # ingest has already stripped the human version suffix (ingest._clean_gene_names)
    assert {"from": "ENSG00000141510", "to": "TP53", "rule": "ensembl"} in full["matrix"]["renamed"]
    assert str(snapshot) not in json.dumps(rec)
    assert (tmp_path / "run" / "diagnostics.json").is_file()      # the portable schema accepts the run


def test_ensembl_to_symbol_maps_ids_and_leaves_other_names(tmp_path, snapshot):
    from grnbench.pipeline import run_prep
    src = _write_counts(tmp_path / "in.h5ad")
    res = run_prep(src, tmp_path / "run", identifier_mapping="ensembl_to_symbol", species="human",
                   nomenclature_dir=snapshot, tf_list=["MARCH1", "TP53"])
    names = set(ad.read_h5ad(res.processed_path).var_names)
    assert "TP53" in names and "MARCH1" in names and "MARCHF1" not in names
    assert "tf_list" not in res.manifest["nomenclature"]


def test_prep_without_the_option_is_unchanged_even_with_a_snapshot(tmp_path, snapshot, monkeypatch):
    from grnbench.pipeline import run_prep
    monkeypatch.setenv(nm.ENV_DIR, str(snapshot))
    src = _write_counts(tmp_path / "in.h5ad")
    res = run_prep(src, tmp_path / "run")
    assert "MARCH1" in set(ad.read_h5ad(res.processed_path).var_names)
    assert "nomenclature" not in res.manifest and "identifier_mapping" not in res.manifest["args"]
    assert not (tmp_path / "run" / "nomenclature.json").exists()


def test_prep_refuses_rather_than_silently_keeping_names(tmp_path, snapshot):
    from grnbench.pipeline import PrepError, run_prep
    src = _write_counts(tmp_path / "in.h5ad")
    with pytest.raises(PrepError, match="needs the organism"):
        run_prep(src, tmp_path / "a", identifier_mapping="official_symbols", nomenclature_dir=snapshot)
    with pytest.raises(PrepError, match="registered nomenclature snapshot"):
        run_prep(src, tmp_path / "b", identifier_mapping="official_symbols", species="human")


def test_the_plan_carries_the_choice_to_prep_and_to_the_command_line(tmp_path, snapshot, monkeypatch):
    from grnbench.autoprep import diagnose, execute_plan, plan_preprocessing
    monkeypatch.setenv(nm.ENV_DIR, str(snapshot))
    src = _write_counts(tmp_path / "in.h5ad", organism="Homo sapiens")
    plan = plan_preprocessing(diagnose(src))
    assert plan.value("identifier_mapping") == "official_symbols" and plan.value("species") == "human"
    argv = plan.cli_args(src, tmp_path / "x", seed=0)
    assert argv[argv.index("--identifier-mapping") + 1] == "official_symbols"
    assert argv[argv.index("--species") + 1] == "human"
    rec = execute_plan(plan, src, tmp_path / "exec")[0]
    assert rec["error"] is None
    assert "MARCHF1" in set(ad.read_h5ad(rec["processed"]).var_names)


def test_without_a_snapshot_plans_carry_no_gene_name_step(tmp_path):
    from grnbench.autoprep import diagnose, plan_preprocessing
    src = _write_counts(tmp_path / "in.h5ad", organism="Homo sapiens")
    plan = plan_preprocessing(diagnose(src))
    assert "identifier_mapping" not in plan.decisions and "species" not in plan.decisions
    assert "--identifier-mapping" not in plan.cli_args(src, tmp_path / "x", seed=0)


def test_prep_command_line_flags(tmp_path, snapshot, capsys):
    from grnbench.cli import main
    src = _write_counts(tmp_path / "in.h5ad")
    assert main([str(src), "--out", str(tmp_path / "ok"), "--identifier-mapping", "official_symbols",
                 "--species", "human", "--nomenclature", str(snapshot)]) == 0
    manifest = json.loads((tmp_path / "ok" / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["nomenclature"]["matrix"]["n_renamed"] == 3
    assert main([str(src), "--out", str(tmp_path / "no"), "--identifier-mapping", "official_symbols"]) == 1
    assert "needs --species" in capsys.readouterr().err


def test_nomenclature_command_fetch_register_check_and_table(tmp_path, monkeypatch, capsys):
    from grnbench.cli_main import main
    monkeypatch.setattr(nm.urllib.request, "urlopen", _fake_opener(FILES))
    snap = tmp_path / "snap"
    assert main(["nomenclature", "fetch", "--out", str(snap)]) == 0
    assert f"{nm.ENV_DIR}={snap}" in capsys.readouterr().out
    assert main(["nomenclature", "fetch", "--out", str(snap)]) == 1          # never over a registered one
    assert "already holds a registered snapshot" in capsys.readouterr().err
    assert main(["nomenclature", "check", "--nomenclature", str(snap)]) == 0
    out = capsys.readouterr().out
    assert "human  HGNC: 9 approved symbols" in out and "mouse  MGI: 7 approved symbols" in out
    data = _write_counts(tmp_path / "in.h5ad")
    assert main(["nomenclature", "check", str(data), "--species", "human", "--nomenclature", str(snap)]) == 0
    out = capsys.readouterr().out
    assert "400 gene names: HGNC: 3 renamed" in out and "MARCH1 -> MARCHF1" in out
    table = tmp_path / "id2symbol.tsv"
    assert main(["nomenclature", "table", "--species", "human", "--out", str(table),
                 "--nomenclature", str(snap)]) == 0
    assert table.read_text(encoding="utf-8").splitlines()[:2] == ["id\tsymbol", "ENSG00000000460\tFIRRM"]
    assert main(["nomenclature", "table", "--species", "human", "--out", str(table),
                 "--nomenclature", str(snap)]) == 1
    copied = tmp_path / "copied"
    copied.mkdir()
    (copied / "hgnc_complete_set.txt").write_text(HGNC, encoding="utf-8")
    assert main(["nomenclature", "register", str(copied)]) == 0
    assert main(["nomenclature", "register", str(copied)]) == 1
    assert main(["nomenclature", "check"]) == 1                               # nothing configured
    assert nm.ENV_DIR in capsys.readouterr().err


# ---------------------------------------------------------------- motif databases and references

def test_motif_databases_are_matched_through_official_symbols(tmp_path, snapshot, monkeypatch):
    pytest.importorskip("pyarrow")
    import pyarrow.feather as pf
    from grnbench.infer import cistarget as ct
    root = tmp_path / "cistarget"
    root.mkdir()
    db_genes = ["SEPT7", "MARCH1", "A1BG"] + [f"BG{i}" for i in range(10)]   # a build with old symbols
    table = pd.DataFrame(np.tile(np.arange(len(db_genes), dtype=np.int16), (2, 1)), columns=db_genes)
    table["motifs"] = ["mX", "mY"]
    pf.write_feather(table, str(root / "hg38_test.genes_vs_motifs.rankings.feather"))
    pd.DataFrame({"#motif_id": ["mX"], "gene_name": ["SEPT7"]}).to_csv(
        root / "motifs-test.hgnc-m0.001-o0.0.tbl", sep="\t", index=False)
    monkeypatch.setenv(ct.ENV_DIR, str(root))
    ct.load_annotation.cache_clear()
    # data with today's symbols: without a snapshot the renamed TF has no motif and MARCHF1 is unknown
    worst = len(db_genes)
    assert ct.motif_ranks(["SEPTIN7"], ["MARCHF1", "A1BG"], species="human").loc["SEPTIN7"].tolist() == [worst, worst]
    monkeypatch.setenv(nm.ENV_DIR, str(snapshot))
    assert ct.motif_ranks(["SEPTIN7"], ["MARCHF1", "A1BG"], species="human").loc["SEPTIN7"].tolist() == [1, 2]


def test_the_benchmark_reference_converges_with_the_data(tmp_path, human):
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
    from real_bench import _reference
    refs = tmp_path / "refs"
    refs.mkdir()
    pd.DataFrame({"source": ["SEPT7", "TP53", "TP53"], "target": ["MARCH1", "A1BG", "MARCHF1"]}).to_csv(
        refs / "collectri_human.tsv", sep="\t", index=False)
    genes = ["SEPTIN7", "MARCHF1", "TP53", "A1BG"]           # data already given official names
    assert _reference(refs, "human", genes) == {("TP53", "A1BG"), ("TP53", "MARCHF1")}
    assert _reference(refs, "human", genes, nom=human) == {("SEPTIN7", "MARCHF1"), ("TP53", "A1BG"),
                                                            ("TP53", "MARCHF1")}


def test_tf_names_unmatched_by_case_are_matched_through_official_symbols(snapshot, monkeypatch):
    from grnbench.tfs import match_tfs_in_data, resolve_tf_names
    genes = ["A1BG", "SEPTIN7", "TP53", "MARCH1"]
    assert resolve_tf_names(genes, ["SEPT7", "TP53", "MARCHF1"]) == ["TP53"]
    monkeypatch.setenv(nm.ENV_DIR, str(snapshot))
    # old TF symbol vs today's data, and today's TF symbol vs old data: both found, data spelling kept
    assert resolve_tf_names(genes, ["SEPT7", "TP53", "MARCHF1"]) == ["SEPTIN7", "TP53", "MARCH1"]
    assert match_tfs_in_data(["SEPT7", "TP53", "NOTATF"], genes) == (["SEPT7", "TP53"], 3)


def _gold_and_manifest(tmp_path, nom_record):
    from grnbench.eval.gold import load_gold
    gold = tmp_path / "gold.tsv"
    pd.DataFrame({"source": ["SEPT7", "TP53"], "target": ["MARCH1", "A1BG"]}).to_csv(gold, sep="\t", index=False)
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps({"nomenclature": nom_record} if nom_record else {}), encoding="utf-8")
    return load_gold(str(gold)), str(manifest)


def test_the_gold_converges_only_when_prep_converged_the_data(tmp_path, human, snapshot):
    from grnbench.cli_eval import _converge_gold
    gold, manifest = _gold_and_manifest(tmp_path, None)
    assert _converge_gold(gold, manifest, str(snapshot)) == (gold, None)
    rec = {"choice": "official_symbols", "species": "human", "snapshot": human.provenance}
    gold, manifest = _gold_and_manifest(tmp_path, rec)
    converged, record = _converge_gold(gold, manifest, str(snapshot))
    assert converged.pairs == frozenset({("SEPTIN7", "MARCHF1"), ("TP53", "A1BG")})
    assert record["authority"] == "HGNC" and record["gold"]["n_renamed"] == 2
    with pytest.raises(ValueError, match="same snapshot"):
        _converge_gold(gold, manifest, None)
    other = {**rec, "snapshot": {**human.provenance, "files": {"hgnc_complete_set.txt": {"sha256": "0" * 64}}}}
    gold, manifest = _gold_and_manifest(tmp_path, other)
    with pytest.raises(ValueError, match="not the one prep used"):
        _converge_gold(gold, manifest, str(snapshot))


def test_screening_splits_a_reference_converged_like_its_candidates(tmp_path, snapshot, monkeypatch):
    from grnbench.autoprep import diagnose
    from grnbench.screen import screen_candidates
    monkeypatch.setenv(nm.ENV_DIR, str(snapshot))
    src = _write_counts(tmp_path / "in.h5ad", organism="Homo sapiens")
    reference = {("SEPT7", "MARCH1"), ("TP53", "A1BG"), ("TP53", "G1"), ("TP53", "G2")}
    screen_candidates(diagnose(src), src, tmp_path / "screen", tf_list=["TP53", "SEPT7"],
                      reference_pairs=reference, max_candidates=1, extra=[])
    split = json.loads((tmp_path / "screen" / "reference_split.json").read_text(encoding="utf-8"))
    halves = {tuple(p) for p in split["selection_half"] + split["evaluation_half"]}
    assert ("SEPTIN7", "MARCHF1") in halves and ("SEPT7", "MARCH1") not in halves
    assert split["nomenclature"]["authority"] == "HGNC"


def test_the_interface_scores_against_the_reference_converged_like_each_prep(tmp_path, human, snapshot, monkeypatch):
    from grnbench.ui.logic import reference_like_prep
    monkeypatch.setenv(nm.ENV_DIR, str(snapshot))
    processed = tmp_path / "ctx" / "processed.h5ad"
    processed.parent.mkdir()
    reference = {("SEPT7", "MARCH1"), ("TP53", "A1BG")}
    assert reference_like_prep(reference, processed) == reference            # no manifest: as given
    (processed.parent / "manifest.json").write_text(json.dumps({"nomenclature": {
        "choice": "official_symbols", "species": "human", "snapshot": human.provenance}}), encoding="utf-8")
    assert reference_like_prep(reference, processed) == {("SEPTIN7", "MARCHF1"), ("TP53", "A1BG")}
    assert reference_like_prep(None, processed) is None


def test_without_a_snapshot_the_selection_is_the_one_earlier_runs_got():
    r = select(_profile(id_verdict="symbols")).results["identifier_mapping"]
    assert (r.chosen, r.best_overall, r.uncertain) == ("keep", "keep", False)
    r = select(_profile(id_verdict="ensembl_only")).results["identifier_mapping"]
    assert (r.chosen, r.best_overall) == ("ensembl_to_symbol", "ensembl_to_symbol")   # main's choice (D-028)
    official = next(o for o in r.options if o.option == "official_symbols")
    assert (official.available, official.unavailable_reason, official.score) == \
        (False, "missing: data:nomenclature", 0.0)


# ---------------------------------------------------------------- where the matrix rule and convergence meet
# (independent review of PR #108: B1 TF union, B2 cisTarget collisions, B3 blocked renames)

def test_a_tf_matched_through_the_snapshot_survives_hvg_selection(snapshot, monkeypatch):
    from grnbench.features import select_features
    monkeypatch.setenv(nm.ENV_DIR, str(snapshot))
    rng = np.random.default_rng(0)
    names = [f"G{i}" for i in range(59)] + ["SEPTIN7"]
    X = rng.negative_binomial(2, 0.3, size=(300, len(names))).astype(np.float32)
    X[:, -1] = 5.0                                   # constant: never an HVG, kept only by the TF union
    adata = ad.AnnData(X=sparse.csr_matrix(X), var=pd.DataFrame(index=names))
    sub, rep = select_features(adata, n_hvg=10, tf_list=["SEPT7"])     # the list has the old symbol
    assert "SEPTIN7" in set(sub.var_names)
    assert (rep["tfs_matched"], rep["tfs_added_by_union"], rep["n_features_kept"]) == (1, 1, 11)


def test_prep_keeps_and_counts_a_tf_matched_through_the_snapshot(tmp_path, snapshot, monkeypatch):
    from grnbench.pipeline import run_prep
    monkeypatch.setenv(nm.ENV_DIR, str(snapshot))
    names = [f"G{i}" for i in range(399)] + ["SEPTIN7"]
    X = np.random.default_rng(0).poisson(3.0, size=(200, len(names))).astype(np.float32)
    X[:, -1] = 3.0                                   # constant: never an HVG
    src = tmp_path / "in.h5ad"
    ad.AnnData(X=sparse.csr_matrix(X), var=pd.DataFrame(index=names)).write_h5ad(src)
    for i, tf_list in enumerate((["SEPT7"], ["SEPT7", "G1"])):
        res = run_prep(src, tmp_path / f"run{i}", tf_list=tf_list, n_hvg=50)    # names kept (the default)
        assert "SEPTIN7" in set(ad.read_h5ad(res.processed_path).var_names)
        n = len(tf_list)
        assert res.manifest["tf_coverage"] == {"requested": n, "matched_in_final_matrix": n}
        assert res.manifest["feature_selection"]["tfs_matched"] == n
        # LM's review of #108 (2026-10-27): the manifest says the snapshot matched the TF list
        assert res.manifest["tf_nomenclature"]["n_matched_through_snapshot"] == 1
        assert res.manifest["tf_nomenclature"]["examples"] == [["SEPT7", "SEPTIN7"]]


# ---------------------------------------------------------------- LM's review of #108 (2026-10-27)
# With the snapshot configured, a TF name still unmatched after case is matched through it, at inference
# too and when prep kept the names. Every manifest that records the TF list says so (`tf_nomenclature`),
# or a different regulator set has no cause on record. Nothing is added when the snapshot was not consulted.

TF_NAMES = [f"G{i}" for i in range(58)] + ["SEPTIN7", "TP53"]


def _snapshot_files(snapshot_dir, species="human"):
    return {k: v["sha256"] for k, v in nm.load(snapshot_dir, species).provenance["files"].items()}


def test_snapshot_tf_matching_says_what_the_snapshot_decided(snapshot, monkeypatch):
    from grnbench.tfs import snapshot_tf_matching
    genes = ["G1", "SEPTIN7", "TP53"]
    assert snapshot_tf_matching(genes, ["SEPT7", "TP53"]) is None              # no snapshot configured
    monkeypatch.setenv(nm.ENV_DIR, str(snapshot))
    assert snapshot_tf_matching(genes, ["tp53", "G1"]) is None                 # matched by case alone: not consulted
    assert snapshot_tf_matching(genes, None) is None                           # no list: every gene regulates
    rec = snapshot_tf_matching(genes, ["SEPT7", "TP53", "NOSUCHGENE"])
    assert rec == {"authority": "HGNC", "species": "human", "files": _snapshot_files(snapshot),
                   "n_not_matched_by_case": 2, "n_matched_through_snapshot": 1,
                   "examples": [["SEPT7", "SEPTIN7"]]}


def test_the_inference_manifest_records_the_snapshot_that_matched_the_tf_list(tmp_path, snapshot, monkeypatch):
    from grnbench.cli_infer import main as infer_main
    src = _write_counts(tmp_path / "in.h5ad", names=TF_NAMES)
    tf_file = tmp_path / "tfs.txt"
    tf_file.write_text("SEPT7\nTP53\n", encoding="utf-8")

    def infer(name):
        out = tmp_path / name
        assert infer_main([str(src), "--out", str(out), "--methods", "pearson_signed",
                           "--tf-list", str(tf_file)]) == 0
        return json.loads((out / "inference_manifest.json").read_text(encoding="utf-8"))

    plain = infer("plain")                                  # the variable unset: only TP53 matches
    assert "tf_nomenclature" not in plain and plain["candidate_universe"]["n_pairs"] == 59
    monkeypatch.setenv(nm.ENV_DIR, str(snapshot))
    through = infer("through")                              # set: SEPT7 is SEPTIN7 as well
    assert through["candidate_universe"]["n_pairs"] == 118
    assert through["effective_tfs"] != plain["effective_tfs"]
    assert through["tf_nomenclature"] == {
        "authority": "HGNC", "species": "human", "files": _snapshot_files(snapshot),
        "n_not_matched_by_case": 1, "n_matched_through_snapshot": 1, "examples": [["SEPT7", "SEPTIN7"]]}


def test_run_method_records_the_snapshot_when_it_matched_a_raw_tf_list(snapshot, monkeypatch):
    from grnbench.infer import run_method
    X = np.random.default_rng(0).poisson(3.0, size=(100, len(TF_NAMES))).astype(np.float32)
    adata = ad.AnnData(X=sparse.csr_matrix(X), var=pd.DataFrame(index=TF_NAMES))
    _, plain = run_method("pearson_signed", adata, tf_list=["SEPT7", "TP53"])
    assert "tf_nomenclature" not in plain
    monkeypatch.setenv(nm.ENV_DIR, str(snapshot))
    _, through = run_method("pearson_signed", adata, tf_list=["SEPT7", "TP53"])
    assert through["tf_nomenclature"]["n_matched_through_snapshot"] == 1
    _, resolved = run_method("pearson_signed", adata, tf_list=["SEPTIN7", "TP53"])    # exact names: not consulted
    assert "tf_nomenclature" not in resolved


def test_a_prep_manifest_has_no_tf_nomenclature_without_a_snapshot(tmp_path):
    from grnbench.pipeline import run_prep
    names = [f"G{i}" for i in range(399)] + ["SEPTIN7"]
    X = np.random.default_rng(0).poisson(3.0, size=(200, len(names))).astype(np.float32)
    src = tmp_path / "in.h5ad"
    ad.AnnData(X=sparse.csr_matrix(X), var=pd.DataFrame(index=names)).write_h5ad(src)
    res = run_prep(src, tmp_path / "run", tf_list=["SEPT7", "G1"], n_hvg=50)
    assert "tf_nomenclature" not in res.manifest and "nomenclature" not in res.manifest


def _cistarget_folder(root, db_genes, annotation):
    import pyarrow.feather as pf
    root.mkdir()
    table = pd.DataFrame(np.tile(np.arange(len(db_genes), dtype=np.int16), (2, 1)), columns=db_genes)
    table["motifs"] = ["mX", "mY"]
    db = root / "hg38_test.genes_vs_motifs.rankings.feather"
    pf.write_feather(table, str(db))
    pd.DataFrame({"#motif_id": [m for m, _ in annotation], "gene_name": [g for _, g in annotation]}).to_csv(
        root / "motifs-test.hgnc-m0.001-o0.0.tbl", sep="\t", index=False)
    return str(db)


def test_cistarget_never_gives_two_data_genes_the_column_the_matrix_kept_apart(tmp_path, snapshot, human,
                                                                              monkeypatch):
    pytest.importorskip("pyarrow")
    from grnbench.infer import cistarget as ct
    root = tmp_path / "cistarget"
    db = _cistarget_folder(root, ["SEPTIN7", "TP53"] + [f"BG{i}" for i in range(10)],
                           [("mX", "TP53"), ("mY", "SEPTIN7")])
    monkeypatch.setenv(ct.ENV_DIR, str(root))
    ct.load_annotation.cache_clear()
    data = ("SEPT7", "CDC10", "TP53")             # the matrix keeps SEPT7 and CDC10: both point at SEPTIN7
    assert [b["from"] for b in human.harmonize(data).audit["blocked"]] == ["SEPT7", "CDC10"]
    _, matched, ranks, worst = ct.load_rankings(db, data, human)
    assert matched == ["TP53"] and ranks[:, 0].tolist() == [1, 1]
    monkeypatch.setenv(nm.ENV_DIR, str(snapshot))
    mr = ct.motif_ranks(list(data), list(data), species="human")
    assert mr.loc["TP53"].tolist() == [worst, worst, 1]
    assert (mr.loc[["SEPT7", "CDC10"]] == worst).all().all()      # neither takes SEPTIN7's motif either
    assert mr.attrs["cistarget_nomenclature_collisions"] == {"n": 2, "examples": ["SEPT7", "CDC10"]}
    # one data gene with the old name still takes today's column and motif
    _, matched, ranks, _ = ct.load_rankings(db, ("SEPT7", "TP53"), human)
    assert matched == ["SEPT7", "TP53"] and ranks[0].tolist() == [0, 1]
    assert ct.motif_ranks(["SEPT7"], ["SEPT7", "TP53"], species="human").loc["SEPT7"].tolist() == [0, 1]
    # Ensembl IDs of one gene are one gene, as in the matrix: both take its column
    assert ct.load_rankings(db, ("ENSG00000141510", "ENSG00000141510_PAR_Y"), human)[1] == [
        "ENSG00000141510", "ENSG00000141510_PAR_Y"]


def test_cistarget_runs_record_the_genes_kept_out_of_the_snapshot_matching(tmp_path, snapshot, monkeypatch):
    pytest.importorskip("pyarrow")
    from grnbench.infer import cistarget as ct
    from grnbench.infer import run_method
    root = tmp_path / "cistarget"
    _cistarget_folder(root, ["SEPTIN7", "TP53", "TP63"] + [f"BG{i}" for i in range(10)], [("mX", "TP53")])
    monkeypatch.setenv(ct.ENV_DIR, str(root))
    ct.load_annotation.cache_clear()
    rng = np.random.default_rng(0)
    expr = pd.DataFrame(rng.normal(size=(40, 4)), columns=["SEPT7", "CDC10", "TP53", "TP63"])
    edges = pd.DataFrame({"source": ["TP53"] * 3, "target": ["SEPT7", "CDC10", "TP63"], "weight": [3.0, 2.0, 1.0]})
    adata = ad.AnnData(expr.to_numpy(dtype=np.float32) + 5.0, var=pd.DataFrame(index=expr.columns))
    # without a snapshot nothing is added to what the run records
    assert "cistarget_nomenclature_collisions" not in ct.cistarget_rerank(edges, expr, species="human").attrs
    assert "method_info" not in run_method("motif_prior", adata, tf_list=["TP53"], assume_normalized=True)[1]
    monkeypatch.setenv(nm.ENV_DIR, str(snapshot))
    expected = {"n": 2, "examples": ["SEPT7", "CDC10"]}
    assert ct.cistarget_rerank(edges, expr, species="human").attrs["cistarget_nomenclature_collisions"] == expected
    for method in ("motif_prior", "pearson_motif"):
        info = run_method(method, adata, tf_list=["TP53"], assume_normalized=True)[1]["method_info"]
        assert info["cistarget_nomenclature_collisions"] == expected
        assert info["cistarget_nomenclature"]["authority"] == "HGNC"


def test_cistarget_case_duplicates_take_one_column_with_or_without_a_snapshot(tmp_path, human):
    pytest.importorskip("pyarrow")
    from grnbench.infer import cistarget as ct
    db = _cistarget_folder(tmp_path / "cistarget", ["TP53"] + [f"BG{i}" for i in range(3)], [("mX", "TP53")])
    for nom in (None, human):          # before PR #108 this raised: 'Field "TP53" exists 2 times in schema'
        assert ct.load_rankings(db, ("TP53", "Tp53", "BG2"), nom)[1] == ["TP53", "Tp53", "BG2"]


# the review's example: SEPT7 and CDC10 both point at SEPTIN7, so the matrix keeps both names
BLOCKED_GENES = [f"G{i}" for i in range(396)] + ["SEPT7", "CDC10", "TP53", "A1BG"]
REVIEW_GOLD = {("TP53", "SEPT7"), ("TP53", "A1BG")}


def test_references_and_tf_lists_keep_the_names_the_matrix_kept(human):
    from grnbench.tfs import resolve_tf_names
    data = human.harmonize(["SEPT7", "CDC10", "TP53", "A1BG"])
    blocked = [b["from"] for b in data.audit["blocked"]]
    assert data.names == ["SEPT7", "CDC10", "TP53", "A1BG"] and blocked == ["SEPT7", "CDC10"]
    gold, audit = nm.converge_pairs(REVIEW_GOLD, human, keep=blocked)
    assert gold == REVIEW_GOLD and {p for p in gold if set(p) <= set(data.names)} == REVIEW_GOLD
    assert audit["n_kept_as_in_data"] == 1
    assert audit["kept_as_in_data"] == [{"name": "SEPT7", "official": "SEPTIN7"}]
    tfs, tf_audit = human.harmonize_list(["SEPT7", "TP53"], keep=blocked)
    assert tfs == ["SEPT7", "TP53"] and tf_audit["n_kept_as_in_data"] == 1
    assert resolve_tf_names(data.names, tfs) == ["SEPT7", "TP53"]
    # the comparison ignores case, so does the rule; renames the matrix applied still converge
    assert nm.converge_pairs({("TP53", "Sept7"), ("MARCH1", "TP53")}, human, keep=blocked)[0] == {
        ("TP53", "Sept7"), ("MARCHF1", "TP53")}


def test_prep_eval_and_interface_keep_the_names_the_matrix_kept(tmp_path, human, snapshot, monkeypatch):
    import sys
    from pathlib import Path

    from grnbench.cli_eval import _converge_gold
    from grnbench.eval.gold import load_gold
    from grnbench.pipeline import run_prep
    from grnbench.ui.logic import reference_like_prep
    src = _write_counts(tmp_path / "in.h5ad", names=BLOCKED_GENES)
    res = run_prep(src, tmp_path / "run", identifier_mapping="official_symbols", species="human",
                   nomenclature_dir=snapshot, tf_list=["SEPT7", "TP53"])
    genes = list(ad.read_h5ad(res.processed_path).var_names)
    assert {"SEPT7", "CDC10"} <= set(genes) and "SEPTIN7" not in genes
    # the TF list prep used still names SEPT7 as the data do
    assert res.manifest["tf_coverage"] == {"requested": 2, "matched_in_final_matrix": 2}
    gold_path = tmp_path / "gold.tsv"
    pd.DataFrame(sorted(REVIEW_GOLD), columns=["source", "target"]).to_csv(gold_path, sep="\t", index=False)
    gold, record = _converge_gold(load_gold(str(gold_path)), str(res.manifest_path), str(snapshot))
    assert gold.pairs == frozenset(REVIEW_GOLD)
    assert {p for p in gold.pairs if set(p) <= set(genes)} == REVIEW_GOLD          # no edge lost
    monkeypatch.setenv(nm.ENV_DIR, str(snapshot))
    assert reference_like_prep(set(REVIEW_GOLD), res.processed_path) == REVIEW_GOLD
    # and the run records the names kept as the data carry them
    assert res.manifest["nomenclature"]["tf_list"]["n_kept_as_in_data"] == 1
    assert record["gold"]["n_kept_as_in_data"] == 1
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
    from real_bench import _reference
    refs = tmp_path / "refs"
    refs.mkdir()
    pd.DataFrame(sorted(REVIEW_GOLD), columns=["source", "target"]).to_csv(
        refs / "collectri_human.tsv", sep="\t", index=False)
    data = human.harmonize(["SEPT7", "CDC10", "TP53", "A1BG"])
    assert _reference(refs, "human", data.names, nom=human,
                      keep=[b["from"] for b in data.audit["blocked"]]) == REVIEW_GOLD


def test_screening_keeps_the_names_the_matrix_kept(tmp_path, snapshot, monkeypatch):
    from grnbench.autoprep import diagnose
    from grnbench.screen import screen_candidates
    monkeypatch.setenv(nm.ENV_DIR, str(snapshot))
    src = _write_counts(tmp_path / "in.h5ad", names=BLOCKED_GENES, organism="Homo sapiens")
    reference = REVIEW_GOLD | {("TP53", "G1"), ("TP53", "G2")}
    screen_candidates(diagnose(src), src, tmp_path / "screen", tf_list=["TP53", "SEPT7"],
                      reference_pairs=reference, max_candidates=1, extra=[])
    split = json.loads((tmp_path / "screen" / "reference_split.json").read_text(encoding="utf-8"))
    assert {tuple(p) for p in split["selection_half"] + split["evaluation_half"]} == reference


# ---------------------------------------------------------------- LD's review of #108 (2026-10-23)
# 1. the organism the data say is the organism of the requested authority, or the run is refused

MOUSE_GENES = [f"Gene{i}" for i in range(397)] + ["Septin7", "Trp53", "mt-Co1"]      # mouse casing
# 85% Ensembl IDs, the rest plain symbols: D-028 refuses an input of more than 90% Ensembl IDs at ingest,
# before any name is mapped, unless an input symbol column or --gene-mapping supplies the symbols
MOUSE_IDS = ([f"ENSMUSG{i:011d}" for i in range(1, 339)] + ["ENSMUSG00000059552", "ENSMUSG00000001833"]
             + [f"G{i}" for i in range(60)])
UPPER_MOUSE = [f"GENE{i}" for i in range(397)] + ["SEPTIN7", "TRP53", "MT-CO1"]      # mouse, upper-cased


@pytest.mark.parametrize("names,organism,evidence", [
    (MOUSE_GENES, None, "casing"),                    # the review's probe: Septin7 became SEPTIN7
    (MOUSE_IDS, None, "ENSMUSG"),
    (GENES, "Mus musculus", "obs['organism']"),
])
def test_prep_refuses_a_species_the_data_contradict(tmp_path, snapshot, names, organism, evidence):
    from grnbench.pipeline import PrepError, run_prep
    src = _write_counts(tmp_path / "in.h5ad", names=names, organism=organism)
    with pytest.raises(PrepError, match="organism") as err:
        run_prep(src, tmp_path / "run", identifier_mapping="official_symbols", species="human",
                 nomenclature_dir=snapshot)
    assert "mouse" in str(err.value) and evidence in str(err.value)
    assert not (tmp_path / "run" / "manifest.json").exists()
    with pytest.raises(PrepError, match="organism"):          # Ensembl IDs only: the authority is still chosen
        run_prep(src, tmp_path / "ids", identifier_mapping="ensembl_to_symbol", species="human",
                 nomenclature_dir=snapshot)


def test_prep_records_the_organism_evidence_it_checked(tmp_path, snapshot):
    from grnbench.pipeline import run_prep
    src = _write_counts(tmp_path / "in.h5ad", names=MOUSE_GENES)
    res = run_prep(src, tmp_path / "run", identifier_mapping="official_symbols", species="mouse",
                   nomenclature_dir=snapshot)
    check = res.manifest["nomenclature"]["species_check"]
    assert (check["requested"], check["verdict"], check["override"]) == ("mouse", "consistent", None)
    assert [(e["value"], e["source"]) for e in check["evidence"]] == [("mouse", "matrix")]
    src = _write_counts(tmp_path / "plain.h5ad")                 # nothing in the data names an organism
    check = run_prep(src, tmp_path / "plain", identifier_mapping="official_symbols", species="human",
                     nomenclature_dir=snapshot).manifest["nomenclature"]["species_check"]
    assert (check["verdict"], check["evidence"], check["override"]) == ("no confident evidence", [], None)


def test_a_recorded_override_lets_a_contradicted_species_through(tmp_path, snapshot):
    """The justified case: mouse data whose symbols were upper-cased read as human, and MGI's case rule
    is what brings them back."""
    from grnbench.pipeline import PrepError, run_prep
    src = _write_counts(tmp_path / "in.h5ad", names=UPPER_MOUSE)
    with pytest.raises(PrepError, match="organism"):
        run_prep(src, tmp_path / "refused", identifier_mapping="official_symbols", species="mouse",
                 nomenclature_dir=snapshot)
    reason = "authors upper-cased the mouse symbols (GEO README)"
    res = run_prep(src, tmp_path / "run", identifier_mapping="official_symbols", species="mouse",
                   nomenclature_dir=snapshot, override_species_check=reason)
    assert {"Septin7", "Trp53", "mt-Co1"} <= set(ad.read_h5ad(res.processed_path).var_names)
    check = res.manifest["nomenclature"]["species_check"]
    assert (check["requested"], check["verdict"], check["override"]) == ("mouse", "overridden", reason)
    assert [e["value"] for e in check["evidence"]] == ["human"]
    assert res.manifest["args"]["override_species_check"] == reason
    with pytest.raises(PrepError, match="override_species_check"):     # an override names its reason
        run_prep(src, tmp_path / "blank", identifier_mapping="official_symbols", species="mouse",
                 nomenclature_dir=snapshot, override_species_check="  ")


def test_prep_command_line_refuses_a_contradicted_species_unless_overridden(tmp_path, snapshot, capsys):
    from grnbench.cli import main
    src = _write_counts(tmp_path / "in.h5ad", names=MOUSE_GENES)
    base = [str(src), "--identifier-mapping", "official_symbols", "--nomenclature", str(snapshot)]
    assert main(base + ["--out", str(tmp_path / "no"), "--species", "human"]) == 1     # a refusal, not a QC gate
    assert "organism" in capsys.readouterr().err
    assert main(base + ["--out", str(tmp_path / "ok"), "--species", "human",
                        "--override-species-check", "probe of LD's review"]) == 0
    manifest = json.loads((tmp_path / "ok" / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["nomenclature"]["species_check"]["verdict"] == "overridden"
    assert main([str(src), "--out", str(tmp_path / "keep"), "--override-species-check", "x"]) == 1
    assert "--override-species-check only applies" in capsys.readouterr().err


# 2. motif_sensitivity counts a TF's motifs with the lookup motif_ranks used

def test_motif_sensitivity_counts_motifs_as_motif_ranks_matches_them(tmp_path, snapshot, monkeypatch):
    pytest.importorskip("pyarrow")
    import sys
    from pathlib import Path
    from grnbench.infer import cistarget as ct
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
    import motif_sensitivity as ms
    root = tmp_path / "cistarget"
    _cistarget_folder(root, ["SEPTIN7", "TP53"] + [f"BG{i}" for i in range(10)],
                      [("mX", "TP53"), ("mY", "SEPTIN7")])
    monkeypatch.setenv(ct.ENV_DIR, str(root))
    monkeypatch.setenv(nm.ENV_DIR, str(snapshot))
    ct.load_annotation.cache_clear()
    data = ("SEPT7", "CDC10", "TP53")            # the matrix keeps SEPT7 and CDC10 apart: both point at SEPTIN7
    M, in_db, K, worst = ms.motif_parts(list(data), data)
    assert (M[:2] == worst).all()                # motif_ranks gives neither SEPTIN7's motif ...
    assert K.tolist() == [0, 0, 1]               # ... so neither counts one (the review saw K = [1, 1])
    assert in_db.tolist() == [False, False, True]
    assert ms.motif_sets(list(data), data) == [frozenset(), frozenset(), frozenset({"mX"})]
    # one gene with the old name still takes today's motif, in both
    M, _, K, _ = ms.motif_parts(["SEPT7"], ("SEPT7", "TP53"))
    assert K.tolist() == [1] and ms.motif_sets(["SEPT7"], ("SEPT7", "TP53")) == [frozenset({"mY"})]


# 3. D-030 states the case-only exception the code implements

@requires_paths(".projectos/DECISIONS.md")
def test_d030_states_that_case_only_duplicates_share_a_column(tmp_path, human):
    pytest.importorskip("pyarrow")
    from pathlib import Path
    from grnbench.infer import cistarget as ct
    text = (Path(__file__).resolve().parents[1] / ".projectos" / "DECISIONS.md").read_text(encoding="utf-8")
    d030 = text[text.index("### D-030"):text.index("\n### ", text.index("### D-030") + 1)]
    assert "differ only by case" in d030 and "TP53" in d030 and "Tp53" in d030
    # what it states: the matrix keeps both, cisTarget matches them by case and gives them one column
    assert human.harmonize(["TP53", "Tp53"]).names == ["TP53", "Tp53"]
    assert ct.colliding_genes(("TP53", "Tp53"), human) == {"TP53": "TP53", "Tp53": "TP53"}
    db = _cistarget_folder(tmp_path / "cistarget", ["TP53"] + [f"BG{i}" for i in range(3)], [("mX", "TP53")])
    _, matched, ranks, _ = ct.load_rankings(db, ("TP53", "Tp53"), human)
    assert matched == ["TP53", "Tp53"] and ranks[:, 0].tolist() == ranks[:, 1].tolist()


# related: TF names matched through the snapshot take the species the run knows, or the one the IDs name

def test_tf_matching_takes_the_species_from_the_run_or_the_ensembl_ids(snapshot, monkeypatch):
    from grnbench.tfs import TFListError, match_tfs_in_data, resolve_tf_names
    monkeypatch.setenv(nm.ENV_DIR, str(snapshot))
    ids = ["ENSMUSG00000059552", "ENSMUSG00000001833", "ENSMUSG00000000001"]
    assert nm.guess_species(ids) == "mouse"                  # all upper case, yet mouse IDs
    assert resolve_tf_names(ids, ["Trp53"]) == ["ENSMUSG00000059552"]
    upper = ["TRP53", "GENE1", "GENE2"]                       # upper case reads as human ...
    with pytest.raises(TFListError):
        resolve_tf_names(upper, ["bbl"])                      # ... and bbl is no HGNC name
    assert resolve_tf_names(upper, ["bbl"], species="mouse") == ["TRP53"]      # the run's species wins
    assert match_tfs_in_data(["bbl", "GENE1"], upper, species="mouse") == (["BBL", "GENE1"], 2)


def test_prep_matches_tfs_through_the_species_it_was_given(tmp_path, snapshot, monkeypatch):
    from grnbench import features
    from grnbench.pipeline import run_prep
    seen = []
    real = features.match_tfs_in_data

    def spy(tf_list, var_names, **kw):
        seen.append(kw.get("species"))
        return real(tf_list, var_names, **kw)
    monkeypatch.setattr(features, "match_tfs_in_data", spy)
    src = _write_counts(tmp_path / "in.h5ad", names=UPPER_MOUSE)
    run_prep(src, tmp_path / "run", identifier_mapping="official_symbols", species="mouse",
             nomenclature_dir=snapshot, override_species_check="upper-cased mouse symbols", tf_list=["bbl"],
             n_hvg=50)
    assert seen and set(seen) == {"mouse"}
