"""Boundary tests for grnbench.ingest: orientation decision, counts check, count plausibility, gene mapping table.

Each test sits exactly on a threshold, or runs a branch no other test reaches, so that a one-token change turns it red.
The mutant each test was written for is named in its docstring."""
from __future__ import annotations

import hashlib

import numpy as np
import pytest
import scipy.sparse as sp

from grnbench.ingest import (
    IngestError,
    _decide_orientation,
    count_plausibility,
    describe_non_counts,
    load_gene_mapping,
    looks_like_counts,
)


def _barcodes(n: int, offset: int = 0) -> list[str]:
    """Distinct 10x-style barcodes: eight ACGT bases and a -1 lane suffix."""
    return ["".join("ACGT"[((i + offset) >> (2 * k)) & 3] for k in range(8)) + "-1" for i in range(n)]


def _genes(n: int, prefix: str = "Gene") -> list[str]:
    return [f"{prefix}{i}" for i in range(n)]


def _not_gene_like(n: int) -> list[str]:
    """Names that start with a digit: neither barcode-like nor gene-like."""
    return [f"{i}x" for i in range(n)]


# ----------------------------------------------------------------------------------------------- orientation #

def test_rows_that_are_barcodes_mean_cells_x_genes():
    """_decide_orientation, branch 1 (rows are barcodes): never run by any other test."""
    transposed, why = _decide_orientation(_barcodes(30), _genes(30), "auto", "t.csv")
    assert transposed is False
    assert why.startswith("rows are cell barcodes")


def test_columns_that_are_barcodes_mean_genes_x_cells():
    transposed, why = _decide_orientation(_genes(30), _barcodes(30), "auto", "t.csv")
    assert transposed is True
    assert why.startswith("columns are cell barcodes")


def test_other_axis_with_exactly_20_percent_barcodes_blocks_the_barcode_rule_for_columns():
    """I01: `col_bc > 0.6 and row_bc < 0.2`. Rows with 20 of 100 barcode-like names are at the bound: not decided
    by barcodes, and nothing else decides either, so the table is refused. With 19 of 100 the barcode rule wins."""
    cols = _barcodes(30)
    at_bound = _barcodes(20) + _genes(80)
    with pytest.raises(IngestError, match="cannot tell whether rows are cells or genes"):
        _decide_orientation(at_bound, cols, "auto", "t.csv")
    under = _barcodes(19) + _genes(81)
    transposed, why = _decide_orientation(under, cols, "auto", "t.csv")
    assert transposed is True and "columns are cell barcodes" in why


def test_other_axis_with_half_barcodes_blocks_the_barcode_rule_for_columns():
    """I01: a rows axis that is half barcodes is not 'rows are genes'; the bound 0.2 must not be loosened to 0.9."""
    with pytest.raises(IngestError, match="cannot tell whether rows are cells or genes"):
        _decide_orientation(_barcodes(50) + _genes(50), _barcodes(30), "auto", "t.csv")


def test_other_axis_with_exactly_20_percent_barcodes_blocks_the_barcode_rule_for_rows():
    """I20: `row_bc > 0.6 and col_bc < 0.2`, mirrored."""
    rows = _barcodes(30)
    with pytest.raises(IngestError, match="cannot tell whether rows are cells or genes"):
        _decide_orientation(rows, _barcodes(20) + _genes(80), "auto", "t.csv")
    transposed, why = _decide_orientation(rows, _barcodes(19) + _genes(81), "auto", "t.csv")
    assert transposed is False and "rows are cell barcodes" in why


def test_other_axis_with_half_barcodes_blocks_the_barcode_rule_for_rows():
    """I20: loosening 0.2 to 0.9 would call a half-barcode columns axis 'genes'."""
    with pytest.raises(IngestError, match="cannot tell whether rows are cells or genes"):
        _decide_orientation(_barcodes(30), _barcodes(50) + _genes(50), "auto", "t.csv")


def test_one_marker_gene_in_a_thousand_rows_decides_genes_x_cells():
    """I03: `row_mk >= 0.001`: one mito gene in 1000 rows (exactly 0.001) is enough; the bound must not become 0.1."""
    rows = ["MT-CO1"] + _genes(999)
    assert len(rows) == 1000
    transposed, why = _decide_orientation(rows, _genes(40, "Cell"), "auto", "t.csv")
    assert transposed is True
    assert why.startswith("rows carry mito/ribo gene markers")


def test_one_marker_gene_in_a_thousand_columns_decides_cells_x_genes():
    """I03, mirrored (`col_mk >= 0.001`)."""
    cols = ["RPL5"] + _genes(999)
    transposed, why = _decide_orientation(_genes(40, "Cell"), cols, "auto", "t.csv")
    assert transposed is False
    assert why.startswith("columns carry mito/ribo gene markers")


def test_markers_on_both_axes_do_not_decide():
    """The marker rule needs the other axis to carry none (`col_mk == 0.0`)."""
    with pytest.raises(IngestError, match="cannot tell whether rows are cells or genes"):
        _decide_orientation(["MT-CO1"] + _genes(999), ["MT-ND1"] + _genes(999), "auto", "t.csv")


def test_the_axis_that_is_clearly_more_gene_like_is_the_gene_axis():
    """Branch 3, both directions (never run): rows 100% gene-like against columns 50% gene-like, and the reverse."""
    rows, cols = _genes(100), _genes(50) + _not_gene_like(50)
    transposed, why = _decide_orientation(rows, cols, "auto", "t.csv")
    assert transposed is True and why.startswith("rows score higher on gene-likeness")
    transposed, why = _decide_orientation(cols, rows, "auto", "t.csv")
    assert transposed is False and why.startswith("columns score higher on gene-likeness")


def test_a_gene_likeness_gap_below_the_margin_is_refused():
    """I02: `row_gene > col_gene + 0.1`: a gap of 0.05 is not decisive (the margin must not be 0.0)."""
    rows, cols = _genes(100), _genes(95) + _not_gene_like(5)
    with pytest.raises(IngestError, match="cannot tell whether rows are cells or genes"):
        _decide_orientation(rows, cols, "auto", "t.csv")
    with pytest.raises(IngestError, match="cannot tell whether rows are cells or genes"):
        _decide_orientation(cols, rows, "auto", "t.csv")            # the mirrored line, `col_gene > row_gene + 0.1`


def test_a_gene_likeness_gap_of_exactly_the_margin_is_refused():
    """I02 at the bound: rows 1.0 against columns 0.9 is a gap of 0.1, which is not greater than 0.1."""
    rows, cols = _genes(100), _genes(90) + _not_gene_like(10)
    with pytest.raises(IngestError, match="cannot tell whether rows are cells or genes"):
        _decide_orientation(rows, cols, "auto", "t.csv")


# ---------------------------------------------------------------------------------------------- looks_like_counts #

@pytest.mark.parametrize("empty", [np.zeros((0, 4)), sp.csr_matrix((0, 4)), sp.csr_matrix((3, 4))])
def test_looks_like_counts_refuses_an_empty_matrix(empty):
    """L423 (never run): no values at all (no rows, or a sparse matrix with nothing stored) is not counts."""
    assert looks_like_counts(empty) == (False, "empty matrix")
    assert describe_non_counts(empty) == "an empty matrix"


def test_a_dense_all_zero_matrix_still_has_values_to_check():
    ok, why = looks_like_counts(np.zeros((3, 4)))
    assert ok and why == "integer, non-negative"


def test_one_non_integer_value_in_two_thousand_is_not_counts():
    """I04: the tolerance is a fraction of 1e-4 of the values; 1 of 2000 (5e-4) is refused, 1e-2 would accept it."""
    X = np.zeros((40, 50))
    X[0, 0] = 2.5
    ok, why = looks_like_counts(X)
    assert not ok and "non-integer" in why


def test_non_integer_fraction_exactly_at_the_tolerance_is_accepted():
    """I04 at the bound: 1 non-integer in 10000 values is exactly 1e-4, which is not above the tolerance."""
    X = np.ones((100, 100))
    X[0, 0] = 1.5
    ok, why = looks_like_counts(X)
    assert ok, why
    X[0, 1] = 1.5                                                    # 2 in 10000: above the tolerance
    assert not looks_like_counts(X)[0]


# ------------------------------------------------------------------------------------------ count plausibility #

def _tabulated(cv: float, n_cells: int = 40, n_genes: int = 25, seed: int = 0) -> np.ndarray:
    """Counts whose per-cell totals have exactly the variation coefficient `cv` (half the cells above, half below)."""
    rng = np.random.default_rng(seed)
    sign = np.where(np.arange(n_cells) % 2 == 0, 1.0, -1.0)
    totals = np.round(10000.0 * (1.0 + cv * sign)).astype(int)
    p = np.full(n_genes, 1.0 / n_genes)
    return np.vstack([rng.multinomial(t, p) for t in totals]).astype(np.float32)


def test_totals_cv_of_three_percent_is_near_identical():
    """I05: TOTALS_CV_NEAR_IDENTICAL is 0.05: a CV of 0.03 is near-identical, 0.07 is only tight."""
    near = count_plausibility(_tabulated(0.03))
    assert near["cv_cell_totals"] == pytest.approx(0.03, abs=1e-3)
    assert "near_identical_totals" in near["flags"] and "tight_totals" not in near["flags"]
    assert near["warn"] is True
    tight = count_plausibility(_tabulated(0.07))
    assert tight["cv_cell_totals"] == pytest.approx(0.07, abs=1e-3)
    assert "tight_totals" in tight["flags"] and "near_identical_totals" not in tight["flags"]


def _with_ones(n_ones: int) -> np.ndarray:
    """1000 non-zero values, every one of them >= 2 except `n_ones`; per-cell totals tight (CV about 0.1)."""
    X = _tabulated(0.10, n_cells=40, n_genes=25)
    X[X < 2] = 2.0
    flat = X.reshape(-1)
    flat[:n_ones] = 1.0
    return X


def test_one_value_equal_to_one_in_a_thousand_is_no_ones():
    """I06: NO_ONES_MAX_SHARE 0.001 with `<=`: 1 one among exactly 1000 non-zero values is still 'no 1s'."""
    one = count_plausibility(_with_ones(1))
    assert one["n_nonzero"] == 1000 and one["share_ones"] == 0.001
    assert "no_ones" in one["flags"] and "tight_totals" in one["flags"] and one["warn"] is True
    none = count_plausibility(_with_ones(0))
    assert none["share_ones"] == 0.0 and "no_ones" in none["flags"]
    two = count_plausibility(_with_ones(2))
    assert two["share_ones"] == 0.002
    assert "no_ones" not in two["flags"] and two["warn"] is False


# -------------------------------------------------------------------------------------------- gene mapping table #

def _table(tmp_path, text: str, name: str = "map.txt"):
    p = tmp_path / name
    p.write_bytes(text.encode("utf-8"))
    return p


def test_gene_mapping_missing_file_is_refused(tmp_path):
    with pytest.raises(IngestError, match="gene mapping table does not exist"):
        load_gene_mapping(tmp_path / "nope.tsv")
    with pytest.raises(IngestError, match="gene mapping table does not exist"):
        load_gene_mapping(tmp_path)                                  # a folder is not a table either


def test_gene_mapping_unreadable_table_is_refused_in_plain_words(tmp_path):
    with pytest.raises(IngestError, match="could not read gene mapping table"):
        load_gene_mapping(_table(tmp_path, ""))


def test_gene_mapping_needs_exactly_two_columns(tmp_path):
    with pytest.raises(IngestError, match=r"exactly two columns \(id, symbol\); found 3"):
        load_gene_mapping(_table(tmp_path, "a,b,c\nd,e,f\n"))


@pytest.mark.parametrize("text", ["id\tsymbol\n", "id,symbol\n", "ENSG1\tTP53\nENSG2\t\n", "ENSG1,TP53\nENSG2,\n"])
def test_gene_mapping_without_rows_or_with_an_empty_cell_is_refused(tmp_path, text):
    with pytest.raises(IngestError, match="contains no mappings or has an empty id/symbol"):
        load_gene_mapping(_table(tmp_path, text))


def test_gene_mapping_header_row_is_skipped_only_when_both_cells_are_header_words(tmp_path):
    with_header, meta = load_gene_mapping(_table(tmp_path, "ID\tSymbol\nENSG1\tTP53\n", "h.tsv"))
    assert with_header == {"ENSG1": "TP53"} and meta["rows"] == 1
    plain, meta = load_gene_mapping(_table(tmp_path, "ENSG1,TP53\nENSG2,MYC\n", "p.csv"))
    assert plain == {"ENSG1": "TP53", "ENSG2": "MYC"} and meta["rows"] == 2
    kept, meta = load_gene_mapping(_table(tmp_path, "id,TP53\nENSG2,MYC\n", "k.csv"))
    assert kept == {"id": "TP53", "ENSG2": "MYC"} and meta["rows"] == 2   # 'TP53' is no header word: both are data


def test_gene_mapping_reads_comma_or_tab_strips_blanks_and_skips_comment_lines(tmp_path):
    text = "# a comment\n ENSG1 , TP53 \nENSG2,MYC\n# another\n"
    mapping, meta = load_gene_mapping(_table(tmp_path, text))
    assert mapping == {"ENSG1": "TP53", "ENSG2": "MYC"}
    assert meta["rows"] == 2
    tabbed, _ = load_gene_mapping(_table(tmp_path, "ENSG1\tTP53\r\nENSG2\tMYC\r\n", "t.tsv"))
    assert tabbed == {"ENSG1": "TP53", "ENSG2": "MYC"}


def test_gene_mapping_provenance_holds_only_digest_and_counts(tmp_path):
    raw = "id,symbol\nENSG1,TP53\nENSG1,TP53\nENSG2,MYC\n"
    p = _table(tmp_path, raw)
    mapping, meta = load_gene_mapping(p)
    assert mapping == {"ENSG1": "TP53", "ENSG2": "MYC"}              # the same pair twice is not a conflict
    assert meta == {"kind": "user_table", "sha256": hashlib.sha256(raw.encode()).hexdigest(),
                    "rows": 3, "unique_ids": 2}
    assert str(tmp_path) not in repr(meta)


def test_gene_mapping_conflict_names_both_symbols(tmp_path):
    with pytest.raises(IngestError, match=r"'ENSG1' -> 'TP53'/'Trp53'"):
        load_gene_mapping(_table(tmp_path, "ENSG1,TP53\nENSG1,Trp53\n"))
