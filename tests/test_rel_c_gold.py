"""Reference-file reading and the reference caution (lane C, release 0.8.0, item C1)."""
from __future__ import annotations

import gzip
import warnings

import numpy as np
import pandas as pd
import pytest

from grnbench.eval.gold import GoldStandard, load_gold
from grnbench.eval.metrics import evaluate_ranking


def _write(tmp_path, name, content, encoding="utf-8"):
    path = tmp_path / name
    path.write_bytes(content.encode(encoding) if isinstance(content, str) else content)
    return path


# ---------------------------------------------------------------------------------- (a) blank rows
def test_lines_without_any_name_are_skipped_counted_and_warned(tmp_path):
    path = _write(tmp_path, "gold.csv", "source,target\nTF1,G1\n,\nTF2,G2\n,\n")
    with pytest.warns(UserWarning, match=r"2 rows"):
        gold = load_gold(str(path))
    assert gold.pairs == frozenset({("TF1", "G1"), ("TF2", "G2")})     # no phantom pair
    assert gold.dropped_rows == 2
    assert any("2 rows" in note and "gold.csv" in note for note in gold.notes)


@pytest.mark.parametrize("line", [",G3", "TF3,", "  ,G3"])
def test_a_row_with_only_one_name_is_refused(tmp_path, line):
    path = _write(tmp_path, "gold.csv", "source,target\nTF1,G1\n" + line + "\n")
    with pytest.raises(ValueError, match="empty gene identifier"):
        load_gold(str(path))


def test_numeric_identifiers_with_a_blank_row_are_not_turned_into_floats(tmp_path):
    path = _write(tmp_path, "gold.tsv", "source\ttarget\n7157\t1956\n\t\n5598\t2064\n")
    with pytest.warns(UserWarning):
        gold = load_gold(str(path))
    assert gold.pairs == frozenset({("7157", "1956"), ("5598", "2064")})
    assert gold.dropped_rows == 1


def test_cells_holding_only_spaces_count_as_blank(tmp_path):
    path = _write(tmp_path, "gold.tsv", "source\ttarget\nTF1\tG1\n \t \n  \t  \n")
    with pytest.warns(UserWarning, match="2 rows"):
        gold = load_gold(str(path))
    assert gold.pairs == frozenset({("TF1", "G1")}) and gold.dropped_rows == 2


def test_a_trailing_line_that_holds_only_a_tab_adds_no_pair(tmp_path):
    path = _write(tmp_path, "gold.tsv", "source\ttarget\nTF1\tG1\n\t")
    with pytest.warns(UserWarning, match="1 row"):
        gold = load_gold(str(path))
    assert gold.pairs == frozenset({("TF1", "G1")})
    assert gold.dropped_rows == 1


# ---------------------------------------------------------------------------------- (b) padded names
def test_whitespace_padded_names_are_stripped_like_the_tf_list(tmp_path):
    path = _write(tmp_path, "gold.csv", "source,target\n TF1 ,G1 \n\tTF2,  G2\nTF3,G3\n")
    with pytest.warns(UserWarning, match="spaces around the gene names of 2 rows"):
        gold = load_gold(str(path))
    assert gold.pairs == frozenset({("TF1", "G1"), ("TF2", "G2"), ("TF3", "G3")})
    assert gold.dropped_rows == 0
    assert len(gold.notes) == 1 and "gold.csv" in gold.notes[0]


def test_a_padded_name_matches_an_edge_list_after_stripping(tmp_path):
    path = _write(tmp_path, "gold.csv", "source,target\n TF1 ,G1\nTF2,G2 \n")
    gold = load_gold(str(path))
    edges = pd.DataFrame({"source": ["TF1", "TF2", "TF3"], "target": ["G1", "G2", "G3"], "weight": [3.0, 2.0, 1.0]})
    out = evaluate_ranking(edges, gold.pairs, with_curve=False)
    assert out["n_gold_in_universe"] == 2


# ---------------------------------------------------------------------------------- (c) duplicate aliases
@pytest.mark.parametrize("header,names", [
    ("source,target,tf", ["source", "tf"]),
    ("regulator,tf,target", ["regulator", "tf"]),
    ("source,target,gene2", ["target", "gene2"]),
    ("gene1,source,target", ["gene1", "source"]),
])
def test_two_columns_that_could_both_be_the_regulator_or_the_target_are_refused(tmp_path, header, names):
    row = ",".join("x" for _ in header.split(","))
    path = _write(tmp_path, "gold.csv", f"{header}\n{row}\n")
    with pytest.raises(ValueError) as caught:
        load_gold(str(path))
    message = str(caught.value)
    assert "gold.csv" in message
    for name in names:
        assert name in message


def test_two_confidence_like_columns_stay_accepted(tmp_path):
    path = _write(tmp_path, "gold.csv", "source,target,confidence,grade\nTF1,G1,A,x\n")
    assert load_gold(str(path)).pairs == frozenset({("TF1", "G1")})


def test_a_repeated_header_that_pandas_renames_counts_as_a_duplicate(tmp_path):
    path = _write(tmp_path, "gold.csv", "source,target,source\nTF1,G1,TF9\n")
    with pytest.raises(ValueError, match="source"):
        load_gold(str(path))


# ---------------------------------------------------------------------------------- (d) encodings and formats
def test_a_utf16_reference_says_to_save_it_as_utf8_naming_the_file(tmp_path):
    path = _write(tmp_path, "gold_utf16.csv", "source,target\nTF1,G1\n", encoding="utf-16")
    with pytest.raises(ValueError) as caught:
        load_gold(str(path))
    assert "gold_utf16.csv" in str(caught.value) and "is not UTF-8" in str(caught.value)
    assert "save it as UTF-8" in str(caught.value)


def test_a_utf16_reference_without_a_byte_order_mark_is_caught_too(tmp_path):
    path = _write(tmp_path, "gold_le.csv", "source,target\nTF1,G1\n", encoding="utf-16-le")
    with pytest.raises(ValueError, match="is not UTF-8"):
        load_gold(str(path))


def test_a_cp1252_reference_says_to_save_it_as_utf8(tmp_path):
    path = _write(tmp_path, "gold_win.csv", "source,target\nTF1,Géne\n", encoding="cp1252")
    with pytest.raises(ValueError, match=r"gold_win\.csv.*is not UTF-8.*save it as UTF-8"):
        load_gold(str(path))


def test_utf8_with_a_byte_order_mark_and_crlf_still_reads(tmp_path):
    path = _write(tmp_path, "gold_bom.csv", b"\xef\xbb\xbfsource,target\r\nTF1,G1\r\nTF2,G2\r\n")
    gold = load_gold(str(path))
    assert gold.pairs == frozenset({("TF1", "G1"), ("TF2", "G2")})


def test_a_gzipped_utf16_reference_is_caught_after_decompression(tmp_path):
    path = tmp_path / "gold.csv.gz"
    with gzip.open(path, "wb") as fh:
        fh.write("source,target\nTF1,G1\n".encode("utf-16"))
    with pytest.raises(ValueError, match="is not UTF-8"):
        load_gold(str(path))


def test_a_semicolon_separated_reference_is_named_as_such(tmp_path):
    path = _write(tmp_path, "gold_semi.csv", "source;target\nTF1;G1\n")
    with pytest.raises(ValueError) as caught:
        load_gold(str(path))
    assert "looks ';'-separated" in str(caught.value)
    assert "gold_semi.csv" in str(caught.value)


def test_a_comma_file_named_tsv_is_named_as_comma_separated(tmp_path):
    path = _write(tmp_path, "gold.tsv", "source,target\nTF1,G1\n")
    with pytest.raises(ValueError, match="looks ','-separated"):
        load_gold(str(path))


def test_an_excel_workbook_is_refused_cleanly(tmp_path):
    path = _write(tmp_path, "gold.xlsx", b"PK\x03\x04 not really a workbook")
    with pytest.raises(ValueError) as caught:
        load_gold(str(path))
    assert "gold.xlsx" in str(caught.value) and "Excel" in str(caught.value) and "CSV or TSV" in str(caught.value)


def test_an_empty_file_is_a_clear_error(tmp_path):
    path = _write(tmp_path, "gold.csv", "")
    with pytest.raises(ValueError, match="gold.csv.*empty"):
        load_gold(str(path))


def test_the_existing_formats_still_read(tmp_path):
    csv = _write(tmp_path, "net.csv", "Gene1,Gene2,Score\nGATA1,KLF1,880\nGATA1,ZFPM1,12\n")
    assert len(load_gold(str(csv))) == 2
    tsv = _write(tmp_path, "g.tsv", "Regulator\tTarget\tConfidence\nTF1\tG1\tA\n")
    assert load_gold(str(tsv)).pairs == frozenset({("TF1", "G1")})
    gz = tmp_path / "net.tsv.gz"
    with gzip.open(gz, "wt", encoding="utf-8") as fh:
        fh.write("source\ttarget\nTF1\tG1\n")
    assert load_gold(str(gz)).pairs == frozenset({("TF1", "G1")})
    assert isinstance(load_gold(str(csv)), GoldStandard)


# ---------------------------------------------------------------------------------- (e) reference caution
def _ranking(n=10):
    return pd.DataFrame({"source": [f"TF{i}" for i in range(n)], "target": [f"G{i}" for i in range(n)],
                         "weight": [float(n - i) for i in range(n)]})


def test_a_single_gold_edge_carries_a_machine_readable_caution():
    out = evaluate_ranking(_ranking(), {("TF3", "G3")}, with_curve=False)
    assert out["reference_caution"] == "single_positive"
    assert "single" in out["reference_caution_note"]
    assert out["n_gold_in_universe"] == 1


def test_a_reference_that_makes_every_candidate_positive_carries_a_caution():
    edges = _ranking(4)
    out = evaluate_ranking(edges, set(zip(edges.source, edges.target)), with_curve=False)
    assert out["reference_caution"] == "all_candidates_positive"
    assert np.isnan(out["auroc"])


def test_a_reference_with_no_reachable_edge_carries_a_caution():
    out = evaluate_ranking(_ranking(), {("OTHER", "GENE")}, with_curve=False)
    assert out["reference_caution"] == "no_positive_in_candidates"


def test_an_ordinary_reference_has_no_caution():
    out = evaluate_ranking(_ranking(), {("TF1", "G1"), ("TF4", "G4"), ("TF7", "G7")}, with_curve=False)
    assert out["reference_caution"] is None and out["reference_caution_note"] is None
