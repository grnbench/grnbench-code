"""E6: the CSV files the interface offers are safe to open in a spreadsheet (a cell never starts a formula)."""
import io
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from grnbench.ui import logic

APP = Path(__file__).resolve().parents[1] / "src" / "grnbench" / "ui" / "app.py"
DANGEROUS = ['=HYPERLINK("http://127.0.0.1:8799/x","click")', "+1+1", "-1+1", "@SUM(A1:A9)", "\tcmd", "\rcmd",
             "=1+1", "-2+3", "+cmd|' /C calc'!A0", "@A1", "=", "+", "-", "@"]
SAFE_TEXT = ["plain", "CD4 T", "a=b", "1+1", "x-y", "", " leading space", "(=1)", "a" + chr(64) + "b.org"]
NUMBERS_AS_TEXT = ["-1.5", "-1e-5", "+3", "5", "1e10", "-0.0", "-inf", "nan"]


def _read(text):
    return pd.read_csv(io.StringIO(text), dtype=str, keep_default_na=False)


def test_text_cells_that_start_a_formula_get_a_quote():
    df = pd.DataFrame({"cell_type": DANGEROUS + SAFE_TEXT + NUMBERS_AS_TEXT})
    got = _read(logic.csv_text(df))["cell_type"].tolist()
    for before, after in zip(DANGEROUS, got[:len(DANGEROUS)]):
        assert after == "'" + before, (before, after)


def test_plain_text_and_numbers_are_left_alone():
    df = pd.DataFrame({"cell_type": SAFE_TEXT + NUMBERS_AS_TEXT})
    got = _read(logic.csv_text(df))["cell_type"].tolist()
    assert got == SAFE_TEXT + NUMBERS_AS_TEXT


def test_numeric_columns_keep_negative_numbers_and_exponents():
    df = pd.DataFrame({"weight": [-1.5, 2.0, -1e-5, 3e12, float("nan")], "n": [-1, 0, 5, 7, 9]})
    assert logic.csv_text(df) == df.to_csv(index=False, lineterminator="\r\n")
    assert "'" not in logic.csv_text(df)


def test_row_labels_column_names_and_categories_are_covered():
    obs = pd.DataFrame({"cell_type": pd.Categorical(["=cmd", "ok", "@x"]), "batch": ["-1+1", "b", "b"],
                        "=colname": [1, 2, 3]}, index=["=AAAC-1", "TTTG-1", "+GGGA-1"])
    got = logic.csv_text(obs, index=True)
    table = _read(got)
    assert table.columns.tolist()[1:] == ["cell_type", "batch", "'=colname"]
    assert table.iloc[:, 0].tolist() == ["'=AAAC-1", "TTTG-1", "'+GGGA-1"]
    assert table["cell_type"].tolist() == ["'=cmd", "ok", "'@x"]
    assert table["batch"].tolist() == ["'-1+1", "b", "b"]
    assert "'" not in logic.csv_text(pd.DataFrame({"a": ["x"]}), index=True)


def test_the_header_cell_of_the_row_labels_is_checked_too():
    df = pd.DataFrame({"a": ["x"]}, index=pd.Index(["r"], name="=HYPERLINK(1)"))
    assert _read(logic.csv_text(df, index=True)).columns.tolist()[0] == "'=HYPERLINK(1)"


def test_the_original_frame_is_not_changed():
    df = pd.DataFrame({"a": ["=x", "y"]}, index=["+i", "j"])
    logic.csv_safe(df)
    assert df["a"].tolist() == ["=x", "y"] and df.index.tolist() == ["+i", "j"]


def test_the_network_and_score_tables_survive_missing_values():
    edges = pd.DataFrame({"source": ["TF1", "=TF2"], "target": ["G1", "-G2"], "weight": [0.5, np.nan],
                          "in reference": [True, False], "rank": [1, 2]})
    table = _read(logic.csv_text(edges))
    assert table["source"].tolist() == ["TF1", "'=TF2"] and table["target"].tolist() == ["G1", "'-G2"]
    assert table["in reference"].tolist() == ["True", "False"]


def test_every_download_in_the_interface_goes_through_csv_text():
    source = APP.read_text(encoding="utf-8")
    assert ".to_csv(" not in source
    assert source.count("logic.csv_text(") >= 3
