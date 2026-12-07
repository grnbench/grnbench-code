"""Reading an edge file back: the separator follows the file's own suffix (release lane B, B5)."""
from __future__ import annotations

import pandas as pd
import pytest

from grnbench.infer.base import MethodError, load_edges, save_edges

EDGES = pd.DataFrame({"source": ["TF1", "TF2", "TF1"], "target": ["G1", "G2", "G3"], "weight": [0.3, 0.9, 0.5]})


@pytest.mark.parametrize("name,sep,compression", [
    ("m1.edges.csv.gz", ",", "gzip"),
    ("m1.edges.tsv.gz", "\t", "gzip"),
    ("m1.edges.tsv", "\t", None),
    ("m1.edges.csv", ",", None),
    ("m1.edges.txt", "\t", None),
    ("m1.edges.txt.gz", "\t", "gzip"),
    ("M1.EDGES.CSV.GZ", ",", "gzip"),
])
def test_the_separator_follows_the_inner_suffix(tmp_path, name, sep, compression):
    path = tmp_path / name
    EDGES.to_csv(path, sep=sep, index=False, compression=compression)
    loaded = load_edges(path)
    assert list(loaded["source"]) == ["TF2", "TF1", "TF1"]            # sorted by weight, descending
    assert list(loaded["weight"]) == [0.9, 0.5, 0.3]


def test_what_save_edges_writes_is_read_back(tmp_path):
    path = save_edges(EDGES, tmp_path, "m1")
    assert path.name == "m1.edges.tsv.gz"
    assert len(load_edges(path)) == 3


def test_a_wrong_separator_says_which_one_was_tried(tmp_path):
    path = tmp_path / "m1.edges.csv.gz"
    EDGES.to_csv(path, sep="\t", index=False, compression="gzip")      # a .csv.gz that is really tab separated
    with pytest.raises(MethodError, match="comma") as err:
        load_edges(path)
    assert "m1.edges.csv.gz" in str(err.value) and "tab" in str(err.value)


def test_a_missing_column_names_the_separator_and_the_columns_found(tmp_path):
    path = tmp_path / "m1.edges.tsv"
    EDGES.drop(columns="weight").to_csv(path, sep="\t", index=False)
    with pytest.raises(MethodError, match="tab") as err:
        load_edges(path)
    assert "weight" in str(err.value) and "'source'" in str(err.value)
