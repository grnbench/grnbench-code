"""E1: an uploaded file is written under a sanitised name that always stays inside the uploads folder."""
from pathlib import Path

import pytest

from grnbench.ui import logic

HOSTILE = [
    "..\\..\\evil.txt", "../../evil.txt", "C:\\evil.txt", "C:evil.txt", "/etc/passwd", "\\\\server\\share\\x.csv",
    "a.txt:evil", "data.csv::$DATA", "NUL", "nul.txt", "con", "COM1.csv", "lpt9", "AUX.h5ad", "t.csv.", "t.csv ",
    "t.csv. .", "", ".", "..", "...", " ", "a\x00b.csv", "x/../../y.csv", "a<b>.csv", 'a"b|c?d*.csv', "line\nbreak.csv",
    "A" * 300 + ".csv", "sub/dir/counts.h5ad", "ünï.csv",
]


@pytest.mark.parametrize("name", HOSTILE)
def test_upload_name_never_leaves_the_uploads_folder(tmp_path, name):
    folder = tmp_path / "uploads"
    path = logic.write_upload(folder, name, b"payload")
    assert path.parent.resolve() == folder.resolve()
    assert path.read_bytes() == b"payload"
    assert path.name not in ("", ".", "..")
    assert not set(path.name) & set('<>:"/\\|?*\x00\n\r\t')
    assert not path.name.endswith((".", " "))
    assert path.name.split(".")[0].upper() not in {"CON", "PRN", "AUX", "NUL", *(f"COM{i}" for i in range(1, 10)),
                                                    *(f"LPT{i}" for i in range(1, 10))}
    assert len(path.name) <= 160
    assert [p for p in tmp_path.rglob("*")] == [folder, path]     # nothing was written anywhere else


def test_upload_keeps_the_extension_the_format_detector_needs(tmp_path):
    folder = tmp_path / "u"
    for name, ending in [("pbmc.h5ad", ".h5ad"), ("counts.csv.gz", ".csv.gz"), ("x.tsv", ".tsv"), ("m.loom", ".loom"),
                         ("A" * 300 + ".h5ad", ".h5ad"), ("t.csv.", ".csv"), ("../a/b.CSV", ".CSV")]:
        assert logic.write_upload(folder, name, b"1").name.endswith(ending), name


def test_names_that_collapse_to_one_file_do_not_overwrite_each_other(tmp_path):
    folder = tmp_path / "u"
    a = logic.write_upload(folder, "t.csv", b"first")
    b = logic.write_upload(folder, "t.csv.", b"second")          # trailing dot collides with t.csv
    c = logic.write_upload(folder, "..\\t.csv", b"third")
    assert len({a, b, c}) == 3
    assert (a.read_bytes(), b.read_bytes(), c.read_bytes()) == (b"first", b"second", b"third")
    assert all(p.name.endswith(".csv") for p in (a, b, c))


def test_the_same_upload_seen_again_reuses_its_file(tmp_path):
    """Streamlit reruns the script on every click: one upload must not become a new copy each time."""
    folder = tmp_path / "u"
    first = logic.write_upload(folder, "pbmc.h5ad", b"x" * 100)
    again = logic.write_upload(folder, "pbmc.h5ad", b"x" * 100)
    assert first == again and len(list(folder.iterdir())) == 1
    other = logic.write_upload(folder, "pbmc.h5ad", b"y" * 100)    # same name, new content: a new file
    assert other != first and first.read_bytes() == b"x" * 100


def test_read_only_file_object_is_accepted(tmp_path):
    """Streamlit hands a memoryview (``UploadedFile.getbuffer()``)."""
    path = logic.write_upload(tmp_path / "u", "a.txt", memoryview(b"abc"))
    assert Path(path).read_bytes() == b"abc"
