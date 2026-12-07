from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "shard_dataset_manifest", ROOT / "benchmarks" / "shard_dataset_manifest.py"
)
assert SPEC and SPEC.loader
SHARDER = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(SHARDER)


def _datasets():
    return [
        {"folder": "a", "filesize": "10", "dataset_id": "1"},
        {"folder": "b", "filesize": "8", "dataset_id": "2"},
        {"folder": "c", "filesize": "6", "dataset_id": "3"},
        {"folder": "d", "filesize": "4", "dataset_id": "4"},
    ]


def test_balanced_shards_are_deterministic_and_complete():
    forward = SHARDER.balanced_shards(_datasets(), 2)
    reverse = SHARDER.balanced_shards(list(reversed(_datasets())), 2)
    assert [[row["folder"] for row in shard] for shard in forward] == [
        [row["folder"] for row in shard] for shard in reverse
    ]
    assert sorted(row["folder"] for shard in forward for row in shard) == ["a", "b", "c", "d"]
    assert [sum(int(row["filesize"]) for row in shard) for shard in forward] == [14, 14]


def test_snapshot_rows_follow_their_dataset():
    shards = SHARDER.balanced_shards(_datasets(), 2)
    snapshot = [
        {"path": f"cellxgene/{folder}/{name}"}
        for folder in ("a", "b", "c", "d")
        for name in ("data.h5ad", "truth.json")
    ]
    split = SHARDER.snapshot_shards(snapshot, shards)
    for dataset_rows, snapshot_rows in zip(shards, split):
        folders = {row["folder"] for row in dataset_rows}
        assert len(snapshot_rows) == 2 * len(folders)
        assert all(any(row["path"].startswith(f"cellxgene/{folder}/") for folder in folders)
                   for row in snapshot_rows)


def test_cli_writes_balanced_dataset_and_snapshot_files(tmp_path):
    datasets = tmp_path / "datasets.tsv"
    datasets.write_text(
        "folder\tfilesize\tdataset_id\n"
        "a\t10\t1\n"
        "b\t8\t2\n"
        "c\t6\t3\n"
        "d\t4\t4\n",
        encoding="utf-8",
    )
    snapshot = tmp_path / "data.tsv"
    snapshot.write_text(
        "path\tbytes\n"
        + "".join(
            f"cellxgene/{folder}/{name}\t1\n"
            for folder in ("a", "b", "c", "d")
            for name in ("data.h5ad", "truth.json")
        ),
        encoding="utf-8",
    )
    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "benchmarks" / "shard_dataset_manifest.py"),
            "--datasets",
            str(datasets),
            "--snapshot",
            str(snapshot),
            "--shards",
            "2",
            "--out-prefix",
            str(tmp_path / "out"),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    assert "shard 1: datasets=2 bytes=14 snapshot_rows=4" in result.stdout
    assert "shard 2: datasets=2 bytes=14 snapshot_rows=4" in result.stdout
    assert (tmp_path / "out-shard1.datasets.tsv").exists()
    assert (tmp_path / "out-shard2.data.tsv").exists()


def test_snapshot_rejects_missing_pair():
    shards = SHARDER.balanced_shards(_datasets()[:1], 1)
    try:
        SHARDER.snapshot_shards([{"path": "cellxgene/a/data.h5ad"}], shards)
    except ValueError as exc:
        assert "exactly two snapshot rows" in str(exc)
    else:
        raise AssertionError("missing truth.json was accepted")


def test_task_manifest_is_reordered_by_shard_and_rerooted():
    datasets = _datasets()
    shards = SHARDER.balanced_shards(datasets, 2)
    payload = {
        "schema_version": 1,
        "task_type": "real",
        "tasks": [
            {"id": row["dataset_id"], "path": f"~/old/cellxgene/{row['folder']}/data.h5ad"}
            for row in reversed(datasets)
        ],
    }
    result = SHARDER.ordered_task_manifest(payload, shards, "~/stage/confirmatory")
    expected_folders = [
        row["folder"] for shard in shards for row in sorted(shard, key=lambda item: item["folder"])
    ]
    assert result["task_count"] == 4
    assert [task["path"] for task in result["tasks"]] == [
        f"~/stage/confirmatory/cellxgene/{folder}/data.h5ad" for folder in expected_folders
    ]
    assert len(result["tasks_sha256"]) == 64
