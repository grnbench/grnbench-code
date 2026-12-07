"""Split a CELLxGENE dataset manifest and its frozen data snapshot into balanced shards.

The split is deterministic and independent of input row order: datasets are sorted by
decreasing ``filesize`` (then by folder), and each is assigned to the currently smallest
shard.  Snapshot rows follow their dataset and keep their original order.

This is an operational storage tool only.  It does not change the registered dataset set,
the task definitions, the model configuration, or any score-affecting option.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path


def balanced_shards(rows: list[dict[str, str]], n_shards: int) -> list[list[dict[str, str]]]:
    """Return deterministic least-loaded shards using the declared file sizes."""
    if n_shards < 1:
        raise ValueError("n_shards must be at least 1")
    folders = [row.get("folder", "") for row in rows]
    if any(not folder for folder in folders):
        raise ValueError("every dataset row must have a folder")
    if len(set(folders)) != len(folders):
        raise ValueError("dataset folders must be unique")
    try:
        ordered = sorted(rows, key=lambda row: (-int(row["filesize"]), row["folder"]))
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError("every dataset row must have an integer filesize") from exc

    shards: list[list[dict[str, str]]] = [[] for _ in range(n_shards)]
    totals = [0] * n_shards
    for row in ordered:
        index = min(range(n_shards), key=lambda i: (totals[i], len(shards[i]), i))
        shards[index].append(row)
        totals[index] += int(row["filesize"])
    return shards


def snapshot_shards(
    snapshot_rows: list[dict[str, str]], dataset_shards: list[list[dict[str, str]]]
) -> list[list[dict[str, str]]]:
    """Assign each frozen snapshot row to the shard containing its dataset folder."""
    folder_to_shard = {
        row["folder"]: index
        for index, shard in enumerate(dataset_shards)
        for row in shard
    }
    assigned: list[list[dict[str, str]]] = [[] for _ in dataset_shards]
    counts = {folder: 0 for folder in folder_to_shard}
    for row in snapshot_rows:
        path = row.get("path", "")
        matches = [folder for folder in folder_to_shard if path.startswith(f"cellxgene/{folder}/")]
        if len(matches) != 1:
            raise ValueError(f"snapshot path belongs to {len(matches)} datasets: {path}")
        folder = matches[0]
        assigned[folder_to_shard[folder]].append(row)
        counts[folder] += 1
    wrong = {folder: count for folder, count in counts.items() if count != 2}
    if wrong:
        raise ValueError(f"each dataset must have exactly two snapshot rows; got {wrong}")
    return assigned


def ordered_task_manifest(
    payload: dict, dataset_shards: list[list[dict[str, str]]], task_root: str
) -> dict:
    """Re-root and order a frozen task set so ``--index`` selects one data shard."""
    tasks = payload.get("tasks")
    if not isinstance(tasks, list):
        raise ValueError("task manifest must contain a tasks list")
    by_folder: dict[str, dict] = {}
    for task in tasks:
        path = str(task.get("path", ""))
        matches = [
            row["folder"]
            for shard in dataset_shards
            for row in shard
            if path.endswith(f"cellxgene/{row['folder']}/data.h5ad")
        ]
        if len(matches) != 1:
            raise ValueError(f"task path belongs to {len(matches)} datasets: {path}")
        by_folder[matches[0]] = task
    all_folders = [row["folder"] for shard in dataset_shards for row in shard]
    if set(by_folder) != set(all_folders) or len(tasks) != len(all_folders):
        raise ValueError("task and dataset manifests do not contain the same dataset set")

    root = task_root.rstrip("/")
    ordered = []
    for shard in dataset_shards:
        for row in sorted(shard, key=lambda item: item["folder"]):
            task = dict(by_folder[row["folder"]])
            task["path"] = f"{root}/cellxgene/{row['folder']}/data.h5ad"
            ordered.append(task)
    canonical = json.dumps(ordered, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()
    return {
        "schema_version": payload.get("schema_version", 1),
        "task_type": payload.get("task_type", "real"),
        "task_count": len(ordered),
        "tasks_sha256": hashlib.sha256(canonical).hexdigest(),
        "tasks": ordered,
    }


def _read(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        columns = list(reader.fieldnames or [])
        rows = list(reader)
    if not columns:
        raise ValueError(f"{path}: missing header")
    if any(None in row or None in row.values() for row in rows):
        raise ValueError(f"{path}: row with missing or extra columns")
    return columns, rows


def _write(path: Path, columns: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(columns)] + ["\t".join(row[column] for column in columns) for row in rows]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--datasets", required=True, type=Path)
    parser.add_argument("--snapshot", required=True, type=Path)
    parser.add_argument("--shards", required=True, type=int)
    parser.add_argument("--out-prefix", required=True, type=Path)
    parser.add_argument("--tasks", type=Path, help="optional frozen full task manifest")
    parser.add_argument("--task-root", help="new portable data root for task paths")
    parser.add_argument("--out-tasks", type=Path)
    args = parser.parse_args(argv)

    dataset_columns, datasets = _read(args.datasets)
    snapshot_columns, snapshot = _read(args.snapshot)
    if not {"folder", "filesize"}.issubset(dataset_columns):
        parser.error("--datasets must contain folder and filesize columns")
    if "path" not in snapshot_columns:
        parser.error("--snapshot must contain a path column")

    shards = balanced_shards(datasets, args.shards)
    frozen = snapshot_shards(snapshot, shards)
    for index, (dataset_rows, snapshot_rows) in enumerate(zip(shards, frozen), start=1):
        dataset_path = Path(f"{args.out_prefix}-shard{index}.datasets.tsv")
        snapshot_path = Path(f"{args.out_prefix}-shard{index}.data.tsv")
        _write(dataset_path, dataset_columns, sorted(dataset_rows, key=lambda row: row["folder"]))
        _write(snapshot_path, snapshot_columns, snapshot_rows)
        total = sum(int(row["filesize"]) for row in dataset_rows)
        print(f"shard {index}: datasets={len(dataset_rows)} bytes={total} snapshot_rows={len(snapshot_rows)}")
    task_options = (args.tasks, args.task_root, args.out_tasks)
    if any(task_options) and not all(task_options):
        parser.error("--tasks, --task-root and --out-tasks must be provided together")
    if args.tasks:
        source_tasks = json.loads(args.tasks.read_text(encoding="utf-8"))
        task_payload = ordered_task_manifest(source_tasks, shards, args.task_root)
        args.out_tasks.parent.mkdir(parents=True, exist_ok=True)
        args.out_tasks.write_text(json.dumps(task_payload) + "\n", encoding="utf-8", newline="\n")
        print(
            f"tasks: count={task_payload['task_count']} sha256={task_payload['tasks_sha256']} "
            f"-> {args.out_tasks}"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
