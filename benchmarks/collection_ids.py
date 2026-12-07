"""Which CELLxGENE collection (study) each dataset of a manifest belongs to.

    python benchmarks/collection_ids.py MANIFEST.tsv --out COLLECTIONS.tsv [--listing SAVED.json]

MANIFEST.tsv is a ``fetch_cellxgene.py`` manifest (``folder`` and ``dataset_id`` columns). The collection of each
dataset is read from the public curation API listing (``fetch_cellxgene.API``), or from a saved copy of it with
``--listing``. COLLECTIONS.tsv has one row per manifest row: folder, dataset_id, the listing's dataset_version_id,
whether that version is the file the manifest downloaded (``version_in_manifest``: the manifest URL names it),
collection_id and collection_name. The listing's sha256 and the date are printed, for the experiment record.
A dataset that is not in the listing, or has no collection_id there, stops the script (exit code 2): no row is guessed.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import sys
from pathlib import Path
from urllib.request import Request, urlopen

FIELDS = ["folder", "dataset_id", "dataset_version_id", "version_in_manifest", "collection_id", "collection_name"]


def collection_rows(manifest: list[dict], listing: list[dict]) -> list[dict]:
    by_id = {d["dataset_id"]: d for d in listing}
    rows, missing = [], []
    for m in manifest:
        d = by_id.get(m["dataset_id"])
        if not d or not d.get("collection_id"):
            missing.append(m["folder"])
            continue
        version = d.get("dataset_version_id") or ""
        rows.append({"folder": m["folder"], "dataset_id": m["dataset_id"], "dataset_version_id": version,
                     "version_in_manifest": "yes" if version and version in m.get("url", "") else "no",
                     "collection_id": d["collection_id"], "collection_name": d.get("collection_name", "")})
    if missing:
        raise ValueError(f"{len(missing)} datasets not in the listing or without a collection_id: {', '.join(missing)}")
    return rows


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("manifest")
    p.add_argument("--out", required=True)
    p.add_argument("--listing", help="saved copy of the curation API listing (JSON) instead of the live API")
    a = p.parse_args(argv)
    if a.listing:
        raw = Path(a.listing).read_bytes()
    else:
        from fetch_cellxgene import API
        with urlopen(Request(API, headers={"User-Agent": "grnbench"}), timeout=300) as r:
            raw = r.read()
    with open(a.manifest, encoding="utf-8", newline="") as fh:
        manifest = list(csv.DictReader(fh, delimiter="\t"))
    try:
        rows = collection_rows(manifest, json.loads(raw))
    except ValueError as exc:
        print(f"collection_ids: {exc}", file=sys.stderr)
        return 2
    with open(a.out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    n_coll = len({r["collection_id"] for r in rows})
    print(f"{len(rows)} datasets, {n_coll} collections; listing sha256 {hashlib.sha256(raw).hexdigest()}, "
          f"read {dt.datetime.now(dt.timezone.utc):%Y-%m-%d}; {sum(r['version_in_manifest'] == 'no' for r in rows)} "
          "datasets whose current version is not the manifest's file")
    return 0


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    sys.exit(main())
