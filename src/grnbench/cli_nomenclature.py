"""``grnbench nomenclature``: official gene names from a registered HGNC/MGI snapshot (D-030).

    grnbench nomenclature fetch [--out DIR] [--species human mouse]
    grnbench nomenclature register DIR
    grnbench nomenclature check [DATA --species human|mouse] [--nomenclature DIR] [--json]
    grnbench nomenclature table --species human|mouse --out FILE [--nomenclature DIR]

``fetch`` downloads the authority files into a new folder (default
``~/grnbench_data/nomenclature/<today>``) and writes ``snapshot.json`` with their sha256;
point ``GRNBENCH_NOMENCLATURE_DIR`` at that folder. ``register`` fingerprints files copied by
hand (for example onto the cluster). ``check`` verifies the snapshot, or shows what a dataset's
gene names would become. ``table`` writes the two-column ``id -> symbol`` table of D-027.
"""
from __future__ import annotations

import argparse
import json
import sys
from datetime import date
from pathlib import Path

from grnbench import nomenclature as nm


def _parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="grnbench nomenclature",
                                 description="Official gene names (HGNC human, MGI mouse) from a registered snapshot.")
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("fetch", help="download and register a new snapshot")
    f.add_argument("--out", default=None, help="a new folder (default ~/grnbench_data/nomenclature/<today>)")
    f.add_argument("--species", nargs="+", default=list(nm.SPECIES), choices=list(nm.SPECIES))
    r = sub.add_parser("register", help="fingerprint authority files copied into DIR")
    r.add_argument("dir")
    c = sub.add_parser("check", help="verify the snapshot, or show what a dataset's names would become")
    c.add_argument("data", nargs="?", default=None, help="a dataset grnbench can load (h5ad, 10x, table)")
    c.add_argument("--species", choices=list(nm.SPECIES), default=None)
    c.add_argument("--nomenclature", default=None, metavar="DIR",
                   help=f"snapshot folder (default ${nm.ENV_DIR})")
    c.add_argument("--json", action="store_true", help="print the full audit as JSON")
    t = sub.add_parser("table", help="write the id -> symbol table D-027 accepts")
    t.add_argument("--species", choices=list(nm.SPECIES), required=True)
    t.add_argument("--out", required=True, help="TSV file to write (refused if it exists)")
    t.add_argument("--nomenclature", default=None, metavar="DIR",
                   help=f"snapshot folder (default ${nm.ENV_DIR})")
    return ap


def _folder(explicit) -> Path:
    folder = nm.resolve_dir(explicit)
    if folder is None:
        raise nm.NomenclatureError(f"no snapshot configured: pass --nomenclature DIR or set {nm.ENV_DIR} "
                                   "(create one with `grnbench nomenclature fetch`)")
    return folder


def _fetch(args) -> int:
    out = Path(args.out) if args.out else Path.home() / "grnbench_data" / "nomenclature" / date.today().isoformat()
    if (out / nm.SNAPSHOT_FILE).exists():
        print(f"grnbench nomenclature: {out} already holds a registered snapshot; fetch into a new folder "
              "(runs recorded its hashes)", file=sys.stderr)
        return 1
    folder = nm.fetch(out, species=args.species)
    meta = json.loads((folder / nm.SNAPSHOT_FILE).read_text(encoding="utf-8"))
    for name, rec in sorted(meta["files"].items()):
        print(f"{name:24s} {rec['bytes']:>12,d} bytes  sha256 {rec['sha256'][:16]}...  {rec['last_modified'] or ''}")
    print(f"\nsnapshot: {folder}\nuse it with:  {nm.ENV_DIR}={folder}")
    return 0


def _register(args) -> int:
    folder = Path(args.dir)
    if (folder / nm.SNAPSHOT_FILE).exists():
        print(f"grnbench nomenclature: {folder} is already registered; `grnbench nomenclature check "
              f"--nomenclature {folder}` verifies it", file=sys.stderr)
        return 1
    path = nm.register(folder)
    print(f"wrote {path}")
    return 0


def _check(args) -> int:
    folder = _folder(args.nomenclature)
    if args.data is None:
        unverified = 0
        for species in nm.SPECIES:
            try:
                nom = nm.load(folder, species)
            except nm.NomenclatureError as exc:
                print(f"{species:6s} not usable: {exc}")
                unverified += 1
                continue
            files = ", ".join(f"{n} sha256 {r['sha256'][:12]}" for n, r in nom.provenance["files"].items())
            print(f"{species:6s} {nom.authority}: {nom.approved_count:,} approved symbols ({files}) - verified")
        return 1 if unverified else 0
    if args.species is None:
        print("grnbench nomenclature check: give --species human or mouse for a dataset", file=sys.stderr)
        return 2
    from grnbench.ingest import load_any
    adata, _ = load_any(args.data)
    audit = nm.load(folder, args.species).harmonize(list(adata.var_names)).audit
    if args.json:
        print(json.dumps(audit, indent=2))
        return 0
    print(f"{audit['n_names']:,} gene names: {nm.summary(audit)}")
    for r in [r for r in audit["renamed"] if r["rule"] != "ensembl"][:30]:
        print(f"  {r['from']:>20s} -> {r['to']:20s} ({r['rule']})")
    for b in audit["blocked"][:10]:
        print(f"  not applied: {b['from']} -> {b['to']} ({b['reason']})")
    if audit["ambiguous"]:
        print(f"  ambiguous, kept: {', '.join(a['name'] for a in audit['ambiguous'][:10])}")
    return 0


def _table(args) -> int:
    out = Path(args.out)
    if out.exists():
        print(f"grnbench nomenclature: {out} exists; nothing is overwritten", file=sys.stderr)
        return 1
    nom = nm.load(_folder(args.nomenclature), args.species)
    table = nom.id_symbol_table()
    out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(out, sep="\t", index=False, lineterminator="\n")
    print(f"wrote {out}: {len(table):,} Ensembl IDs with one {nom.authority} symbol each")
    return 0


def main(argv: list[str] | None = None) -> int:
    try:
        args = _parser().parse_args(argv)
    except SystemExit as exc:      # argparse prints its own usage; hand back the code instead of exiting
        return int(exc.code or 0)
    try:
        return {"fetch": _fetch, "register": _register, "check": _check, "table": _table}[args.cmd](args)
    except nm.NomenclatureError as exc:
        print(f"grnbench nomenclature: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
