"""EXP-20261108-GB-1: read-only check of the rows of the job (``rows/main`` and ``rows/new``) that the committed
files do not show by themselves. Usage: ``python rows_check.py ROWS_PARENT_DIR [OUT.txt]``.

It prints and, if OUT is given, writes (LF line endings) only counts:
- which ``grnbench`` file and ``src`` folder each tree imported, and its ``code_commit`` and ``status``;
- how many datasets have a different ``facts`` or ``plans`` object between the trees (exact equality, not the
  classifier of ``plan_ab.py``);
- for datasets present in two roots (the same dataset name), how many differ in ``plans`` or ``facts`` between
  the roots, per tree (a determinism check).
"""
import collections
import glob
import json
import sys


def main(argv):
    base = argv[1]
    rows = {"main": {}, "new": {}}
    for tag in rows:
        for f in glob.glob(f"{base}/rows/{tag}/*.json"):
            with open(f, encoding="utf-8") as fh:
                r = json.load(fh)
            rows[tag][(r["root"], r["dataset"])] = r
    out = [f"rows per tree: { {t: len(v) for t, v in rows.items()} }"]
    for t, v in rows.items():
        for field in ("grnbench_file", "src", "code_commit", "status"):
            out.append(f"{t} {field}: {dict(collections.Counter(r[field] for r in v.values()))}")
    nf = npl = 0
    for k, a in rows["main"].items():
        b = rows["new"][k]
        nf += a["facts"] != b["facts"]
        npl += a["plans"] != b["plans"]
    out.append(f"datasets whose facts differ between the trees: {nf}; whose plans differ: {npl}")
    by = collections.defaultdict(list)
    for k in rows["main"]:
        by[k[1]].append(k[0])
    multi = {d: sorted(r) for d, r in by.items() if len(r) > 1}
    kinds = collections.Counter(tuple(r) for r in multi.values())
    out.append(f"datasets present in more than one root: {len(multi)} {dict(kinds)}")
    for tag in rows:
        bad = 0
        for d, rs in multi.items():
            first = rows[tag][(rs[0], d)]
            for r in rs[1:]:
                other = rows[tag][(r, d)]
                bad += other["plans"] != first["plans"] or other["facts"] != first["facts"]
        out.append(f"{tag}: shared datasets whose plans or facts differ between roots: {bad} of {len(multi)}")
    text = "\n".join(out) + "\n"
    sys.stdout.write(text)
    if len(argv) > 2:
        with open(argv[2], "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
