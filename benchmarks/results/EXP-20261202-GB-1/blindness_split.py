"""EXP-20261202-GB-1, note of 2026-12-04 (LM's review of this PR, B6-2): the pairs of the primary family split by how
many of their two methods had a score on sets A or B before this run.

    python benchmarks/results/EXP-20261202-GB-1/blindness_split.py COMPARE_DIR --out DIR [--family auprc_ratio_baseline]

``COMPARE_DIR/<family>/comparison.json`` is the output of the registered ``grnbench compare`` command. Descriptive and
never tested: it chooses no hypothesis and changes no decision; it reads the Holm decisions of the comparison as they are
and counts, for the pairs among the family's methods, those with both methods, exactly one, or neither in a fixed list
of "scored before" methods. Two lists are counted: the nine registered in section 1 of the record, and those nine plus
``grnboost2_cistarget`` (scored on two set-B datasets by EXP-20261018-LD-1, a correction made on 2026-12-04, item 13 of
section 3). Writes ``blindness_split_<family>.json`` and prints one line per list. Exit code 2 on an input that does not fit.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

PRIMARY = "auprc_ratio_baseline"
# Section 1 of the record (registered): methods with a score on sets A or B before this run.
PRIOR_REGISTERED = frozenset({"pearson_signed", "spearman_signed", "clr", "pearson_motif", "motif_prior",
                              "regdiffusion", "regdiffusion_motif", "grnboost2", "grnboost2_motif"})
# Item 13 of section 3 (2026-12-04): EXP-20261018-LD-1 also scored grnboost2_cistarget (descriptive, baseline ctx0) on
# two set-B datasets, 44941fdb and 4ec57620.
PRIOR_SCORED = PRIOR_REGISTERED | {"grnboost2_cistarget"}
KEYS = ("both", "one", "none")


class SplitError(ValueError):
    """An input that does not fit what ``grnbench compare`` writes."""


def split_pairs(comparison: dict, prior: frozenset[str]) -> dict[str, dict[str, int]]:
    """Per class (``both``, ``one``, ``none`` of the pair's methods in ``prior``): pairs, supported, unresolved."""
    methods = list(comparison.get("methods", []))
    unknown = sorted(prior - set(methods))
    if unknown:
        raise SplitError(f"{', '.join(unknown)} not in the family's methods")
    pairs = comparison.get("pairs", [])
    k = len(methods)
    if len(pairs) != k * (k - 1) // 2:
        raise SplitError(f"{len(pairs)} pairs for {k} methods: the pairs are incomplete or duplicated")
    out = {key: {"pairs": 0, "supported": 0, "unresolved": 0} for key in KEYS}
    seen = set()
    for p in pairs:
        a, b, w = p["a"], p["b"], p.get("winner")
        if a not in methods or b not in methods or a == b or frozenset((a, b)) in seen:
            raise SplitError(f"pair {a}/{b} is not a distinct pair of the family: the pairs are incomplete or duplicated")
        seen.add(frozenset((a, b)))
        if w is not None and w not in (a, b):
            raise SplitError(f"pair {a}/{b} has winner {w!r}, which is neither of them")
        cls = out[KEYS[2 - ((a in prior) + (b in prior))]]
        cls["pairs"] += 1
        cls["supported" if w is not None else "unresolved"] += 1
    return out


def run(compare_dir, out_dir, family: str = PRIMARY) -> list[str]:
    path = Path(compare_dir) / family / "comparison.json"
    if not path.is_file():
        raise SplitError(f"no {family}/comparison.json under {compare_dir}")
    comparison = json.loads(path.read_text(encoding="utf-8"))
    result = {"family": family, "source": f"{family}/comparison.json", "n_methods": len(comparison["methods"]),
              "n_pairs": len(comparison["pairs"]), "classes": "both, one, none = how many methods of the pair are in the list"}
    lines = []
    for name, prior in (("registered_nine", PRIOR_REGISTERED), ("ten", PRIOR_SCORED)):
        split = split_pairs(comparison, prior)
        result[name] = {"methods": sorted(prior), "split": split}
        lines.append(f"{name} ({len(prior)} methods): " + "; ".join(
            f"{k}: {split[k]['supported']} supported of {split[k]['pairs']} pairs" for k in KEYS))
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    with open(out / f"blindness_split_{family}.json", "w", encoding="utf-8", newline="") as fh:
        fh.write(json.dumps(result, indent=2) + "\n")
    return lines


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("compare_dir")
    p.add_argument("--out", required=True)
    p.add_argument("--family", default=PRIMARY)
    a = p.parse_args(argv)
    try:
        lines = run(a.compare_dir, a.out, a.family)
    except (OSError, ValueError, KeyError) as exc:      # SplitError is a ValueError
        print(f"blindness_split: {exc}", file=sys.stderr)
        return 2
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
