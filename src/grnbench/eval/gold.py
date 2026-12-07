"""Gold-standard loading for GRN evaluation.

Two sources:
- a local file (``.tsv``/``.csv``/``.txt``, optionally ``.gz``) with regulator/target columns
  (header aliases matched case-insensitively), UTF-8 encoded;
- DoRothEA via decoupler (optional dependency), spec format ``dorothea<levels>``
  e.g. ``dorotheaABC`` (confidence A, B and C).
"""
from __future__ import annotations

import gzip
import re
import warnings
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

# "Gene1,Gene2" is the BEELINE convention and, through it, the de-facto format of
# most published GRN ground truths (ChIP-seq, STRING and lof/gof networks alike).
# Accepting "gene2" as a target while omitting "gene1" as a source made every one
# of them unreadable, which is how this asymmetry was found.
_COL_ALIASES = {
    "source": {"source", "regulator", "tf", "tf1", "gene1", "g1", "from",
               "transcription_factor", "regulator_symbol"},
    "target": {"target", "target_gene", "gene2", "g2", "to", "target_symbol"},
    "confidence": {"confidence", "confidence_level", "grade"},
}
_EXCEL_SUFFIXES = (".xlsx", ".xlsm", ".xls", ".ods")
_SEPARATORS = ((";", "';'"), ("\t", "tab"), (",", "','"), ("|", "'|'"))


@dataclass(frozen=True)
class GoldStandard:
    """A reference network.

    ``dropped_rows`` counts the file rows that had no usable regulator or no usable target; ``notes`` holds the
    same facts (and any other change made while reading) as sentences, which were also raised as warnings.
    """
    name: str
    pairs: frozenset[tuple[str, str]]
    origin: str
    dropped_rows: int = 0
    notes: tuple[str, ...] = ()

    def __len__(self) -> int:
        return len(self.pairs)


def _canon(col: str) -> str | None:
    c = str(col).strip().lower()
    for canon, aliases in _COL_ALIASES.items():
        if c in aliases:
            return canon
    return None


def load_gold(spec: str) -> GoldStandard:
    """Load a gold standard from a path or a ``dorothea<levels>`` spec."""
    candidate = Path(spec)
    if candidate.exists():
        return _load_file(candidate)
    low = spec.lower()
    if low.startswith("dorothea"):
        return _load_dorothea(levels=spec[len("dorothea"):])
    raise FileNotFoundError(
        f"gold standard '{spec}': not a file and not a dorothea* spec"
    )


def _not_utf8(p: Path) -> ValueError:
    return ValueError(f"{p.name} is not UTF-8 text (it may be UTF-16 or Windows-1252, for example saved from Excel); "
                      "save it as UTF-8 (in Excel: Save As, CSV UTF-8) and try again")


def _check_encoding(p: Path, gz: bool) -> None:
    """Catch UTF-16, with or without a byte order mark, before pandas decodes it as UTF-8 full of NUL bytes."""
    try:
        with (gzip.open(p, "rb") if gz else open(p, "rb")) as fh:
            head = fh.read(4096)
    except (OSError, EOFError) as exc:
        raise ValueError(f"{p.name} cannot be read ({exc}); check that it is a plain CSV or TSV table") from exc
    if b"\x00" in head:           # any UTF-16 or UTF-32 table: its ASCII header has NUL bytes, a UTF-8 table never does
        raise _not_utf8(p)




def _role_columns(df: pd.DataFrame) -> dict[str, list[str]]:
    """Columns of the table by role. A header repeated in the file arrives as ``name.1`` and counts as ``name``."""
    names = [str(c) for c in df.columns]
    found: dict[str, list[str]] = {}
    for col in names:
        repeated = re.fullmatch(r"(.+)\.(\d+)", col)
        base = repeated.group(1) if repeated and repeated.group(1) in names else col
        canon = _canon(base)
        if canon:
            found.setdefault(canon, []).append(col)
    return found


def _load_file(p: Path) -> GoldStandard:
    if p.name.lower().endswith(_EXCEL_SUFFIXES):
        raise ValueError(f"{p.name} is an Excel workbook; in Excel use Save As and choose CSV UTF-8 or Text (tab "
                         "delimited), then give grnbench that CSV or TSV file")
    # decide the separator on the name with any .gz stripped, so "net.csv.gz" is
    # read as CSV rather than silently parsed as one wide tab-separated column
    gz = p.name.lower().endswith(".gz")
    stem = p.name[:-3] if gz else p.name
    sep = "\t" if stem.lower().endswith((".tsv", ".txt")) else ","
    _check_encoding(p, gz)
    try:
        # strings throughout (numeric identifiers stay 7157, not 7157.0); a gene called NA or None is a name,
        # not a missing cell
        df = pd.read_csv(p, sep=sep, dtype=str, keep_default_na=False, encoding="utf-8-sig")
    except UnicodeDecodeError as exc:
        raise _not_utf8(p) from exc
    except pd.errors.EmptyDataError as exc:
        raise ValueError(f"{p.name} is empty: it has no header row and no edges") from exc
    except pd.errors.ParserError as exc:
        raise ValueError(f"{p.name} cannot be read as a table ({exc}); check that every row has the same "
                         "number of fields") from exc
    mapping = _role_columns(df)
    if "source" not in mapping or "target" not in mapping:
        if len(df.columns) == 1:
            header = str(df.columns[0])
            for char, label in _SEPARATORS:
                if char in header and char != sep:
                    read_as = "tab" if sep == "\t" else "','"
                    raise ValueError(f"{p.name} looks {label}-separated but was read as {read_as}-separated; save it "
                                     "with commas (.csv) or tabs (.tsv) between the columns")
        raise ValueError(
            f"{p.name}: need regulator + target columns "
            f"(accepted names: {sorted(_COL_ALIASES['source'])} / "
            f"{sorted(_COL_ALIASES['target'])}); found {list(df.columns)}"
        )
    for role, label in (("source", "regulator"), ("target", "target")):
        if len(mapping[role]) > 1:
            raise ValueError(f"{p.name}: more than one column could be the {label} "
                             f"({', '.join(mapping[role])} all map to '{role}'); keep only one")
    raw = {role: df[mapping[role][0]].astype(str) for role in ("source", "target")}
    clean = {role: values.str.strip() for role, values in raw.items()}
    empty = {role: values == "" for role, values in clean.items()}
    if (empty["source"] ^ empty["target"]).any():
        raise ValueError(f"{p.name}: empty gene identifier in the regulator/target columns")
    keep = ~(empty["source"] & empty["target"])                  # a line with no names at all (a trailing tab)
    dropped = int((~keep).sum())
    padded = int((((raw["source"] != clean["source"]) | (raw["target"] != clean["target"])) & keep).sum())
    pairs = frozenset(zip(clean["source"][keep], clean["target"][keep]))
    notes: list[str] = []
    if dropped:
        notes.append(f"{p.name}: {dropped} {'row' if dropped == 1 else 'rows'} without any gene name "
                     f"{'was' if dropped == 1 else 'were'} skipped")
    if padded:
        notes.append(f"{p.name}: spaces around the gene names of {padded} {'row' if padded == 1 else 'rows'} "
                     "were removed")
    for note in notes:
        warnings.warn(note, UserWarning, stacklevel=3)
    return GoldStandard(name=p.stem, pairs=pairs, origin=str(p), dropped_rows=dropped, notes=tuple(notes))


def _load_dorothea(levels: str = "ABC") -> GoldStandard:
    from grnbench.tfs import decoupler_network
    reg = decoupler_network("dorothea", organism="human", levels=levels or "ABC")
    cols = {c.lower(): c for c in reg.columns}
    src = cols.get("source", reg.columns[0])
    tgt = cols.get("target", reg.columns[1])
    pairs = frozenset(zip(reg[src].astype(str), reg[tgt].astype(str)))
    return GoldStandard(name=f"dorothea{levels}", pairs=pairs,
                        origin=f"decoupler dorothea(levels={levels!r})")


def coverage_report(edges_files: dict[str, pd.DataFrame], gold: GoldStandard,
                    case_sensitive: bool = False) -> dict:
    """How much of the gold can each method's candidate space even see?

    Case-folded by default, for the same reason scoring is: an expression matrix
    in MGI case against an upper-case ChIP-seq network reports "0 / 64557 gold
    reachable", which reads as a genuinely tiny candidate space rather than the
    identifier mismatch it actually is.
    """
    def norm(s: str) -> str:
        return s if case_sensitive else str(s).upper()

    report = {}
    gold_pairs = {(norm(s), norm(t)) for s, t in gold.pairs}
    gold_sources = {s for s, _ in gold_pairs}
    for name, edges in edges_files.items():
        candidates = {(norm(s), norm(t))
                      for s, t in zip(edges["source"], edges["target"])}
        report[name] = {
            "gold_pairs": len(gold),
            "gold_reachable": len(gold_pairs & candidates),
            "tf_coverage_in_data": len({s for s, _ in candidates} & gold_sources),
        }
    return report
