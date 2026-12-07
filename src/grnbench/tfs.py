"""Transcription-factor list utilities.

The platform never lets HVG selection silently drop TFs; these helpers load a
TF list and report its coverage in the dataset. DoRothEA fetching is optional
(via ``decoupler``).
"""
from __future__ import annotations

import re
from collections.abc import Iterable, Sequence
from pathlib import Path

import pandas as pd

_TF_COL_HINTS = ("tf", "symbol", "gene", "name", "source")


class TFListError(ValueError):
    pass


class DuplicateGeneNamesError(TFListError):
    """The same gene name appears twice in the expression matrix."""


def resolve_tf_names(
    gene_names: Sequence[object] | Iterable[object],
    tf_names: Iterable[object] | None,
    *,
    species: str | None = None,
) -> list[str]:
    """Resolve requested TFs to the original expression identifiers.

    Matching uses Unicode ``casefold`` so, for example, ``POU5F1`` resolves to
    the expression column ``Pou5f1``.  Returned names retain expression order
    and spelling.  Case-insensitive collisions and explicit TF selections that
    match nothing are errors because either would make the regulator universe
    ambiguous or silently expand it to all genes in legacy adapters.

    ``tf_names=None`` means every expression gene is a candidate regulator.
    ``species`` is the organism of the names when the caller knows it (a prep that mapped
    them): a registered nomenclature snapshot (D-030) then matches the rest through that
    organism's authority, never through one guessed from the names.
    """
    genes = [str(name) for name in gene_names]
    by_fold: dict[str, list[str]] = {}
    for gene in genes:
        by_fold.setdefault(gene.casefold(), []).append(gene)

    seen: set[str] = set()
    duplicated = list(dict.fromkeys(g for g in genes if g in seen or seen.add(g)))
    if duplicated:
        raise DuplicateGeneNamesError(
            f"duplicate gene names ({len(duplicated):,}, e.g. {', '.join(duplicated[:3])}): make var_names "
            "unique (e.g. adata.var_names_make_unique()) or sum the duplicated columns")
    collisions = {fold: names for fold, names in by_fold.items() if len(names) > 1}
    if collisions:
        examples = ", ".join("/".join(names) for names in list(collisions.values())[:3])
        raise TFListError(
            "ambiguous expression identifiers under case-insensitive matching: "
            f"{examples}"
        )

    if tf_names is None:
        return genes
    requested = [str(name).strip() for name in tf_names]
    requested = [name for name in requested if name]
    if not requested:
        raise TFListError("empty TF list: provide at least one regulator identifier")

    mapping = _requested_to_genes(genes, by_fold, requested, species)
    found = set(mapping.values())
    resolved = [gene for gene in genes if gene in found]
    if not resolved:
        raise TFListError(
            f"none of the requested TF identifiers match expression genes: {len(requested):,} TF names "
            f"(e.g. {', '.join(requested[:3])}) against {len(genes):,} genes (e.g. {', '.join(genes[:3])}). "
            "Check the organism and the identifier type (gene symbols or Ensembl IDs) of the data and the list")
    return resolved


def _requested_to_genes(genes: list[str], by_fold: dict[str, list[str]], requested: list[str],
                        species: str | None = None) -> dict[str, str]:
    """Requested TF name -> expression gene: casefold first; with a registered HGNC/MGI snapshot
    (D-030) a name still unmatched is matched through its approved symbol when exactly one
    expression gene shares it (an old TF symbol against data with today's name, or back).
    The authority is ``species``'s when the caller knows it, else the one the genes' Ensembl IDs
    or symbol casing point at (:func:`grnbench.nomenclature.guess_species`)."""
    out = {name: by_fold[name.casefold()][0] for name in requested if name.casefold() in by_fold}
    missing = [name for name in requested if name not in out]
    if not missing:
        return out
    from grnbench import nomenclature as nm
    try:
        nom = nm.get(species or nm.guess_species(genes))
    except nm.NomenclatureError as exc:
        raise TFListError(f"nomenclature snapshot: {exc}") from exc
    if nom is None:
        return out

    def key(name: str) -> str:
        r = nom.resolve(name)
        return (r.target if r.target is not None else name).casefold()
    by_key: dict[str, list[str]] = {}
    for gene in genes:
        by_key.setdefault(key(gene), []).append(gene)
    for name in missing:
        hits = by_key.get(key(name), [])
        if len(hits) == 1:
            out[name] = hits[0]
    return out


def snapshot_tf_matching(gene_names, tf_names, *, species: str | None = None) -> dict | None:
    """What a registered nomenclature snapshot (D-030) did when ``tf_names`` were matched to ``gene_names``.

    A manifest that records the regulator set (``effective_tfs``) records this next to it, so a set that
    differs with ``GRNBENCH_NOMENCLATURE_DIR`` set has its cause on record (LM's review of #108). None when
    the snapshot was not consulted: no snapshot configured, no list, a species without an authority, or
    every name matched by case alone, so a default manifest is unchanged. Otherwise the authority, the
    snapshot's file hashes, how many names case alone did not match, how many the snapshot matched, and
    the first pairs (requested name, expression gene). ``species`` as in :func:`resolve_tf_names`.
    """
    if tf_names is None:
        return None
    genes = [str(name) for name in gene_names]
    by_fold: dict[str, list[str]] = {}
    for gene in genes:
        by_fold.setdefault(gene.casefold(), []).append(gene)
    requested = list(dict.fromkeys(s for s in (str(name).strip() for name in tf_names) if s))
    missing = [name for name in requested if name.casefold() not in by_fold]
    if not missing:
        return None
    from grnbench import nomenclature as nm
    try:
        nom = nm.get(species or nm.guess_species(genes))
    except nm.NomenclatureError as exc:
        raise TFListError(f"nomenclature snapshot: {exc}") from exc
    if nom is None:
        return None
    mapping = _requested_to_genes(genes, by_fold, requested, species)
    through = [[name, mapping[name]] for name in missing if name in mapping]
    return {"authority": nom.authority, "species": nom.species,
            "files": {name: rec["sha256"] for name, rec in nom.provenance["files"].items()},
            "n_not_matched_by_case": len(missing), "n_matched_through_snapshot": len(through),
            "examples": through[:10]}


_HEADER_WORDS = frozenset(_TF_COL_HINTS) | {
    "tfs", "genes", "symbols", "names", "regulator", "regulators", "id", "ids", "factor", "factors",
    "transcription", "ensembl", "hgnc", "mgi", "identifier", "identifiers"}


def _looks_like_header(label: object) -> bool:
    """Whether the first row of a one-column table names the column (TF, gene_symbol, Regulators ...)
    rather than being the first gene symbol."""
    tokens = [t for t in re.split(r"[^a-z0-9]+", str(label).strip().lower()) if t]
    return any(t in _HEADER_WORDS for t in tokens)


def load_tf_list(path: str | Path) -> list[str]:
    """Load TF symbols from ``.txt`` (one per line) or ``.csv``/``.tsv``.

    For tabular input, the first column matching a known alias (tf/symbol/
    gene/name/source, case-insensitive) is used, else the first column. A one-column file whose
    first row is not a header word (a gene symbol such as ``TP53``) is read as header-less.
    Returns uppercase, deduplicated symbols preserving order.
    """
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(p)
    sfx = p.suffix.lower()
    if sfx == ".txt":
        names = p.read_text(encoding="utf-8-sig").splitlines()
    elif sfx in {".csv", ".tsv"}:
        sep = "\t" if sfx == ".tsv" else ","
        df = pd.read_csv(p, sep=sep, dtype=str)
        if len(df.columns) == 1 and not _looks_like_header(df.columns[0]):
            # one column whose first row is a gene symbol, not a name for the column: no header
            df = pd.read_csv(p, sep=sep, dtype=str, header=None)
        col = next((c for c in df.columns if str(c).strip().lower() in _TF_COL_HINTS),
                   df.columns[0])
        names = df[col].dropna().tolist()      # a blank cell is no TF (str(nan) would be 'NAN')
    else:
        raise TFListError(f"Unsupported TF list format '{sfx or '(no extension)'}' ({p.name}): use .txt "
                          "(one symbol per line), .csv or .tsv")
    out: list[str] = []
    for n in names:
        s = str(n).strip().upper()
        if s and not s.startswith("#") and s not in out:
            out.append(s)
    if not out:
        raise TFListError(f"No TF symbols parsed from {p}")
    return out


def match_tfs_in_data(tf_list: list[str], var_names, *, species: str | None = None) -> tuple[list[str], int]:
    """Return (matched TFs present in data, total requested).

    Matching is case-insensitive; human symbols conventionally arrive already
    uppercased by :func:`load_tf_list`. ``species`` as in :func:`resolve_tf_names`.
    """
    genes = [str(name) for name in var_names]
    resolve_tf_names(genes, tf_list, species=species)     # the same refusals (collisions, nothing matched)
    by_fold = {gene.casefold(): [gene] for gene in genes}
    mapping = _requested_to_genes(genes, by_fold, [s for s in (str(tf).strip() for tf in tf_list) if s], species)
    # The requested spelling is kept for the counts reported by preprocessing; the HVG union
    # (``features.select_features``) and inference use ``resolve_tf_names``, which gives the
    # expression spelling, also for a TF matched through the nomenclature snapshot (D-030).
    matched = [str(tf).upper() for tf in tf_list if str(tf).strip() in mapping]
    return matched, len(tf_list)


def decoupler_network(kind: str = "dorothea", organism: str = "human", levels: str = "ABC"):
    """DoRothEA or CollecTRI from decoupler, across its 1.x (``dc.get_*``) and
    2.x (``dc.op.*``) APIs. Returns the decoupler frame (source, target, ...)."""
    try:
        import decoupler as dc
    except ImportError as e:
        raise RuntimeError(
            "decoupler is required for DoRothEA/CollecTRI: "
            "pip install 'grnbench[dorothea]' or pip install decoupler"
        ) from e
    op = getattr(dc, "op", None)
    if kind == "dorothea":
        if op is not None and hasattr(op, "dorothea"):
            return op.dorothea(organism=organism, levels=list(levels or "ABC"))
        return dc.get_dorothea(organism=organism, levels=levels or "ABC")
    if kind == "collectri":
        if op is not None and hasattr(op, "collectri"):
            return op.collectri(organism=organism)
        return dc.get_collectri(organism=organism)
    raise ValueError(f"unknown decoupler network {kind!r}")


def fetch_dorothea(organism: str = "human", levels: str = "ABC"):
    """Fetch DoRothEA regulons via decoupler (optional dependency).

    Returns a DataFrame with columns ``[source(set), target, confidence]``.
    """
    reg = decoupler_network("dorothea", organism=organism, levels=levels)
    cols = {c.lower(): c for c in reg.columns}
    src = cols.get("source") or reg.columns[0]
    tgt = cols.get("target") or reg.columns[1]
    conf = cols.get("confidence") or cols.get("confidence_level")
    out = reg[[src, tgt] + ([conf] if conf else [])].copy()
    out.columns = ["source", "target"] + (["confidence"] if conf else [])
    return out


def fetch_regulator_sources(kind: str, organism: str = "human") -> list[str]:
    """Return the exact regulator symbols exposed by a curated collection.

    The returned list is sorted and deduplicated so it can be snapshotted and
    fingerprinted before preprocessing.  Fetching the collection is never a
    fallback: callers surface provider/network failures to the user.
    """
    if kind == "dorothea":
        network = fetch_dorothea(organism=organism)
    elif kind == "collectri":
        network = decoupler_network("collectri", organism=organism)
    else:
        raise TFListError(f"unknown curated regulator source {kind!r}")
    cols = {str(c).lower(): c for c in network.columns}
    source_col = cols.get("source")
    if source_col is None:
        raise TFListError(f"{kind} did not return a 'source' column")
    names = sorted({str(v).strip() for v in network[source_col] if str(v).strip()})
    if not names:
        raise TFListError(f"{kind} returned no regulator symbols for {organism}")
    return names
