"""Official gene nomenclature: HGNC for human, MGI for mouse (D-030).

Gene names drift. The data, the TF lists, the reference networks and the motif databases each
carry the symbols of their build year, and a gene renamed between them silently drops out of the
overlap. This module maps any of them to the approved symbols of one registered snapshot of the
naming authority's files, offline. Rule order for one name, first match wins:

1. exact approved symbol;
2. case-only difference: the approved spelling;
3. Ensembl gene ID (version and ``_PAR_Y`` suffix stripped): the gene that carries it;
4. previous (withdrawn) symbol: its current symbol;
5. alias or synonym: its current symbol.

A name with more than one candidate is ``ambiguous`` and stays as given. The snapshot is fetched
with ``grnbench nomenclature fetch``; ``snapshot.json`` records each file's sha256 and
:func:`load` refuses a file that changed since it was registered.
"""
from __future__ import annotations

import csv
import functools
import hashlib
import json
import os
import re
import tempfile
import urllib.request
from collections import defaultdict
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

ENV_DIR = "GRNBENCH_NOMENCLATURE_DIR"
SNAPSHOT_FILE = "snapshot.json"
SPECIES = ("human", "mouse")
AUTHORITY = {"human": "HGNC", "mouse": "MGI"}
SOURCES = {
    "human": {"hgnc_complete_set.txt":
              "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"},
    "mouse": {"MRK_List1.rpt": "https://www.informatics.jax.org/downloads/reports/MRK_List1.rpt",
              "MRK_ENSEMBL.rpt": "https://www.informatics.jax.org/downloads/reports/MRK_ENSEMBL.rpt"},
}
LICENCES = {
    "human": "CC0 1.0 (HGNC; citation recommended: Seal et al., Genenames.org: the HGNC resources "
             "in 2023, Nucleic Acids Res.)",
    "mouse": "CC BY 4.0 (MGI; cite Mouse Genome Informatics, The Jackson Laboratory)",
}
RULES = ("approved", "case", "ensembl", "previous", "alias", "ambiguous", "unmapped")
ENSEMBL_GENE_RE = re.compile(r"^(ENS(?:MUS)?G\d{11})(?:\.\d+)?(?:_PAR_Y)?$")
MGI_GENE_TYPES = frozenset({"Gene", "Pseudogene"})
_FILE_SPECIES = {name: species for species, files in SOURCES.items() for name in files}


class NomenclatureError(RuntimeError):
    """The snapshot is missing, incomplete, malformed or changed on disk."""


# ---------------------------------------------------------------- snapshot

def resolve_dir(explicit: str | os.PathLike | None = None) -> Path | None:
    """The snapshot folder: an explicit value, else ``$GRNBENCH_NOMENCLATURE_DIR``, else None."""
    if explicit:
        return Path(explicit)
    env = os.environ.get(ENV_DIR, "").strip()
    return Path(env) if env else None


def snapshot_available(explicit: str | os.PathLike | None = None) -> bool:
    """True when a snapshot folder is configured and holds a ``snapshot.json``."""
    folder = resolve_dir(explicit)
    return folder is not None and (folder / SNAPSHOT_FILE).is_file()


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(out_dir: str | os.PathLike, species: Sequence[str] = SPECIES, opener=None) -> Path:
    """Download the authority files of ``species`` into ``out_dir`` and register them.

    Use a new folder for a new snapshot (for example one per date): overwriting a registered
    snapshot changes the hashes that earlier runs recorded.
    """
    opener = opener or urllib.request.urlopen
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    meta: dict[str, dict] = {}
    for sp_name in species:
        if sp_name not in SOURCES:
            raise NomenclatureError(f"official nomenclature is available for human or mouse, not {sp_name!r}")
        for name, url in SOURCES[sp_name].items():
            fd, tmp = tempfile.mkstemp(dir=out, prefix=f".{name}.", suffix=".part")
            try:
                with os.fdopen(fd, "wb") as fh, opener(url, timeout=120) as resp:
                    for chunk in iter(lambda: resp.read(1 << 20), b""):
                        fh.write(chunk)
                    headers = getattr(resp, "headers", None) or {}
                    meta[name] = {"last_modified": headers.get("Last-Modified")}
                os.replace(tmp, out / name)
            except BaseException:
                Path(tmp).unlink(missing_ok=True)
                raise
    register(out, _meta=meta)
    return out


def register(directory: str | os.PathLike, _meta: dict | None = None) -> Path:
    """Fingerprint the authority files present in ``directory`` into ``snapshot.json``.

    For files fetched elsewhere and copied here (for example onto the cluster).
    """
    folder = Path(directory)
    files = {}
    for name, sp_name in _FILE_SPECIES.items():
        path = folder / name
        if path.is_file():
            files[name] = {"species": sp_name, "url": SOURCES[sp_name][name], "sha256": _sha256(path),
                           "bytes": path.stat().st_size,
                           "last_modified": (_meta or {}).get(name, {}).get("last_modified")}
    if not files:
        raise NomenclatureError(f"no nomenclature file in {folder}; expected one of {sorted(_FILE_SPECIES)}")
    manifest = {"schema": 1, "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                "files": files, "licences": dict(LICENCES)}
    path = folder / SNAPSHOT_FILE
    path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    load.cache_clear()
    return path


@functools.lru_cache(maxsize=8)
def load(directory: str | os.PathLike, species: str) -> "Nomenclature":
    """Parse the registered snapshot for ``species`` after checking every file's sha256."""
    if species not in SOURCES:
        raise NomenclatureError(f"official nomenclature is available for human or mouse, not {species!r}")
    folder = Path(directory)
    manifest_path = folder / SNAPSHOT_FILE
    if not manifest_path.is_file():
        raise NomenclatureError(f"no nomenclature snapshot in {folder}: run `grnbench nomenclature fetch "
                                f"--out {folder}` (or `grnbench nomenclature register` for copied files)")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    recorded = manifest.get("files", {})
    for name in SOURCES[species]:
        if name not in recorded or not (folder / name).is_file():
            raise NomenclatureError(f"{name} is missing from the snapshot in {folder}: "
                                    "run `grnbench nomenclature fetch`")
        if _sha256(folder / name) != recorded[name].get("sha256"):
            raise NomenclatureError(f"{name} changed since it was registered (sha256 differs); fetch a "
                                    "new snapshot into a new folder instead of overwriting one")
    tables = _read_hgnc(folder) if species == "human" else _read_mgi(folder)
    provenance = {"authority": AUTHORITY[species], "species": species, "licence": LICENCES[species],
                  "snapshot_created_utc": manifest.get("created_utc"),
                  "files": {name: {k: recorded[name].get(k) for k in ("sha256", "bytes", "last_modified", "url")}
                            for name in SOURCES[species]}}
    return Nomenclature(species=species, provenance=provenance, **tables)


def guess_species(names: Iterable) -> str:
    """The authority for names whose organism the caller does not know.

    Ensembl gene IDs name it (ENSG human, ENSMUSG mouse) when they are most of the names; they
    are upper case whatever the organism, so they never vote on casing. Otherwise symbol casing:
    human symbols are upper case (TP53), mouse symbols title case (Trp53).
    """
    names = [str(n) for n in names]
    ids = [m.group(1) for m in map(ENSEMBL_GENE_RE.match, (n.strip() for n in names)) if m]
    if ids and 2 * len(ids) > len(names):
        mouse = sum(i.startswith("ENSMUSG") for i in ids)
        return "mouse" if 2 * mouse > len(ids) else "human"
    alpha = [n for n in names if any(c.isalpha() for c in n) and not ENSEMBL_GENE_RE.match(n.strip())]
    if not alpha:
        return "human"
    return "human" if sum(n == n.upper() for n in alpha) / len(alpha) >= 0.5 else "mouse"


# Weights of grnbench.context's organism facts: obs['organism'] 12, Ensembl prefixes 10, symbol casing 4,
# a binomial, taxon id or genome build in the metadata 3; a bare "human"/"mouse" in a text 1 (not confident).
CONFIDENT_WEIGHT = 3


def species_check(adata, species: str, override: str | None = None) -> dict:
    """Compare the organism the data say, before any renaming, with ``species``, whose authority was asked for.

    The evidence is the engine's own organism detection (:func:`grnbench.context.extract_from_adata`):
    the gene identifiers (Ensembl prefixes, symbol casing) and the AnnData metadata (``obs['organism']``,
    a species named in ``uns``). Only confident facts count (weight >= ``CONFIDENT_WEIGHT``). A confident
    fact naming another organism refuses the run (:class:`NomenclatureError`): renaming mouse genes with
    HGNC, or human genes with MGI, would rename them silently and wrongly. ``override`` is the reason to go
    ahead anyway (mouse symbols upper-cased by a pipeline read as human); it is recorded. Returns the
    record for the manifest.
    """
    from grnbench.context import extract_from_adata

    if override is not None and not str(override).strip():
        raise NomenclatureError("override_species_check needs the reason the requested organism is right")
    facts = [f for f in extract_from_adata(adata).evidence("organism") if f.weight >= CONFIDENT_WEIGHT]
    evidence = [{"value": f.value, "source": f.source, "snippet": f.snippet, "weight": f.weight} for f in facts]
    against = [e for e in evidence if e["value"] != species]
    if against and override is None:
        said = "; ".join(f"{e['value']} ({e['source']}: {e['snippet']})" for e in against)
        raise NomenclatureError(
            f"the data name another organism than {species}, whose {AUTHORITY[species]} names were asked for: "
            f"{said}. Pass the organism the data are (--species), or keep the names (--identifier-mapping "
            f"keep). If the data are {species} although they read otherwise (for example mouse symbols "
            "upper-cased by a pipeline), pass --override-species-check REASON; the reason is recorded")
    verdict = "overridden" if against else ("consistent" if evidence else "no confident evidence")
    return {"requested": species, "verdict": verdict, "evidence": evidence,
            "override": None if override is None else str(override).strip()}


def get(species: str | None, directory: str | os.PathLike | None = None) -> "Nomenclature | None":
    """The nomenclature for ``species`` when a snapshot is configured, else None.

    None also for a species without an official nomenclature here (anything but human and
    mouse). A configured but broken snapshot raises :class:`NomenclatureError`.
    """
    folder = resolve_dir(directory)
    if folder is None or species not in SOURCES:
        return None
    return load(folder, species)


# ---------------------------------------------------------------- parsing

def _items(value: str | None) -> list[str]:
    """Pipe-separated list field -> clean items."""
    out = []
    for raw in (value or "").split("|"):
        item = raw.strip().strip('"').strip()
        if item:
            out.append(item)
    return out


def _bare_ensembl(value: str | None) -> str | None:
    m = ENSEMBL_GENE_RE.match((value or "").strip())
    return m.group(1) if m else None


def _freeze(index: dict[str, set[str]]) -> dict[str, tuple[str, ...]]:
    return {k: tuple(sorted(v)) for k, v in index.items()}


def _dict_rows(path: Path, **kw):
    csv.field_size_limit(max(csv.field_size_limit(), 1 << 24))
    fh = open(path, encoding="utf-8", errors="replace", newline="")
    return fh, csv.DictReader(fh, delimiter="\t", **kw)


def _require(reader, path: Path, columns: Iterable[str]) -> None:
    missing = sorted(set(columns) - set(reader.fieldnames or ()))
    if missing:
        raise NomenclatureError(f"{path.name} lacks the columns {missing}: not the expected file layout")


def _read_hgnc(folder: Path) -> dict:
    path = folder / "hgnc_complete_set.txt"
    approved: set[str] = set()
    fold, previous, alias, ensembl = (defaultdict(set) for _ in range(4))
    fh, reader = _dict_rows(path)
    with fh:
        _require(reader, path, ("symbol", "status", "alias_symbol", "prev_symbol", "ensembl_gene_id"))
        for row in reader:
            symbol = (row.get("symbol") or "").strip()
            if (row.get("status") or "").strip() != "Approved" or not symbol:
                continue
            approved.add(symbol)
            fold[symbol.casefold()].add(symbol)
            for old in _items(row.get("prev_symbol")):
                previous[old.casefold()].add(symbol)
            for other in _items(row.get("alias_symbol")):
                alias[other.casefold()].add(symbol)
            gene_id = _bare_ensembl(row.get("ensembl_gene_id"))
            if gene_id:
                ensembl[gene_id].add(symbol)
    return {"approved": frozenset(approved), "fold": _freeze(fold), "previous": _freeze(previous),
            "alias": _freeze(alias), "ensembl": _freeze(ensembl)}


def _read_mgi(folder: Path) -> dict:
    path = folder / "MRK_List1.rpt"
    current_col = "Current Marker Symbol (if withdrawn)"
    synonyms_col = "Marker Synonyms (pipe-separated)"
    approved: set[str] = set()
    fold, previous, alias, ensembl = (defaultdict(set) for _ in range(4))
    withdrawn: list[tuple[str, list[str]]] = []
    fh, reader = _dict_rows(path, quoting=csv.QUOTE_NONE)
    with fh:
        _require(reader, path, ("Marker Symbol", "Status", "Marker Type", synonyms_col, current_col))
        for row in reader:
            symbol = (row.get("Marker Symbol") or "").strip()
            status = (row.get("Status") or "").strip()
            if not symbol:
                continue
            if status == "O" and (row.get("Marker Type") or "").strip() in MGI_GENE_TYPES:
                approved.add(symbol)
                fold[symbol.casefold()].add(symbol)
                for other in _items(row.get(synonyms_col)):
                    alias[other.casefold()].add(symbol)
            elif status == "W":
                current = [c.strip() for c in re.split(r"[|,]", row.get(current_col) or "") if c.strip()]
                withdrawn.append((symbol, current))
    for old, current in withdrawn:
        for symbol in current:
            if symbol in approved:
                previous[old.casefold()].add(symbol)
    with open(folder / "MRK_ENSEMBL.rpt", encoding="utf-8", errors="replace", newline="") as fh:
        for row in csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
            if len(row) > 5 and row[1].strip() in approved:
                gene_id = _bare_ensembl(row[5])
                if gene_id:
                    ensembl[gene_id].add(row[1].strip())
    return {"approved": frozenset(approved), "fold": _freeze(fold), "previous": _freeze(previous),
            "alias": _freeze(alias), "ensembl": _freeze(ensembl)}


# ---------------------------------------------------------------- mapping

@dataclass(frozen=True)
class Resolution:
    """What one name becomes: ``target`` is None when it stays as given."""
    name: str
    target: str | None
    rule: str
    candidates: tuple[str, ...] = ()


@dataclass
class Harmonized:
    """Feature-safe renaming of a name list (see :meth:`Nomenclature.harmonize`)."""
    names: list[str]
    groups: dict[str, list[int]]
    audit: dict


def _pick(name: str, candidates: tuple[str, ...], rule: str) -> Resolution:
    if not candidates:
        return Resolution(name, None, "unmapped")
    if len(candidates) == 1:
        return Resolution(name, candidates[0], rule, candidates)
    return Resolution(name, None, "ambiguous", candidates)


@dataclass(frozen=True, eq=False)
class Nomenclature:
    """Approved symbols of one authority, with the indexes the rules need."""
    species: str
    provenance: dict
    approved: frozenset
    fold: dict = field(repr=False)
    previous: dict = field(repr=False)
    alias: dict = field(repr=False)
    ensembl: dict = field(repr=False)

    @property
    def authority(self) -> str:
        return AUTHORITY[self.species]

    @property
    def approved_count(self) -> int:
        return len(self.approved)

    def resolve(self, name) -> Resolution:
        """Apply the rule order to one name."""
        text = "" if name is None else str(name)
        stripped = text.strip()
        if not stripped:
            return Resolution(text, None, "unmapped")
        gene_id = _bare_ensembl(stripped)
        if gene_id is not None:
            return _pick(text, self.ensembl.get(gene_id, ()), "ensembl")
        if stripped in self.approved:
            return Resolution(text, stripped, "approved")
        key = stripped.casefold()
        for rule, index in (("case", self.fold), ("previous", self.previous), ("alias", self.alias)):
            if key in index:
                return _pick(text, index[key], rule)
        return Resolution(text, None, "unmapped")

    def _audit(self) -> dict:
        return {"authority": self.authority, "species": self.species}

    def harmonize(self, names: Iterable, rules: Iterable[str] | None = None) -> Harmonized:
        """Feature-safe renaming for an expression matrix's genes.

        A rename never lands on a name already present, and two names never share a target,
        except Ensembl IDs of one gene: those are renamed together and listed in ``groups`` so
        the caller sums them (as D-027 sums exact duplicates). Everything else stays as given.
        ``rules`` limits which rules may rename (``{"ensembl"}`` maps IDs only); every name is
        still resolved and counted.
        """
        allowed = None if rules is None else set(rules)
        names = ["" if n is None else str(n) for n in names]
        res = [self.resolve(n) for n in names]
        counts = dict.fromkeys(RULES, 0)
        for r in res:
            counts[r.rule] += 1
        present = set(names)
        blocked: dict[int, str] = {}
        by_target: dict[str, list[int]] = {}
        for i, r in enumerate(res):
            if r.target is None or r.target == names[i] or (allowed is not None and r.rule not in allowed):
                continue
            if r.target in present:
                blocked[i] = "target already present"
            else:
                by_target.setdefault(r.target, []).append(i)
        applied: set[int] = set()
        groups: dict[str, list[int]] = {}
        merged = []
        for target, idx in by_target.items():
            if len(idx) == 1:
                applied.add(idx[0])
            elif all(res[i].rule == "ensembl" for i in idx):
                applied.update(idx)
                groups[target] = idx
                merged.append({"to": target, "from": [names[i] for i in idx]})
            else:
                for i in idx:
                    blocked[i] = "several names share this target"
        out = [res[i].target if i in applied else names[i] for i in range(len(names))]
        audit = {**self._audit(), "n_names": len(names), "counts": counts,
                 "rules_applied": "all" if allowed is None else sorted(allowed),
                 "n_renamed": len(applied), "n_blocked": len(blocked),
                 "renamed": [{"from": names[i], "to": res[i].target, "rule": res[i].rule} for i in sorted(applied)],
                 "blocked": [{"from": names[i], "to": res[i].target, "rule": res[i].rule, "reason": blocked[i]}
                             for i in sorted(blocked)],
                 "ambiguous": [{"name": r.name, "candidates": list(r.candidates)} for r in res
                               if r.rule == "ambiguous"],
                 "merged": merged,
                 "unmapped_examples": [r.name for r in res if r.rule == "unmapped"][:20]}
        return Harmonized(out, groups, audit)

    def _converge(self, names: list[str], keep: Iterable = ()) -> tuple[dict[str, str], dict, list, list, list]:
        """Map distinct names one by one (convergence mode): name -> new name.

        ``keep``: names the data carry as given although this snapshot would rename them, i.e. the
        renames the matrix blocked (``harmonize(...).audit["blocked"]``). A name equal to one of
        them up to case stays as given, as the data keep it: converging it would point at a symbol
        the data do not carry and lose the match. Comparisons downstream ignore case, as here.
        """
        held = {str(k).casefold() for k in keep}
        mapping, renamed, ambiguous, kept = {}, [], [], []
        counts = dict.fromkeys(RULES, 0)
        for name in dict.fromkeys(names):
            r = self.resolve(name)
            counts[r.rule] += 1
            if name.casefold() in held:
                mapping[name] = name
                if r.target is not None and r.target != name:
                    kept.append({"name": name, "official": r.target})
                continue
            mapping[name] = r.target if r.target is not None else name
            if r.target is not None and r.target != name:
                renamed.append({"from": name, "to": r.target, "rule": r.rule})
            elif r.rule == "ambiguous":
                ambiguous.append({"name": name, "candidates": list(r.candidates)})
        return mapping, counts, renamed, ambiguous, kept

    def harmonize_list(self, names: Iterable, keep: Iterable = ()) -> tuple[list[str], dict]:
        """Convergence for a TF list: map every name, then drop later duplicates.

        ``keep``: the names the data's matrix kept although the snapshot would rename them (see
        :meth:`_converge`); they stay as given.
        """
        names = ["" if n is None else str(n) for n in names]
        mapping, counts, renamed, ambiguous, kept = self._converge(names, keep)
        out = list(dict.fromkeys(mapping[n] for n in names))
        audit = {**self._audit(), "n_in": len(names), "n_out": len(out), "counts": counts,
                 "n_renamed": len(renamed), "n_duplicates_dropped": len(names) - len(out),
                 "renamed": renamed, "ambiguous": ambiguous,
                 "n_kept_as_in_data": len(kept), "kept_as_in_data": kept}
        return out, audit

    def harmonize_edges(self, df: pd.DataFrame, columns: tuple[str, str] = ("source", "target"),
                        keep: Iterable = ()) -> tuple[pd.DataFrame, dict]:
        """Convergence for a network: map both columns, then drop duplicate edges (first kept).

        ``keep`` as in :meth:`harmonize_list`.
        """
        src, tgt = columns
        names = [str(v) for v in pd.concat([df[src], df[tgt]], ignore_index=True)]
        mapping, counts, renamed, ambiguous, kept = self._converge(names, keep)
        out = df.copy()
        out[src] = [mapping[str(v)] for v in out[src]]
        out[tgt] = [mapping[str(v)] for v in out[tgt]]
        out = out.drop_duplicates(subset=[src, tgt], keep="first").reset_index(drop=True)
        audit = {**self._audit(), "n_edges_in": len(df), "n_edges_out": len(out),
                 "n_duplicate_edges_dropped": len(df) - len(out), "n_names": sum(counts.values()),
                 "counts": counts, "n_renamed": len(renamed), "renamed": renamed, "ambiguous": ambiguous,
                 "n_kept_as_in_data": len(kept), "kept_as_in_data": kept}
        return out, audit

    def apply_to_adata(self, adata, rules: Iterable[str] | None = None):
        """Rename an AnnData's genes (feature-safe) and sum Ensembl IDs of one gene.

        Returns a new object and the audit; the input is not modified. X and every layer are
        summed over a merged group; ``varm`` cannot be summed and is dropped when a group exists.
        ``var['nomenclature_source']`` keeps the original name(s). ``rules`` as in :meth:`harmonize`.
        """
        original = [str(v) for v in adata.var_names]
        h = self.harmonize(original, rules=rules)
        audit = dict(h.audit)
        n = len(original)
        head = list(range(n))
        for idx in h.groups.values():
            for i in idx:
                head[i] = idx[0]
        keep = [i for i in range(n) if head[i] == i]
        source = ["|".join(original[j] for j in h.groups[h.names[i]]) if h.names[i] in h.groups
                  and h.groups[h.names[i]][0] == i else original[i] for i in keep]
        if not h.groups:
            out = adata.copy()
        else:
            column = {old: new for new, old in enumerate(keep)}
            out = adata[:, keep].copy()
            out.X = _sum_columns(adata.X, head, column, len(keep))
            for key in list(adata.layers.keys()):
                out.layers[key] = _sum_columns(adata.layers[key], head, column, len(keep))
            if len(adata.varm.keys()):
                audit["dropped"] = [f"varm/{k}" for k in adata.varm.keys()]
                for key in list(out.varm.keys()):
                    del out.varm[key]
        out.var_names = pd.Index([h.names[i] for i in keep])
        out.var["nomenclature_source"] = source
        return out, audit

    def id_symbol_table(self) -> pd.DataFrame:
        """Unique Ensembl ID -> approved symbol pairs, the two-column table D-027 accepts."""
        rows = sorted((gene_id, symbols[0]) for gene_id, symbols in self.ensembl.items() if len(symbols) == 1)
        return pd.DataFrame(rows, columns=["id", "symbol"])


def _sum_columns(matrix, head: list[int], column: dict[int, int], n_out: int):
    """Sum the columns of ``matrix`` that share a head; keeps sparsity and dtype."""
    n = len(head)
    dtype = matrix.dtype
    agg = sp.csr_matrix((np.ones(n, dtype=dtype), (np.arange(n), [column[head[i]] for i in range(n)])),
                        shape=(n, n_out))
    if sp.issparse(matrix):
        out = (matrix @ agg).asformat(matrix.format)
    else:
        out = np.asarray((agg.T @ np.asarray(matrix).T).T)
    return out.astype(dtype, copy=False)


def blocked_names(audit: dict | None) -> list[str]:
    """The names a matrix kept although the snapshot would rename them, from a :meth:`harmonize`
    audit or the ``matrix`` record of a prep manifest (``compact`` keeps the full list)."""
    return [b["from"] for b in (audit or {}).get("blocked", [])]


def converge_pairs(pairs, nom: Nomenclature, keep: Iterable = ()) -> tuple[set, dict]:
    """(source, target) pairs renamed through ``nom`` (convergence mode), with the audit.

    ``keep``: the names the data's matrix kept although the snapshot would rename them
    (:func:`blocked_names`); they stay as given, so no pair loses the data it matched.
    """
    edges = pd.DataFrame(sorted(map(tuple, pairs)), columns=["source", "target"])
    edges, audit = nom.harmonize_edges(edges, keep=keep)
    return set(zip(edges["source"], edges["target"])), audit


def converge_like_prep(pairs, prep_manifest: dict | None, directory: str | os.PathLike | None = None
                       ) -> tuple[set, dict | None]:
    """Reference pairs renamed through the snapshot a prep used, when that prep gave the data official
    names (D-030); unchanged (record None) when it kept them.

    Raises :class:`NomenclatureError` when the snapshot is not configured or is not the one the prep
    recorded: scoring renamed data against an unconverged reference silently misses every renamed gene.
    """
    rec = (prep_manifest or {}).get("nomenclature") or {}
    if rec.get("choice") != "official_symbols":
        return set(map(tuple, pairs)), None
    nom = get(rec.get("species"), directory)
    if nom is None:
        raise NomenclatureError(f"prep gave the data official {rec['snapshot']['authority']} names: the reference "
                                f"must take them from the same snapshot - set {ENV_DIR} or pass --nomenclature DIR")
    used = {k: v["sha256"] for k, v in rec["snapshot"]["files"].items()}
    here = {k: v["sha256"] for k, v in nom.provenance["files"].items()}
    if used != here:
        raise NomenclatureError("the configured nomenclature snapshot is not the one prep used (sha256 differs): "
                                "point it at the snapshot recorded in the prep manifest")
    # names the prep's matrix kept although the snapshot would rename them stay as the data carry them
    out, audit = converge_pairs(pairs, nom, keep=blocked_names(rec.get("matrix")))
    return out, {"authority": nom.authority, "files": here,
                 "pairs": {k: audit[k] for k in ("n_edges_in", "n_edges_out", "n_renamed", "counts", "renamed",
                                                 "n_kept_as_in_data", "kept_as_in_data")}}


def compact(audit: dict, examples: int = 20) -> dict:
    """The audit for a run manifest: every count, every name that was not a plain ID lookup.

    Renames by the ``ensembl`` rule are deterministic given the snapshot and can number tens of
    thousands, so only their count and a few examples are kept here; the full audit is written
    next to the manifest.
    """
    out = {k: v for k, v in audit.items() if k not in ("renamed", "unmapped_examples")}
    renamed = audit.get("renamed", [])
    out["renamed"] = [r for r in renamed if r["rule"] != "ensembl"]
    by_id = [r for r in renamed if r["rule"] == "ensembl"]
    out["n_renamed_from_ensembl"] = len(by_id)
    out["renamed_from_ensembl_examples"] = by_id[:examples]
    out["unmapped_examples"] = list(audit.get("unmapped_examples", []))[:examples]
    return out


def summary(audit: dict) -> str:
    """One line for warnings and reports, from a harmonize/apply_to_adata audit."""
    counts = audit.get("counts", {})
    how = ", ".join(f"{k} {counts[k]}" for k in ("case", "ensembl", "previous", "alias") if counts.get(k))
    parts = [f"{audit.get('authority', '?')}: {audit.get('n_renamed', 0)} renamed" + (f" ({how})" if how else "")]
    if counts.get("ambiguous"):
        parts.append(f"{counts['ambiguous']} ambiguous kept")
    if audit.get("n_blocked"):
        parts.append(f"{audit['n_blocked']} renames not applied (would collide)")
    if audit.get("merged"):
        parts.append(f"{len(audit['merged'])} genes summed from several Ensembl IDs")
    if counts.get("unmapped"):
        parts.append(f"{counts['unmapped']} not in the official list, kept")
    return "; ".join(parts)
