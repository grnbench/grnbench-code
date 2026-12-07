"""Dataset context: what the data are, read from every place that says so.

Sources, in the order they are consulted:

* the **matrix** itself (gene identifiers -> organism, Ensembl prefixes);
* the AnnData **metadata** (``uns`` text, CELLxGENE-style ``obs`` columns
  such as ``assay``/``organism``/``tissue``, batch/donor/cell-type columns; a
  curated species field, ``organism``/``organism_ontology_term_id`` in ``uns``
  or ``obs``, decides only when it can be verified (an NCBITaxon id or a name of
  the species table): then it is the organism, never outvoted, D-036);
* **README-like files** shipped next to the data (README*, *.md, *.txt, ...);
* **download pages** (GEO, Zenodo, CELLxGENE, any URL the user gives).

Extraction is rule-based and deterministic on purpose: the same inputs always
give the same context, and every fact keeps the source and the text snippet
it came from so the user can check it. Facts are weighted votes; when sources
disagree the conflict is reported instead of silently resolved.
"""
from __future__ import annotations

import html
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path
from urllib.parse import parse_qs, urlparse
from urllib.request import Request, urlopen

import pandas as pd

from grnbench.hygiene import _LABEL_MISSING_TOKENS, label_strings

MAX_TEXT_BYTES = 1_000_000
MAX_README_FILES = 12
README_PATTERNS = ("README*", "readme*", "*.md", "*.rst", "*.txt", "*.json", "*.yaml", "*.yml")
_SKIP_NAMES = {"desktop.ini"}

# (regex, value, weight). Species binomials, taxon ids and genome builds are
# strong evidence; the bare words "human"/"mouse" also appear in passing
# ("human disease", "mouse model of"), so they vote weakly.
_ORGANISM_RULES = [
    (r"\bhomo sapiens\b|ncbitaxon:9606|\bhg19\b|\bhg38\b|\bgrch3[78]\b", "human", 3),
    (r"\bhuman\b", "human", 1),
    (r"\bmus musculus\b|ncbitaxon:10090|\bmm10\b|\bmm39\b|\bgrcm3[89]\b", "mouse", 3),
    (r"\bmouse\b|\bmice\b|\bmurine\b", "mouse", 1),
]
# (regex, platform, technology). "umi" = molecule counts from a droplet/UMI
# protocol; "full_length" = read counts from plate-based full-length protocols.
_PLATFORM_RULES = [
    (r"10x genomics|\bchromium\b|\b10x\b", "10x Chromium", "umi"),
    (r"drop-?seq", "Drop-seq", "umi"),
    (r"\bindrops?\b", "inDrop", "umi"),
    (r"\bcel-?seq2?\b", "CEL-seq", "umi"),
    (r"\bmars-?seq2?\b", "MARS-seq", "umi"),
    (r"\bseq-?well\b", "Seq-Well", "umi"),
    (r"\bsplit-?seq\b", "SPLiT-seq", "umi"),
    (r"\bsci-rna-seq3?\b", "sci-RNA-seq", "umi"),
    (r"smart-?seq ?3", "Smart-seq3", "full_length"),
    (r"smart-?seq ?2|smart-?seq\b|\bsmarter\b", "Smart-seq2", "full_length"),
    (r"fluidigm c1", "Fluidigm C1", "full_length"),
]
_TECHNOLOGY_RULES = [
    (r"\bumis?\b|unique molecular identifier", "umi"),
    (r"full[- ]length", "full_length"),
]
_VALUE_TYPE_RULES = [
    (r"raw (?:umi )?counts?|unnormali[sz]ed|umi counts|count matri(?:x|ces)|read counts", "raw_counts"),
    (r"\btpm\b|\bfpkm\b|\brpkm\b|log[- ]?normali[sz]ed|\blog2?\s*\(|normali[sz]ed (?:expression|data|counts|values)",
     "normalized"),
]
_ACCESSION_RULES = [
    r"\b(GSE\d{3,})\b", r"\b(E-MTAB-\d+)\b", r"\b(PRJNA\d+)\b", r"\b(SRP\d{4,})\b",
    r"\b(10\.5281/zenodo\.\d+)\b",
]
_FLAG_RULES = {
    "time_course": r"time[- ]?course|pseudo-?time|differentiation|time[- ]points?|trajector",
    "perturbation": r"perturb-?seq|\bcrispr\b|knock-?out|knock-?down|\bsgrnas?\b",
}
_TISSUE_RE = re.compile(r"\btissue\s*[:=]\s*([A-Za-z][^\n;,|\t]{1,60})", re.IGNORECASE)
_N_CELLS_RE = re.compile(r"\b(\d{1,3}(?:,\d{3})+|\d{3,7})\s+(?:single[- ])?(?:cells|nuclei)\b",
                         re.IGNORECASE)

_CELL_TYPE_COL_RE = re.compile(r"cell_?type|celltype|cell_ontology|annotation|cluster|leiden|louvain",
                               re.IGNORECASE)
_DONOR_COL_RE = re.compile(r"donor|patient|individual|subject", re.IGNORECASE)
# CELLxGENE-schema obs columns whose (majority) value is descriptive text.
_TEXT_OBS_COLS = ("assay", "organism", "tissue", "suspension_type", "development_stage")


@dataclass
class Fact:
    key: str
    value: str
    source: str
    snippet: str = ""
    weight: int = 1


@dataclass
class DatasetContext:
    facts: list[Fact] = field(default_factory=list)
    sources_read: list[str] = field(default_factory=list)
    sources_failed: list[dict] = field(default_factory=list)
    # The label as written for a value stored in lower case ({(key, value): label}), for a reader that needs the
    # case: the high-mito tissue matcher splits camelCase words (#161). The label kept is the one seen with the
    # highest weight (its strongest evidence), the first seen on a tie, so uns read before obs cannot hide the
    # curated obs label. Not in ``to_dict``.
    spellings: dict = field(default_factory=dict)
    # {(key, value): {label: highest weight it was seen with}}, labels in the order first seen.
    spelling_weights: dict = field(default_factory=dict)

    def add(self, key, value, source, snippet="", weight=1) -> None:
        self.facts.append(Fact(key, str(value), source, snippet.strip(), int(weight)))

    def votes(self, key: str) -> dict[str, int]:
        out: dict[str, int] = {}
        for f in self.facts:
            if f.key == key:
                out[f.value] = out.get(f.value, 0) + f.weight
        return out

    def get(self, key: str) -> str | None:
        """Highest-weighted value; ties go to the value seen first. The organism follows ``resolve_organism``
        (D-036): verified curated species fields decide, never outvoted (``votes`` still lists every source)."""
        if key == "organism":
            return resolve_organism(self)[0]
        facts = self.evidence(key)
        votes: dict[str, int] = {}
        for f in facts:
            votes[f.value] = votes.get(f.value, 0) + f.weight
        return max(votes, key=votes.get) if votes else None

    def all(self, key: str) -> list[str]:
        return list(self.votes(key))

    def evidence(self, key: str) -> list[Fact]:
        return [f for f in self.facts if f.key == key]

    def conflicts(self) -> dict[str, dict[str, int]]:
        single = {"organism", "technology", "value_type"}
        return {k: v for k in single if len(v := self.votes(k)) > 1}

    def spelling(self, key: str, value: str | None) -> str:
        """The label as written behind a value stored in lower case, else the value itself ("" for None)."""
        return self.spellings.get((key, value), value or "")

    def add_lower(self, key, label, source, snippet="", weight=1) -> None:
        """``add`` the label in lower case (as stored and shown) and remember how it was written: the spelling with
        the highest weight, the first seen on a tie."""
        label, weight = str(label), int(weight)
        self.add(key, label.lower(), source, snippet, weight)
        seen = self.spelling_weights.setdefault((key, label.lower()), {})
        seen[label] = max(seen.get(label, weight), weight)
        self.spellings[(key, label.lower())] = max(seen, key=seen.get)   # max keeps the first of equal weights

    def summary(self) -> dict:
        keys = ("organism", "technology", "platform", "value_type", "tissue",
                "cell_type_key", "batch_key", "donor_key", "time_course",
                "perturbation", "n_cells_declared")
        out = {k: self.get(k) for k in keys}
        out["accessions"] = self.all("accession")
        return out

    def to_dict(self) -> dict:
        return {"summary": self.summary(), "conflicts": self.conflicts(),
                "facts": [asdict(f) for f in self.facts],
                "sources_read": list(self.sources_read),
                "sources_failed": list(self.sources_failed)}


def _snippet(text: str, m: re.Match, pad: int = 60) -> str:
    a, b = max(0, m.start() - pad), min(len(text), m.end() + pad)
    return " ".join(text[a:b].split())


def extract_from_text(text: str, source: str, ctx: DatasetContext | None = None) -> DatasetContext:
    """Add every rule match in ``text`` to ``ctx`` (created when None)."""
    ctx = ctx if ctx is not None else DatasetContext()
    if not text:
        return ctx
    for pattern, value, weight in _ORGANISM_RULES:
        for m in re.finditer(pattern, text, re.I):
            ctx.add("organism", value, source, _snippet(text, m), weight)
    for pattern, platform, tech in _PLATFORM_RULES:
        m = re.search(pattern, text, re.I)
        if m:
            ctx.add("platform", platform, source, _snippet(text, m), 2)
            ctx.add("technology", tech, source, _snippet(text, m), 2)
    for pattern, tech in _TECHNOLOGY_RULES:
        m = re.search(pattern, text, re.I)
        if m:
            ctx.add("technology", tech, source, _snippet(text, m), 1)
    for pattern, value in _VALUE_TYPE_RULES:
        m = re.search(pattern, text, re.I)
        if m:
            ctx.add("value_type", value, source, _snippet(text, m), 1)
    seen = set()
    for pattern in _ACCESSION_RULES:
        for m in re.finditer(pattern, text, re.IGNORECASE):
            acc = m.group(1).upper() if not m.group(1).startswith("10.") else m.group(1)
            if acc not in seen:
                seen.add(acc)
                ctx.add("accession", acc, source, _snippet(text, m))
    for key, pattern in _FLAG_RULES.items():
        m = re.search(pattern, text, re.I)
        if m:
            ctx.add(key, "yes", source, _snippet(text, m))
    for m in _TISSUE_RE.finditer(text):
        ctx.add_lower("tissue", m.group(1).strip(), source, _snippet(text, m), 2)
    for m in _N_CELLS_RE.finditer(text):
        ctx.add("n_cells_declared", m.group(1).replace(",", ""), source, _snippet(text, m))
    return ctx


def species_label(text: str) -> str:
    """'human' / 'mouse' for those two, else the lower-case binomial (e.g. 'macaca mulatta')."""
    low = " ".join(str(text).lower().split())
    if "homo sapiens" in low or low in {"human", "ncbitaxon:9606"}:
        return "human"
    if "mus musculus" in low or low in {"mouse", "ncbitaxon:10090"}:
        return "mouse"
    return low


_CASING_SNIPPET = "gene symbol casing looks {}"

# Curated species fields (D-036): CELLxGENE schema 6+ keeps them in uns, earlier schemas in obs. A value decides
# only when grnbench can verify it: a valid NCBITaxon id, or a species name of the table below. Agreeing verified
# fields are the organism (`resolve_organism`); gene-name casing (4), gene-id prefixes (10) and free text never
# outvote them, their weight only shows in the votes. Anything else does not decide (see `organism_value`).
CURATED_WEIGHT = 12
ORGANISM_FIELDS = ("organism", "organism_ontology_term_id")
CURATED_SOURCES = tuple(f"metadata:{where}['{key}']" for where in ("uns", "obs") for key in ORGANISM_FIELDS)
# Fact keys (weight 0) that record what a curated field held when it decides nothing, for the plan's warnings.
PLACEHOLDER_ORGANISM = "organism_placeholder"        # a missing-value token: ignored
UNVERIFIABLE_ORGANISM = "organism_unverifiable"      # a value grnbench cannot verify as a species
SEVERAL_ORGANISMS = "organism_several"               # verified species, more than one (value "human|mouse")
UNLABELLED_ORGANISM = "organism_unlabelled"          # an obs field naming one species leaves cells unlabelled
SPARSE_ORGANISM = "organism_sparse"                  # an obs field naming species in too few cells to decide
STRAY_ORGANISM = "organism_stray"                    # values of an obs field in too few of its labelled cells
# An obs organism column decides only when its labelled cells (not NaN, empty or a placeholder) are at least this
# share of the cells; below it the column is sparse: it neither decides nor contradicts (`resolve_organism`).
OBS_ORGANISM_MIN_SHARE = 0.5
# In a column with enough labelled cells, a value (a species, whatever its spelling, or another value) counts only
# when it labels at least this share of the labelled cells; the others are stray: ignored, with one note.
# Xenografts and barnyards have far larger minorities.
OBS_ORGANISM_MIN_VALUE_SHARE = 0.05
# The species grnbench can verify: every organism of the CELLxGENE listing on disk (2026-10) and the common
# organisms of single-cell work, with their NCBITaxon ids: (scientific names, id, common names). Names are read
# in any case after `_cleaned`; a genus-initial abbreviation ("D. melanogaster") is derived from each scientific
# name and a plural from each common name ("mice", "fruit flies"); a value that starts with a scientific name
# followed by one of the fixed forms of `_qualifies` (a listed subspecies, a listed strain, the species' own taxonomic
# authority: "Mus musculus domesticus", "Mus musculus C57BL/6", "Homo sapiens L.") is that species, and any other
# text after the name makes the value unverifiable. Any other NCBITaxon id is another species, kept as the id
# ("ncbitaxon:8090").
_SPECIES_TABLE = (
    (("Homo sapiens",), 9606, ("human",)),
    (("Mus musculus",), 10090, ("mouse", "house mouse")),
    (("Rattus norvegicus",), 10116, ("rat", "brown rat")),
    (("Danio rerio",), 7955, ("zebrafish",)),
    (("Drosophila melanogaster",), 7227, ("fruit fly",)),
    (("Caenorhabditis elegans",), 6239, ()),
    (("Gallus gallus",), 9031, ("chicken",)),
    (("Xenopus laevis",), 8355, ("african clawed frog",)),
    (("Xenopus tropicalis",), 8364, ("western clawed frog",)),
    (("Macaca mulatta",), 9544, ("rhesus macaque", "rhesus monkey")),
    (("Macaca fascicularis",), 9541, ("crab-eating macaque", "cynomolgus monkey")),
    (("Callithrix jacchus",), 9483, ("common marmoset", "marmoset")),
    (("Microcebus murinus",), 30608, ("gray mouse lemur", "grey mouse lemur", "mouse lemur")),
    (("Pan troglodytes",), 9598, ("chimpanzee",)),
    (("Gorilla gorilla",), 9593, ("gorilla", "western gorilla")),
    (("Sus scrofa",), 9823, ("pig", "wild boar")),
    (("Sus scrofa domesticus",), 9825, ("domestic pig",)),
    (("Bos taurus",), 9913, ("cattle", "cow")),
    (("Canis lupus familiaris", "Canis familiaris"), 9615, ("dog",)),
    (("Ovis aries",), 9940, ("sheep",)),
    (("Saccharomyces cerevisiae",), 4932, ("budding yeast", "baker's yeast")),
    (("Arabidopsis thaliana",), 3702, ("thale cress",)),
)
# The subspecies epithets grnbench accepts after a table scientific name (D-036, LD's review of #163): a closed
# list, because a lone lower-case word after a binomial is as often free text ("Homo sapiens sample") as an epithet.
# An epithet not listed here makes the value unverifiable (conservative: no curated list, one warning).
_SUBSPECIES = {
    "homo sapiens": ("sapiens", "neanderthalensis"),
    "mus musculus": ("musculus", "domesticus", "castaneus", "molossinus", "bactrianus", "gentilulus"),
    "gallus gallus": ("gallus", "domesticus"),
    "macaca fascicularis": ("fascicularis",),
    "pan troglodytes": ("troglodytes", "verus", "ellioti", "schweinfurthii", "vellerosus"),
    "gorilla gorilla": ("gorilla", "diehli"),
    "sus scrofa": ("scrofa",),
    "bos taurus": ("taurus",),
}
_SPECIES_OF_ID = {f"ncbitaxon:{taxon}": species_label(names[0]) for names, taxon, _ in _SPECIES_TABLE}
_SCIENTIFIC = {name.lower(): species_label(names[0]) for names, _, _ in _SPECIES_TABLE for name in names}


def _abbreviations() -> dict:
    out, seen = {}, {}
    for name, species in _SCIENTIFIC.items():
        genus, *rest = name.split()
        abbr = f"{genus[0]}. {' '.join(rest)}"
        seen.setdefault(abbr, set()).add(species)
        out[abbr] = species
    return {a: s for a, s in out.items() if len(seen[a]) == 1}      # an abbreviation two species share: none


def _plural(name: str) -> str | None:
    """'mouse' -> 'mice', 'fruit fly' -> 'fruit flies', 'rat' -> 'rats'; None for a name that is its own plural."""
    *head, last = name.split()
    if last in ("zebrafish", "sheep", "cattle"):
        return None
    if last == "mouse":
        last = "mice"
    elif last.endswith("y") and last[-2:-1] not in ("a", "e", "i", "o", "u"):
        last = last[:-1] + "ies"
    elif last.endswith(("s", "sh", "ch", "x")):
        last += "es"
    else:
        last += "s"
    return " ".join([*head, last])


_COMMON = {c: species_label(names[0]) for names, _, commons in _SPECIES_TABLE for c in commons}
_PLURALS = {p: s for c, s in _COMMON.items() if (p := _plural(c)) is not None and p not in _COMMON}
_NAMES = {**_PLURALS, **_COMMON, **_abbreviations(), **_SCIENTIFIC}
_BY_LENGTH = sorted(_SCIENTIFIC, key=len, reverse=True)           # 'sus scrofa domesticus' before 'sus scrofa'
_TAXON_RE = re.compile(r"ncbitaxon:[1-9]\d*")
_OBO_TAXON = re.compile(r"(?:https?://purl\.obolibrary\.org/obo/|obo:)?NCBITaxon_(\d+)\b", re.IGNORECASE)
_YEAR_COMMA = re.compile(r",\s*(?=(?:1[7-9]|20)\d\d\b)")       # 'Linnaeus, 1758': an authority, not a list
_SPLIT = re.compile(r"\s*(?:[;,|+&/×]|\bx\b|\band\b|\bor\b)\s*", re.IGNORECASE)


def _cleaned(value: str) -> str:
    """An OBO or PURL NCBITaxon id read as 'ncbitaxon:<id>' ('NCBITaxon_9606', 'obo:NCBITaxon_9606',
    'http://purl.obolibrary.org/obo/NCBITaxon_9606'), '_' read as a space, a parenthetical dropped ('Homo sapiens
    (human)'), the comma of an authority before its year dropped ('Mus musculus Linnaeus, 1758'), white space
    collapsed, trailing '.', ',', ';' and ':' dropped ('Homo sapiens.'; 'N.A.' and 'n.a' read the same)."""
    v = _OBO_TAXON.sub(lambda m: f"ncbitaxon:{m.group(1)}", value)
    v = _YEAR_COMMA.sub(" ", re.sub(r"\([^)]*\)", " ", v.replace("_", " ")))
    return " ".join(v.split()).rstrip(".,;: ")


# The explicit missing-value tokens and "not known" phrases, read through `_cleaned`, and D-034's missing-label
# tokens ("?", "unk", ...: `hygiene.missing_label_mask`): a field that holds one is ignored, like a missing field.
# A phrase that asserts something ("Multiple organisms", "Mixed sample", "Human donor") is not one of them.
PLACEHOLDERS = frozenset(_cleaned(p).lower() for p in {
    "", "na", "n/a", "n.a.", "n.d.", "none", "null", "nan", "unknown", "not available", "not specified",
    "not applicable", "unspecified", "tbd", "tbc", "-", "missing", "not determined", "undetermined",
    "to be determined", "to be confirmed", "unknown species", "unknown organism", "not reported", "not recorded",
    "see metadata", *_LABEL_MISSING_TOKENS})


# The fixed forms of text after a table scientific name (D-036, LD's and LM's reviews of #163), read on the cleaned
# value (`_cleaned` has dropped parentheticals, the comma before a year and a trailing '.'). Each is a closed list,
# because no shape separates free text from a designation ("PBMC10k" from "C57BL6", "Patient 2021" from "Hamilton
# 1822"); a value outside the lists is unverifiable (conservative: no curated list, one warning), and a list grows
# by adding to its table here:
# * an authority: the one of that species (`_AUTHORS`): "L" or "Linnaeus", optionally with the year, for the species
#   Linnaeus described, else the author's name with the year, optionally after initials ("Hamilton 1822",
#   "J. F. Miller 1777");
# * a strain designation: one of the strains of that species (`_STRAINS`), in any case ("C57BL/6", "C57BL/6J",
#   "BALB/c", "129S1/SvImJ", "CD-1"); the species without a list (human, rat, ...) have none;
# * a subspecies: an epithet of `_SUBSPECIES` for that species, in any case, optionally after "subsp." or "ssp.",
#   optionally followed by that species' authority ("Mus musculus subsp. domesticus", "Homo sapiens sapiens
#   Linnaeus 1758").
_AUTHORS = {            # lower-case scientific name -> (surname, year) of the authority accepted after it
    "homo sapiens": ("Linnaeus", 1758),
    "mus musculus": ("Linnaeus", 1758),
    "danio rerio": ("Hamilton", 1822),
    "microcebus murinus": ("Miller", 1777),
}
_STRAINS = {            # lower-case scientific name -> strain designations accepted after it
    "mus musculus": (
        "C57BL/6", "C57BL/6J", "C57BL/6N", "C57BL/6NCrl", "C57BL/6JRj", "C57BL/10", "C57BL/10J",
        "BALB/c", "BALB/cJ", "BALB/cByJ", "129/Sv", "129S1/SvImJ", "129S6/SvEvTac", "129X1/SvJ",
        "CD-1", "DBA/2", "DBA/2J", "NOD", "NOD/ShiLtJ", "FVB/N", "FVB/NJ", "C3H", "C3H/HeJ", "C3H/HeN",
        "CBA", "CBA/J", "A/J", "AKR/J", "SJL/J", "SWR/J", "NZB", "NZW", "MRL/lpr", "BTBR"),
}
_STRAIN_SET = {name: frozenset(s.lower() for s in strains) for name, strains in _STRAINS.items()}
_SUBSPECIES_FORM = re.compile(r"(?:(?:subsp|ssp)\.? )?([A-Za-z]+)(?: (.+))?")


def _is_authority(name: str, text: str) -> bool:
    """Whether ``text`` is the taxonomic authority of the table species ``name`` (lower case) in a fixed form."""
    spec = _AUTHORS.get(name)
    if spec is None:
        return False
    surname, year = spec
    if surname == "Linnaeus" and text in ("L", "Linnaeus"):
        return True
    return re.fullmatch(rf"(?:[A-Z]\. ?)*{surname} {year}", text) is not None


def _qualifies(name: str, rest: str) -> bool:
    """Whether ``rest``, the text after the table scientific name ``name`` (lower case), is one of the fixed forms
    above. Anything else (free text: "healthy donor", "bone marrow", "sample", "donor1", "Patient 2021") is not."""
    if _is_authority(name, rest) or rest.lower() in _STRAIN_SET.get(name, ()):
        return True
    m = _SUBSPECIES_FORM.fullmatch(rest)
    return bool(m) and m.group(1).lower() in _SUBSPECIES.get(name, ()) and (
        m.group(2) is None or _is_authority(name, m.group(2)))


def _one_species(v: str) -> str | None:
    """The species one cleaned value names, or None: an NCBITaxon id, a table name (scientific, common or
    abbreviated), or a table scientific name followed by one of the fixed forms of `_qualifies` (a listed
    subspecies, a listed strain or the species' own taxonomic authority)."""
    low = v.lower()
    if _TAXON_RE.fullmatch(low):
        return _SPECIES_OF_ID.get(low, low)
    if low in _NAMES:
        return _NAMES[low]
    if len(low) != len(v):
        return None                              # lower-casing moved characters: the text after a name is unclear
    for name in _BY_LENGTH:
        if low.startswith(name + " "):
            return _SCIENTIFIC[name] if _qualifies(name, v[len(name):].strip()) else None
    return None


def organism_value(value) -> tuple[str, str | tuple[str, ...] | None]:
    """What a curated organism field holds (D-036): ``("species", s)``, ``("several", (s1, s2, ...))``,
    ``("placeholder", None)`` or ``("unverifiable", None)``.

    A species is verified: an NCBITaxon id (non-zero, no leading zero; the table's ids map to their species, any
    other is ``"ncbitaxon:<id>"``; the OBO and PURL forms too), a name of the species table in any case after
    `_cleaned` (scientific, common, plural or genus-initial: "Homo sapiens", "human", "humans", "H. sapiens" ->
    'human'; "D. melanogaster" -> 'drosophila melanogaster'), or a table scientific name followed by a listed
    subspecies, a listed strain or the species' own taxonomic authority in the fixed forms of `_qualifies` ("Mus
    musculus domesticus", "Mus musculus C57BL/6", "Homo Sapiens Sapiens", "Mus musculus Linnaeus, 1758"); other
    text after the name ("Homo sapiens healthy donor", "Homo sapiens sample", "Homo sapiens donor1", "Homo sapiens
    Patient 2021") makes the value unverifiable. Several species are separated by ';', ',', '/', '|', '+', '&', 'x', 'and' or 'or' ("Homo
    sapiens; Mus musculus"); an empty or placeholder part is ignored ("Homo sapiens; Not available" is Homo
    sapiens), and a part that is neither a verified species nor a placeholder makes the whole field unverifiable. A
    placeholder is one of ``PLACEHOLDERS`` (missing-value tokens, D-034's missing-label tokens and "not known"
    phrases). Anything else, a non-string included, is unverifiable: it never becomes the organism."""
    if not isinstance(value, str):
        return "unverifiable", None
    v = _cleaned(value)
    if v.lower() in PLACEHOLDERS:
        return "placeholder", None
    species = _one_species(v)
    if species is not None:
        return "species", species
    parts = [_cleaned(p) for p in _SPLIT.split(v)]
    if len(parts) > 1:
        kept = [p for p in parts if p.lower() not in PLACEHOLDERS]      # an empty or placeholder part is ignored
        if not kept:
            return "placeholder", None
        found = [_one_species(p) for p in kept]
        if all(found):
            distinct = tuple(dict.fromkeys(found))
            return ("several", distinct) if len(distinct) > 1 else ("species", distinct[0])
    return "unverifiable", None


def curated_species(value) -> str | None:
    """The one verified species a curated organism field names (``organism_value``), or None."""
    kind, species = organism_value(value)
    return species if kind == "species" else None


def is_curated(f: Fact) -> bool:
    """An organism fact read from a curated species field (D-036): a verified species."""
    return f.key == "organism" and f.source in CURATED_SOURCES and f.weight >= CURATED_WEIGHT


def _shown(value) -> str:
    return " ".join(str(value).split())[:80]


def _share(n: int, total: int) -> str:
    """``n`` of ``total`` as a percentage with one decimal, never rounded to all or none: '60.0%', '0.1%', '100%'
    only when exact, '>99.9%' and '<0.1%' at the edges."""
    if n == total:
        return "100%"
    if n == 0:
        return "0%"
    p = 100 * n / total
    if p >= 99.95:
        return ">99.9%"
    if p < 0.05:
        return "<0.1%"
    return f"{p:.1f}%"


def _uns_reading(key: str, value) -> tuple:
    """How one uns organism field reads: ``(kind, species, snippet, unlabelled cells, cells, stray note)`` (see
    `_obs_reading`)."""
    kind, species = organism_value(value)
    return kind, species, f"uns['{key}']: {_shown(value)}", 0, 1, "", 1, False


def _obs_reading(obs, key: str) -> tuple | None:
    """How one obs organism column reads (D-036): ``(kind, species, snippet, unlabelled cells, cells, stray note,
    deciding cells, spread)``, or None when it is absent. NaN, empty and placeholder cells are unlabelled and
    dropped first; the remaining values are grouped (the spellings of one verified species together, any other
    value alone). When the labelled cells are at least ``OBS_ORGANISM_MIN_SHARE`` of the cells, a group counts only
    when it labels at least ``OBS_ORGANISM_MIN_VALUE_SHARE`` of the labelled cells, and the counted groups must
    themselves cover ``OBS_ORGANISM_MIN_SHARE`` of the cells: then the others are stray (named in the stray note)
    and the column reads on the counted values; otherwise the column is spread (sparse, as when too few cells are
    labelled) and reads on all its values. The deciding cells are the counted ones (the labelled ones when no value
    is dropped); a column whose deciding cells are below ``OBS_ORGANISM_MIN_SHARE`` of the cells is sparse
    (`_add_organism_fields`). The values are read with ``organism_value``: one verified species is the column's
    species, several are a mixed sample (never the majority's species), and a value that is not verifiable makes
    the column unverifiable. A column with no labelled cell is a placeholder, shown by its majority value."""
    if key not in obs.columns or not len(obs):
        return None
    column = obs[key]
    total = len(column)
    counts = column[column.notna()].astype(str).value_counts()
    unlabelled = total - int(counts.sum())
    groups: dict = {}
    for value, n in counts.items():
        if n <= 0:
            continue
        kind, species = organism_value(value)
        if kind == "placeholder":
            unlabelled += int(n)
            continue
        group = groups.setdefault(("species", species) if kind == "species" else (kind, str(value)),
                                  [[], 0, kind, species])
        group[0].append(str(value))
        group[1] += int(n)
    if not groups:
        majority = str(label_strings(column).value_counts().index[0])
        return ("placeholder", None, f"majority value of obs['{key}']: {_shown(majority)}", unlabelled, total, "",
                0, False)
    ranked = sorted(groups.values(), key=lambda g: (-g[1], g[0][0]))
    labelled = total - unlabelled
    deciding, stray, spread = labelled, [], False
    if labelled >= OBS_ORGANISM_MIN_SHARE * total:
        floor = OBS_ORGANISM_MIN_VALUE_SHARE * labelled
        counted = [g for g in ranked if g[1] >= floor]
        deciding = sum(g[1] for g in counted)
        if deciding >= OBS_ORGANISM_MIN_SHARE * total:
            stray = [g for g in ranked if g[1] < floor]
            ranked = counted
        else:
            spread = True          # the counted values cover too few cells: sparse, read on all its values
    values = [v for g in ranked for v in g[0]]
    shown = "; ".join(_shown(v) for v in values[:5]) + (f"; ... ({len(values) - 5} more)" if len(values) > 5 else "")
    lead = "majority value" if unlabelled == 0 and len(values) == 1 and not stray else "labelled values"
    text = f"{lead} of obs['{key}']: {shown}"
    note = ""
    if stray:
        said = [f"{g[1]:,} of {labelled:,} labelled cells say '{' / '.join(_shown(v) for v in g[0])}'"
                for g in stray[:5]]
        rest = stray[5:]
        note = f"obs['{key}']: " + ", ".join(said) + (
            f", and {len(rest)} more values in {sum(g[1] for g in rest):,} cells" if rest else "")
    if any(g[2] == "unverifiable" for g in ranked):
        return "unverifiable", None, text, unlabelled, total, note, deciding, spread
    found = tuple(dict.fromkeys(s for g in ranked for s in (g[3] if g[2] == "several" else (g[3],))))
    return ("species", found[0], text, unlabelled, total, note, deciding, spread) if len(found) == 1 else \
        ("several", found, text, unlabelled, total, note, deciding, spread)


def _add_organism_fields(ctx, where: str, readings: dict) -> bool:
    """The organism facts of one place (``where`` 'uns' or 'obs'), from the readings of the fields present
    (`_uns_reading`, `_obs_reading`). A verified species is one curated fact per place (when label and term id
    agree, the one labelling more cells, the label's on a tie; both when they disagree), plus a weight-0 note when
    it leaves cells unlabelled; an obs field whose deciding cells are fewer than ``OBS_ORGANISM_MIN_SHARE`` of the
    cells is sparse (a weight-0 note with the species it names); the other readings are weight-0 notes. True when a
    field was present."""
    named = []
    for key in ORGANISM_FIELDS:
        if key not in readings:
            continue
        kind, species, text, unlabelled, total, stray, deciding, spread = readings[key]
        source = f"metadata:{where}['{key}']"
        if stray:
            ctx.add(STRAY_ORGANISM, f"{where}['{key}']", source, stray, 0)
        if kind in ("species", "several") and deciding < OBS_ORGANISM_MIN_SHARE * total:
            names, share = text.split("]: ", 1)[-1], f"{deciding:,} of {total:,} cells ({_share(deciding, total)})"
            ctx.add(SPARSE_ORGANISM, species if kind == "species" else "|".join(species), source,
                    f"{where}['{key}'] names {names}, but the values that label at least "
                    f"{OBS_ORGANISM_MIN_VALUE_SHARE:.0%} of its labelled cells cover only {share}" if spread else
                    f"{where}['{key}'] names {names} in only {share}", 0)
        elif kind == "species":
            named.append((key, species, text, unlabelled, total, deciding))
        elif kind == "several":
            ctx.add(SEVERAL_ORGANISMS, "|".join(species), source, text, 0)
        elif kind == "placeholder":
            ctx.add(PLACEHOLDER_ORGANISM, f"{where}['{key}']", source, text, 0)
        else:
            ctx.add(UNVERIFIABLE_ORGANISM, f"{where}['{key}']", source, text, 0)
    if len({n[1] for n in named}) == 1:
        named = [min(named, key=lambda n: n[3])]
    for key, species, text, *_ in named:
        ctx.add("organism", species, f"metadata:{where}['{key}']", text, CURATED_WEIGHT)
    if len(named) == 1 and named[0][3]:
        key, species, _, unlabelled, total, deciding = named[0]
        labelled = total - unlabelled
        who = (f"its labelled cells name '{species}', which is used for the whole dataset" if deciding == labelled
               else f"{deciding:,} of its {labelled:,} labelled cells ({_share(deciding, labelled)}) name '{species}', "
                    f"which is used for the whole dataset; the other {labelled - deciding:,} are stray")
        ctx.add(UNLABELLED_ORGANISM, species, f"metadata:{where}['{key}']",
                f"{where}['{key}'] is unlabelled (NaN, empty or a placeholder) in {unlabelled:,} of {total:,} cells "
                f"({_share(unlabelled, total)}): {who}", 0)
    return bool(readings)


def _top(facts) -> str | None:
    """The highest-weighted value of ``facts``, or None when there is none or the top is a tie."""
    votes: dict[str, int] = {}
    for f in facts:
        votes[f.value] = votes.get(f.value, 0) + f.weight
    ranked = sorted(votes.values(), reverse=True)
    if not ranked or (len(ranked) > 1 and ranked[0] == ranked[1]):
        return None
    return max(votes, key=votes.get)


def _first_vote(facts) -> str | None:
    """Main's vote: the highest-weighted value, ties to the value seen first."""
    votes: dict[str, int] = {}
    for f in facts:
        votes[f.value] = votes.get(f.value, 0) + f.weight
    return max(votes, key=votes.get) if votes else None


def resolve_organism(ctx: DatasetContext) -> tuple[str | None, str, str]:
    """``(organism, status, detail)`` from the organism evidence (D-036). Statuses:

    * ``curated``: the verified curated fields name one species (and a field naming several species, if any,
      lists it): it is the organism, never outvoted;
    * ``contradiction``: they name different species (or a field naming several species does not list the curated
      one), so the metadata contradicts itself and none is used. The other evidence may only choose among the
      species the fields name: the gene identifiers when they name one of them (none of them: not resolved, None),
      without gene identifiers the text vote among them, else (a tie, or nothing) not resolved;
    * ``mixed`` / ``mixed-unresolved``: a field names several verified species: the gene identifiers' species when
      it is one of them, else not resolved. That is the organism recorded: a sample that names several species
      takes no curated list for any of them (``mixed_prior_block``, whatever this status is);
    * ``unverifiable``: a field holds a value grnbench cannot verify, or (no curated field deciding) a sparse obs
      field names a species the gene identifiers do not: the organism comes from the other evidence, as on main,
      but no species-specific curated list is used for it (``curated_prior_block``);
    * ``evidence``: no curated field decides: main's vote over the matrix and the text (a sparse obs field that
      names the gene identifiers' species leaves it so).

    A sparse obs field (labelled cells below ``OBS_ORGANISM_MIN_SHARE``) neither decides nor contradicts.
    ``detail`` says what decided a ``contradiction`` ("gene", "outside": the gene identifiers name none of the
    species, "text", "tie") or a ``mixed`` sample ("gene"), or "sparse" when a sparse field makes it
    ``unverifiable``."""
    facts = ctx.evidence("organism")
    curated = [f for f in facts if is_curated(f)]
    others = [f for f in facts if not is_curated(f)]
    gene = [f for f in others if f.source == "matrix"]
    listed = {s for f in ctx.evidence(SEVERAL_ORGANISMS) for s in f.value.split("|")}
    if curated:
        named = {f.value for f in curated}
        if len(named) == 1 and (not listed or named <= listed):
            return curated[0].value, "curated", ""
        choices = named | listed
        if gene:
            return (gene[0].value, "contradiction", "gene") if gene[0].value in choices else \
                (None, "contradiction", "outside")
        text = _top([f for f in others if f.value in choices])
        return text, "contradiction", "text" if text is not None else "tie"
    if listed:
        if gene and gene[0].value in listed:
            return gene[0].value, "mixed", "gene"
        return None, "mixed-unresolved", ""
    sparse = {s for f in ctx.evidence(SPARSE_ORGANISM) for s in f.value.split("|")}
    blocks = bool(sparse) and not (gene and sparse == {gene[0].value})
    if ctx.evidence(UNVERIFIABLE_ORGANISM) or blocks:
        return _first_vote(others), "unverifiable", "sparse" if blocks else ""
    return _first_vote(others), "evidence", ""


def curated_prior_block(ctx: DatasetContext) -> str | None:
    """Why no species-specific curated list (DoRothEA, CollecTRI) or reference network may be used for this
    organism (D-036), or None: an unverifiable organism field, or an organism the curated fields leave unresolved."""
    organism, status, detail = resolve_organism(ctx)
    if status == "unverifiable":
        parts = []
        if ctx.evidence(UNVERIFIABLE_ORGANISM):
            fields = "; ".join(f.snippet for f in ctx.evidence(UNVERIFIABLE_ORGANISM))
            parts.append(f"the organism field ({fields}) cannot be verified as a species")
        if detail == "sparse":
            fields = "; ".join(f.snippet for f in ctx.evidence(SPARSE_ORGANISM))
            parts.append(f"the organism field ({fields}) labels too few cells to decide and the gene identifiers "
                         "do not confirm it")
        return "; ".join(parts)
    if status == "mixed-unresolved":
        return "the organism field names several species and the gene identifiers name none of them"
    if status == "contradiction" and organism is None:
        if detail == "outside":
            return "the curated organism fields contradict each other and the gene identifiers name another species"
        return "the curated organism fields contradict each other and the other evidence does not decide"
    return None


def _and_joined(names: list[str]) -> str:
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]


def mixed_prior_block(ctx: DatasetContext) -> str | None:
    """Why no species-specific prior (a curated TF list, a reference network) may be used because the sample mixes
    species (D-036, D-038), or None.

    A sample is mixed when any ``organism_several`` fact says it names several species, whatever the pair, the
    kind of evidence and the status ``resolve_organism`` gives: a curated ``uns`` or ``obs`` organism field naming
    several species (D-036 reads every species of its table, so human plus zebrafish counts although D-038 reads
    human and mouse only), or D-038's evidence (genome prefixes or Ensembl ids of both species, symbol casing, an
    organism column of ``obs``), with or without D-038's double lock. The reason names the species and what was
    seen. Metadata that contradict each other without naming several species are not a mix (D-036's
    ``contradiction``)."""
    facts = ctx.evidence(SEVERAL_ORGANISMS)
    if not facts:
        return None
    species = list(dict.fromkeys(s for f in facts for s in f.value.split("|")))
    seen = "; ".join(dict.fromkeys(f.snippet for f in facts))
    return f"the sample mixes species ({_and_joined(species)}: {seen})"


def mixed_prior_warning(reason: str) -> str:
    """The plan warning of the guard: what was found (``mixed_prior_block``), what is not applied, what to do. The
    words "TF list" and "regulator" carry it from the plan into the run's regulator record, manifest and report."""
    return (f"{reason[0].upper()}{reason[1:]}: no species-specific curated list (DoRothEA, CollecTRI) or reference "
            "network is applied, and every gene is a candidate regulator. Give a TF list to restrict them, or split "
            "the file by species to use one organism's list (D-036, D-038).")


def _source_words(f: Fact) -> str:
    if f.source == "matrix":
        return ("gene-name casing" if f.snippet.startswith(_CASING_SNIPPET.format(""))
                else "the Ensembl gene-ID prefix")
    return f.source


def _gene_id_disagreement(ctx: DatasetContext) -> tuple[str, Fact, str] | None:
    """``(organism, curated fact, "<evidence> says '<organism>'")`` when the curated organism (D-036) disagrees
    with the gene-identifier evidence (gene-name casing, an ENSG/ENSMUSG prefix); else None."""
    used, status, _ = resolve_organism(ctx)
    if status != "curated":
        return None
    facts = ctx.evidence("organism")
    others = sorted({f"{_source_words(f)} says '{f.value}'" for f in facts
                     if f.source == "matrix" and f.value != used})
    if not others:
        return None
    lead = next(f for f in facts if is_curated(f))
    return used, lead, ", ".join(others)


def organism_note(ctx: DatasetContext) -> str:
    """For the regulators reason: when the curated organism (D-036) disagrees with the gene-identifier evidence
    (gene-name casing, an ENSG/ENSMUSG prefix), that the curated one is used and that a TF list or reference
    network for it may not match the gene identifiers; else "". Free text naming another species adds no note:
    the plan's "Sources disagree on organism" warning already reports it, with the votes."""
    found = _gene_id_disagreement(ctx)
    if found is None:
        return ""
    used, lead, others = found
    return (f"the organism '{used}' is the curated metadata ({lead.snippet}); {others}: not followed, but TF "
            f"lists and reference networks are matched to the genes by identifier, so one for '{used}' may not "
            "match these genes")


def organism_warning(ctx: DatasetContext) -> str:
    """The plan warning for the same disagreement as ``organism_note`` (one per plan), or ""."""
    found = _gene_id_disagreement(ctx)
    if found is None:
        return ""
    used, lead, others = found
    return (f"Organism '{used}' comes from the curated metadata ({lead.snippet}), which is never outvoted (D-036), "
            f"but {others}: TF lists and reference networks are matched to the genes by identifier, so check that "
            f"the ones for '{used}' match these gene identifiers.")


NO_CURATED_LIST = ("no species-specific curated list (DoRothEA, CollecTRI) or reference network is applied; set "
                   "organism_ontology_term_id (or a recognised species name) or pass --tf-list")
_SPARSE_TEXT = f"too few labelled cells to decide (at least {OBS_ORGANISM_MIN_SHARE:.0%} needed)"


def _says(f: Fact) -> str:
    """"uns['organism'] says 'Healthy donor'" from a weight-0 field note (snippet "<field>: <value>"; for obs,
    "majority value of obs[...]: ..." or "labelled values of obs[...]: ...", see `_obs_reading`)."""
    value = f.snippet.split("]: ", 1)[-1]
    if f.source.startswith("metadata:uns"):
        return f"{f.value} says '{value}'"
    if f.snippet.startswith("majority"):
        return f"the majority of {f.value} says '{value}'"
    return f"the labelled cells of {f.value} say '{value}'"


def organism_field_warnings(ctx: DatasetContext) -> list[str]:
    """The plan warnings about the curated organism fields (D-036), one per kind, in a fixed order: fields that
    contradict each other, a field naming several species (a mixed sample: ``mixed_prior_block``), unverifiable
    values (or sparse fields that block), placeholders, sparse fields that do not decide, unlabelled cells."""
    organism, status, detail = resolve_organism(ctx)
    out = []
    several = [f for f in ctx.evidence(SEVERAL_ORGANISMS) if f.source != "matrix"]      # fields only: ids are no field
    if status == "contradiction":
        quoted = [", ".join("'" + s + "'" for s in f.value.split("|")) for f in several]
        named = "; ".join([f"{f.snippet} ('{f.value}')" for f in ctx.evidence("organism") if is_curated(f)]
                          + [f"{f.snippet} ({q})" for f, q in zip(several, quoted)])
        gene = next((f.value for f in ctx.evidence("organism") if f.source == "matrix"), None)
        decided = {"gene": f"the organism comes from the gene identifiers, '{organism}'",
                   "outside": f"the gene identifiers name '{gene}', which no field names, so the organism is not "
                              f"resolved and {NO_CURATED_LIST}",
                   "text": f"the organism comes from the text, '{organism}'",
                   "tie": f"the other evidence does not decide, so the organism is not resolved and {NO_CURATED_LIST}"}
        out.append(f"Curated organism fields contradict each other: {named}. None is used (D-036): {decided[detail]}.")
    elif several:
        fields = "; ".join(f.snippet for f in several)
        # The sample is mixed (``mixed_prior_block``): the organism recorded is the one the other evidence names, and
        # no curated list is applied for it (the plan's next warning says so).
        if status == "mixed":
            out.append(f"The organism field names several species ({fields}); the gene identifiers name "
                       f"'{organism}', one of them, which is recorded as the organism: the sample is mixed (D-036).")
        elif status == "mixed-unresolved":
            out.append(f"The organism field names several species ({fields}) and the gene identifiers name none of "
                       "them, so the organism is not resolved: the sample is mixed (D-036).")
        elif status == "curated":
            lead = next(f for f in ctx.evidence("organism") if is_curated(f))
            out.append(f"The organism field names several species ({fields}); the curated field ({lead.snippet}) "
                       f"names '{organism}', one of them, which is recorded as the organism: the sample is mixed "
                       "(D-036).")
    odd = ctx.evidence(UNVERIFIABLE_ORGANISM)
    sparse = ctx.evidence(SPARSE_ORGANISM)
    blocking = sparse if detail == "sparse" else []
    gene = next((f.value for f in ctx.evidence("organism") if f.source == "matrix"), None)
    got = f" (the organism '{organism}' comes from the other evidence)" if organism else ""
    if odd and not blocking:
        says = "; ".join(_says(f) for f in odd)
        one = len(odd) == 1
        lead = (f"The organism field {says}: grnbench cannot verify it as a species" if one else
                f"The organism fields {says}: grnbench cannot verify them as species")
        if status == "unverifiable":
            out.append(f"{lead}, so {NO_CURATED_LIST}{got} (D-036).")
        else:
            out.append(f"{lead}, so {'it is' if one else 'they are'} not used (D-036).")
    elif blocking:
        if not odd and len(blocking) == 1:
            genes = f"the gene identifiers say '{gene}'" if gene else "no gene identifiers confirm it"
            out.append(f"The organism field {blocking[0].snippet}: {_SPARSE_TEXT}, and {genes}, so "
                       f"{NO_CURATED_LIST}{got} (D-036).")
        else:
            fields = "; ".join([_says(f) for f in odd] + [f.snippet for f in blocking])
            out.append(f"The organism fields {fields}: none of them is a verified species of these cells (a value "
                       f"grnbench cannot verify, or {_SPARSE_TEXT}), so {NO_CURATED_LIST}{got} (D-036).")
    placeholders = ctx.evidence(PLACEHOLDER_ORGANISM)
    if placeholders:
        out.append("Organism field holds a missing-value placeholder, so it is not used (D-036): "
                   + "; ".join(f.snippet for f in placeholders))
    for f in sparse:
        if f in blocking:
            continue
        if status in ("curated", "contradiction", "mixed", "mixed-unresolved"):
            out.append(f"Organism field {f.snippet}: {_SPARSE_TEXT}, so it is not used (D-036).")
        else:
            out.append(f"Organism field {f.snippet}: {_SPARSE_TEXT}; it agrees with the gene identifiers ('{gene}'), "
                       f"so the organism comes from the other evidence, '{organism}' (D-036).")
    for f in ctx.evidence(STRAY_ORGANISM):
        out.append(f"Organism field {f.snippet}: too few to count (at least {OBS_ORGANISM_MIN_VALUE_SHARE:.0%} of the "
                   "labelled cells), ignored (D-036).")
    for f in ctx.evidence(UNLABELLED_ORGANISM):
        if status == "curated" and f.value == organism:
            out.append(f"Organism field {f.snippet} (D-036).")
    return out


# --- mixed gene nomenclature: mixed species (D-038) ------------------------------------------------------------ #
# A run infers one organism's network against one organism's references. A sample that mixes species is refused by
# default; a double lock (an explicit allow and a written reason) lets the person go on, and the override is
# recorded everywhere the run is read. Ensembl ids next to symbols within one species are NOT a mix: CELLxGENE files
# keep the Ensembl id of every gene without a symbol (20-30% of the features); the real-data scan of 2026-10-29
# found that an identifier-type rule at 20% would refuse 129 of 232 single-species datasets, so it was dropped.
# hygiene.detect_id_type still warns about mixed identifiers (QC gate gene_id_type), as before D-038.
# The fact key and its value ("human|mouse") are those of PR #163 (D-036), which adds the same fact from curated
# multi-species fields; this weight-0 fact never votes for an organism.
SEVERAL_ORGANISMS = "organism_several"
# Gene identifiers: each species' ids (Ensembl ENSG / ENSMUSG, or a genome prefix such as GRCh38_ / mm10___, the two
# forms added together) must be at least this share of all features. A barnyard reference holds about half of each; a
# pure sample holds none of the other species' ids, or a handful (spike-ins, a transgene, a reporter) far below 10%.
MIXED_ID_MIN_SHARE = 0.10
# Gene symbols, read by casing (human all upper case, mouse capitalised), over the symbols that classify: each
# must be at least this share. Higher than for ids because casing is weaker evidence: pure human data holds
# lower-case names (C1orf112 is excluded explicitly, a few others remain) and pure mouse data holds upper-case
# clone names (AY036118, ...), each a few percent; a mixed symbol matrix holds about half of each. Ensembl gene ids
# of any species (ENSG, ENSMUSG, ENSRNOG, ...) are left out of both classes before counting: an upper-case id is
# not a human symbol (a mouse sample with unmapped ENSMUSG ids is not a mix).
MIXED_SYMBOL_MIN_SHARE = 0.20
# A curated organism column in obs: each species must label at least this share of the cells. The same 5% as
# PR #163's OBS_ORGANISM_MIN_VALUE_SHARE: below it a value is a stray label, above it a real population.
MIXED_METADATA_MIN_SHARE = 0.05
MIXED_ORGANISM_COLUMNS = ("organism", "organism_ontology_term_id")      # PR #163's ORGANISM_FIELDS
# The written reason of an override: at least this many characters once white space is collapsed (about three
# short words: what the sample is and why one organism's references still serve), at least two words of two or
# more letters, at least MIN_REASON_DISTINCT_LETTERS different letters (no 'aaaa bbbb'), and not only placeholder
# words (alone, repeated or run together: 'ok', 'yes yes', 'testtest'). The rule refuses an empty or token reason;
# it cannot judge a sincere one, so the reason is recorded where every reader of the run sees it.
MIN_OVERRIDE_REASON_CHARS = 15
MIN_REASON_DISTINCT_LETTERS = 5
PLACEHOLDER_REASON_WORDS = frozenset({
    "a", "abc", "allow", "allowed", "asdf", "bar", "baz", "because", "continue", "do", "done", "dummy", "fine",
    "fixme", "foo", "force", "go", "ignore", "it", "just", "k", "n", "na", "no", "none", "nothing", "ok", "okay",
    "override", "placeholder", "please", "proceed", "qwerty", "reason", "run", "skip", "sure", "tbd", "test",
    "tested", "testing", "todo", "whatever", "x", "xx", "xxx", "y", "yeah", "yep", "yes",
})
_PLACEHOLDER_MAX = max(map(len, PLACEHOLDER_REASON_WORDS))
ALLOW_FLAG = "--allow-mixed-nomenclature (Python: allow_mixed_nomenclature=True)"
REASON_FLAG = '--mixed-nomenclature-reason "TEXT" (Python: mixed_nomenclature_reason="TEXT")'
OVERRIDE_BANNER = "MIXED NOMENCLATURE OVERRIDE (D-038)"
_GENOME_PREFIX = {"human": re.compile(r"^(?:GRCh\d+|hg\d+)[_-]+", re.IGNORECASE),
                  "mouse": re.compile(r"^(?:GRCm\d+|mm\d+)[_-]+", re.IGNORECASE)}
_ENSEMBL = {"human": re.compile(r"^ENSG\d"), "mouse": re.compile(r"^ENSMUSG\d")}
_ANY_ENSEMBL_GENE = re.compile(r"^ENS[A-Z]*G\d")       # ENSG, ENSMUSG, ENSRNOG, ...: left out of the casing rule
_HUMAN_CASE = re.compile(r"^(?:MT-)?[A-Z][A-Z0-9]*(?:-[A-Z0-9]+)?$")       # TP53, MT-CO1, HLA-A
_HUMAN_ORF = re.compile(r"^C\d+orf\d+$")                                  # C1orf112: human, lower case 'orf'
_MOUSE_CASE = re.compile(r"^(?:mt-)?[A-Z][a-z0-9]*[a-z][a-z0-9]*(?:-[a-z0-9]+)?$")   # Trp53, mt-Co1, H2-k1
_SPECIES_TERM = {"ncbitaxon:9606": "human", "ncbitaxon:10090": "mouse"}


class MixedNomenclatureError(ValueError):
    """The sample mixes species (D-038), or an override is incomplete; the message names the evidence and what
    to do."""


MixedSpeciesError = MixedNomenclatureError       # the name of the first version of D-038


def _two_species(shares: dict[str, float], floor: float) -> bool:
    return sum(v >= floor for v in shares.values()) >= 2


def _row(source: str, shares: dict, floor: float, detail: str) -> dict:
    return {"kind": "species", "source": source, "min_share": floor,
            **{k: round(float(v), 4) for k, v in shares.items()}, "detail": detail}


def _id_forms(prefix: int, ensembl: int, n: int) -> str:
    """How one species' gene ids are written: 'genome prefix', 'Ensembl id' or, in both forms,
    '7% genome prefix and 5% Ensembl id'."""
    if prefix and ensembl:
        return f"{prefix / n:.0%} genome prefix and {ensembl / n:.0%} Ensembl id"
    return "genome prefix" if prefix else "Ensembl id"


def _ids_detail(ids: dict, n_prefix: dict, n_ensembl: dict, n: int) -> str:
    """The one sentence of a two-species reading of the gene ids. A mix written in one form keeps the sentence of
    that form; a mix across the two forms (or a species in both) names the form of each species."""
    floor = f"{MIXED_ID_MIN_SHARE:.0%}"
    if not any(n_ensembl.values()):
        return (f"{ids['human']:.0%} of the gene ids carry a human genome prefix (GRCh38_, hg19_, ...) "
                f"and {ids['mouse']:.0%} a mouse one (mm10_, GRCm39_, ...), each at least {floor}")
    if not any(n_prefix.values()):
        return (f"{ids['human']:.0%} of the gene ids are human Ensembl ids (ENSG*) and "
                f"{ids['mouse']:.0%} mouse ones (ENSMUSG*), each at least {floor}")
    forms = {s: _id_forms(n_prefix[s], n_ensembl[s], n) for s in ("human", "mouse")}
    return (f"{ids['human']:.0%} of the gene ids are human and {ids['mouse']:.0%} mouse, each at least {floor} "
            f"(human: {forms['human']}; mouse: {forms['mouse']})")


def mixed_nomenclature_evidence(adata) -> list[dict]:
    """Every piece of evidence that ``adata`` mixes species (D-038), or [].

    One dict per piece: ``kind`` ("species"), ``source`` ("gene ids", "gene symbols" or the obs column),
    ``min_share`` (the threshold each side passed), the shares ``human`` and ``mouse`` (rounded to 4 decimals)
    and ``detail`` (one sentence). Gene identifiers (one reading: each species' genome-prefixed and Ensembl ids
    added together, so two species count as two whatever form their ids take; else symbol casing) and each
    curated organism column of ``obs`` are read separately. Ensembl ids next to symbols of one species are not
    evidence."""
    out = []
    names = pd.Index(adata.var_names).astype(str)
    n = max(len(names), 1)
    n_prefix = {s: int(names.str.match(rx).sum()) for s, rx in _GENOME_PREFIX.items()}
    n_ensembl = {s: int(names.str.match(rx).sum()) for s, rx in _ENSEMBL.items()}
    prefixed = {s: float(k) / n for s, k in n_prefix.items()}
    ensembl = {s: float(k) / n for s, k in n_ensembl.items()}
    id_shares = {s: float(n_prefix[s] + n_ensembl[s]) / n for s in n_prefix}      # a species' ids, in either form (B1)
    if _two_species(id_shares, MIXED_ID_MIN_SHARE):
        out.append(_row("gene ids", id_shares, MIXED_ID_MIN_SHARE, _ids_detail(id_shares, n_prefix, n_ensembl, n)))
    elif max(ensembl.values()) + max(prefixed.values()) < 0.5:          # symbols, not ids
        ids = names.str.match(_ANY_ENSEMBL_GENE)                        # ids are not symbols: no casing
        human = (names.str.match(_HUMAN_CASE) | names.str.match(_HUMAN_ORF)) & ~ids
        mouse = names.str.match(_MOUSE_CASE) & ~names.str.match(_HUMAN_ORF) & ~ids
        classified = int(human.sum() + mouse.sum())
        if classified:
            shares = {"human": float(human.sum()) / classified, "mouse": float(mouse.sum()) / classified}
            if _two_species(shares, MIXED_SYMBOL_MIN_SHARE):
                out.append(_row("gene symbols", shares, MIXED_SYMBOL_MIN_SHARE,
                                f"of the {classified:,} gene symbols read by casing, {shares['human']:.0%} look "
                                f"human (all upper case) and {shares['mouse']:.0%} mouse (capitalised), each at "
                                f"least {MIXED_SYMBOL_MIN_SHARE:.0%}"))
    obs = getattr(adata, "obs", None)
    total = len(obs) if obs is not None else 0
    for col in MIXED_ORGANISM_COLUMNS:
        if not total or col not in obs.columns:
            continue
        cells = {"human": 0, "mouse": 0}
        for value, k in obs[col].astype(str).value_counts().items():
            species = curated_species(value)           # D-036's reader: abbreviations, plurals, OBO ids, strains
            if species in cells:
                cells[species] += int(k)
        shares = {s: k / total for s, k in cells.items()}
        if _two_species(shares, MIXED_METADATA_MIN_SHARE):
            out.append(_row(f"obs['{col}']", shares, MIXED_METADATA_MIN_SHARE,
                            f"obs['{col}'] labels {shares['human']:.0%} of the cells human and "
                            f"{shares['mouse']:.0%} mouse, each at least {MIXED_METADATA_MIN_SHARE:.0%}"))
    return out


def mixed_species_evidence(adata) -> list[tuple[str, tuple[str, ...], str]]:
    """``[(source, species, what was seen)]``: the evidence of :func:`mixed_nomenclature_evidence` as tuples."""
    return [("matrix" if e["source"].startswith("gene ") else f"metadata:{e['source']}", ("human", "mouse"),
             e["detail"]) for e in mixed_nomenclature_evidence(adata)]


def _placeholder_run(word: str) -> bool:
    """Whether ``word`` is placeholder words run together ('ok', 'okok', 'testtest'); linear, no regex backtracking."""
    ends = [True] + [False] * len(word)
    for i in range(1, len(word) + 1):
        ends[i] = any(ends[j] and word[j:i] in PLACEHOLDER_REASON_WORDS
                      for j in range(max(0, i - _PLACEHOLDER_MAX), i))
    return ends[-1]


def override_reason_problem(reason) -> str | None:
    """Why ``reason`` cannot justify a mixed-species override (D-038), or None when it can."""
    text = " ".join(str(reason or "").split())
    if not text:
        return f"the reason of {REASON_FLAG} is empty: say what the sample is and why it is still usable"
    if len(text) < MIN_OVERRIDE_REASON_CHARS:
        return (f"the reason of {REASON_FLAG} is {len(text)} characters long; it must be at least "
                f"{MIN_OVERRIDE_REASON_CHARS} characters: say what the sample is and why it is still usable")
    words = re.findall(r"[^\W\d_]+", text.casefold())          # letters of any script, not only a-z
    if all(_placeholder_run(w) for w in words):
        return (f"the reason of {REASON_FLAG} is a placeholder ({text!r}): say what the sample is and why it is "
                "still usable")
    if sum(len(w) >= 2 for w in words) < 2 or len(set("".join(words))) < MIN_REASON_DISTINCT_LETTERS:
        return (f"the reason of {REASON_FLAG} ({text!r}) is not a sentence: say in words what the sample is and "
                "why it is still usable")
    return None


def override_problem(allow, reason) -> str | None:
    """Why the pair (``allow``, ``reason``) is not a complete override (D-038), or None.

    Neither given is no override (None). Going on takes both: either one alone is refused, naming the other,
    and the reason must pass :func:`override_reason_problem`."""
    given = reason is not None
    if not allow and not given:
        return None
    if allow and not given:
        return (f"{ALLOW_FLAG} needs {REASON_FLAG} as well: going on with a mixed-species sample takes both, the "
                "permission and the reason that is recorded")
    if not allow:
        return (f"{REASON_FLAG} needs {ALLOW_FLAG} as well: going on with a mixed-species sample takes both, the "
                "permission and the reason that is recorded")
    return override_reason_problem(reason)


def mixed_nomenclature_message(evidence, organism: str | None = None) -> str:
    """The refusal (D-038): what was found with its shares, why going on is not advised, what to do instead and
    how to go on anyway. ``organism``: the organism the run would go on as (the vote of the matrix and metadata)."""
    as_what = (f"as {organism}, the organism the gene names and metadata vote for" if organism
               else "under one organism's references although the evidence does not say which")
    lines = ["Refusing a mixed-species sample (D-038).", "What was found:"]
    lines += [f"  - {e['detail']}." for e in evidence]
    lines += ["Why going on is not advised:",
              f"  - grnbench infers one organism's network and scores it against that organism's references "
              f"(TF lists, CollecTRI/DoRothEA, motif databases). This run would go on {as_what}: the other "
              "species' genes would be matched against the wrong references, most dropping out without a word and "
              "the ones whose names coincide scored against another organism's regulation; an edge between genes "
              "of two species is not biology, and the QC thresholds would mix two species' cells.",
              "What to do instead:",
              "  - split the file by species: the cells of each species, with that species' genes only, in a file "
              "of their own (for a barnyard sample, give each cell to the species that holds most of its counts), "
              "and run each file separately.",
              f"To go on anyway (not advised), give both {ALLOW_FLAG} and {REASON_FLAG}, a reason of at least "
              f"{MIN_OVERRIDE_REASON_CHARS} characters; the override and its reason are recorded in manifest.json, "
              "the plan, report.md and the diagnostics."]
    return "\n".join(lines)


mixed_species_message = mixed_nomenclature_message


def override_record(evidence, reason: str) -> dict:
    """The ``nomenclature_override`` block of an accepted override: evidence sentences, shares, reason."""
    return {"accepted": True, "reason": " ".join(str(reason).split()),
            "evidence": [e["detail"] for e in evidence],
            "shares": [{k: v for k, v in e.items() if k != "detail"} for e in evidence]}


def override_warning(record: dict) -> str:
    """The one warning line of an accepted override: plan, manifest, report, terminal."""
    return (f"{OVERRIDE_BANNER}: this sample mixes species (human and mouse) ({'; '.join(record['evidence'])}). "
            f"The default refusal was overridden with --allow-mixed-nomenclature; reason given: "
            f"\"{record['reason']}\". Results are not comparable with single-organism runs.")


def refuse_mixed_nomenclature(adata, *, allow: bool = False, reason: str | None = None) -> dict | None:
    """The double lock of D-038.

    An incomplete override (``allow`` without ``reason`` or the reverse, or a placeholder reason) raises
    :class:`MixedNomenclatureError` whatever the data. A mixed-species sample raises it with the evidence named,
    unless both locks are given: then the accepted override record (:func:`override_record`) is returned. A
    single-species sample returns None (the locks, if given, override nothing)."""
    problem = override_problem(allow, reason)
    if problem:
        raise MixedNomenclatureError(problem)
    evidence = mixed_nomenclature_evidence(adata)
    if not evidence:
        return None
    if allow:
        return override_record(evidence, reason)
    raise MixedNomenclatureError(mixed_nomenclature_message(evidence, extract_from_adata(adata).get("organism")))


def refuse_mixed_before_identifier_policy(error, *, allow: bool = False, reason: str | None = None) -> None:
    """D-038 reads the raw feature names before D-028 maps or validates them.

    ``error`` is the ``ingest.IdentifierPolicyError`` raised while loading; it carries
    ``mixed_nomenclature_evidence``, what :func:`mixed_nomenclature_evidence` reads on the raw names. An incomplete
    override (one lock alone, or a placeholder reason) raises :class:`MixedNomenclatureError` first, whatever the
    data, as :func:`refuse_mixed_nomenclature` does. With evidence and no override this raises :class:`MixedNomenclatureError`, so a human+mouse sample is refused as one
    and not as an identifier problem. With both locks it returns and the caller re-raises ``error``: the override
    never lifts D-028, a run goes on only when the input also passes D-028 (with any mapping it needs), and then
    :func:`refuse_mixed_nomenclature` records the override on the loaded data. Without evidence (one species, for
    example mouse Ensembl ids without a symbol source) it returns and D-028 stands alone."""
    problem = override_problem(allow, reason)          # an incomplete lock is refused whatever the data
    if problem:
        raise MixedNomenclatureError(problem) from error
    evidence = getattr(error, "mixed_nomenclature_evidence", None)
    if not evidence:
        return
    if allow:
        return
    raise MixedNomenclatureError(mixed_nomenclature_message(evidence)) from error


def refuse_mixed_species(adata) -> None:
    """Raise :class:`MixedNomenclatureError` naming the evidence when ``adata`` mixes species."""
    refuse_mixed_nomenclature(adata)


def extract_from_adata(adata, ctx: DatasetContext | None = None) -> DatasetContext:
    """Facts carried by the matrix and its AnnData metadata."""
    from grnbench.hygiene import detect_batch_column, organism_hint

    ctx = ctx if ctx is not None else DatasetContext()
    mixed = mixed_species_evidence(adata)           # D-038: gene ids and symbols ("matrix"), organism columns of obs
    for source, species, what in mixed:
        if source == "matrix":                       # no organism field reads these
            ctx.add(SEVERAL_ORGANISMS, "|".join(species), source, what, 0)
    names = pd.Index(adata.var_names).astype(str)
    ens_human = names.str.startswith("ENSG").mean()
    ens_mouse = names.str.startswith("ENSMUSG").mean()
    if ens_human > 0.5:
        ctx.add("organism", "human", "matrix", f"{ens_human:.0%} of gene ids are ENSG*", 10)
    elif ens_mouse > 0.5:
        ctx.add("organism", "mouse", "matrix", f"{ens_mouse:.0%} of gene ids are ENSMUSG*", 10)
    else:
        hint = organism_hint(names)
        if hint in ("human-like", "mouse-like"):
            ctx.add("organism", hint.split("-")[0], "matrix",
                    _CASING_SNIPPET.format(hint), 4)
    ctx.sources_read.append("matrix")

    uns = getattr(adata, "uns", None) or {}
    # D-036: a curated species field is a fact (one species), text votes (several) or nothing, never prose.
    uns_text = []
    for key, value in uns.items():
        if key in ORGANISM_FIELDS:
            continue
        if isinstance(value, str) and len(value) < 20_000:
            uns_text.append(f"{key}: {value}")
    if uns_text:
        extract_from_text("\n".join(uns_text), "metadata:uns", ctx)
    uns_fields = _add_organism_fields(ctx, "uns", {k: _uns_reading(k, uns[k]) for k in ORGANISM_FIELDS
                                                   if k in uns and uns[k] is not None})
    if uns_text or uns_fields:
        ctx.sources_read.append("metadata:uns")

    obs = adata.obs
    for col in _TEXT_OBS_COLS:
        if col == "organism":
            # Curated species field: it names species other than human/mouse (macaque, marmoset, zebrafish...)
            # that gene casing cannot. Read without its unlabelled cells, every remaining value (`_obs_reading`).
            _add_organism_fields(ctx, "obs", {k: r for k in ORGANISM_FIELDS if (r := _obs_reading(obs, k)) is not None})
            continue
        if col in obs.columns and len(obs):
            # NaN and placeholders ('unknown', 'not available', ...) are no value: they never become the majority
            kept = obs[col].dropna()
            kept = kept[~kept.astype(str).map(lambda v: _cleaned(v).lower() in PLACEHOLDERS)]
            if not len(kept):
                continue
            top = kept.astype(str).value_counts()
            value = str(top.index[0])
            extract_from_text(f"{col}: {value}", f"metadata:obs['{col}']", ctx)
            if col == "tissue":
                ctx.add_lower("tissue", value, f"metadata:obs['{col}']",
                        f"majority value of obs['{col}']", 3)
    # D-038's reading of an organism column, only where D-036 recorded no several-species fact for that source
    # (it reads the column by other floors: a column that labels 20% of the cells is sparse for D-036, 5% each for
    # D-038): one fact per source, D-036's when both read it
    recorded = {f.source for f in ctx.evidence(SEVERAL_ORGANISMS)}
    for source, species, what in mixed:
        if source != "matrix" and source not in recorded:
            ctx.add(SEVERAL_ORGANISMS, "|".join(species), source, what, 0)
    batch, how = detect_batch_column(adata)
    if batch is not None:
        ctx.add("batch_key", batch, "metadata:obs", f"column '{batch}' ({how})", 2)
    for col in obs.columns:
        n = obs[col].nunique()
        if _DONOR_COL_RE.search(str(col)) and 2 <= n <= 500:
            ctx.add("donor_key", col, "metadata:obs", f"column '{col}' with {n} levels", 2)
        if _CELL_TYPE_COL_RE.search(str(col)) and 2 <= n <= 300:
            # Curated annotation columns outrank cluster assignments.
            low = str(col).lower()
            weight = (4 if low in {"cell_type", "celltype", "cell_ontology_class", "cell_type_label"}
                      else 3 if "type" in low or "annotation" in low or "ontology" in low else 1)
            ctx.add("cell_type_key", col, "metadata:obs", f"column '{col}' with {n} levels", weight)
    return ctx


def _looks_like_table(head: str) -> bool:
    lines = [ln for ln in head.splitlines()[:5] if ln.strip()]
    return bool(lines) and all(max(ln.count("\t"), ln.count(",")) >= 20 for ln in lines)


def discover_text_files(data_path: str | Path) -> list[Path]:
    """README-like files next to the data (and one level up for 10x folders)."""
    p = Path(data_path)
    folders = [p] if p.is_dir() else [p.parent]
    folders.append(folders[0].parent)
    found: list[Path] = []
    for folder in folders:
        if not folder.is_dir():
            continue
        for pattern in README_PATTERNS:
            for f in sorted(folder.glob(pattern)):
                if (f.is_file() and f.name.lower() not in _SKIP_NAMES and f != p
                        and f not in found and f.stat().st_size <= MAX_TEXT_BYTES):
                    found.append(f)
        if found:
            break  # the data folder's own README wins over the parent's
    return found[:MAX_README_FILES]


def read_text_file(path: str | Path) -> str | None:
    """Text content, or None for tables/binary files that only look like text."""
    raw = Path(path).read_bytes()[:MAX_TEXT_BYTES]
    if b"\x00" in raw[:4096]:
        return None
    text = raw.decode("utf-8", errors="replace").replace("\r\n", "\n").replace("\r", "\n")
    return None if _looks_like_table(text[:4096]) else text


def html_to_text(page: str) -> str:
    page = re.sub(r"(?is)<(script|style|noscript)\b.*?</\1>", " ", page)
    page = re.sub(r"(?i)<br\s*/?>|</(p|div|tr|li|h\d)>", "\n", page)
    page = re.sub(r"(?s)<[^>]+>", " ", page)
    return re.sub(r"[ \t\r\f\v]+", " ", html.unescape(page).replace("\xa0", " "))


def geo_text_url(url_or_accession: str) -> str | None:
    """The plain-text (SOFT, brief) GEO record for a GSE/GSM URL or accession."""
    s = url_or_accession.strip()
    acc = None
    if re.fullmatch(r"(?i)G(SE|SM)\d+", s):
        acc = s.upper()
    else:
        parsed = urlparse(s)
        if "ncbi.nlm.nih.gov" in parsed.netloc and "/geo/" in parsed.path:
            acc = (parse_qs(parsed.query).get("acc") or [None])[0]
    if not acc:
        return None
    return (f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}"
            "&targ=self&form=text&view=brief")


def fetch_url_text(url: str, timeout: float = 20.0, opener=urlopen) -> str:
    target = geo_text_url(url) or url
    req = Request(target, headers={"User-Agent": "grnbench-context/1.0"})
    with opener(req, timeout=timeout) as resp:
        raw = resp.read(MAX_TEXT_BYTES)
        ctype = resp.headers.get("Content-Type", "") if getattr(resp, "headers", None) else ""
    text = raw.decode("utf-8", errors="replace")
    return html_to_text(text) if "html" in ctype or text.lstrip()[:1] == "<" else text


def build_context(data_path: str | Path | None = None, adata=None, *,
                  text_files=None, urls=(), notes: str | None = None,
                  discover: bool = True, fetch=fetch_url_text) -> DatasetContext:
    """Collect facts from the matrix, metadata, README files, URLs and notes.

    Network or file problems never raise: they are listed in
    ``sources_failed`` with the reason, and the context is built from what
    could be read.
    """
    ctx = DatasetContext()
    if adata is not None:
        extract_from_adata(adata, ctx)
    files = list(text_files or [])
    if discover and data_path is not None:
        files += [f for f in discover_text_files(data_path) if f not in files]
    for f in files:
        try:
            text = read_text_file(f)
        except OSError as exc:
            ctx.sources_failed.append({"source": str(f), "reason": str(exc)})
            continue
        if text is None:
            continue
        extract_from_text(text, f"readme:{Path(f).name}", ctx)
        ctx.sources_read.append(f"readme:{Path(f).name}")
    for url in urls:
        url = str(url).strip()
        if not url:
            continue
        try:
            text = fetch(url)
        except Exception as exc:  # noqa: BLE001 - offline/HTTP errors are data here
            ctx.sources_failed.append({"source": url, "reason": f"{type(exc).__name__}: {exc}"})
            continue
        extract_from_text(text, f"url:{url}", ctx)
        ctx.sources_read.append(f"url:{url}")
    if notes:
        extract_from_text(notes, "user-notes", ctx)
        ctx.sources_read.append("user-notes")
    return ctx
