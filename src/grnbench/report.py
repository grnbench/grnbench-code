"""Markdown run report + JSON manifest generation."""
from __future__ import annotations

import argparse
import hashlib
import html
import json
import math
import platform
import os
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

STATUS_ICON = {"pass": "PASS", "warn": "WARN", "fail": "FAIL"}

_MD_SPECIAL = re.compile(r"([\\`*_\[\]()<>#|~!$&:])")


def md_escape(value) -> str:
    """Text from data made inert in Markdown (the interface's ``st.markdown`` and the reports' ``.md`` files).

    Every character Markdown, raw HTML, a link, an image, a table or Streamlit's own syntax (``$math$``,
    ``:color[text]``, ``:icon:``) could read is backslash-escaped, and a line break becomes a space, so a label
    from a data file shows as the text it is and can never open a tag, a link or an image."""
    return _MD_SPECIAL.sub(r"\\\1", " ".join(str(value).split()))


def code_span(value) -> str:
    """``value`` as a Markdown code span that the data inside cannot close: the fence is one backtick longer than
    the longest run of backticks in the value (CommonMark), and a line break becomes a space."""
    text = " ".join(str(value).split()) or " "
    fence = "`" * (max((len(run) for run in re.findall(r"`+", text)), default=0) + 1)
    pad = " " if text.startswith("`") or text.endswith("`") else ""
    return f"{fence}{pad}{text}{pad}{fence}"


def md_text(value) -> str:
    """``value`` as plain text inside a Markdown report file (``report.md``, ``report_fallback.md``).

    Lighter than ``md_escape``, so that a sentence reads the same in the file as in the manifest: ``&`` and ``<``
    become entities (no tag opens), a backtick and a backslash that precedes punctuation are escaped, ``](`` is
    broken so no link or image forms, a ``|`` cannot split a table cell and a line break becomes a space."""
    text = " ".join(str(value).split())
    text = re.sub(r"\\(?=[!-/:-@\[-`{-~])", r"\\\\", text)       # a backslash before punctuation would escape it
    text = text.replace("&", "&amp;").replace("<", "&lt;").replace("`", "\\`").replace("|", "\\|")
    return text.replace("](", "]\\(")


def html_text(value) -> str:
    """``value`` escaped for the body or an attribute of an HTML page."""
    return html.escape(str(value), quote=True)


def file_fingerprint(path: str | Path, full_below_mb: int = 300) -> dict:
    """Full streamed SHA256; directories use a sorted recursive inventory.

    ``full_below_mb`` remains accepted for compatibility but no longer truncates
    hashing. Symlinks are rejected to avoid reading outside the named input.
    """
    p = Path(path)
    if p.is_symlink() or (hasattr(p, 'is_junction') and p.is_junction()):
        raise ValueError(f"Linked input is not supported: {p}")
    if p.is_dir():
        files = []
        for base, dirs, names in os.walk(p, followlinks=False):
            for name in dirs + names:
                item = Path(base) / name
                linked = item.is_symlink() or (hasattr(item, 'is_junction') and item.is_junction())
                # Python <3.12 lacks Path.is_junction; reparse directories also
                # must be rejected before os.walk can descend into them.
                attrs = getattr(item.lstat(), 'st_file_attributes', 0)
                if linked or (item.is_dir() and attrs & 0x400):
                    raise ValueError(f"Linked directory entry is not supported: {item}")
            for name in names:
                item = Path(base) / name
                fp = file_fingerprint(item)
                fp['path'] = item.relative_to(p).as_posix()
                files.append(fp)
        files.sort(key=lambda item: item['path'])
        digest = hashlib.sha256(json.dumps(files, sort_keys=True,
                                          separators=(',', ':')).encode()).hexdigest()
        return {'path': str(p), 'kind': 'directory', 'files': files,
                'size_bytes': sum(f['size_bytes'] for f in files), 'sha256': digest}
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b''):
            h.update(chunk)
    return {'path': str(p), 'size_bytes': p.stat().st_size, 'sha256': h.hexdigest()}


def sequence_identity(values) -> dict:
    """Exact ordered identifiers with an unambiguous content digest."""
    values = [str(v) for v in values]
    return {'count': len(values), 'values': values,
            'sha256': hashlib.sha256(json.dumps(values, ensure_ascii=False,
                                               separators=(',', ':')).encode()).hexdigest()}


def require_empty_output(path: str | Path, *, allow_failed_diagnostic: bool = True) -> Path:
    """Refuse output reuse rather than mix artifacts from different runs.

    A lone schema-v1 failure diagnostic is the one safe exception: it contains
    no run artifact and exists specifically to explain an attempt that stopped
    before producing one.  A retry may replace it, while every other existing
    file still makes reuse fail loudly.  ``allow_failed_diagnostic=False``
    drops that exception for outputs that never write a diagnostic (``demo``),
    which would otherwise leave the stale one next to their files.
    """
    out = Path(path)
    if out.exists():
        entries = list(out.iterdir())
        retryable = False
        if allow_failed_diagnostic and len(entries) == 1 and entries[0].name == "diagnostics.json":
            try:
                diagnostic = json.loads(entries[0].read_text(encoding="utf-8"))
                retryable = (
                    diagnostic.get("schema") == "grnbench.diagnostics"
                    and diagnostic.get("schema_version") == 1
                    and diagnostic.get("outcome") == "failed"
                )
            except (OSError, ValueError, AttributeError):
                retryable = False
        if entries and not retryable:
            raise ValueError(
                f"Output directory must be empty; choose a new path: {out}. If it holds the partial result of an "
                "interrupted run, that run cannot be resumed: choose a new --out and start again.")
    out.mkdir(parents=True, exist_ok=True)
    return out


def thread_count(value: str) -> int:
    """argparse type for --threads: a CPU budget of at least 1."""
    n = int(value)
    if n < 1:
        raise argparse.ArgumentTypeError(f"must be at least 1, got {n}")
    return n


def _dist_version(name: str) -> str:
    """Installed version of a distribution, or 'not installed'/'unknown'.

    Uses importlib.metadata rather than ``module.__version__``: scanpy and
    anndata deprecated the attribute, and querying it emits FutureWarnings all
    over the test suite.
    """
    from importlib.metadata import PackageNotFoundError, version
    try:
        return version(name)
    except PackageNotFoundError:
        return "not installed"
    except Exception:  # noqa: BLE001 - metadata backends vary; never break a run
        return "unknown"


def _thread_settings() -> dict:
    """Thread settings measured to change Scrublet doublet calls (#147).

    Pool file paths are dropped on purpose: they are personal paths.
    """
    names = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMBA_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
    out: dict = {"env": {k: os.environ.get(k) for k in sorted(names)},
                 "threadpools": None, "numba": None, "cpu": None}
    keep = ("user_api", "internal_api", "version", "num_threads", "architecture")
    try:
        from threadpoolctl import threadpool_info
        # threadpoolctl can return a function as version (scipy_mmio): keep JSON scalars only
        pools = [{k: p[k] if isinstance(p[k], (str, int, float, type(None))) else None
                  for k in keep if k in p} for p in threadpool_info()]
        out["threadpools"] = sorted(pools, key=lambda p: (str(p.get("internal_api")),
                                                          str(p.get("version"))))
    except Exception:  # noqa: BLE001 - provenance only; never break a run
        pass
    try:
        if "numba" in sys.modules:  # do not import numba just to record this
            out["numba"] = sys.modules["numba"].get_num_threads()
        out["cpu"] = platform.processor() or None
    except Exception:  # noqa: BLE001 - provenance only; never break a run
        pass
    return out


def environment_block() -> dict:
    import grnbench  # own package: __version__ is authoritative even from a source tree
    from importlib.metadata import distributions
    return {
        "grnbench": grnbench.__version__,
        "python": platform.python_version(),
        "scanpy": _dist_version("scanpy"),
        "anndata": _dist_version("anndata"),
        "numpy": _dist_version("numpy"),
        "pandas": _dist_version("pandas"),
        "scipy": _dist_version("scipy"),
        "arboreto": _dist_version("arboreto"),
        "platform": platform.platform(),
        "threads": _thread_settings(),
        "installed_distributions": dict(sorted(
            (d.metadata['Name'], d.version) for d in distributions() if d.metadata['Name'])),
    }


def build_manifest(input_fp: dict, ingest: dict, qc: dict, steps: list[dict],
                   strategy: str, recommendations: list[dict],
                   outputs: dict, extra: dict | None = None) -> dict:
    manifest = {
        "grnbench_run": True,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "input": input_fp,
        "ingest": ingest,
        "qc": qc,
        "steps": steps,
        "strategy_chosen": strategy,
        "recommendations": recommendations,
        "outputs": outputs,
        "environment": environment_block(),
    }
    if extra:
        manifest.update(extra)
    return manifest


def forced_gates(manifest: dict | None) -> list[dict]:
    """``[{name, detail}]`` of the QC gates a prep went past (``--force`` or the interface's tick box), read from the
    manifest's ``forced_past_gates`` and its failed gates; empty when nothing was forced."""
    if not (manifest or {}).get("forced_past_gates"):
        return []
    return [{"name": g.get("name"), "detail": g.get("detail")}
            for g in (manifest.get("qc") or {}).get("gates") or [] if g.get("status") == "fail"]


def forced_gates_sentence(gates: list[dict]) -> str:
    """'Forced past failed QC gate(s): name (detail); ...', the one wording every report uses."""
    return "Forced past failed QC gate(s): " + "; ".join(f"{g['name']} ({g['detail']})" for g in gates)


def render_report(manifest: dict, diagnostics: dict | None = None) -> str:
    """Human-readable markdown report from the run manifest."""
    qc = manifest["qc"]
    m = qc["metrics"]
    lines: list[str] = []
    add = lines.append

    add("# GRN-Bench preprocessing report")
    add("")
    override = manifest.get("nomenclature_override")
    if override:                       # D-038: before anything else, so no reader misses it
        from grnbench.context import OVERRIDE_BANNER
        add(f"> **WARNING - {OVERRIDE_BANNER}.** The default refusal of a sample that mixes species was "
            "overridden by the user. Not advised: results are not comparable with single-organism runs.")
        add(">")
        for line in override.get("evidence") or []:
            add(f"> - Found: {md_text(line)}")
        add(f"> - Reason given: \"{md_text(override.get('reason', ''))}\"")
        add("")
    forced = forced_gates(manifest)
    if forced:                         # a run past a failed gate means something else: say so first
        add(f"> **WARNING - {md_text(forced_gates_sentence(forced))}.** The default refusal was overridden.")
        add("")
    add(f"- Generated: {manifest['created_utc']}")
    add(f"- Input: {code_span(manifest['input']['path'])} "
        f"({manifest['input'].get('size_bytes', 0) / 1e6:.1f} MB)")
    add(f"- Strategy: **{md_text(manifest['strategy_chosen'])}**")
    add(f"- Goal: **{md_text((manifest.get('args') or {}).get('goal', 'pooled'))}**")
    add("")
    add("## Ingest")
    add("")
    ing = manifest["ingest"]
    add(f"- Format: {code_span(ing['fmt'])} - counts source: {code_span(ing['counts_source'])}"
        + (" - table transposed" if ing.get("transposed") else ""))
    if ing.get("n_duplicates_merged"):
        add(f"- Duplicate genes merged by sum: **{md_text(ing['n_duplicates_merged'])}**")
    if ing.get("version_suffixes_stripped"):
        add(f"- Ensembl version suffixes stripped: {md_text(ing['version_suffixes_stripped'])}")
    for note in ing.get("notes", []):
        add(f"- Note: {md_text(note)}")
    cp = ing.get("count_plausibility") or {}
    if "cv_cell_totals" in cp or "share_ones" in cp:
        parts = []
        if "cv_cell_totals" in cp:
            parts.append(f"CV of cell totals {cp['cv_cell_totals']:.3g}")
        if "share_ones" in cp:
            parts.append(f"1s are {cp['share_ones']:.1%} of non-zero values, "
                         f"max {cp['max_value']:g}")
        add(f"- Count plausibility: {'; '.join(parts)} - flags: "
            f"{', '.join(md_text(f) for f in cp.get('flags') or []) or 'none'}")
    add("")
    add("## QC metrics")
    add("")
    add("| metric | value |")
    add("|---|---|")
    for k, v in m.items():
        add(f"| {md_text(k)} | {v:.4g} |" if isinstance(v, float) else f"| {md_text(k)} | {md_text(v)} |")
    add("")
    add("## QC gates")
    add("")
    add("| gate | status | detail |")
    add("|---|---|---|")
    for g in qc["gates"]:
        status = STATUS_ICON.get(g["status"]) or md_text(str(g["status"]).upper())     # a status from a file is data
        add(f"| {md_text(g['name'])} | **{status}** | {md_text(g['detail'])} |")
    add("")
    warn_list = manifest.get("warnings") or []
    if warn_list:
        add("## Warnings")
        add("")
        for w in warn_list:
            add(f"- **{md_text(w)}**")
        add("")
    if manifest.get("organism_hint"):
        add(f"- Organism hint from symbols: {code_span(manifest['organism_hint'])}")
    gid = manifest.get("gene_id_type") or {}
    if gid:
        add(f"- Gene-ID verdict: {code_span(gid.get('verdict'))} "
            f"(ensembl frac {gid.get('ensembl_frac', 0):.1%})")
    add("## Strategy recommendation")
    add("")
    add("| rank | strategy | reason |")
    add("|---|---|---|")
    for r in manifest["recommendations"]:
        add(f"| {md_text(r['rank'])} | {code_span(r['strategy'])} | {md_text(r['reason'])} |")
    add("")
    add("## Steps")
    add("")
    for s in manifest["steps"]:
        desc = md_text(s.get("detail", ""))
        dims = ""
        if "n_cells_after" in s:
            dims = f" -> {s['n_cells_after']} cells x {s['n_genes_after']} genes"
        add(f"- **{md_text(s['step'])}**{dims} {desc}".rstrip())
    add("")
    add("## Outputs")
    add("")
    for k, v in manifest["outputs"].items():
        add(f"- {md_text(k)}: {code_span(v)}")
    add("")
    add("## Hard rules honored")
    add("")
    add("- Raw counts verified at ingest; no imputation applied anywhere.")
    add("- Every step recorded above with parameters; input fingerprinted in manifest.json.")
    add("")
    from grnbench.diagnostics import render_diagnostics_markdown
    lines.extend(render_diagnostics_markdown(diagnostics).splitlines())
    return "\n".join(lines)


def json_strict(value):
    """``value`` with every NaN and infinity (a Python or numpy float) replaced by ``None``, through dicts, lists
    and tuples: JSON has no NaN, and the bare ``NaN`` that ``json.dumps`` writes is refused by every strict parser."""
    if isinstance(value, dict):
        return {k: json_strict(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_strict(v) for v in value]
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if type(value).__module__ == "numpy" and hasattr(value, "dtype") and getattr(value.dtype, "kind", "") == "f" \
            and getattr(value, "ndim", 0) == 0:   # a float array is left to default=str, as before
        return value if math.isfinite(float(value)) else None
    return value


def write_json(path: Path, obj: dict) -> None:
    """Strict JSON: an undefined value (NaN, an infinity) is written as ``null``, never as a bare ``NaN``."""
    path.write_text(json.dumps(json_strict(obj), indent=2, default=str, allow_nan=False), encoding="utf-8")
