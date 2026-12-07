"""LaTeX reports generated from result files: no number is ever typed into a template.

    grnbench report <run_dir | EXP-ID> [--exp EXP-ID] [--out DIR]   # one experiment
    grnbench report --paper [--out paper/build]                      # draft from paper/CLAIMS.md

How numbers get into the text: every value is computed from the run's ``rows/*.json`` and written
as a macro into ``values.tex`` (``\\newcommand{\\gbDiffAuprcRatioAutoPearsonMotifVsPearsonSigned}{+0.229}``);
tables are written to ``tables/*.tex``; the prose templates below only reference macros and
tables (a test fails if a template contains a digit). Methods text comes from the experiment
record (``experiments/EXP-*.md``), limitations from the record's deviations and from the rows
(doublet fallbacks, model errors, missing datasets). Figures are the PNGs written by ``grnbench viz``.

Statistics are the declared-family path of ``benchmarks/real_bench.py``: ``compare_units`` per
declared pair over datasets, Holm over all directed hypotheses of a metric and arm. The family is
the one recorded for the run at plan time (``grnbench.eval.family``), not the code's current one.

Structure and mechanics follow the end-of-pipeline report of Luca's thesis pipeline
(``save_final_report`` in its ``networkv6.py``, ReportLab): the pipeline itself emits the report as
its last step (``real_bench.py report``), wrapped so a report failure never fails the run; a title
block with the generation time and run folder; a configuration summary built from dicts
(``table_from_dict``, after the thesis ``create_table_from_dict``); performance overall, per unit
(there: per fold; here: per dataset) and summarised across units; a comparative summary; then
visualizations and explainability with captions; and a plain-text fallback when the PDF engine
is missing (there: ``_save_text_report_fallback`` without ReportLab; here: ``report_fallback.md``
without a TeX engine). The output format is LaTeX instead of ReportLab so the tables and text
drop straight into the paper.
"""
from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

from grnbench.project import find_project_root

METRICS = {"auprc_ratio": "AUPRC ratio", "epr": "EPR"}
ARMS = ("auto", "baseline")
PER_DATASET_MODELS = 10          # model columns one per-dataset table holds at normal size

REPORT_TEMPLATE = r"""\documentclass{article}
\usepackage{fullpage,booktabs,graphicx,hyperref,float,array}
\input{values.tex}
\title{<<TITLE>>}
\author{grnbench report generated from <<EXP>>}
\date{}
\begin{document}
\maketitle
\section*{Status}
<<STATUS>>
\section{Configuration summary}
\input{tables/configuration.tex}
\section{Pipeline diagnostics}
<<DIAGNOSTICS>>
\section{Methods}
<<METHODS>>
\section{Results}
\subsection{Primary comparison}
<<PRIMARY>>
\subsection{Performance per model, across datasets}
\input{tables/models.tex}
\subsection{Performance per dataset}
\input{tables/per_dataset.tex}
\subsection{Comparative summary: declared comparisons}
<<COMPARISON_TABLES>>
\section{Visualizations and explainability}
<<FIGURES>>
\section{Limitations}
<<LIMITATIONS>>
\end{document}
"""

PAPER_TEMPLATE = r"""\documentclass{article}
\usepackage{fullpage,booktabs,graphicx,hyperref,float,array}
\title{GRNBench: draft assembled from confirmatory experiments}
\author{}
\date{}
\begin{document}
\maketitle
\section*{How to read this draft}
Each section below is generated from one experiment listed in \texttt{paper/CLAIMS.md}. Numbers come
from the experiments' result files; claims marked draft are not yet reproduced by a second person.
<<SECTIONS>>
\section*{Background references}
\nocite{*}
\bibliographystyle{unsrt}
\bibliography{references}
\end{document}
"""

TEMPLATES = (REPORT_TEMPLATE, PAPER_TEMPLATE)


# --------------------------------------------------------------------------- helpers

_TEX_CONTROL = re.compile(r"[\x00-\x1f\x7f-\x9f  ]")


def tex_escape(text: str) -> str:
    """``text`` from data as plain LaTeX text: every special character escaped; a line break or a blank line (which
    LaTeX reads as a new paragraph, a break inside a table cell) becomes a space; a text that starts with ``[``
    or ``*`` gets ``\\relax`` in front, or it would be read as the length of ``\\\\[len]`` (or ``\\\\*``) before it."""
    rep = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#", "_": r"\_",
           "{": r"\{", "}": r"\}", "~": r"\textasciitilde{}", "^": r"\textasciicircum{}"}
    plain = " ".join(_TEX_CONTROL.sub(" ", str(text)).split())
    out = "".join(rep.get(c, c) for c in plain).replace("`", "")
    return "\\relax " + out if out[:1] in ("[", "*") else out


def macro_name(*parts: str) -> str:
    """'diff', 'auprc_ratio', 'auto', 'pearson_motif' -> 'gbDiffAuprcRatioAutoPearsonMotif'."""
    words = {"0": "Zero", "1": "One", "2": "Two", "3": "Three", "4": "Four", "5": "Five",
             "6": "Six", "7": "Seven", "8": "Eight", "9": "Nine"}
    out = "gb"
    for p in parts:
        for w in re.split(r"[^A-Za-z0-9]+", str(p)):
            w = "".join(words.get(c, c) for c in w)
            out += w[:1].upper() + w[1:]
    return out


class MacroNames(dict):
    """``{macro name: value}`` for ``values.tex``, plus ``.names``: the name each key (the parts given to
    ``macro_name``) really has. Two keys that ``macro_name`` writes alike (a model ``a_b`` and a model ``a-b``) both
    get a short letter suffix from a hash of the key, so neither number is lost; a key nothing else collides with
    keeps its plain name (and so does every name of an existing report)."""

    def __init__(self, entries: dict[tuple, str]):
        groups: dict[str, list[tuple]] = {}
        for parts in entries:
            groups.setdefault(macro_name(*parts), []).append(parts)
        names: dict[tuple, str] = {}
        for base, keys in groups.items():
            for parts in keys:
                names[parts] = base if len(keys) == 1 else base + self._suffix(parts)
        super().__init__({names[parts]: value for parts, value in entries.items()})
        self.names = names

    @staticmethod
    def _suffix(parts: tuple) -> str:
        import hashlib
        digest = hashlib.sha1("\x1f".join(parts).encode("utf-8", "surrogatepass")).hexdigest()[:6]
        return "X" + "".join(chr(ord("a") + int(c, 16)) for c in digest)      # macro names hold letters only

    def name(self, *parts: str) -> str:
        return self.names.get(tuple(str(p) for p in parts)) or macro_name(*parts)


def fmt(x: float, signed: bool = False, digits: int = 3) -> str:
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "n/a"
    return f"{x:+.{digits}f}" if signed else f"{x:.{digits}f}"


def fmt_p(p: float) -> str:
    return "n/a" if p is None or not np.isfinite(p) else (f"{p:.2g}" if p < 0.001 else f"{p:.3f}")


def load_rows(run_dir: Path) -> pd.DataFrame:
    rows = sorted((Path(run_dir) / "rows").glob("*.json"))
    if rows:
        return pd.DataFrame([json.loads(p.read_text(encoding="utf-8")) for p in rows])
    csv = next(iter(sorted(Path(run_dir).glob("all_rows_real.csv"))), None)
    if csv is None:
        raise FileNotFoundError(f"{run_dir}: no rows/*.json or all_rows_real.csv")
    return pd.read_csv(csv)


def model_matrix(df: pd.DataFrame, arm: str, metric: str) -> pd.DataFrame:
    suffix = f"_{arm}_{metric}"
    cols = {c[2:-len(suffix)]: c for c in df if c.startswith("m_") and c.endswith(suffix)}
    mat = pd.DataFrame({m: pd.to_numeric(df[c], errors="coerce") for m, c in cols.items()})
    mat.index = df["task"].astype(str)
    return mat


def declared_pairs() -> list[tuple[str, str]]:
    from grnbench.declared_pairs import DECLARED_PAIRS
    return list(DECLARED_PAIRS)


def run_family_record(run_dir: Path) -> dict:
    """The family recorded at plan time for the run in ``run_dir`` (the copy ``run`` pinned in its
    RUN_CONFIG.json), as ``real_bench.report`` uses it; the code's declaration, said once, if none.
    A family found only in a task manifest was added after the run started and is refused."""
    from grnbench.declared_pairs import declared_family
    from grnbench.eval.family import run_family

    return run_family(run_dir, declared_family())


def recorded_run_family(run_dir: Path) -> dict | None:
    """The family pinned for the run in ``run_dir``, resolved as ``run_family_record`` does; None
    when the run recorded none (callers then keep the code's declaration, as before #175)."""
    from grnbench.declared_pairs import declared_family
    from grnbench.eval.family import recorded_family, resolve_family

    recorded = recorded_family(run_dir)
    return None if recorded is None else resolve_family(recorded, declared_family(), Path(run_dir).resolve())


def comparisons(df: pd.DataFrame, metric: str, arm: str, pairs=None) -> list[dict]:
    """Declared pairs present in the data: compare_units per pair, Holm over the directed family.
    ``pairs``: the run's recorded pairs (``run_family_record``); None = the code's declaration."""
    from grnbench.eval.comparison import compare_units, holm_adjust

    mat = model_matrix(df, arm, metric)
    recs, raw = [], []
    for a, b in (declared_pairs() if pairs is None else pairs):
        if a not in mat or b not in mat:
            continue
        pair = mat[[a, b]].dropna()
        if len(pair) < 3:
            continue
        res = compare_units(pair)["pairs"][0]
        recs.append({"a": a, "b": b, "n": len(pair), "diff": float(res["difference"]),
                     "ci": res["simultaneous_ci"]})
        raw += [res["p_a_gt_b"], res["p_b_gt_a"]]
    if recs:
        adj = holm_adjust(raw)
        for i, r in enumerate(recs):
            r["p_a_gt_b"], r["p_b_gt_a"], r["family"] = float(adj[2 * i]), float(adj[2 * i + 1]), len(raw)
            r["supported"] = r["a"] if r["p_a_gt_b"] < .05 else r["b"] if r["p_b_gt_a"] < .05 else "unresolved"
    return recs


def table_from_dict(data: dict, caption: str) -> str:
    """Two-column key/value table (after the thesis pipeline's ``create_table_from_dict``)."""
    rows = "\n".join(f"{tex_escape(k)} & {tex_escape(v)} \\\\" for k, v in data.items() if v not in (None, ""))
    return ("\\begin{table}[H]\\centering\\small\n"
            f"\\caption{{{tex_escape(caption)}}}\n"
            "\\begin{tabular}{p{0.3\\linewidth}p{0.62\\linewidth}}\\toprule\n"
            f"{rows}\n\\bottomrule\\end{{tabular}}\\end{{table}}\n")


# --------------------------------------------------------------------------- experiment record

def find_record(exp: str, root: Path | None = None) -> Path | None:
    project_root = root if root is not None else find_project_root()
    if project_root is None:
        return None
    p = project_root / "experiments" / f"{exp}.md"
    return p if p.exists() else None


def record_fields(record: Path | None) -> dict[str, str]:
    """'- key: value' bullets of an experiment record (continuation lines appended).

    A later '- status:' replaces an earlier one (a reproduction signed in section 4b supersedes 'done'), except a
    section that only REGISTERS a rerun that has not produced a result ('registered before the run'): that is not
    the record's status, and it used to win just by being the last bullet of the file."""
    if record is None:
        return {}
    fields, key, fence = {}, None, False
    for line in record.read_text(encoding="utf-8").splitlines():
        if line.strip().startswith("```"):        # fenced code is never part of a value
            fence = not fence
            continue
        if fence:
            continue
        # a key is anything up to the first ': ' (commas, semicolons and backticks allowed)
        m = re.match(r"^- ([A-Za-z][^:]*?):(?:\s+(.*))?$", line)
        if m:
            key = m.group(1).strip().lower()
            if key == "status" and "status" in fields and re.match(r"[\s*_]*registered\b", m.group(2) or "", re.I):
                key = None                       # kept the earlier status; the continuation lines go with this bullet
                continue
            fields[key] = (m.group(2) or "").strip()
        elif key and line.startswith("  "):
            fields[key] += " " + line.strip()
        elif not line.strip() or line.startswith("#"):
            key = None
    return fields


def _plain_record_value(value: str) -> str:
    """Remove lightweight Markdown decoration before inserting record text into LaTeX prose."""
    return re.sub(r"[*_`]", "", str(value)).strip().rstrip(".")


def _record_kind(fields: dict) -> str:
    """'confirmatory' or 'exploratory' when the record's type says so, else its first word, else 'not recorded'.
    The one fallback for the Status line, the primary comparison and Limitations: a record without a type is
    never called exploratory (#339), and only a confirmatory type supports a headline claim."""
    value = _plain_record_value(fields.get("type") or "").lower()
    if not value:
        return "not recorded"
    m = re.search(r"\b(confirmatory|exploratory)\b", value)
    return m.group(1) if m else value.split()[0]


def resolve_input(target: str, root: Path | None = None) -> tuple[Path, str | None]:
    """A run directory, or an EXP id whose record names its `report input:` folder."""
    p = Path(target)
    if p.is_dir():
        exp = next((part for part in p.resolve().parts[::-1] if part.startswith("EXP-")), None)
        return p, exp
    project_root = root if root is not None else find_project_root()
    if project_root is None:
        raise FileNotFoundError(f"{target}: not a folder and grnbench repository root not found")
    rec = find_record(target, project_root)
    if rec is None:
        raise FileNotFoundError(f"{target}: not a folder and no experiments/{target}.md")
    f = record_fields(rec)
    # the path is the first `quoted` span; records add a full stop or prose after it
    value = f.get("report input", "")
    quoted = re.search(r"`([^`]+)`", value)
    folder = quoted.group(1).strip() if quoted else value.strip()
    if not folder:
        folder = f"benchmarks/results/{target}"
    return project_root / folder, target


# --------------------------------------------------------------------------- build

def _tables(df: pd.DataFrame, out: Path, family: dict | None = None) -> tuple[dict, list[str], dict]:
    """``family``: the run's recorded family, whose pairs, metrics and arms are compared; None =
    the code's declaration (pairs) with METRICS and ARMS."""
    entries: dict[tuple, str] = {}          # the parts of each macro name -> its value (MacroNames resolves clashes)
    (out / "tables").mkdir(parents=True, exist_ok=True)
    auto, base = model_matrix(df, "auto", "auprc_ratio"), model_matrix(df, "baseline", "auprc_ratio")
    n_rows = len(df)
    entries[("n", "datasets")] = str(n_rows)
    lines = [r"\begin{table}[H]\centering\small",
             r"\caption{Reference recovery per model (CollecTRI evaluation half; AUPRC ratio, "
             r"1 = random). Unit = dataset; n per model shown.}",
             r"\begin{tabular}{lrrrr}\toprule",
             r"model & n & mean (auto) & median (auto) & mean (baseline) \\ \midrule"]
    for m in auto.mean().sort_values(ascending=False).index:
        a = auto[m].dropna()
        b = base[m].dropna() if m in base else pd.Series(dtype=float)
        entries[("mean", "auprc_ratio", "auto", str(m))] = fmt(a.mean())
        entries[("n", "auto", str(m))] = str(len(a))
        lines.append(f"{tex_escape(m)} & {len(a)} & {fmt(a.mean())} & {fmt(a.median())} & {fmt(b.mean())} \\\\")
    lines += [r"\bottomrule\end{tabular}\end{table}"]
    (out / "tables" / "models.tex").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # per unit (the thesis report's per-fold table): one row per dataset, auto arm
    cols = list(auto.mean().sort_values(ascending=False).index)
    # full dataset names, wrapping after each '__' in a fixed column, and model names set vertically: ten models fit
    # the page at normal size, more go to a second table (the whole table shrunk to the line width was unreadable
    # and cut the names at 48 characters, #339)
    shown = [str(task).replace("cxg__", "") for task in auto.index]
    names = [tex_escape(s if shown.count(s) == 1 else f"{s}~{shown[:i + 1].count(s)}").replace(r"\_\_", r"\_\_\allowbreak{}")
             for i, s in enumerate(shown)]
    t = []
    for start in range(0, len(cols), PER_DATASET_MODELS):
        part = cols[start:start + PER_DATASET_MODELS]
        more = (f" (models {start + 1} to {start + len(part)} of {len(cols)})"
                if len(cols) > PER_DATASET_MODELS else "")
        t += [r"\begin{table}[H]\centering\small\setlength{\tabcolsep}{4pt}",
              r"\caption{AUPRC ratio per dataset, auto pipeline (1 = random); the unit of analysis" + more + ".}",
              r"\begin{tabular}{>{\raggedright\arraybackslash}p{0.34\linewidth}" + "r" * len(part) + r"}\toprule",
              "dataset & " + " & ".join(r"\rotatebox{90}{" + tex_escape(c) + "}" for c in part) + r" \\ \midrule"]
        for name, (_, r) in zip(names, auto[part].iterrows()):
            t.append(name + " & " + " & ".join(fmt(v, digits=2) for v in r) + r" \\")
        t.append(r"\midrule")
        for label, fn in (("mean", "mean"), ("median", "median"), ("SD", "std")):
            t.append(label + " & " + " & ".join(fmt(getattr(auto[c].dropna(), fn)(), digits=2) for c in part) + r" \\")
        t += [r"\bottomrule\end{tabular}\end{table}"]
    if not cols:   # a candidate study's rows carry no per-model scores: an empty tabular breaks LaTeX
        t = [r"\emph{No per-model AUPRC ratio in this run's rows, so no per-dataset table.}"]
    (out / "tables" / "per_dataset.tex").write_text("\n".join(t) + "\n", encoding="utf-8")

    comp_inputs, all_comps = [], {}
    pairs = [tuple(p) for p in family["pairs"]] if family else None
    for metric in (family["metrics"] if family else METRICS):
        label = METRICS.get(metric, metric)
        for arm in (family["arms"] if family else ARMS):
            recs = comparisons(df, metric, arm, pairs=pairs)
            if not recs:
                continue
            all_comps[(metric, arm)] = recs
            name = f"comparisons_{re.sub(r'[^A-Za-z0-9_-]', '_', f'{metric}_{arm}')}"
            while f"\\input{{tables/{name}.tex}}" in comp_inputs:      # two labels that sanitise alike keep both tables
                name += "_x"
            t = [r"\begin{table}[H]\centering\small",
                 f"\\caption{{Declared comparisons, {tex_escape(label)}, {tex_escape(arm)} pipeline: paired t over "
                 f"datasets (compare\\_units), one-sided p per direction, Holm over {recs[0]['family']} "
                 f"directed hypotheses; 95\\% interval of the mean paired difference, per pair, not "
                 f"adjusted for multiplicity (decisions by Holm only).}}",
                 r"\begin{tabular}{llrrlrrl}\toprule",
                 # short header cell, stacked on two lines (the caption carries the full label): the long
                 # label pushed the table about 166 pt into the margin (LM review of #189)
                 r"A & B & n & mean A$-$B & \shortstack{95\% interval\\(per pair)} & "
                 r"$p_{A>B}$ Holm & $p_{B>A}$ Holm & supported \\ \midrule"]
            for r in recs:
                lo, hi = r["ci"] if r["ci"] and r["ci"][0] is not None else (None, None)
                ci = "unbounded" if lo is None else f"[{fmt(lo, True)}, {fmt(hi, True)}]"
                t.append(f"{tex_escape(r['a'])} & {tex_escape(r['b'])} & {r['n']} & {fmt(r['diff'], True)} & "
                         f"{ci} & {fmt_p(r['p_a_gt_b'])} & {fmt_p(r['p_b_gt_a'])} & {tex_escape(r['supported'])} \\\\")
                key = (str(metric), str(arm), str(r["a"]), "vs", str(r["b"]))
                entries[("diff", *key)] = fmt(r["diff"], True)
                entries[("ciLow", *key)] = "n/a" if lo is None else fmt(lo, True)
                entries[("ciHigh", *key)] = "n/a" if hi is None else fmt(hi, True)
                entries[("pHolm", *key)] = fmt_p(r["p_a_gt_b"])
                entries[("pHolmRev", *key)] = fmt_p(r["p_b_gt_a"])
                entries[("n", *key)] = str(r["n"])
                entries[("family", str(metric), str(arm))] = str(r["family"])
            t += [r"\bottomrule\end{tabular}\end{table}"]
            (out / "tables" / f"{name}.tex").write_text("\n".join(t) + "\n", encoding="utf-8")
            comp_inputs.append(f"\\input{{tables/{name}.tex}}")
    return MacroNames(entries), comp_inputs, all_comps


def _primary(fields: dict, comps: dict, names: "MacroNames | None" = None) -> str:
    """Pre-registered decision rule applied to the data. Co-primary hypotheses are
    separated by ';' in the record field and get one paragraph each (same family)."""
    # Only fragments that parse as "A > B | metric | arm" are hypotheses: a note after the spec
    # may itself contain ';' (EXP-20260925-LM-2: "...; no content change)").
    specs = [s for s in fields.get("primary comparison", "").split(";") if _PRIMARY_RE.match(s)] or [""]
    return "".join(_primary_one(s, fields, comps, names) for s in specs)


_PRIMARY_RE = re.compile(r"\s*`?([\w]+)\s*>\s*([\w]+)\s*\|\s*([\w]+)\s*\|\s*([\w]+)")


def _primary_one(spec: str, fields: dict, comps: dict, names: "MacroNames | None" = None) -> str:
    nm = names.name if names is not None else macro_name
    m = re.match(r"\s*`?([\w]+)\s*>\s*([\w]+)\s*\|\s*([\w]+)\s*\|\s*([\w]+)", spec)
    kind = _record_kind(fields)
    if not m:
        return ("No machine-readable primary comparison in the record (field "
                "\\texttt{primary comparison: A > B | metric | arm}); results are descriptive.\n")
    a, b, metric, arm = m.groups()
    rec = next((r for r in comps.get((metric, arm), []) if r["a"] == a and r["b"] == b), None)
    if rec is None:
        return f"The primary comparison {tex_escape(a)} vs {tex_escape(b)} has no data in this run.\n"
    key = (metric, arm, a, "vs", b)
    verdict = ("supported" if rec["p_a_gt_b"] < .05 else "refuted" if rec["p_b_gt_a"] < .05
               else "inconclusive (not resolved; this is not evidence of equality)")
    label = ("Pre-registered primary hypothesis" if kind == "confirmatory"
             else "Primary comparison (exploratory)" if kind == "exploratory"
             else f"Primary comparison (type {tex_escape(kind)})")
    caveat = ("" if kind == "confirmatory" else " Exploratory: this cannot support a headline claim."
              if kind == "exploratory" else " The record does not mark it confirmatory: this cannot support a headline claim.")
    return (f"\\paragraph{{{label}.}} {tex_escape(a)} $>$ {tex_escape(b)} on {tex_escape(METRICS.get(metric, metric))}, "
            f"{tex_escape(arm)} pipeline. Mean paired difference \\{nm('diff', *key)}{{}} "
            f"(95\\% interval per pair, not adjusted for multiplicity, \\{nm('ciLow', *key)}{{}} to \\{nm('ciHigh', *key)}{{}}), "
            f"n = \\{nm('n', *key)}{{}} datasets, paired t, Holm over "
            f"\\{nm('family', metric, arm)}{{}} directed hypotheses: "
            f"$p_{{\\mathrm{{Holm}}}}$ = \\{nm('pHolm', *key)}{{}}. Verdict by the rule fixed in the "
            f"record: \\textbf{{{verdict}}}."
            + caveat + "\n")


def _methods(fields: dict, df: pd.DataFrame) -> str:
    keys = ["type", "hypothesis", "question", "primary endpoint", "secondary endpoints",
            "unit of analysis", "datasets", "exclusions", "exclusion rules", "comparison family",
            "test", "seeds", "models", "code", "environment", "data", "machine"]
    # a record key may carry a parenthetical, e.g. "secondary endpoints (reported, not used for h1)"
    found = [next((f for f in fields if f == k or f.startswith(k + " (")), None) for k in keys]
    items = [f"\\item[{tex_escape(f)}] {tex_escape(_plain_record_value(fields[f]) if f == 'type' else fields[f])}"
             for f in found if f and fields.get(f)]
    models = sorted({c[2:].rsplit("_auto_", 1)[0] for c in df if c.startswith("m_") and "_auto_auprc_ratio" in c})
    items.append(f"\\item[models scored] {tex_escape(', '.join(models))}")
    return "\\begin{description}\n" + "\n".join(items) + "\n\\end{description}\n"


def _limitations(fields: dict, df: pd.DataFrame, kind: str) -> str:
    items = []
    if kind == "exploratory":
        items.append("Exploratory experiment: results need a confirmatory rerun before a headline claim.")
    elif kind != "confirmatory":
        items.append(f"Experiment type {tex_escape(kind)}, not confirmatory: results need a confirmatory record "
                     "and run before a headline claim.")
    for k in ("deviations", "deviations from section 1"):
        if fields.get(k) and not fields[k].lower().startswith("none"):
            items.append("Recorded deviation: " + tex_escape(fields[k]))
    dbl = [c for c in df if c.endswith("_doublets")]
    if dbl:
        fb = df[dbl].astype(str).apply(lambda s: s.str.contains("heuristic")).any(axis=1)
        if fb.any():
            items.append(f"Doublet calling fell back to the heuristic in {int(fb.sum())} of {len(df)} datasets.")
    else:
        items.append("The run did not record which doublet caller ran (rows predate the fallback record).")
    if "error" in df and df["error"].notna().any():
        items.append(f"{int(df['error'].notna().sum())} datasets errored: "
                     + tex_escape(", ".join(df.loc[df['error'].notna(), 'task'].astype(str))))
    errs = [c for c in df if c.startswith("m_") and c.endswith("_error")]
    for c in errs:
        n = int(df[c].notna().sum())
        if n:
            items.append(f"Model error in {n} dataset(s): {tex_escape(c[2:-6])}.")
    if not items:
        items.append("None recorded.")
    return "\\begin{itemize}\n" + "\n".join(f"\\item {i}" for i in items) + "\n\\end{itemize}\n"


_TEX_SAFE_PATH = re.compile(r"[A-Za-z0-9_./+@=, -]+")


def _figures(run_dir: Path, out: Path) -> str:
    viz = next((d for d in (run_dir / "viz", run_dir.parent / "viz", out / "viz") if d.is_dir()), None)
    if viz is None:
        return "No figures: run \\texttt{grnbench viz} on the run folder first.\n"
    index = (viz / "index.md").read_text(encoding="utf-8") if (viz / "index.md").exists() else ""
    blocks = []
    for png in sorted(viz.rglob("*.png")):
        rel = png.relative_to(viz).as_posix()
        line = next((l for l in index.splitlines() if rel in l or png.name in l), "")
        # "- [qc_X.png](qc_X.png) (n = 3799 cells) - built from `tasks.json`" -> "qc_X (n = 3799 cells), built from
        # tasks.json": the list dash goes, the link keeps its text (the figure's name; its question is only drawn
        # inside the PNG), and the '*' of 'rows/*.json' stays (#339)
        cap = re.sub(r"!?\[([^\]]*)\]\([^)]*\)", lambda m: Path(m.group(1)).stem, re.sub(r"^\s*[-+*]\s+", "", line))
        cap = " ".join(re.sub(r"\*\*|[`|#]", " ", cap.replace(" - built from ", ", built from ")).split())
        cap = cap.strip(" -") or png.stem
        # referenced in place (no copy): path relative to the .tex file
        try:
            src = os.path.relpath(png, out).replace(os.sep, "/")
        except ValueError:                      # another drive: there is no relative path
            src = ""
        if not _TEX_SAFE_PATH.fullmatch(src):
            # braces, %, #, $, &, ^, ~, a backslash or a control character in a path cannot be written in
            # \includegraphics{...} without unbalancing it or running something: say so, do not guess
            blocks.append(f"\\emph{{Figure not included: the file name {tex_escape(png.name)} has characters "
                          "LaTeX cannot read in a path (or no relative path exists); rename the file.}\n")
            continue
        blocks.append("\\begin{figure}[H]\\centering\n"
                      # a tall figure (the embeddings are 1.5 times taller than wide) capped below the text height:
                      # one too tall for a page, after a section heading, left a blank page (#339)
                      f"\\includegraphics[width=0.85\\linewidth,height=0.75\\textheight,keepaspectratio]{{{src}}}\n"
                      f"\\caption{{{tex_escape(cap)}}}\n\\end{{figure}}")
    return "\n".join(blocks) + "\n" if blocks else "No figures found in the viz folder.\n"


def _diagnostics_tex(document: dict | None) -> str:
    """LaTeX rendering of the same validated rows used by Markdown and HTML."""
    from grnbench.diagnostics import diagnostics_view, format_choices, format_dimensions

    view = diagnostics_view(document)
    if not view["available"]:
        return tex_escape(view["note"]) + "\n"
    summary = (
        "Overall outcome: " + tex_escape(view["outcome"])
        + "; selected candidate: " + tex_escape(view["selected_candidate"] or "none")
        + "; usable candidates: "
        + tex_escape(", ".join(view["usable_candidates"]) or "none") + ".\n"
    )
    rows = []
    for entry in view["entries"]:
        failure = "--"
        if entry["failure_category"]:
            failure = f"{entry['failure_category']}: {entry['message']}"
        values = (
            entry["stage"], entry["name"], entry["context"], entry["outcome"],
            format_dimensions(entry["before"]), format_dimensions(entry["after"]),
            format_choices(entry["choices"]), failure,
        )
        rows.append(" & ".join(tex_escape(value) for value in values) + r" \\")
    table = (
        r"\begin{small}\begin{tabular}{llllllp{0.20\linewidth}p{0.20\linewidth}}" + "\n"
        r"\toprule stage & candidate/model & context & outcome & before & after & choices & failure \\ \midrule" + "\n"
        + "\n".join(rows) + "\n" + r"\bottomrule\end{tabular}\end{small}" + "\n"
    )
    return summary + table + _override_tex(view) + _forced_tex(view) + _retention_tex(view)


def _override_tex(view: dict) -> str:
    """A mixed-nomenclature override (D-038), from the same rows as the Markdown and HTML reports."""
    from grnbench.diagnostics import OVERRIDE_TITLE, override_sections

    out = []
    for entry, head, items in override_sections(view):
        out.append("\n\\paragraph{" + tex_escape(OVERRIDE_TITLE) + "} "
                   + tex_escape(f"{entry['stage']} {entry['name']}, context {entry['context']}: {head}") + "\n"
                   + "\\begin{itemize}\n" + "".join("\\item " + tex_escape(item) + "\n" for item in items)
                   + "\\end{itemize}\n")
    return "".join(out)


def _forced_tex(view: dict) -> str:
    """Entries that went past failed QC gates, from the same rows as the Markdown and HTML reports."""
    from grnbench.diagnostics import forced_gate_sections

    return "".join("\n\\textbf{" + tex_escape(f"{entry['stage']} {entry['name']}, context {entry['context']}: {sentence}.")
                   + "}\n" for entry, sentence in forced_gate_sections(view))


def _retention_tex(view: dict) -> str:
    """The retention ledger rows of the same view (one small table per prep entry)."""
    from grnbench.diagnostics import RETENTION_COLUMNS, RETENTION_NOTE, retention_sections

    sections = retention_sections(view)
    if not sections:
        return ""
    out = ["\n\\paragraph{Retention ledger} " + tex_escape(RETENTION_NOTE) + "\n"]
    head = " & ".join(tex_escape(c) for c in RETENTION_COLUMNS) + r" \\ \midrule"
    for entry, rows in sections:
        # '>' is not a text glyph in the default (OT1) font encoding: draw the arrow in math mode
        body = "\n".join(" & ".join(tex_escape(v).replace(" -> ", r" $\to$ ") for v in row) + r" \\"
                         for row in rows)
        out.append(
            tex_escape(f"{entry['stage']} {entry['name']}, context {entry['context']}:") + "\n"
            # both TF name columns hold up to 20 names: they wrap instead of widening the table
            r"\begin{small}\begin{tabular}{llllp{0.22\linewidth}p{0.22\linewidth}}" + "\n"
            r"\toprule " + head + "\n" + body + "\n" + r"\bottomrule\end{tabular}\end{small}" + "\n")
    return "\n".join(out)


def build_report(target: str, exp: str | None = None, out: Path | None = None,
                 root: Path | None = None, compile_pdf: bool = True) -> Path:
    project_root = root if root is not None else find_project_root()
    run_dir, exp_found = resolve_input(target, project_root)
    exp = exp or exp_found or run_dir.name
    rec = find_record(exp, project_root) if project_root else None
    fields = record_fields(rec)
    df = load_rows(run_dir)
    from grnbench.diagnostics import read_diagnostics
    diagnostics = read_diagnostics(run_dir)
    out = Path(out or run_dir / "latex")
    out.mkdir(parents=True, exist_ok=True)
    # the Holm family frozen for this run at plan time, not the code's current declaration
    family = run_family_record(run_dir) if any(str(c).startswith("m_") for c in df) else None
    macros, comp_inputs, comps = _tables(df, out, family=family)
    commit_file = next((f for f in (run_dir / "CODE_COMMIT", run_dir.parent / "CODE_COMMIT") if f.exists()), None)
    config = {"experiment": exp, "type": _plain_record_value(fields.get("type") or "not recorded"),
              "owner": fields.get("owner"),
              "datasets (rows)": str(len(df)), "models": ", ".join(sorted(
                  {c[2:].rsplit("_auto_", 1)[0] for c in df if c.startswith("m_") and c.endswith("_auto_auprc_ratio")})),
              # the arms the statistics used: the recorded family's, the code's only without one
              "arms": ", ".join(family["arms"] if family else ARMS), "code": fields.get("code"),
              "code commit (run folder)": commit_file.read_text(encoding="utf-8").strip() if commit_file else None,
              "environment": fields.get("environment"), "machine": fields.get("machine"),
              "seeds": fields.get("seeds"), "run folder": _rel(run_dir, project_root),
              "generated": datetime.now().strftime("%Y-%m-%d %H:%M")}
    (out / "tables" / "configuration.tex").write_text(
        table_from_dict(config, "Configuration of the run, from the experiment record and the run folder."),
        encoding="utf-8")
    (out / "values.tex").write_text(
        "% generated by grnbench report from result files - do not edit\n"
        + "\n".join(f"\\newcommand{{\\{k}}}{{{v}}}" for k, v in sorted(macros.items())) + "\n",
        encoding="utf-8")
    kind = _record_kind(fields)
    status_value = _plain_record_value(fields.get("status", "not recorded"))
    reproduced = _plain_record_value(fields.get("reproduced by", "nobody yet"))
    status = (f"Experiment {tex_escape(exp)}, type: {tex_escape(kind)}. "
              f"Record status: {tex_escape(status_value)}. "
              f"Reproduced by: {tex_escape(reproduced)}.")
    title = next((l[2:].strip() for l in (rec.read_text(encoding="utf-8").splitlines()
                                            if rec else []) if l.startswith("# ")), exp)
    parts = {"TITLE": tex_escape(title), "EXP": tex_escape(exp), "STATUS": status, "METHODS": _methods(fields, df),
             "DIAGNOSTICS": _diagnostics_tex(diagnostics), "PRIMARY": _primary(fields, comps, macros),
             "COMPARISON_TABLES": "\n".join(comp_inputs), "FIGURES": _figures(run_dir, out),
             "LIMITATIONS": _limitations(fields, df, kind)}
    # one pass: a value that holds the text of another placeholder (a model called <<METHODS>>) is not expanded again
    tex = re.sub(r"<<([A-Z_]+)>>", lambda m: parts[m.group(1)], REPORT_TEMPLATE)
    main = out / "report.tex"
    main.write_text(tex, encoding="utf-8")
    if compile_pdf and compile_tex(main) is None:
        _text_fallback(out, exp, config, comps, diagnostics)
    return main


def _rel(path: Path, root: Path | None) -> str:
    if root is None:
        return Path(path).name
    try:
        return Path(path).resolve().relative_to(Path(root).resolve()).as_posix()
    except ValueError:
        return Path(path).name


def _text_fallback(out: Path, exp: str, config: dict, comps: dict,
                   diagnostics: dict | None = None) -> Path:
    """Plain-text report when no TeX engine is installed (the thesis pipeline did the same when
    ReportLab was missing): configuration and every declared comparison, from the same numbers."""
    from grnbench.report import md_text
    lines = [f"# {md_text(exp)}: report (text fallback, no TeX engine found)", ""]
    lines += [f"- {md_text(k)}: {md_text(v)}" for k, v in config.items() if v not in (None, "")]
    for (metric, arm), recs in comps.items():
        lines += ["", f"## {md_text(METRICS.get(metric, metric))}, {md_text(arm)} pipeline (paired t, Holm over "
                      f"{recs[0]['family']} directed hypotheses; intervals per pair, not adjusted for "
                      "multiplicity)", "",
                  "| A | B | n | mean A-B | 95% interval, per pair, not adjusted for multiplicity | "
                  "p(A>B) Holm | p(B>A) Holm | supported |",
                  "|---|---|---|---|---|---|---|---|"]
        for r in recs:
            lo, hi = r["ci"] if r["ci"] and r["ci"][0] is not None else (None, None)
            ci = "unbounded" if lo is None else f"[{fmt(lo, True)}, {fmt(hi, True)}]"
            lines.append(f"| {md_text(r['a'])} | {md_text(r['b'])} | {r['n']} | {fmt(r['diff'], True)} | {ci} | "
                         f"{fmt_p(r['p_a_gt_b'])} | {fmt_p(r['p_b_gt_a'])} | {md_text(r['supported'])} |")
    from grnbench.diagnostics import render_diagnostics_markdown
    lines += ["", render_diagnostics_markdown(diagnostics)]
    path = out / "report_fallback.md"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def write_bib(path: Path) -> int:
    from grnbench.kb import REFERENCES
    entries = []
    for r in REFERENCES.values():
        field = "doi" if "doi.org/" in r.link else "url"
        val = r.link.split("doi.org/", 1)[1] if field == "doi" else r.link
        entries.append(f"@misc{{{r.key},\n  note = {{{tex_escape(r.citation)}}},\n  {field} = {{{val}}}\n}}")
    path.write_text("\n\n".join(entries) + "\n", encoding="utf-8")
    return len(entries)


def build_paper(out: Path | None = None, root: Path | None = None, compile_pdf: bool = True) -> Path:
    """One draft from the confirmatory experiments listed in paper/CLAIMS.md."""
    project_root = root if root is not None else find_project_root()
    if project_root is None or not (project_root / "paper" / "CLAIMS.md").exists():
        raise FileNotFoundError(
            "grnbench report --paper requires a grnbench repository checkout (paper/CLAIMS.md not found)"
        )
    out = Path(out or project_root / "paper" / "build")
    out.mkdir(parents=True, exist_ok=True)
    claims = (project_root / "paper" / "CLAIMS.md").read_text(encoding="utf-8")
    exps = []
    for line in claims.splitlines():
        cells = [c.strip() for c in line.split("|")]
        if len(cells) > 6 and cells[5] in ("confirmed", "reproduced-computational", "reproduced"):
            exps += [e for e in re.findall(r"EXP-[\w-]+", cells[3]) if e not in exps]
    sections = []
    for exp in exps:
        fields = record_fields(find_record(exp, project_root))
        if not fields.get("type", "").lower().startswith(("confirmatory", "**confirmatory")):
            continue
        sub = build_report(exp, out=out / exp, root=project_root, compile_pdf=False)
        # every experiment defines the same macro names: prefix them per experiment
        # (\gbDiff... -> \gbEXP...LMTwoDiff...) so sections do not redefine each other's numbers
        tag = macro_name(exp)[2:]
        for f in (out / exp / "values.tex", sub):
            f.write_text(re.sub(r"\\gb(?=[A-Z])", lambda _m: "\\gb" + tag, f.read_text(encoding="utf-8")),
                         encoding="utf-8")
        body = sub.read_text(encoding="utf-8")
        body = body.split("\\maketitle", 1)[1].split("\\end{document}", 1)[0]
        body = body.replace("\\input{", f"\\input{{{exp}/")
        body = re.sub(r"(\\includegraphics\[[^\]]*\]\{)", lambda m: m.group(1) + f"{exp}/", body)
        body = body.replace("\\section{", "\\subsection{").replace("\\section*{", "\\subsection*{")
        title = tex_escape(exp)
        sections.append(f"\\input{{{exp}/values.tex}}\n\\section{{{title}}}\n{body}")
    n_refs = write_bib(out / "references.bib")
    tex = PAPER_TEMPLATE.replace("<<SECTIONS>>", "\n".join(sections) if sections else
                                 "No confirmed or reproduced claim in paper/CLAIMS.md yet.\n")
    main = out / "paper.tex"
    main.write_text(tex, encoding="utf-8")
    print(f"paper draft: {len(sections)} experiment section(s), {n_refs} references")
    if compile_pdf:
        compile_tex(main)
    return main


def compile_tex(main: Path) -> Path | None:
    """latexmk, else tectonic, else pdflatex; an engine that fails falls through to the next.
    None (with its errors, or with instructions when no engine is installed) if none wrote a PDF."""
    main = Path(main)
    failed = []
    for cmd in (["latexmk", "-pdf", "-interaction=nonstopmode", "-quiet", main.name],
                ["tectonic", main.name],
                ["pdflatex", "-interaction=nonstopmode", main.name]):
        if shutil.which(cmd[0]):
            pdf = main.with_suffix(".pdf")
            pdf.unlink(missing_ok=True)       # an old PDF of an earlier report is not this build's result
            res = subprocess.run(cmd, cwd=main.parent, capture_output=True, text=True,
                                 encoding="utf-8", errors="replace")
            if pdf.exists():
                print(f"compiled {pdf}")
                return pdf
            errs = [l for l in (res.stdout + res.stderr).splitlines() if l.startswith(("!", "error"))]
            failed.append(f"{cmd[0]} ran but wrote no PDF for {main}:\n" + "\n".join(errs[:5]))
    if failed:
        print("\n".join(failed))
        return None
    print(f"no TeX engine found: wrote {main}. Build it with one of: `latexmk -pdf {main.name}` "
          f"(TeX Live / MiKTeX), `tectonic {main.name}`, or `quarto install tinytex` then latexmk, "
          f"run inside {main.parent}")
    return None
