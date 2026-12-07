"""Assemble the paper's narrative Markdown from its reviewed section files.

The generated experiment report from ``grnbench report --paper`` is a
different artifact.  This module builds only the narrative working draft and
does not claim to produce a submission PDF.
"""
from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Sequence


SECTION_FILES = (
    "00_front_abstract.md",
    "01_introduction.md",
    "02_tool.md",
    "03_methods.md",
    "04_results.md",
    "05_discussion_availability.md",
    "06_references.md",
)


def assemble_manuscript(repo_root: Path) -> str:
    """Return the deterministic narrative manuscript in publication order."""
    section_dir = repo_root / "paper" / "manuscript" / "sections"
    missing = [name for name in SECTION_FILES if not (section_dir / name).is_file()]
    if missing:
        raise FileNotFoundError(f"missing manuscript section(s): {', '.join(missing)}")
    chunks = [(section_dir / name).read_text(encoding="utf-8").rstrip() for name in SECTION_FILES]
    return "\n\n---\n\n".join(chunks) + "\n"


_COMMENT = re.compile(r"[ \t]*<!--.*?-->", re.DOTALL)
_BLANK_RUNS = re.compile(r"\n[ \t]*(?:\n[ \t]*){2,}")


def strip_source_comments(text: str) -> str:
    """Remove HTML source comments and the spaces or tabs just before each one.

    A comment placed before punctuation ("only <!-- src -->.") must not leave a space before it ("only.").
    Newlines are kept, so paragraphs stay apart; a comment between two words keeps the space after it.
    """
    return _COMMENT.sub("", text)


def render_public(text: str) -> str:
    """Return the text a reader sees: source comments stripped, runs of blank lines collapsed to one."""
    out = _BLANK_RUNS.sub("\n\n", strip_source_comments(text))
    return out.strip() + "\n"


_MARKER = re.compile(r"\[(?:DECISION|DETAIL NEEDED|NUMBER NEEDED|TABLE NEEDED|URL NEEDED|DOI NEEDED)[^\]]*\]")
_PANDOC_FALLBACK = Path(r"C:\Program Files\Quarto\bin\tools\pandoc.exe")
# (caption file in paper/manuscript/sections, image in paper/figures); a missing one prints a red marker.
_FIGURES = (
    ("fig1_caption.md", "fig1_workflow.pdf"),
    ("fig2_caption.md", "fig_reference_free.pdf"),
    ("fig3_caption.md", "fig_motif_lift.pdf"),
)


# Inline code is set in \texttt, which never breaks a line: let long paths wrap after / _ . - and similar.
_LUA_CODE = r"""
local esc = {["\\"]="\\textbackslash{}", ["{"]="\\{", ["}"]="\\}", ["$"]="\\$", ["&"]="\\&", ["#"]="\\#",
             ["^"]="\\^{}", ["_"]="\\_", ["%"]="\\%", ["~"]="\\~{}"}
function Code(c)
  local s = c.text:gsub(".", function(ch)
    local e = esc[ch] or ch
    if ch:find("[/_.%-=,:]") then e = e .. "\\allowbreak{}" end
    return e
  end)
  return pandoc.RawInline("latex", "\\texttt{" .. s .. "}")
end
"""


def pdf_source(repo_root: Path) -> str:
    """Markdown for the PDF: public text, markers highlighted, figures before the references."""
    text = render_public(assemble_manuscript(repo_root))
    text = _MARKER.sub(lambda m: f"=={m.group(0)}==", text)  # pandoc `mark` (bold red below): cannot be missed
    body, _, refs = text.partition("\n# References\n")
    refs = re.sub(r"\bdoi:(\S+?)(?=[.,;]?(?:\s|$))", r"<https://doi.org/\1>", refs.strip())  # breakable link
    refs = refs.replace("\n", "\n\n")  # one reference per paragraph
    sec = repo_root / "paper" / "manuscript" / "sections"
    figs = ["# Figures\n"]
    fig_dir = repo_root / "paper" / "figures"
    for caption_name, image_name in _FIGURES:
        if (fig_dir / image_name).is_file():
            figs.append(f"![]({(fig_dir / image_name).as_posix()})\n")
        else:
            figs.append(f"==[DETAIL NEEDED: image paper/figures/{image_name} is missing]==\n")
        caption_file = sec / caption_name
        if caption_file.is_file():
            figs.append(render_public(caption_file.read_text(encoding="utf-8")).strip() + "\n")
        else:
            figs.append(f"==[DETAIL NEEDED: caption file {caption_name} is missing]==\n")
    return body.rstrip() + "\n\n" + "\n".join(figs) + "\n# References\n\n" + refs + "\n"


def build_pdf(repo_root: Path, out: Path) -> None:
    """Build the reader's PDF with pandoc and tectonic; raise RuntimeError naming what is missing."""
    pandoc = shutil.which("pandoc") or (str(_PANDOC_FALLBACK) if _PANDOC_FALLBACK.is_file() else None)
    tectonic = shutil.which("tectonic")
    missing = [n for n, v in (("pandoc (or Quarto, which bundles it)", pandoc), ("tectonic", tectonic)) if not v]
    if missing:
        raise RuntimeError("cannot build the PDF, missing: " + ", ".join(missing))
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "manuscript.md"
        src.write_text(pdf_source(repo_root), encoding="utf-8")
        lua = Path(tmp) / "code.lua"
        lua.write_text(_LUA_CODE, encoding="utf-8")
        cmd = [
            pandoc, str(src), "-f", "markdown+mark+autolink_bare_uris-yaml_metadata_block-smart",
            "--lua-filter", str(lua), "-o", str(out),
            f"--pdf-engine={tectonic}", "--resource-path", str(repo_root),
            "-V", "geometry:margin=2cm", "-V", "fontsize=10pt", "-V", "colorlinks=true",
            "-V", "header-includes=\\emergencystretch=3em\\def\\hl#1{\\textbf{\\textcolor{red}{#1}}}"
                  "\\usepackage{etoolbox}\\AtBeginEnvironment{longtable}{\\footnotesize}",
        ]
        result = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8")
    if result.returncode:
        raise RuntimeError("pandoc/tectonic failed:\n" + result.stderr[-3000:])


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Assemble GRNBench's narrative working-draft manuscript")
    parser.add_argument("--repo-root", type=Path, default=Path.cwd())
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument(
        "--check",
        action="store_true",
        help=("verify that the sections assemble; with an explicit --out, also fail if that output "
              "is missing or stale"),
    )
    parser.add_argument(
        "--submission",
        action="store_true",
        help="fail closed if the manuscript cites non-reproduced claims or has audit errors",
    )
    parser.add_argument(
        "--public",
        action="store_true",
        help="write the reader's text: HTML source comments stripped, no space left before punctuation",
    )
    parser.add_argument(
        "--pdf", type=Path, default=None, metavar="OUT.pdf",
        help="build the reader's PDF (needs pandoc and tectonic): comments stripped, markers highlighted, figures embedded",
    )
    args = parser.parse_args(argv)

    root = args.repo_root.resolve()
    if args.submission:
        from grnbench.paper_checker import Severity, run_paper_audit

        findings = run_paper_audit(root, submission_mode=True)
        errors = [f for f in findings if f.severity == Severity.ERROR]
        if errors:
            print("submission mode failed: non-reproduced claims or audit errors detected:", file=sys.stderr)
            for err in errors:
                print(f"  [{err.category}] {err.location}: {err.message}", file=sys.stderr)
            return 1
    if args.pdf:
        try:
            build_pdf(root, args.pdf)
        except RuntimeError as exc:
            print(exc, file=sys.stderr)
            return 1
        print(f"wrote {args.pdf}")
        return 0
    out = args.out or root / "paper" / "build" / "manuscript.md"
    expected = assemble_manuscript(root)
    if args.public:
        expected = render_public(expected)
    if args.check:
        if args.out is None:
            print("manuscript sections assemble cleanly")
            return 0
        if not out.is_file() or out.read_text(encoding="utf-8") != expected:
            print(f"stale or missing manuscript: {out}", file=sys.stderr)
            return 1
        print(f"manuscript is current: {out}")
        return 0

    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(expected, encoding="utf-8")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
