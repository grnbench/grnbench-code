# paper/

Everything that will appear in the manuscript, and nothing typed by hand that a script can make.

| file | what |
|---|---|
| `make_figures.py` | regenerates every table in `tables/` and figure in `figures/` from committed results: `python paper/make_figures.py` |
| `CLAIMS.md` | claims ledger: each sentence-level claim -> experiment IDs -> result files -> reproduced by |
| `REPORTING_CHECKLIST.md` | the statistics and reporting standard every claim must meet (Nature reporting summary / life-sciences checklist) |
| `CONTRIBUTIONS.md` | CRediT contribution log, per PR / experiment |
| `AVAILABILITY.md` | draft code and data availability statements, software versions |
| `manuscript/` | narrative working-draft sources, citation evidence, open-item ledger and deterministic assembly inputs |

## Rules

1. A claim enters the manuscript only through `CLAIMS.md`, with experiment IDs from `experiments/`.
2. Headline claims need a **confirmatory** experiment (pre-registered, see `experiments/README.md`).
   Exploratory results may be described as exploratory, never as the finding.
3. **Second-person reproduction**: the claim's status becomes `reproduced` only after someone other
   than the owner reran it from the record (section 4 of the record filled). That person decides
   and checks every step from the record alone, on their own account, with data they fetched or copied themselves and checked against the registered sha256 (D-020),
   and signs section 4; an agent may type the commands. Only `reproduced` claims go into a submitted draft. A rerun
   directed by the owner's side (even an independent agent rerun that did not run the experiment)
   gives `reproduced-computational`: a second computation agrees, a second-person reproduction is pending.
4. Tables and figures: add a function to `make_figures.py`, commit the generated output in the
   same PR. A reviewer runs `python paper/make_figures.py` and checks `git diff --exit-code paper/`.
5. Every number in the text is copied from a generated table, with the table named next to it in
   `CLAIMS.md`.
6. Licence: code is MIT (`LICENSE`), compatible with journal code-sharing policies. Open decision
   D-018: confirm MIT and the copyright holder name before submission; data we redistribute keep
   their own licences (CELLxGENE datasets are CC BY 4.0; check each one in `experiments/datasets.tsv`).

## Reading the draft as a PDF

```bash
python -m grnbench.manuscript --pdf paper/build/grnbench_v1_draft.pdf
```

Needs `pandoc` (or Quarto, which bundles it) and `tectonic` on the PATH; it stops with a message naming what is missing.
Tectonic downloads its LaTeX packages on the first run (about a minute), after that the build takes about 20 seconds.
The PDF is built from the public text (HTML source comments stripped) with the figures of `paper/figures/` before the
references. Every `[DETAIL NEEDED: ...]`, `[DECISION ...]`, `[NUMBER NEEDED ...]` and similar marker is printed in bold red, and
a missing Figure 1 image is marked the same way, so nobody posts a draft with open items. The working notes inside the section
files (the "Sources" blocks and "Figures and tables this section needs") are still printed: they are text, not comments.
`paper/build/` is not tracked. This is a reading copy for co-authors, not a typeset submission file.
