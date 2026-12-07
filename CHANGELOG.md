# Changelog

## Unreleased

### Docs and interface
- PDF report (`grnbench report`, #339): a record without a `type` reads "not recorded" in the Status line, the
  primary comparison and Limitations as in Table 1, never "exploratory" (only a confirmatory type is
  pre-registered); figure captions start with the figure's name, not an empty "-"; tall figures are capped
  below the page height, which removes the blank page before section 5; the per-dataset table keeps normal size
  with full dataset names (model names set vertically, at most ten models per table) instead of shrinking to fit.
- A failed QC gate can be passed in the interface too (#338): when cleaning is refused, page 5 (Clean) names the
  failed gates with their details and the plan's reason, and a box, off by default, sets the plan's "Proceed past
  failed QC gates" decision (`grnbench prep --force`); the exact commands then carry `--force`. The Quick run never
  forces: its refusal says how to go on (page 5, or the command with `--force`). After a refused cleaning, page 6
  disables Run models and Continue and says why.
- A run forced past failed QC gates says which ones in every report: "Forced past failed QC gate(s): name
  (detail)" heads the prep `report.md`, the evaluation report (Markdown and HTML, with `--prep-manifest`), the
  terminal of `grnbench prep` and `grnbench run`, and the interface's cleaning, models, benchmark and quick-run
  results; the portable `diagnostics.json` carries the gates (`forced_gates`) to the later reports. The names and
  details come from the manifest's failed gates next to `forced_past_gates`. Nothing changes for a run that forced
  nothing (#338).
- Exit codes of `grnbench prep` and `grnbench run` match the documented contract: 2 only for a QC gate failure, 1
  for every other refusal (a missing subset key, no cells left in a context, a contradicted species ...), which
  used to exit 2 as well (#338).

### Project
- EXP-20261202-GB-1 registered (#342, confirmatory, not run): all 28 built-in inference methods on the 40 datasets of sets A and B,
  all pairs compared on the AUPRC ratio (baseline arm) with `grnbench compare`, plus seconds and edge overlap as descriptive
  outputs. Record, snapshot manifest and index row; then its analysis scripts (tables for `grnbench compare` with the
  complete-case rule, edge Jaccard, sizing decision) with tests, and the sizing job file `hpc/sizing_bench.sbatch`. No engine or runner
  code, number, claim or default changes.
- EXP-20261202-GB-1 results (#342, confirmatory, not reproduced): 40 of 40 datasets scored; in the primary family (AUPRC ratio,
  baseline arm, 28 methods, 39 datasets) Holm supports a winner in 269 of 378 pairs and leaves 109 unresolved. Rows, reports,
  tables, `grnbench compare` outputs, edge Jaccard, a per-method summary and three exploratory checks declared before the
  analysis (`method_summary.py`, `exploratory_checks.py`, with tests), and the draft figure script. No claim, no `paper/` change,
  no engine or runner code, no default changes; a second-person rerun is required first.
- Release record: tag `v0.8.0` and the Zenodo deposit (DOI 10.5281/zenodo.24262690) resolve gates H6 and H8 (#326, #327).
  Release metadata only; no product behaviour, claim or decision changes.

## [0.8.0] - 2026-11-28 — interface and context-aware cleaning

### Project
- Release qualification: an uninvolved external evaluator completed all eight usability-protocol tasks without
  assistance, all outcomes passed, clarity scores were 4 or 5, and the artifact validator exited successfully
  (#325). Evidence and release metadata only; no product behaviour, package contents, claim or decision changes.
- Release qualification: real Linux x86_64 and Windows x64 full-suite, package-build, isolated wheel-install,
  five-entry-point and README quickstart evidence resolve platform gates H1 and H2 for the final 0.8.0 tree
  (#211). Evidence and release metadata only; no product behaviour, package contents, claim or decision changes.
- Release qualification: refresh the source-fingerprinted macOS evidence, package hashes, isolated wheel-install
  smoke and documentation quickstart on the final 0.8.0 source tree (#211). Qualification evidence only: no
  product behaviour, registered result, claim, default or decision changes.
- Interface CSV downloads use CRLF record separators so carriage-return-prefixed text is quoted and round-trips as
  one spreadsheet cell; the existing formula-injection prefix remains intact (#322). No registered result, claim,
  default or decision changes.
- The HTML report writes the null counters it reads back from `report.json` as escaped text, and only numbers enter
  the total of skipped shuffles; a one-string plugin command is split through the plugin module's own splitter (review
  notes of #308). Reports built from the program's own numbers are unchanged: no number, claim or decision changes.
- R bridge on Windows: after a timeout, a non-zero `taskkill` no longer reports "process may still be running" when
  the whole process tree is gone; the processes listed before the kill are checked with `psutil` (#313, item 8). Without
  `psutil`, or if the tree cannot be listed, the message stays as before. No number, claim or decision changes.
- README: the old "v0.7.0" label before the sentence about the ranking is gone, so the 0.8.0 deposit does not open on an
  older version number. The sentence and every number are unchanged.
- `grnbench run` no longer drops every score when one method fails (#313, item 1): the finished edge lists are
  evaluated, the run is recorded as `partial_failure` with the failed methods in its `infer` stage, and the exit code
  stays non-zero. Runs where every method succeeds, or every method fails, behave as before. No registered number,
  claim or decision changes.
- `eval/gold.py`: the tab separator is written as `\t` again, not as a raw tab character that an editor could turn
  into spaces (review note of #308). Same syntax tree as before: no behaviour, number, claim or decision changes.
- Preprocessing report wording (left out of #307; #308): the cell-filter step reports the cells removed and, per
  reason, the cells each test flags (they can add up to more, and the text says so); a warning says when the subsample
  target is at or above the number of cells, so nothing is subsampled. Text and warnings only: the same cells are kept.
  No registered number, claim or decision changes.
- Changelog correction in the gate H9 entry below: it said a copy of a GPL-3.0 BEELINE script was still tracked; it was
  removed by #307, as `docs/DATA_LICENCES.md` says. Text only: no code, number, claim or decision changes.
- The release-export test fixture now sets the shell script executable bit both in Git and on disk, so its source
  repository is clean on filemode-aware macOS/Linux hosts as well as Windows (#310). Tests only; export behaviour is
  unchanged.
- `RELEASE_CHECKLIST.md` gate H7: "DOI only; no public repository for V1", marked RESOLVED (decided on #247). Checklist only: no code, number, claim or decision changes.
- Release gate H5 resolved (#247): the three version strings were made 0.8.0 by the release fixes below, the changelog heading reads 0.8.0, and a test keeps them equal. The tag is cut after the last merge (H6); `release/engineering_evidence.json` still names the 0.7.0 wheel until its refresh.
- EXP-20261116-GB-1 results (exploratory, #273): the dataset C8 lost to #169 is scored with C8's code plus the #171
  fix (job 767788); EPR lift +0.0898 on that one dataset; C8 is unchanged (n = 119). Record section 3, rows, report,
  `viz/` and `latex/` in `benchmarks/results/EXP-20261116-GB-1/`.
- Pre-release bug sweep (each defect reproduced by a command, then fixed with a test that fails first; 7 new `tests/test_fix_*.py` files). Tier 2: four changes can alter output on well-formed input (the fourth: the stratified subsample reserves one cell per class whenever the target size allows, so the kept cells change when a class would have got none). (1) `lasso` and `ppcor` no longer depend on gene units (columns are z-scored), so `lasso`, `ppcor` and `community` weights change on every dataset and the `alpha` of `lasso` means alpha on z-scored data. (2) Sparse matrices that store explicit zeros: genes per cell, sparsity and `min_cells_per_gene` count only non-zero values, as the dense path did. (3) Ribosomal genes are matched by a pattern (`RPS6KA1`, `RPL22L1`, ... are no longer ribosomal), which changes `n_ribo_genes` and the `exclude_qc_genes` set. Also: the D-038 refusal reads obs organism spellings as D-036 does; a NaN or placeholder obs tissue no longer outvotes a README; `top_k_overlap` with a universe ignores unpredicted pairs; `compare_units` abstains when paired differences are at rounding scale; null p-values tolerate float noise; ingest keeps gene names `NA`/`null`, sums R-style duplicate genes, reads plain 10x v3 folders (gene-expression rows only, like scanpy: a CITE-seq folder gives the same genes plain or gzipped) and an h5ad without `X`; a reference file is now refused when two columns map to the same role or a regulator/target cell is blank, and a name that merely contains `tsv` is no longer read as tab-separated; clean errors instead of tracebacks in `run`, `compare`, `calibrate`, plugins and `eval --overlap-k`; the interface keeps the held-out reference after a pipeline edit; `grnbench report` prints the record's own status; the release audit reads UTF-16 and every text type, and 23 UTF-16 audit logs lost the Windows user name (they are also re-encoded to UTF-8; every line is kept); `tfs.txt` and the tests in the sdist are gone. Not done, for the team: author emails in git history, 0.7.0 vs 0.8.0-dev, `tex_escape` of `<>|` (would change committed reports), a minimum n of 3 in the power functions (two tests use n = 2), a hard error for a mistyped `--stratify-key` (a test pins the fallback), typo'd keywords ignored by adapters.
- Manuscript: GB's and LM's funding and competing interests filled as "none" from their declarations on #247; only A. Tangherloni's stay open. No claim, number or decision changes.
- The paper tables (`paper/make_figures.py`), `benchmarks/epr_power.py` and `benchmarks/motif_sensitivity.py` (gate 2) test the comparison family recorded for the run in its `RUN_CONFIG.json` when it has one, as `real_bench report` does; runs without a record keep the code's declaration (#180, follow-up to #175). Tier 2 (touches `paper/make_figures.py`); `python paper/make_figures.py` leaves every committed table and figure identical.
- Source of the CollecTRI and DoRothEA references stated as decoupler 2.2.0 fetches them (#207): human CollecTRI is a fixed Zenodo file (record 8192729), mouse CollecTRI is that file translated through HCOP, DoRothEA is a live OmniPath query. Labels in `benchmarks/data_manifest.py`, the registered rows of `experiments/datasets.tsv` (source column only), `paper/AVAILABILITY.md` and two notes; dated update under D-020 with the file and line of each source and a fresh human fetch that reproduces the registered sha256. No hash, default or result changes. Tier 2.
- Paper Fig. 1 (workflow): `fig_workflow` in `paper/make_figures.py` generates `paper/figures/fig1_workflow.{svg,pdf,png}` (11 boxes, counts read live from `kb` and `list_methods()`; spec in `fig1_caption.md`); captions of Figs. 2 and 3 added as `fig2_caption.md` and `fig3_caption.md`. Mechanism and existing numbers only: no result, claim or default changes.
- Dependencies: `pandas>=2.0,<3` in `pyproject.toml`. An install without the lock (another Python version, as the README allows) got pandas 3.1.1: there an obs organism column with no labelled cell raised `IndexError` (`context.py:525`) and a user model in the interface failed on a missing path read as `NaN`. pandas 3 next to the lock's anndata 0.12 fails on every `.h5ad` write. `requirements/windows-py313.lock.txt` (pandas 3.0.5, unchanged since 2026-09-25 and used by nothing) is removed: `requirements/lock-py311.txt` is the one lock. The paper tables are identical under pandas 2.3.3 and 3.1.1.
- Tool validation harness (`benchmarks/tool_validation.py`, record EXP-20261120-GB-1, issue #280): runs every built-in model on simulated data with a known network that the project never used (SERGIO DS2 and DS4-DS8, BEELINE Synthetic and Curated HSC, mCAD, VSC), with the source papers' own preprocessing (none: continuous clean data), and checks eight pre-registered criteria (chance-level null model and shuffled truth, signal on SERGIO, the BEELINE class pattern, determinism, gene-order invariance, completeness). SERGIO runs in two modes (no regulator list; the true regulators as list, scored on TF x genes), because scoring a run that was given the list on all gene pairs lets even a random ranking reach ratio 10 on DS1. The unit is the network, not the replicate. Exploratory; it does not exercise the cleaning engine and feeds no claim. 31 tests in `tests/test_tool_validation.py`. After review: V3a and V3b are `n/a` (never PASS) when a registered method or one of the six registered networks is missing, and the floor of 5 networks is no longer lowered to the networks present; `REPORT.md` names the universe of each table (TF x genes for `sergio_tflist`, all ordered gene pairs for the others) and was regenerated from the unchanged rows: every verdict and every other result file is identical.
- External-user pass (`gb/external-user-fixes`, #282): what a first-time user hit on a clean install, fixed. Gzipped
  text tables (`.csv.gz`, `.tsv.gz`, `.txt.gz`) are read instead of refused; a cut-short or damaged gzip file says so
  and names the file (also for a `.gz` inside a 10x folder, which used to be blamed on the folder layout), and a
  plain-text file that only carries a `.gz` name says so. A loom file written by AnnData keeps its gene and cell
  names; a loom with no gene-name attribute loads with numbered genes and a note saying they will not match a TF
  list or a reference. Interface, step 3: a choice changed in a dropdown is announced on the page (at the top, under
  the decision and above the Continue buttons) as not applied until "Apply ... and rebuild the plan" is pressed,
  and that leaving the page drops it; before, it was dropped silently. `grnbench eval --help` and
  `grnbench run --help` now give the default number of nulls (50) and say what `--null-mode degree` is: no p-value,
  about 17 s per draw against milliseconds for the other two modes on the demo, and on a complete TF x gene list it
  can produce no draw at all. README: one install path (the lock file, as in the tutorial, plus `pip install loompy`
  for `.loom`, which the lock does not hold), the Quickstart runs three fast models in about 15 seconds and says that
  GENIE3 alone took 22 to 31 minutes, the dead link to `docs/GRN_PLATFORM_PLAN.md` is gone, and the cell filters of
  the command line (no mitochondrial cap) versus the interface's Quick run (fixed baseline) and Step by step
  (cut-offs from the data) are written down with the demo's cell counts. No default, registered number, claim or
  experiment record changes.
- Interface look (`grnbench ui`, #274): a research-instrument theme. Ink on white with one dark accent (`#1F4E8C`,
  8.3:1 with white text), 4 px radii, hairline rules, the operating system's own font plus a monospaced face for
  labels, versions and commands (no web font is fetched), square-cornered option buttons for short choices, a plain
  menu with a rule on the current screen, a monochrome brand mark with the version, notices drawn as a coloured
  rule instead of a coloured box, a lighter fill of the accent on a dark page (`#4067A3`, 3.3:1 on the
  background) also used for one-series score bars. Screen titles and ledes are shorter and more technical, with
  the same meaning (menu groups and step labels unchanged). Fixes a stray `**` in the pipeline screen's goal
  line. The quick run puts a Run panel beside the inputs (what will run, what is still missing, the Run
  button), kept in view while the inputs scroll and stacked under them on a narrow window: the Run button moves
  from about 1,340 px down the page to about 530 px on a 1280 x 800 screen. A chosen option is outlined, not
  filled, so the only solid button is the next action. Notes under inputs became tooltips, question-style
  labels became names, the CSV/TSV layout control shows only for a text table, the gene-ID mapping moved to
  Advanced options. Cosmetic and layout only: no number, default or claim changes.
- `CITATION.cff`: Lorenzo De Santis's ORCID and affiliations (Bocconi University; Humanitas University), as he posted them on #247 (decisions 7 and 8), for the citation file and the Zenodo creators list. Order and the other authors' data unchanged.
- Dated note in section 4c of `experiments/EXP-20261003-LM-1.md` (#246): after GB's signature, the record lists two differences between the committed and the rerun `CONFIRM` files that 4b lists and 4c did not (four differences of 1 or 2 units in the last place in `p_a_gt_b` of the secondary conditions; "two-sided" against "one-sided" in line 3 of `CONFIRM.md`). The rule, the result and the signature are untouched; no status, number or claim changes.
- Scientific goal contract (#60, D-058): plans and runs now record schema-v1 `goal` (`pooled`, the default,
  or `per_cell_type`) separately from the lower-level `context_scope`. `per_cell_type` executes every eligible
  cell type. The goal fixes the compatible context, candidate and evaluation family; screening no longer varies
  pooled versus cell-type scope. D-019 remains intact: one pooled network may be macro-scored against
  context-specific truths, but it is never ranked with separate per-cell-type networks; per-cell-type output
  requires matching context truth and never borrows another context's truth. Manifests, portable diagnostics,
  generated reports, reproduction commands and both interface flows carry the same goal; historical plans
  without it remain readable as pooled. Goal selection never changes or bypasses a QC threshold. The contract
  composes with D-038: the mixed-species double lock and the no-curated-prior guard remain enforced for either
  goal. D-058 was accepted by GB on PR #209 (2026-11-06).
- `CITATION.cff`: Gabriele Bambini's ORCID and affiliations (Bocconi University; Humanitas University; University of Pavia), for the author data asked in #247 (decisions 7 and 8). Order and the other authors' data unchanged.
- C7 reproduction under D-026 Level 2 (#246): section 4c of `experiments/EXP-20261003-LM-1.md` registers the rule before the run, and `benchmarks/c7_level2_equivalence.py` (test: `tests/test_c7_level2_equivalence.py`) judges the rerun: same tasks, n and exclusions, same direction and Holm decision for the 6 declared comparisons, TOST within +-0.02 on both primaries, plus non-vacuity checks. The rerun (job 745745, 60 of 60 rows) meets Level 2 and its small outputs are in `benchmarks/results/EXP-20261003-LM-1-repro-GB-L2/`; GB signed 4c on 2026-11-08. No default or claim changes.
- D-030 update of 2026-11-01: two phrases that said who posted a comment are reworded to name the person
  (GB, LM). No decision text, status, number or claim changes; signed sections of experiment records are untouched.
- EXP-20261108-GB-1 (exploratory, #256): plan A/B of main before and after #187 (D-038, the wider B1 rule) on every real dataset on the cluster (293 datasets, job 746921, completed). Result in the record and `benchmarks/results/EXP-20261108-GB-1/`: all 293 plans identical on the two trees, no refusal, no change of organism, TF source or choices on any registered root. Plans only, no model run; no claim changes.
- EXP-20261022-GB-1 section 4 records LD's signed second-person reproduction of C8 on the original
  clean commit and frozen 120-dataset task set. Three deterministic staging shards fit the 65.5 GB
  rerun within quota; all 120 tasks are terminal (119 completed, the same one dataset permanently
  failed), and the generated D-026 comparison is Level 2 MET: identical four decisions and primary
  rows, mean paired EPR difference 0.000000 within +/-0.02 (issue #242, PR #243). The claim remains
  `draft` pending the separate GB/LM scientific decision on its #41/T3 caveat.
- Engineering release readiness (#211): repaired wheel/sdist inclusion and added package-integrity tests;
  verified a self-contained quickstart; added an external usability
  protocol, blank evidence form and output validator; added bounded release hygiene/privacy auditing and a
  decision-gated `grnbench check-release`. Structured engineering evidence is tied to a source fingerprint and
  exact artifact hashes; the checker rejects stale source, incomplete CLI smokes, failed quickstart validation,
  invalid macOS/usability status and unresolved human release gates. Text fingerprints are stable across LF and
  CRLF checkouts, and release audits include R scripts.
- EXP-20261016-LM-1 results (#192): job 727090 on code 881175c, both screens analysed as registered (RPE1 73 TFs,
  K562 109). All 12 hypotheses are inconclusive in both screens: the motif prior's lift on knockdown responders (H1a),
  its need for TF-specific motifs (H1b), and every model against its own gene propensity (H2), with the
  intervals and the design's detectable effect in record section 3. For RegDiffusion the paired t against its own
  propensity clears Holm in both screens, but the TF-label permutation does not, so the gain is not shown to be
  TF-specific and H2 stays inconclusive. Results, reports and hashes in
  `benchmarks/results/EXP-20261016-LM-1/`; edges stay on the cluster.
- EXP-20261022-GB-2 (exploratory stress test, #140) accounted for under rule (e), no job launched: of the 240 registered tasks 112 completed, 2 ended in a permanent error (`TypeError` in `anndata` `write_h5ad`) and 126 are missing (63 each for `doublets_20` and `damaged_15`, the three 24 h jobs being used up). New `benchmarks/task_accounting.py` (with a test) writes `MISSING.tsv` and `ACCOUNTING.json` from the registered task list and the rows; the small result files are in `benchmarks/results/EXP-20261022-GB-2/` and the record has the dated deviations (clean-first order, so the 17 datasets with stress conditions are not a random sample; home-path prefix redacted in two error rows). No claim, no default, no registered number changes.
- `CITATION.cff`: Luca Mascaro's ORCID and affiliations (Bocconi University; Humanitas University), for
  the author data asked in #247 (decisions 7 and 8). Order and the other authors' data unchanged.
- `docs/tutorial.md`: user tutorial from install to a model comparison report (interface, command line,
  bringing your own model, reading the scores). Docs only; no code or result changes.
- EXP-20261031-LM-1 (exploratory, #107, condition 2 of LM's D-030 agreement): with gene names converged to one HGNC/MGI snapshot, C6's Pearson motif lift (auto, AUPRC ratio) is smaller by 0.025 [-0.031, -0.018] on 15 human datasets (15 of 15 lower) and 0.029 [-0.052, -0.006] on 5 mouse; cells and evaluation edges held fixed, null control exact. `benchmarks/d030_onoff.py`; no claim changes.
- Degree floor and per-TF AUPRC ratio (`grnbench.eval.degree`, EXP-20261105-LM-1, #229): three pair-free
  baselines scored from reference degrees (TF out-degree, target in-degree, their product) and a per-TF AUPRC ratio
  normalised by the exact expected AP of a random order (a TF-constant score gets exactly 1; prevalence would put a
  random ranking near 2 to 3 for TFs with few positives). `benchmarks/degree_floor.py` applies them to a registered
  run's kept artifacts; EXP-20261105-LM-2 (#231) applies them to C4 and C5. Diagnostics only: no report or
  default changes.
- The knowledge-base `regulators` choice is executable instead of display-only (#131, D-033): an
  explicit TF list wins; otherwise DoRothEA, CollecTRI or all genes is resolved once and reused by
  preprocessing, screening, inference and scoring. Curated lists are snapshotted and fingerprinted
  with source and organism; downstream stages reuse that exact biological scope. If the standard
  source cannot be obtained, the engine records the warning in the plan, manifests and reports and
  continues on all genes. Screening can display scores from different regulator universes but labels
  them incomparable and protects the automatic winner from crossing universes. Real-data tasks
  without reference TFs explicitly retain their historical `all_genes` behaviour.
- Run manifests record the thread settings (OMP/OpenBLAS/MKL/numba variables, threadpoolctl pools without file paths, CPU) in `environment.threads`; provenance only, no result changes (#147 step 3).
- EXP-20260925-LM-2 record: dated correction (2026-10-31) in section 4: C4's route to `reproduced` is a new second-person rerun under D-026 Level 2, as D-026 says since its 2026-10-22 amendment (the record names no CPU vendor or BLAS); the older line naming a rerun on the registered platform class stays above it.
- Official gene names (D-030 accepted 2026-11-01, issue #107): `grnbench nomenclature fetch|register|check|table` keeps a
  fingerprinted HGNC (human) / MGI (mouse) snapshot. With one configured (`GRNBENCH_NOMENCLATURE_DIR`) the
  cleaning step `identifier_mapping` brings case, Ensembl IDs, previous symbols and aliases to the approved symbol
  before QC (`official_symbols`, picked by the selector for human and mouse; `ensembl_to_symbol` stays the ingest mapping of D-028 and
  runs through the snapshot only when one is configured), and the TF list, the screening and real-data benchmark references, the gold of `grnbench eval`, the
  interface's scores and the cisTarget databases are matched through the same snapshot (`grnbench run` takes
  `--identifier-mapping`, `--species`, `--nomenclature`). Ambiguous names and renames that would collide stay as given
  and are recorded (`nomenclature` in the manifest, full audit in `nomenclature.json`). Where the matrix kept a
  name because its rename would collide, TF lists, references and the gold keep it too (`n_kept_as_in_data`), and
  cisTarget matches such data genes as without a snapshot (`cistarget_nomenclature_collisions` in the method's
  provenance); a TF matched through the snapshot under another name is kept by the HVG union under the data's
  name (independent review of PR #108). LD's review of #108: prep refuses a `--species` the data contradict
  (Ensembl prefixes, symbol casing, `obs['organism']`, a species named in `uns`) unless
  `--override-species-check REASON`, and records the check as `nomenclature.species_check`;
  `benchmarks/motif_sensitivity.py` counts a TF's motifs with the collision-aware lookup `motif_ranks` uses;
  TF names matched through the snapshot take the run's organism, else the one Ensembl IDs name (ENSMUSG was
  read as human); D-030 states that names differing only by case (TP53, Tp53) share one cisTarget column.
  Without a snapshot no number changes; provenance changes: `plan.json`
  `kb_version` 2026.10.2 -> 2026.10.3, the `identifier_mapping` options gain `official_symbols` (unavailable for `missing: data:nomenclature` without a snapshot; in
  `executors.PLAN_STEPS`, D-031, because `run_prep` runs it), the profile's
  dependencies gain `identifier_mapping.official_symbols: false`, `run_manifest.json` args gain
  `identifier_mapping`, `nomenclature`, `species`, `override_species_check` = null and the eval provenance arguments gain
  `nomenclature` = null. cisTarget `load_rankings` no longer raises
  when two data genes differ only by case (TP53, Tp53): both take the one database column, as casefold matching
  says. Knowledge base 2026.10.3 (57 options). LM's review of #108 (2026-10-27, point 1): a TF name matched
  through the snapshot is on record (`tf_nomenclature`: authority, species, file hashes, counts, first pairs)
  in the prep manifest, in `inference_manifest.json` and in each method's provenance, and absent when the
  snapshot was not consulted. Main merged in after #98: `ensembl_to_symbol` is main's (D-028), the snapshot is
  the authority for names only when configured, and its step runs after ingest (D-030 update 2026-10-30).
  GB accepted D-030 on 2026-11-01 with LM's three conditions (D-030 update 2026-11-01): the default stays off, an
  on/off run on C6 comes before any confirmatory use, the ingest part waits.
- Negative control (D-037): a new model `random_baseline` scores every candidate TF-target pair with a seeded
  uniform random weight (an empirical null for AUPRC ratio and EPR). Runs of `real_bench.py` and `candidate_study.py` planned
  from now on score it and report it in a separate "Negative control (random)" table; it is never in a
  comparison family. Task lists planned before it run and report byte-identically.
  Review fixes (LM, #186): the table states the reading rule (the null level depends on the number of
  evaluation positives; a check for a gross error, not a test against 1) and prints those positives (min-max
  over datasets) next to the mean; new runs record the control's seed (20261027) and draw rule
  (`RUN_CONFIG.json` `negative_control_draws`, candidate_study rows `negative_control.draws`); the text no
  longer says the seed is never taken from `--seed` (`grnbench infer`/`run` pass it); one fixed draw per
  universe, so arms that share a gene set show identical control scores.
- Quiet log (#202): scanpy no longer prints "adata.X seems to be already log-transformed" from `features.select_features`.
  The cleaning strategy leaves `uns['log1p']` on the object and the scratch copy, whose X is rebuilt from counts,
  carried it; the marker is dropped on the copy only. A false alarm: the selected genes, the cleaned matrix and the
  manifest (non-timing fields) are identical before and after on a synthetic prep and a synthetic plan-then-execute run.
- Mixed-species samples are refused by default, with a double lock to go on (D-038): human and mouse gene ids
  (ENSG/ENSMUSG or barnyard genome prefixes, each at least 10% of the features), human and mouse symbol casing
  (each at least 20%), or a curated organism column naming both (each at least 5% of the cells). Ensembl ids next
  to symbols within one species are not refused (an identifier-type rule was tried in this PR and dropped: the
  real-data scan of 2026-10-29 found it would refuse 129 of 232 single-species CELLxGENE datasets); hygiene's
  mixed-identifier warning is unchanged. The refusal says what was found with its shares, why going on is not
  advised, what to do instead (split the file by species) and how to go on anyway: `grnbench prep`/`run` need both
  `--allow-mixed-nomenclature` and `--mixed-nomenclature-reason "TEXT"` (`diagnose`, `run_prep`: the same pair;
  the interface: a checkbox and a reason box, the run button disabled until both are filled). Either one alone
  is refused, and so is a reason under 15 characters or made of placeholders (ok, yes, test). An override is
  recorded in `manifest['args']`, a `nomenclature_override` block, the plan (replayed by its recorded command),
  the first warning, a block at the top of `report.md`, the portable diagnostics (new closed
  `nomenclature_override` field, `docs/DIAGNOSTICS.md`) and the terminal. Single-species samples, their plans,
  manifests and diagnostics are unchanged.
- The D-038 casing rule leaves Ensembl gene ids of any species (ENSG, ENSMUSG, ENSRNOG, ...) out of both casing
  classes: a mouse sample with 25% unmapped ENSMUSG ids was refused as a human/mouse mix, because an upper-case id
  read as a human symbol. Tests pin each threshold at its boundary (ids and genome prefixes 9% pass, 10% refused;
  symbols 19% / 20%; organism column 4% / 5%) (LM review of #187).
- D-038 reads the raw feature names before D-028 (LD's decision on #187, after #98): a human+mouse file of Ensembl
  ids is refused as a mixed-species sample, not as ">90% Ensembl ids without a symbol source"; a pure mouse file
  with unmapped ENSMUSG ids is still D-028's refusal alone. Both locks do not lift D-028: a mixed sample goes on
  only with a symbol column or a `--gene-mapping` table, and then D-038's `nomenclature_override` and D-028's
  `identifier_provenance` stay two records. `IdentifierPolicyError` carries the evidence of the raw names
  (`mixed_nomenclature_evidence`); `context.refuse_mixed_before_identifier_policy` is called by `diagnose` and
  `run_prep`. Four order tests in `tests/test_mixed_nomenclature.py`.
- D-038 lock check comes before the evidence check (LD's review of #187): `diagnose` with one lock alone (or a
  placeholder reason) on a pure-species input that D-028 refuses, such as mouse with unmapped ENSMUSG ids, was
  answered with D-028's `IdentifierPolicyError`; it now names the missing lock, as `run_prep` already did. Two
  regression tests (each half lock) and one pinning that the complete pair leaves D-028 alone.
- D-038 reads a species' gene ids in either form (LM's blocking finding B1 on #187, reproduced by LD): 40 `GRCh38_`
  names next to 40 `ENSMUSG` ids, or the mirror, passed without the double lock, because genome prefixes and Ensembl ids
  were read as alternatives. Each species' share is now its prefixed plus its Ensembl ids over all features, then the
  unchanged 10% applies; a mix in one form keeps its sentences. Tests in `tests/test_mixed_species.py` (eight fail on
  4f33ea8). A mix across readings (genome prefixes next to mouse symbols, or a species' Ensembl ids next to the
  other species' symbols, at any share) is still not seen: LM's finding 4.
- A sample that mixes species takes no species-specific curated list (D-036, D-038; GB's order on #187): whichever pair
  (human plus zebrafish passed `diagnose` and, since #145, got `dorothea:human`), whichever evidence (an `uns` or `obs`
  organism field, genome prefixes, Ensembl ids, symbol casing) and with or without the double lock, the planner chooses
  all genes as regulators, or the person's own TF list, never DoRothEA or CollecTRI, and the plan, `regulators.json`,
  the manifest warnings and `report.md` say why. The `organism_several` fact is recorded once per column (D-036's;
  D-038's only where D-036 recorded none), so D-036's warning no longer starts with D-038's shares. An explicit
  request for a curated source runs as before (the same list is fetched and applied); its decision source now reads
  "user", and the note that a list "may not match these genes" is dropped for every mixed sample. Plans of
  single-species samples are unchanged on what the new golden pins (context, profile, choices, warnings, `tf_source`,
  regulator and gene-name scores: `tests/golden/pure_species_plans_pr187.json`; the presets' whole plans stay pinned by
  their own golden); 16 parameter sets of `tests/test_silent_defaults.py` change: 13 expect `none` instead of
  `dorothea:<organism>` (9) or `file` (4), 3 changed their warnings only.
- D-034 (proposed): a missing-label cell-type group ("unknown", "NA", "?", ... as `hygiene.missing_label_mask`
  reads them) is no longer a cell type. It is treated like NaN labels: left out of the profile's type counts
  and of the selector's per-cell-type rule, and never a per-cell-type or selected-type context; the pooled
  context keeps it. The unlabelled-cells warning counts it and names the values; a group of 200+ cells is named
  in the context reason. Plans change only where such labels exist (presets: `raw_droplets`, one "none"
  barcode; registered datasets with an "unknown" type are listed in D-034).
  Confirmed by EXP-20261025-GB-1 on all 290 cluster datasets: of the registered datasets only C6/C7's ovary
  `c32b7e3d` changes its executed contexts (4 -> 3; the 3 shared cleaned matrices identical); C4/C5 change
  only texts.
- D-035 (proposed): one HVG default for every entry point. `grnbench prep` and `grnbench run` without
  `--n-hvg` now mean `--n-hvg auto`, the planner's rule (`autoprep.default_n_hvg`, shared with
  `plan_preprocessing`: the selector's hvg choice and the 1.5x rule) computed on the matrix as loaded, after
  cell calling, before QC (an unfiltered matrix without `--cell-calling knee`: on the knee's called-cell count,
  as the planner, with a warning to use `--cell-calling knee`, or, when the knee finds no cliff, a filtered
  matrix or another cell caller); `--n-hvg all` keeps every filtered gene, a
  number keeps that many. The manifest
  records the resolved value (`args.n_hvg`) and `n_hvg_auto` (requested, resolved, the matrix size, why); the
  CLI prints it. `PrepPlan.cli_args` always writes `--n-hvg` (the number or `all`). **Reproduction:** a
  `grnbench prep`/`run` command recorded before this change without `--n-hvg` used every gene; replay it with
  `--n-hvg all`. No committed script relies on the old default (`hpc/grnbench.sbatch` passes `--n-hvg 3000`;
  the benchmarks run plans through `execute_plan`). #162's `[NO --n-hvg]` warning and `run_prep(note_all_genes=)`
  are removed, and with them #162's `manifest['args']['note_all_genes']` (LD's review of #162); an omitted
  `--n-hvg` is told from an explicit one by `n_hvg_auto` and its `n_hvg_auto` step. #162's plan-replay regression
  (`tests/test_engine.py`: a plan keeping every gene replays with the manifest steps, warnings and args
  `execute_plan` wrote, and the same matrix) passes here unchanged.
- D-036 (proposed): the organism comes from the curated species fields first, when they can be verified.
  `uns['organism']` / `uns['organism_ontology_term_id']` (CELLxGENE schema 6+) and the columns
  `obs['organism']` / `obs['organism_ontology_term_id']` decide only with a verifiable value: a valid NCBITaxon
  id (also in its OBO and PURL forms, `NCBITaxon_9606`, `obo:NCBITaxon_9606`,
  `http://purl.obolibrary.org/obo/NCBITaxon_9606`; the table's ids mapped, another id kept as "ncbitaxon:<id>")
  or a name of the species table (a literal table in `context.py`: every organism of the CELLxGENE listing and
  the common organisms of single-cell work, with their ids; scientific, common, plural ("mice", "humans") or
  genus-initial names, in any case after a cleaning of underscores, parentheticals and trailing punctuation
  ("Homo sapiens."); after a scientific name only a listed subspecies, a strain of that species' closed list or
  the species' own taxonomic authority in a fixed form, "Mus musculus domesticus", "Mus musculus C57BL/6", "Mus
  musculus Linnaeus, 1758"; any other text after the name, "Homo sapiens healthy donor", "Homo sapiens sample",
  "Homo sapiens donor1", "Homo sapiens Patient 2021", makes the value unverifiable: LD's and LM's reviews of #163).
  Placeholders, the missing-value tokens and "not known" phrases (na, n/a, n.a., n.d.,
  none, null, nan, unknown, not available, not specified, not applicable, unspecified, tbd, tbc, "-", "",
  missing, not determined, undetermined, to be determined, to be confirmed, unknown species, unknown organism,
  not reported, not recorded, see metadata) and D-034's missing-label tokens ("?", "unk"), are ignored like a
  missing field. An obs column is read without its NaN, empty and placeholder cells, and decides only when the
  labelled cells are at least half of the cells (`OBS_ORGANISM_MIN_SHARE`). In such a column a value counts only
  when it labels at least 5% of the labelled cells (`OBS_ORGANISM_MIN_VALUE_SHARE`); rarer values are stray,
  ignored with one note giving their counts, and the counted values must still cover half of the cells (else the
  column is sparse, read on all its values). One verified species among the counted values is the curated value
  (one warning says what share is unlabelled) and several are a mixed sample (never the majority's species). A
  sparser column neither decides nor contradicts: next to a deciding curated field it is ignored with a note;
  naming the gene identifiers' species it leaves them to decide (curated list allowed);
  naming another species the dataset is unverifiable (no curated list, one warning with the column's share).
  Shares never round to 100% or 0% when not exact (">99.9%", "<0.1%"). An unverifiable value makes the column
  unverifiable. Any
  other value ("Pending annotation", "Healthy donor", "Bone marrow", "Mouse model", "Multiple organisms",
  "Mixed sample") is
  unverifiable: it never becomes the organism, the organism comes from the other evidence as on main, but no
  species-specific curated list (DoRothEA, CollecTRI) or reference network is used for it, and the plan warns
  once (a wrong species' curated prior is a silent error; an unused curated list is a loud, conservative one).
  A field naming several verified species is a mixed sample: the gene identifiers' species when it is one of them
  (with a warning), else unresolved with no curated list; an empty or placeholder part is ignored ("Homo sapiens;
  Not available" is Homo sapiens), another unverifiable part makes the field unverifiable; next to a curated
  field that names one of its species, that species is used with the same mixed-sample warning. Verified fields
  that contradict each other (label vs id, uns vs obs, a curated species a several-species field does not list)
  are all left out of the decision, and the other evidence may only choose among the species they name: the gene
  identifiers when they name one of them (another species: unresolved, no curated list), without them the text,
  else unresolved; one warning names them. A deciding curated organism is never outvoted by free text or gene
  identifiers (the first version let Ensembl prefixes 10 plus one README "Homo sapiens" 3 beat a curated 12);
  when the gene
  identifiers point to another organism, the regulators reason and one plan warning say so, because TF lists and
  references are matched by gene identifier. Free text that names another species is left to the existing
  "Sources disagree on organism" warning; free text still votes human/mouse only. Other species get the designed
  path (no curated TF list warning, no DoRothEA, no reference); `resolve_tf_list("dorothea:<other>")` fails
  clearly.
  Presets and demo: identical plans. Registered C4-C7 rows: organism unchanged; exploratory EXP-20261001-LD-1
  other-species rows would change (listed in D-036).
- Report intervals (issue #178, option C, D-039 amending D-008): every per-pair 95% interval in the
  real-data reports, `compare_runs`, `motif_sensitivity` and the paper tables is labelled "per pair, not
  adjusted for multiplicity"; new generated supplementary table `paper/tables/T_S_bonferroni_intervals.md`
  with Bonferroni simultaneous intervals for C4-C7 (computed after registration, decisions by Holm only);
  `comparison.directed_bonferroni_interval`. No registered number changes (A/B regeneration in the PR).
  After LM's review: the LaTeX comparison tables use a short stacked header cell ("95% interval (per
  pair)") so the label no longer pushes them into the margin, the caption keeps the full label; the supplement caption says "primary
  pairs"; the records of C4-C7 and EXP-20260925-LM-1 carry dated notes on the interval wording.
- EXP-20261016-LM-1 registered (confirmatory knockdown validation, RPE1 design and K562 replication, TF as the unit under D-022; claim issue #192): draft banner removed after check P8 closed, then launched on the cluster.
- Register EXP-20261018-LD-1 and add a fail-loud, resumable comparison of grnbench's cisTarget
  pruning with the unmodified official pySCENIC 0.12.1 `ctx` CLI on identical expression matrices,
  full GRNBoost2 adjacencies and registered human/mouse cisTarget resources. The reference package
  runs in a separate pinned Python 3.10 environment (`hpc/setup_pyscenic_env.sh` bootstraps pip 23.3.2 via conda-forge);
  the primary final supported-pair endpoint is not met, while the separately exported union of
  activating-module pairs matches exactly (Jaccard 1.0). Production model code is unchanged (#110).
- EXP-20261022-GB-1 results (#139): on 119 of the 120 confirmatory datasets of the D-057 pool the motif
  prior lifts Pearson's EPR in the auto arm by +0.149 [+0.067, +0.230], p_Holm 0.000424 (H1 supported);
  T3 not run; one dataset missing under rule (e) (the #169 error); report generated with `--partial`
  (record section 3, three dated deviations for GB to accept). Rows, reports and hashes in
  `benchmarks/results/EXP-20261022-GB-1/`; artifacts stay on the cluster.
- The Holm comparison family is frozen when a run is planned, not read from the code at report
  time (audit 2026-09-27, 7.13). `real_bench.py plan` and `candidate_study.py plan` write the declared
  family (pairs, metrics, arms, direction rule, `holm`, family size) into the task manifest with a
  sha256 of its substantive fields only, so rewording its description never flags an older run
  (`grnbench.eval.family`); `real_bench.py run` and `candidate_study.py run` pin it in
  `RUN_CONFIG.json`; `real_bench.py report`, `candidate_study.py confirm` and `grnbench report` apply
  the recorded pairs, metrics and arms, print one loud line on stderr naming the fields if the code now
  declares others, and refuse a record whose test, correction, direction, unit or Holm scope the code
  does not compute (candidate_study: also its endpoint). Runs planned before this fall back to the
  code's declaration and say so once; regenerating every committed real_bench/candidate_study report
  with main's code and with this change gives byte-identical files. The family itself is unchanged.
  The configuration table of `grnbench report` (`tables/configuration.tex`, and the text fallback)
  states the recorded family's arms too, not the arms the code declares now (LD review).
  Only the family pinned in `RUN_CONFIG.json` counts: one found only in a task manifest (no
  `RUN_CONFIG.json`, or one pinned without a family) was added after the run started and is
  refused, never announced as recorded at plan time (LM review, B1). The declaration moved to
  `grnbench.declared_pairs` with main's #104, so `grnbench report` still needs no `benchmarks/`.
  `run` also refuses to pin a family on a folder that already holds scored rows and has no
  `RUN_CONFIG.json` (a family chosen after scoring would be reported as fixed at plan time), and a
  report refuses a `RUN_CONFIG.json` whose `config_sha256` does not match the file (edited or typed by
  hand); plans without a family resume as before (LM re-review, N1).
- The full suite is green again after separating three baseline failures from unrelated planner work:
  the R bridge now gives R the normalized relative output path it already validates, its conda PATH test
  follows the platform-specific layout, README text is normalised across LF/CRLF before evidence snippets
  are extracted, and the option-availability golden was regenerated by its committed generator with
  cross-platform tolerance for tiny numeric reduction differences (#167).
- `fetch_cellxgene.py --one-per-collection` keeps the smallest H5AD of each CELLxGENE collection (one
  dataset per study, `collection_id` in the manifest) `--max-cells` lifts the 50,000-cell cap and `--exclude-collections` skips whole
  studies, `--listing` selects from a saved listing; `benchmarks/used_datasets.py` lists every dataset
  and study any record or result on any branch used; `benchmarks/subgroup_breakdown.py` gives the
  declared descriptive breakdown of a paired difference by organism, assay family and cell vs nucleus; the
  defaults select exactly as before (pinned by a test). `benchmarks/split_pool.py` splits a pool into a
  confirmatory and an exploratory part by sha256 of a seed and the dataset id. D-057 (ACTIVE, GB's go of 2026-10-23): a pool of
  200 never-used datasets of every kind from studies never used before, 120 confirmatory and 80 exploratory; EXP-20261022-GB-1
  (confirmatory, EPR lift of the motif prior) and EXP-20261022-GB-2 (exploratory stress test) registered,
  not run.
- `benchmarks/motif_sensitivity.py` registers the set `EXP-20261022-GB-1` (T3 on the 120 confirmatory datasets of
  the D-057 pool, record section 1) and, for a set whose record registers T3 alone (`T3_FAMILY_SETS`), adds a
  report block with T3's own family: Holm over its 2 directed hypotheses from the same `compare_units`
  p-values, and the record's decision. Existing sets, the declared table and the verdict are unchanged. The block
  says it decides T3 for the set and that the declared table is descriptive. GB accepted this deviation from
  section 1's "no analysis change" on 2026-10-29; the record lists it as deviation 4 of section 3 (LM's review of #191).
  T3 runs at `d409d92` (`lm/t3-run-commit`: `7e4bcb6` plus this block and #190's results), not at `main`, because #86 would
  fail gate 1 on every unit there; record section 3, deviation 5, 2026-11-05.
- D-022 accepted (ACTIVE, GB and LD on #79): the next experiments test networks against CRISPRi knockdowns; a single-screen experiment may take the TF as its unit, with a dependence-keeping null and a replication set. TP53 in breast cancer is parked as an exploratory example of use, run after the engine plan.
- Symmetric statistics (Pearson, Spearman, mutual information, partial correlation) now give bit-identical weights to A->B and B->A. `numpy.corrcoef` divides the covariance by the two standard-deviation vectors one after the other, so reciprocal entries could differ in the last bit (on a seeded 300 x 60 matrix, 581 of 1,770 pairs; `np.cov` itself is symmetric), and tie-aware AUPRC then split or merged 2-edge tie blocks differently on Windows and Linux: about 1.5% of the AUPRC ratio on the measured pair of #82, around its third decimal. Registered results reproduce at their recorded commit (`CODE_COMMIT`); new runs of the same data can differ from them at about that size.
- Screening and benchmark scoring subsample cells by a hash of the barcode, not by position (D-024):
  a few cells more or fewer upstream (scrublet differing across platforms) no longer reshuffle the
  3,000-cell sample or flip the screened choice. Two effects on new runs: the cap changes only above
  3,000 cells; the 150-cell halves of `edge_stability` change on every sufficiently large matrix, below
  the cap too. `engine_bench` and `real_bench` pin `cell_sampling` (`blake2b64-seed-barcode-v1`) in
  `RUN_CONFIG.json` (`real_bench` also `max_score_cells`) and refuse to resume an output without it.
- Screening with a reference ranks a candidate scored on a strict subset of a non-failed candidate's contexts
  after it and `rank_candidates` marks it `fewer_contexts` (#75, D-023 proposed); failed candidates and
  candidates with a non-finite score are unrankable, rank last and flag nobody. Future auto-arm choices can
  differ; reproductions of registered rows use each record's CODE_COMMIT. Impact on the
  C4-C6 experiments in `benchmarks/screen_subset_impact.py` and a dated note in each record.
- Knockdown evaluator `grnbench.eval.knockdown` (TF = unit, D-022 proposed): per-TF AUPRC ratio or top-k hit rate
  of predicted targets against knockdown responders, a leave-one-TF-out gene-propensity control per network, the
  response propensity, and a joint TF-label permutation null next to `compare_units` + Holm; draft record
  EXP-20261016-LM-1 (not registered until D-022 is ACTIVE). Its runner (`benchmarks/knockdown_bench.py`,
  `benchmarks/knockdown_score.py`), one resumable job `hpc/knockdown_run.sbatch`, the D-020 snapshot
  `experiments/EXP-20261016-LM-1.snapshot.tsv`, the P9 sensitivity stratum (`total-shift`, `score --total-shift`)
  and the design's detectable effect (`benchmarks/knockdown_checks/p11_power.py`). `data_manifest.py` names the
  `perturb/` source (Replogle 2022, Zenodo 7041849). After an independent review: the AUPRC is the expected AP
  over random order inside tied blocks (`metrics.expected_average_precision`), the report prints the random
  expectation for its own units, `combine` gives "not replicated" in either screen order, inference and truth
  share one control mask and `score` refuses a control cell used twice or a swapped screen. Second review: a
  failed model makes the inference `incomplete` (exit 3) until its second failure on the same commit (exclusion
  (c)), Holm always runs over the registered 24 directed hypotheses (a missing arm has p = 1), `run.json` refuses
  a resume from another commit, snapshot, model list or permutation count, `truth.json` names the right test
  normalisation, and `knockdown_score.py infer` takes `--experiment`.
- `fetch_cellxgene.py --from-manifest` (#156) now writes the same `README.md` as the listing route: it takes
  the collection name and citation from the CELLxGENE listing by dataset id, and warns on stderr, per dataset,
  when it cannot (the download goes on). The empty README it wrote before was the cause of C6's
  `n_warnings` 4 -> 3 on rerun (EXP-20261002-LM-1, section 4b); no score was affected.
- Per-cell-type plans no longer apply ComBat or per-batch centring when the batch column is the
  cell-type context column: every resulting context has one batch, so the executable plan now
  keeps the requested choice as provenance, runs the selected normalization without the impossible
  correction and explains the fallback. A CLI `--n-hvg` request above the available gene count now
  says in the terminal, manifest and report that every remaining gene was kept (#164).
- Silent behaviours made loud, nothing else changed (#149 items 1, 3, 4, 5, 6; #116): Ensembl identifiers
  with no mitochondrial gene found by symbol now say that the per-cell mito filter is off and the mito gate
  always passes (plan reason and `run_prep` warning); a missing-label group such as "unknown" that becomes a
  per-cell-type context is named in the context reason (still inferred: excluding it is a decision); a
  context that ends below 200 cells after QC gets a `run_prep` warning (a planner context or a user's
  `--subset-key`/`--subset-value` alike: "fewer than 200 cells, the minimum the planner uses for a
  per-cell-type context"); `grnbench prep`/`run` without
  `--n-hvg` say that all filtered genes are used and that the planner defaults to 1,000 HVGs plus the TFs;
  an organism guessed from gene-name casing while `uns['organism']` says another is named in the
  regulators reason; and when the knee finds no cliff on an unfiltered matrix, `diagnose` records it, the
  plan warns and the cell-calling reason says so instead of "? of ? barcodes (>= nan counts)". A/B on
  every simulator preset and the demo: identical choices, values, contexts, warnings and processed
  matrices; only these notes and warnings are added.
  Review fix (LD): `--n-hvg all` is an explicit value (every filtered gene, no note; `grnbench run` too),
  a plan's recorded command always names `--n-hvg` (the number, or `all` when the plan keeps every gene)
  and `manifest['args']['note_all_genes']` records whether the note was asked for, so the replayed command
  of a plan writes the manifest steps and warnings `execute_plan` wrote, not only the same matrix.
- Tests now restore the method and plugin registries after every case, so a UI test that registers
  a user model cannot make a later plugin test fail only because of collection order (#183).
- Recorded per-context preprocessing commands now use ``--subset-value=<label>`` so labels that
  begin with ``-`` replay as data rather than being misread as command-line options (#172).
- A stratified subsample whose context contains only missing labels now fails that context with an
  actionable `PrepError` instead of dividing by zero and aborting the remaining contexts (#169).
- `benchmarks/plan_ab.py` (`list`, `run`, `execute`, `compare`) and `hpc/plan_ab.sbatch`: plan A/B of two
  code trees on every real dataset of the given roots, each dataset in a fresh child interpreter that
  imports grnbench from its tree; both plans (with and without the TF list) per tree, then `execute_plan`
  with each tree where the with-TF plans differ (shapes and sha256 of the cleaned matrices, processed
  files deleted), then `COMPARE.md`, every difference attributed to #161, #162, D-034, D-036 or
  UNEXPLAINED. No model, no score. Rows resume; an error is a row. EXP-20261025-GB-1 (exploratory)
  registers the run of main against #161-#163 on the cluster's datasets.
- EXP-20261025-GB-1 results (#165, HPC job 718092, `benchmarks/results/EXP-20261025-GB-1/`): on 290 real
  datasets 56 plans differ and every difference is explained by #161-#163 (no defect found); of the 40
  contexts both trees ran, 39 cleaned matrices are identical and 1 fails on both trees with the same
  error; of the registered datasets only C6/C7's ovary `c32b7e3d`
  changes its executed contexts (4 -> 3 under D-034). `plan_ab.py compare`, extended after the run and
  rerun on the unchanged rows: the two D-034 knock-on warnings are checked against the rows ("D-034
  knock-on", the job's 17 UNEXPLAINED), D-036 fires only on a changed organism, regulators, `tf_source`
  or organism warning ("D-036 vote text" otherwise), run-time warnings are compared, an execute row that
  failed on one tree says what the other ran, and the outputs are LF on every OS.
- EXP-20261025-GB-1 after review (#170): `plan_ab.py compare` classifies an execute row that failed or is
  missing on one tree (D-034 only when the rows prove #169's empty stratified pool, else UNEXPLAINED, and
  counted in `unexplained`; the main-only bone-marrow error is D-034), keeps both trees' hashes for every
  shared context in `compare.json` (`shared_contexts` 40, `shared_identical` 39, `shared_failed_both` 1)
  and ends `COMPARE.md` with one newline; `hpc/plan_ab.sbatch` runs under Bash 3.2. Report regenerated
  from the unchanged rows (record deviation 2026-10-26). Second review (LD): `compare` exits 2 and writes
  nothing when no dataset has a run row for both requested tags (a portable result folder, whose `rows/`
  and `exec/` stay on the HPC, or a wrong tag), so it can no longer overwrite a valid `compare.json` and
  `COMPARE.md` with an empty 0-dataset result; no result file changes.
  Third review (LM): the record carries a dated D-057 deviation (the A/B read the confirmatory part of
  the pool, plans only; no effect on EXP-20261022-GB-1, but those 120 datasets cannot serve a later
  confirmatory question about planner defaults) and lists the later commits of #161-#163 that the run did
  not cover; the PR text is refreshed.
- Preprocessing plans now tell the truth when a requested option falls back: pseudobulk names the
  ignored batch/normalization choices, per-batch MAD names its global fallback, small matrices name
  the all-gene HVG fallback, and context plans name pooled/largest-type behaviour. Random and
  stratified cell subsampling have an explicit runtime mode recorded in the manifest, and unknown
  decision keys are refused instead of ignored (#132).
- Report diagnostics (#59): Markdown, HTML and LaTeX reports now consume one validated schema-v1
  diagnostic view for preparation, screening and model outcomes, choices, failure categories and
  before/after dimensions. Historical runs are marked unavailable; malformed or unsupported
  diagnostics fail clearly instead of being guessed from other artifacts. Readers require the
  complete schema and the writer's bounded choice allowlist; one-shot reports fingerprint and
  render the final diagnostic rather than retaining the temporary partial artifact.
- `grnbench.eval.power`: power, needed number of datasets and smallest detectable effect of the paired t
  over datasets (G*Power matched-pairs model, noncentral t; one-sided = the directed test of
  `compare_units`), tested against the G*Power manual and a simulation. `benchmarks/epr_power.py` re-reads
  C4's EPR comparison from its committed rows (gate: the registered report code must reprint the committed
  lines) and writes a descriptive diagnosis and planning tables. EXP-20261020-GB-1 (exploratory, #127): the
  EPR lift of the motif prior in C4 was underpowered at n = 20; C4 is unchanged. After the review of #129
  the report also reruns the registered code with each dataset left out (the verdict changes in 0 of 20
  drops in the auto arm, 2 of 20 in the baseline arm), no longer reports power at C4's own estimate, and
  `n_for_power` never plans fewer than 3 datasets.
- Optional R bridge (#135, D-032 proposed): `grnbench.rbridge` runs R as an `Rscript --vanilla` subprocess
  from a dedicated conda env `grnbench-r` (`requirements/r-bridge.yml` on Linux, `requirements/r-bridge.R`
  on both systems, `docs/R_BRIDGE.md`), with seed and RNG kind fixed by `r/_wrapper.R` and R and package
  versions in `session.json`; the package probe runs once per cache. `grnbench env` (and the sidebar's
  Environment popover, which starts R only on its button) lists R, its packages and the other optional
  tools with the command to install what is missing. grnbench installs nothing; `GRNBENCH_RSCRIPT=none`
  turns R off. It never switches quietly to another R: an R you named, or a conda env that exists but
  does not work, is an error, and `grnbench env` exits 1 for it. The method's own `set.seed` calls and
  RNG changes are recorded; a timeout or Ctrl+C kills R with its child processes. Not wired into the
  knowledge base's availability yet (step 2c): planner output is unchanged.
- An option of the knowledge base is available only when its dependencies are installed AND grnbench can
  run it (`kb.DecisionPoint.availability`; new `executors.py`, whose `PLAN_STEPS` table both availability
  and the plan read, and which never offers imputation or scVI's denoised expression, D-002). An option
  grnbench cannot run is never chosen by the selector, and forcing one fails loudly with the reason and
  the install hint (D-031). Closes the audit finding "external options silently dropped" (#128, step 2a).
  Declared change, only where R, scvi or CellBender is installed: the selector no longer picks
  scDblFinder, EmptyDrops, DecontX & co., which the plan then ignored, and picks the best option grnbench
  can run (e.g. Scrublet). Without them (every registered run) plans, warnings and the C7
  `skipped_variants` are unchanged. The "best option ... is unavailable" warning names what actually
  runs; what it would take to run the best option is in `plan.option_notes` and in the interface. Not
  fixed here: regulator options are recorded only (#131); six other plan/run mismatches (#132).
- The knowledge base can see R packages through the R bridge (step 2c, #135, D-032): with
  `GRNBENCH_R_BRIDGE=1`, `kb` asks `rbridge.requirement_status` for `r:` requirements (one cached probe);
  off, the default, an R package counts as missing without starting R, so plans, `grnbench kb`, the
  interface and reruns of registered experiments are unchanged. The rpy2 path is gone. No R option has a
  grnbench executor yet, so with the bridge on an installed package only changes the reason to "no grnbench
  executor ... yet". `grnbench env` says whether R is on for planning.
- `test_grnbench_ui_hands_the_theme_to_streamlit` compares the app path after resolving it, so it no longer fails
  where the home directory is a symlink, as on the cluster (#124).
- `grnbench.seeds` (#126, step 1a): `DEFAULT_SEED = 42`, `derive` (named child seeds from `SeedSequence`,
  31 bits), `SeedPlan` (`legacy` / `master` / `derived`; `seed_for` = the seed a component really uses,
  `kwargs` = what its call passes, under the real parameter name; knobs per entry point follow the call site)
  and `LEGACY`, the seed each component gets today per entry point (prep, infer, eval and run CLIs, interface,
  real_bench with and without a reference, engine_bench, candidate_study). `tests/test_seeds_legacy.py` reads
  every value back from its default, constant or call-site literal, follows the call path that hands it on,
  and checks that every RNG constructor and known RNG consumer in the functions holding it uses it (model
  internals, simulator and task enumerations included); it does not see a random call through an object
  outside its consumer list, nor arithmetic on a seed inside a callee it does not trace. Not covered
  (`seeds.NOT_COVERED`, their registered values pinned): `beeline_backtest.py`, `motif_sensitivity.py`,
  `calibration.py`, `demo.py`, and Python and entry-point plugin runners. Nothing calls it yet: no seed,
  default or output changes.
- A user override keeps what the engine chose (#113): a typed value or a knowledge-base choice other than the
  selector's carries `auto_value`, `auto_reason` and `auto_source`, the executable value the engine's own plan
  would use (e.g. the MAD bound when `fixed` is chosen), its reason and source, written to `plan.json` only on
  those decisions; a plan built without choices or with the selector's own is byte-identical; setting the
  engine's value again withdraws the override; a broken trio or an unknown key in `plan.json` is refused; the
  interface reads "auto: X (why) → you: Y (chosen: option)" and 0 switches off a threshold the engine left off.
  "Apply ... and rebuild the plan" in step 3 now keeps the values the new choices set (e.g. `fixed` 200 / 20%):
  the threshold boxes, which kept their old values on the server and in the browser and wrote them back as the
  engine's, are given the new plan's values; a value typed in a box stays typed, also one sent with the click.
- Tests: every registered model (17 default, 11 extra) runs once through the registry on tiny data
  (`tests/test_registry_smoke.py`). Each must give edges to every regulator of its list and to no other gene,
  with weights that are not all equal, sorted high to low; the cisTarget methods must report motif-supported
  edges, and every motif method must rank the planted motif targets well above co-expressed genes without a
  motif. Only aracne3 (java, `ARACNE3_JAR`), regdiffusion and regdiffusion_motif (regdiffusion, torch) may
  skip, as their dependencies are outside the lock file, and only while one of them is really absent
  ("not tested here: <registry reason> (waits for: <dependency>)"); a crashed availability probe, an unusable
  synthetic cisTarget folder, a method unavailable for any other reason and a registered method without a
  smoke run all fail (#114).
- EXP-20261003-GB-1 run and recorded (issue #52): every dataset of C6 and C4 passed gate 1 and gate 2;
  verdicts from the generated report: C6 inconclusive, C4 mixed, combined inconclusive, so the caveat
  on C4/C6 stays as worded. Results in `benchmarks/results/EXP-20261003-GB-1/`, record section 3.
- EXP-20260925-LM-2 section 4b (#24): GB's second-person rerun on the Bocconi HPC is DIFFERENT from
  the committed rows (exact and `--rtol 1e-9`; H1 unchanged in direction, +0.183 vs +0.182). C4 stays
  `reproduced-computational`.
- `benchmarks/compare_runs.py`: judges a rerun of a registered experiment against its committed
  results from files (task ids, every row field with timings excluded, `REPORT_REAL.md` modulo line
  endings and timing columns, and the record's `primary comparison`); `verdict: MATCH` / `DIFFERENT` /
  `NOT EVALUABLE`, optional tolerance, `--json` for the record. A primary is required (`--rows-only`
  says so in the verdict); a record or `--primary` that does not parse is an error, and a primary with
  fewer than 3 usable units on a side is `NOT EVALUABLE`, never `MATCH`. For the LM-2 human
  reproduction (#24).
- Motif methods (`motif_prior`, `*_motif`, `*_cistarget`) record cisTarget coverage (genes found, regulators with a motif, database names) in the run provenance as `motif_coverage` and warn when under 50% of genes are found or no regulator has a motif (Ensembl IDs?); scores unchanged (#76 M13).
- `grnbench.explore` (EXPLORATORY, descriptive, no claim): per-(dataset, TF) atlas with detection rate and per-TF AUPRC ratio, TF detectability and motif-vs-coexpression figures, per-TF evidence cards, from saved run artifacts.
- `docs/related_work.md`: the field's research lines and narrative arcs, open questions (2026), where our
  results fit, and the figure and explainability conventions that earned trust; every claim labelled.
- `benchmarks/fetch_perturb.py`: the Replogle 2022 CRISPRi screens (K562 genome-wide, RPE1; also K562
  essential and Norman 2019) from scPerturb (Zenodo 7041849, CC BY 4.0), pinned by size and md5, into
  any data root. Fetched as parallel byte ranges: one connection from the Bocconi login node gets about
  0.25 MB/s. The join appends the parts in place after an md5 check of the stream (no second copy of
  the file, which filled a home quota at 3 GB of 8.8 on the cluster) and reports any I/O error by file name.
- Issue #39 (#40): the default `lasso` branch centers X and y before `lasso_path` (no intercept), so
  lasso scores change; its provenance records `params.path = centered`. EXP-20260917-PRE-1's lasso
  rows (and so claim C2's comparison family) came from the uncentered path. `--threads` (>= 1, default
  4) now bounds random_forest, GENIE3 and GRNBoost2 in primary inference (`grnbench infer`/`run`,
  `beeline_backtest.py`), not only in the stability re-runs: they used every core before, so wall
  time changes on machines with more than 4 cores; scores do not. A dask Client that cannot start now
  raises with its cause. The BEELINE backtest refuses duplicate dataset/method scores;
  `grnbench.sbatch` and `beeline_backtest.sbatch` take the checkout from `SLURM_SUBMIT_DIR` and refuse
  one without `pyproject.toml`.
- Follow-ups to #40 (#46): the default `community` scores change too, because `lasso` is one of its default
  members (they moved with the centered path). `extra_trees` now honours `--threads` (it used every core
  before; scores do not change). The default lasso path calls `lasso_path(alphas=20)` instead of the
  `n_alphas=20` that scikit-learn 1.9 deprecates and 1.11 removes; the scores are bit-identical.
  `grnbench.sbatch` and `beeline_backtest.sbatch` now export `PYTHONPATH="$REPO_DIR/src..."` like
  `engine_bench.sbatch`, so the job runs the checkout `GIT_COMMIT` names, not the env's install.
- `grnbench report --paper` builds again: the record's `report input` path is the first quoted span
  (EXP-20261002-LM-1 ends it with a full stop); a run with no per-model scores (a candidate study) gets a
  note instead of an empty table that stopped LaTeX; `compile_tex` reads engine output as UTF-8 and says
  when an installed engine wrote no PDF instead of "no TeX engine found".
- Audit of 2026-09-27 brought onto main (`audit/2026-09-27/`); dated caveat on C4-C6 and in
  `docs/models_that_work.md`: the motif-prior lift is partly TF-level and database-membership (#41).
- Eleven more inference methods from the literature, native and registered as *extra*
  (`grnbench methods`, `--methods all` or by name): `bicor`, `wgcna_tom`, `propr_rho`, `aracne_dpi`,
  `mrnet`, `tigress`, `bbsr`, `pcnet`, `extra_trees`, `gradient_boosting`, `community` (mean rank of
  fixed members). `MethodSpec.default` and `list_methods()["default"]` mark the set that
  `--methods available` (and `grnbench run`) runs; it is exactly the 17 methods registered before, so no
  past experiment changes meaning. They are reimplementations from the published descriptions, not the
  original packages: `docs/models_catalog.md` says where each differs and lists what is not built in and
  why (PIDC, time-series methods, multiome methods, deep models). Exploratory until an experiment record
  declares them; `clr` now shares `_clr_scores` with `bbsr`, same output.
- Interface (`grnbench ui`): **0 · Quick run** (data, models, Run: baseline cleaning, models, scores with a
  reference), a model picker with presets, family, speed and tier (default / extra / yours, the engine's own
  vocabulary) shared by the quick run and step 6, **8 · Explore data** (PCA or UMAP of the cells coloured by any annotation, before
  vs after cleaning side by side, gene and TF table, expression violins) and **9 · Explore results** (ranked
  edges with a right/wrong flag, network of the best edges, Jaccard agreement between models, precision-recall,
  per-TF recovery of reference targets). The explorers are marked exploratory (D-010); ties are handled with
  the repository's rule (tied blocks kept whole, expected hits at the cut), detection is read from the counts
  layer, TF recovery counts only reference TFs and targets that are genes of the data, one helper
  (`reference_for_scoring`) decides which reference every page scores on, and each model's edges are
  validated and its provenance written next to them. The explorers never make a whole sparse matrix dense
  (per-gene mean and variance are summed sparsely; only the sampled cells x selected genes are converted), the
  precision-recall curve counts the regulator x gene universe instead of listing it (equal to `evaluate_ranking`
  on the listed universe, tested), and the network is directed (A -> B and B -> A are two arrows; each arrow
  runs the whole edge, so plotly keeps its head wherever the two markers do not overlap, at any plot width).
  New logic in `grnbench/ui/logic.py` and `grnbench/ui/catalog.py`, tested in `tests/test_ui_explore.py`;
  nothing in the engine changes.
- Interface, found by driving the whole tool as a newcomer (issue #70, `tests/test_ui_regressions.py`): the
  step-1 path box shared its key with the session value of the same name, so Analyse from a file path always
  crashed; the cell-by-gene orientation of a table can be named when it cannot be guessed; Stop kills the
  model process (models run in a child process); a quick run that cleaned no context stops with a message
  instead of showing "Done"; a corrupt TF list or an unusable reference is one red line, not a traceback;
  with no TF list the picker marks lasso, tigress and community as slow (every gene becomes a regulator) and
  warns before running them; step 4 keeps the context scope fixed, warns when the plan was edited in step 3 and
  refuses a no-op or repeated alternative; Apply uses the choices on screen, not a hidden pending change; after
  a screening the interface names the winning pipeline and lists the cell types it left out (the engine ranks
  candidates by the mean over their own contexts; changing that rule is a decision for the owners, not this PR).
- Interface redesign (`grnbench ui`): ten screens in three menu groups (Start here / Step by step / Explore) with
  plain-language names (the numbers 0, 8 and 9 are gone; steps 1-7 keep theirs); a menu that ticks what produced
  something; on every screen a header saying where you are and what the screen is for; numbered cards; empty
  states that explain what is missing and offer the way forward; Back / Continue buttons; after a quick run the
  results come first (cells kept, genes, models run, the highest score with "one dataset is not a ranking") and the
  form folds away; a one-sentence quality verdict and a pipeline overview in plain language; the score chart marks
  the random level and the table explains each score in a tooltip; typed values survive a visit to another page.
  The look is one accent, neutral overlays that hold in light and dark, segmented radios and colour-blind-safe
  chart colours; `grnbench ui` passes it to Streamlit as command-line options (an option you give wins). Running
  "Clean" again after a quick run no longer fails with "Output directory must be empty": the next run is written
  beside the first (`clean-2`). Results say what they were scored on (full reference or held-out half) and how to read
  the AUPRC ratio; a quality warning says what it means; a plan warning about an option that cannot run is put in words
  and the option dropdowns show names, not ids. Light and dark follow the browser; the sidebar starts closed on a phone.
  The `ui` extra now asks for streamlit>=1.54 (the pages use `width="stretch"`, `icon_position` and the light/dark theme
  options; the interface tests were also run with 1.54 in front of the lock's 1.64). New `ui/steps.py`, `ui/style.py`,
  `ui/theme.py`; tested in `tests/test_ui_frame.py`.
- Tool end to end (#74), found by driving the command line and the interface on hard inputs: a matrix with
  NaN or infinity, a reference no candidate edge can reach, and contradictory `prep` options are refused
  instead of giving all-zero or all-NaN results; cell types whose labels differ only in punctuation, case or
  a '.' at the 80-character cut, or already spell another label's folder, no longer share a folder, and
  cells with no label are not a context; missing `--tf-list` and the prep warnings are said out loud;
  `grnbench kb --write-docs` to a folder says so instead of a traceback; unreadable files, `.loom` without
  loompy, repeated gene headers and stray whitespace in gene names are handled; `python -m grnbench` works,
  built-in commands answer `--help` and refuse stray arguments (`grnbench kb` too), `grnbench demo` writes
  only into a new or empty folder (not even next to a failed run's diagnostic), `grnbench ui` listens on
  localhost, `grnbench run` checks `--gold` first and skips a
  method that cannot run here; `grnbench viz` creates nothing on a wrong path and reads candidate-study
  rows. What is left is the checklist in #76; the screening ranking rule is #75.
- Portable per-dataset `diagnostics.json` (#56): preprocessing, candidate screening, standalone
  inference and `grnbench run` emit one schema-versioned structure with bounded failures, applied
  choices and before/after dimensions; recursive validation excludes paths, identities, barcodes
  and expression values so reports and the UI can safely share it. Runtime diagnostic writes are
  non-fatal, strict JSON is cross-platform, and a lone failed diagnostic no longer blocks the
  CLI-recommended retry while every real pre-existing artifact remains protected. Effective and
  requested preprocessing strategies are distinct, subset runs and failures use their real context
  label, paths containing spaces remain private, and raw-droplet dimensions retain the pre-calling
  barcode count.
- Identifier provenance and refusal guards (#58, D-028): ingest maps only from an input-carried
  symbol column or an explicit `--gene-mapping` table, records the table SHA256 and the complete
  source-to-representative sum audit in manifests and portable diagnostics, strips human and mouse
  Ensembl versions, and refuses unresolved Ensembl-only or measured unsafe case/cross-convention
  collision sets. Exact duplicates never count toward the refusal thresholds. The first real-data
  calibration (EXP-20261010-LD-1) preserved a failed cumulative-manifest preflight with no matrices
  inspected; EXP-20261010-LD-2 instead pins an exact approved-input snapshot, stages only those
  files in job-local scratch and refuses a missing or changed byte before calibration. That run
  accepted 32/33 inputs but found one false refusal on zebrafish, so the guard remains blocked and
  the negative result is retained rather than weakening the gate post hoc. D-028 keeps the measured
  merge/refusal rule for confidently identified human/mouse inputs; another or unknown organism
  retains distinct case-only spellings with a portable warning while exact duplicates are still summed.
  EXP-20261011-LD-1 found that v1 did not recognise non-human/mouse Ensembl prefixes before its
  symbol-casing fallback (32/33 accepted). A real-shape regression now recognises those identifiers
  as scope `other`; EXP-20261011-LD-2 passed the exact snapshot with 33/33 accepted and no
  refusal/error, preserving all 91 zebrafish groups while human/mouse retained guarded merging.
  Review fixes select the input symbol column with the greatest usable coverage, preserve D-027's
  two-group floor on small panels, expose `ensembl_to_symbol` to the executor registry, and carry an
  explicit mapping consistently through diagnosis, screening, benchmark execution, the interface,
  cleaning and the generated reproduction command.
- Ingest (#42): integer input that does not look raw (near-identical cell totals, 0/1 only) gets a loud
  warning recorded in the manifest, not a refusal until calibrated (`benchmarks/count_plausibility.py`);
  refusals say what the data look like and list count-like layers as suggestions.
- Knee cell calling ignores barcodes under 100 UMIs (DropletUtils' `lower`), as its docstring always
  said it followed: with 10 the ambient-to-empty drop won on heart_10k_v3 (92k cells for 7.7k).
- `benchmarks/fetch_10x_raw.py` and raw10x discovery in `candidate_study.py`: 8 public 10x raw and filtered
  matrices (#50) for EXP-20261004-LM-2.
- `paper/make_figures.py` also writes the main figures (`fig_motif_lift`: C4-C6 forest plot, AUPRC and EPR;
  `fig_reference_free`: C7) as PDF and 300 dpi PNG from the same committed results; `--out DIR` redirects all output.
- `paper/make_figures.py` generates the motif-lift tables (C4-C6, AUPRC and EPR), the reference-free
  selection table (C7) and the cleaning-variant table (EXP-20261004-LM-1) from committed results.
- `candidate_study.py`: every candidate also scored against the baseline on the genes both share
  (`pair_eval_*`), so gene-set-changing candidates are compared on one edge universe.
- EXP-20261003-LM-1: without a reference the fixed baseline beats the engine's former choice (claim C7);
  D-021 makes the baseline the engine's choice when no reference is given.
- `engine_bench.py` / `real_bench.py`: a worker killed by the OOM killer now ends the run (retryable,
  resubmission resumes) instead of hanging until the Slurm time limit (`pool_results`).
- Engine robustness (found by EXP-20261002-LM-2): screening fails one candidate, never all, when a
  context cannot be screened; strategies may not emit NaN/inf (`PrepError`); Pearson residuals give a
  zero-count gene 0 instead of NaN; ComBat drops one-cell batches with a warning.
- D-020 pins reference networks per registered experiment: historical reproductions keep their
  hashes; new runs prefer versioned upstream releases or use a dated, exact snapshot manifest.
  `data_manifest.py` argument parsing is now order-independent for reliable strict checks.
- EXP-20261001-LD-1: completed 740/740 synthetic and 40/40 real task accounting, generated stress
  curves, real-data visualizations and LaTeX, retained every refusal/failure, and added portable
  task/data manifests. Real auto cleaning usually ties the baseline; the run remains exploratory.
- `real_bench.py report --out <RUN>` falls back to `tasks.json` when `real_tasks.json`
  is absent, so runs planned before D-019 (EXP-20260926-LM-1) regenerate unchanged.
- EXP-20261002-LM-1: the motif prior lift (C4, C5) replicates on 20 never-used datasets (claim C6).
- `benchmarks/candidate_study.py`: every engine candidate, the baseline and one-change variants scored
  on real datasets under controlled degradations (EXP-20261002-LM-2).
- Registered Lorenzo (`@lorenzo-de-santis`, initials `LD`) in the team metadata.
- Pinned environment `requirements/lock-py311.txt`; `hpc/setup_env.sh` installs it. CI runs on
  Ubuntu / Python 3.11 with that lock, on PRs and `main` only.
- HPC: `hpc/hpc.sh` (check/sync/run/submit/status/log/cancel/fetch; per-user `.env.hpc`, never a
  username in the repo) replaces `hpc/sync_to_cluster.sh`; `docs/HPC.md`. `grnbench.sbatch` and
  `beeline_backtest.sbatch` now ask for 8 CPUs (the `stud` QOS cap), not 16.
- `.gitattributes` keeps shell scripts LF.
- `grnbench viz` (`grnbench.viz`, one style file, Okabe-Ito palette): QC and embeddings before/after,
  decisions, score distributions, paired lifts, PR curves, top-k network, TF recovery and error
  analysis, motif lift by TF, calibration, stability, attribution helpers for learned models.
  `real_bench.py run --keep-artifacts` keeps edges, processed data and decisions for it.
- `grnbench report` (`grnbench.texreport`): LaTeX report per experiment and `--paper` draft with a
  bibliography from the KB; numbers only from result files (templates are digit-free, tested);
  `real_bench.py report` now also writes `viz/` and `latex/`. Structure follows the thesis
  pipeline's end-of-run report.

### Added
- Context-specific synthetic validation (D-019): the simulator writes shared, union and per-cell-type
  truth; selection/evaluation splits happen before context expansion; pooled and split predictions
  are macro-scored against each context. `engine_bench.py --stress-grid` fixes a 740-task design
  across four network-sharing regimes, eight progressive corruptions and mixed worst cases, with
  generated statistical/relative/operational breaking points. Benchmark task lists and
  score-affecting run configurations are hashed; atomic rows have explicit retry/terminal statuses;
  final reports require complete accounting (`--partial` is watermarked). HPC jobs can retain the
  12 pre-declared synthetic artifact sentinels and now propagate `MAX_ATTEMPTS`.
- `grnbench ui`: Streamlit interface (data -> profile -> pipeline -> compare pipelines ->
  clean -> models incl. user models -> benchmark). `grnbench demo`, `grnbench kb`.
- `grnbench.kb`: preprocessing knowledge base - 14 stages, 15 decision points, 56 options,
  51 references, evidence level per option; `docs/knowledge/preprocessing_kb.md` generated
  from it (a test keeps them in sync).
- `grnbench.context`: dataset context from the matrix, AnnData metadata, README files and
  download pages (GEO text records), rule-based with snippets and conflict reporting.
- `grnbench.profile` / `grnbench.selector`: dataset profile (protocol from count values,
  unfiltered-droplet check, batch x cell-type Cramer's V, batch silhouette) and rule-based
  selection with reasons, uncertainty and one-change candidate pipelines.
- `grnbench.autoprep`: executable plans (MAD cell bounds, per-batch bounds, strategy
  resolution, one run per cellular context) with the exact CLI; `grnbench.screen`: candidate
  pipelines run and scored on the data, reference split into selection/evaluation halves.
- Strategies `metacells` (k-means on PCA within batch, counts summed, purity reported) and
  `cpm_log1p_center_batch`.
- `run_prep`/`grnbench prep`: `--subset-key/--subset-value` (applied after doublet calling on
  all cells), `--exclude-qc-genes`, `--per-batch-bounds`, `--max-genes-per-cell`,
  `--max-counts-per-cell`, `--max-pct-mito`, `--cells-per-metacell`.

### Results
- EXP-20261001-LD-1 (exploratory): 740/740 synthetic tasks completed and 40/40 real tasks reached a
  terminal state (33 completed, seven expected BEELINE refusals). On 23 paired scored real datasets,
  auto usually ties baseline and shows no consistent recovery gain. Two completed datasets with a
  usable reference (`paul15`, `pbmc3k_raw`) produced no model score and remain explicit findings.
- `paper/tables/T_models_real_EXP-20260925-LM-1.md` regenerated: it still had the 45-character
  truncated dataset ids fixed in #7 (numbers unchanged).

### Added (HPC experiment tooling, EXP-20260926-LM-1)
- `hpc/engine_bench.sbatch`: `MODELS` (models joined by `+`, since `sbatch --export` splits on
  commas) and `KEEP_ARTIFACTS=1` reach `real_bench.py run`; the job copies `GIT_COMMIT` to
  `$OUT/CODE_COMMIT`. `hpc/setup_env.sh`: `WITH_TORCH=1` installs RegDiffusion + CPU torch from the
  pinned line in the lock header. `hpc/fetch_cistarget.sh`: the six cisTarget v10 files.
- `fetch_cellxgene.py --from-manifest`: fetch exactly the datasets of an earlier manifest (no
  listing, no re-selection). `data_manifest.py --check`: verify a data root against
  `experiments/datasets.tsv` (exit 1 on any mismatch or unlisted file; LF/CRLF-only differences
  in text files are reported as `ok-eol`).
- `grnbench report`: several `;`-separated co-primary comparisons in a record each get a verdict.

### Fixed
- `benchmarks/knockdown_bench.py` `usable_cells` runs under pandas 3: the in-place `ok &= ...` on the array of `Series.to_numpy()` raised `ValueError: output array is read-only` (copy-on-write); now `ok = ok & ...`. Output under the locked pandas 2.3.3 is unchanged.
- Diagnostics redaction (#179): an absolute path glued after ':' or '.' (`dir:/scratch/x`, `failed:D:\Data\x`, `x./home/y`) is now redacted by `safe_message` and refused by `validate_portable`; ratios, `https://` URLs, versions and `./`, `../` are kept.
- `hpc/engine_bench.sbatch`: a plain (non-array) job's work folder carries its Slurm job id
  (`gb_engine_<job>_0`). Every plain job used `gb_engine_0_0` under the same TMPDIR, so the first job to end
  removed the other's folder: the 2026-10-23 pool pilot lost a dataset to `FileNotFoundError` when the
  candidate-study pilot ended (#139). No output depends on the folder's name. An empty argument list no longer stops the script on Bash 3.2 (macOS) under `set -u`.
- High-mitochondrial tissues are matched by whole words (#149 item 2; audit 2026-09-27): the fragments
  `renal`, `atri`, `ventric`, `septum`, `cardi`, `hepat` matched inside other words, so adrenal gland,
  "pediatric"/"psychiatric", brain ventricles, the lateral septum, the cardia of the stomach and the
  hepatic flexure of the colon relaxed the mito gate to 60% with a false reason. The tissue text is
  normalised first (`autoprep.tissue_words`: words split at a lower -> Upper boundary followed by a lower-case
  letter, so "iPSC" stays one word, and at letter/digit boundaries; lower case; `_` and `-` read as spaces; runs
  of white space as one). Only the matcher splits: the context stores and shows the label in lower case as on
  main, and the planner hands the matcher the label as written (`DatasetContext.spelling`). Plurals match (hearts, livers, endocardiums), so snake_case, hyphenated, camelCase, digit-suffixed and
  plural spellings (`skeletal_muscle_tissue`, `left-ventricle`, `SkeletalMuscle`, `heart1`, `hearts`) relax as
  on main. Of the 732 CELLxGENE tissue labels, 9 lose the relaxation (all of them non-cardiac, non-renal or
  non-hepatic) and none gains it. Over the labels and their spellings (6,981 strings: upper case, trailing
  space, hyphens, underscores, plural, camelCase, digit suffixes, lower-case concatenation), 103 lose it on
  purpose (those 9 in every spelling, plus adrenal, suprarenal gland, lateral septum, the lateral ventricle,
  pararenal fat, psychiatric, the hepatic flexure in any spacing or run together, liverwort, deliver, heartwood), bare
  "ventricle" loses it (heart or brain), the brown adipose tissue spellings main missed gain it (4), and no
  high-mito spelling regresses except one trade-off kept on purpose: a label written as one lower-case word
  (`skeletalmuscletissue`, `heartleftventricle`) is not split, because finding a word inside a run of
  letters is what relaxed liverwort, deliver and heartwood. Of the 53 multi-word high-mito labels written that
  way, main relaxed 52 and this rule 5 (the `hepat`/`nephr` words), so 47 lose it. The tissues of every
  committed row and registered dataset table match as before. The label as written that the matcher reads is the
  one with the strongest evidence (highest weight; the first seen on a tie), no longer the first seen: uns
  "tissue: skeletalmuscle" (weight 2) hid the curated `obs['tissue']` "SkeletalMuscle" (weight 3), read after it,
  and kept the 25% gate (review of #161).
- `aracne3` now drives the real ARACNe3 program (issue #105). The adapter ran
  `java -jar $ARACNE3_JAR -i … -o … -t …`, a command that neither ARACNe3 (a native C++ program that
  needs `-e`, `-r` and `-o`) nor its Java predecessor ARACNe-AP (where `-t` is the TF file) accepts, and
  it wrote cells as rows. It now runs `ARACNe3_app_release -e expr.tsv -r regulators.txt -o out
  --seed 42 --threads 1 --runid grnbench` in a fresh temporary working folder, found through
  `GRNBENCH_ARACNE3_BIN` or PATH (`ARACNE3_JAR` is no longer read), with genes as rows, and reads
  `consolidated-net_grnbench.tsv` strictly (weight = MI, direction = sign of the Spearman correlation);
  `extra_args` accepts only flags ARACNe3 reads. Written against upstream commit `3d8791a` and tested
  with a stand-in for the program (`tests/test_aracne3.py`) and then run against the real program on the
  HPC, where it works as written (EXP-20261018-GB-1). The method never ran before, so no result changes.
  A relative `GRNBENCH_ARACNE3_BIN` is made absolute when it is found: the program starts inside its own
  temporary folder, where the relative path passed the availability check but failed the run (LM review).
  `grnbench.seeds` now records aracne3's seed (library row `model.aracne3` = 42, the program's `--seed`,
  traced from the command line) and lists `benchmarks/aracne3_smoke.py` as not covered.
- ARACNe3 on the HPC (EXP-20261018-GB-1, issue #109): `hpc/aracne3_build.sbatch` builds the pinned
  upstream program inside a job (the cluster has no cmake; a pinned Kitware binary in `~/tools`) and
  refuses an incomplete submodule download; `hpc/aracne3_smoke.sbatch` runs `benchmarks/aracne3_smoke.py`,
  which calls the `aracne3` adapter against the real program on a fixed PBMC3k subset and records the exit
  status, messages, edges and whether same-seed runs repeat with 1 and 4 threads (`--resummarize` rewrites
  a finished run's summary from its files). Result: the adapter works as written (exit 0, ARACNe3 read
  one sample per cell, 478 edges parsed); same-seed runs repeat byte for byte with 1 thread; with 4
  threads the null model differed between runs while the network did not. `hpc/README.md` has the
  measured build steps, including the paced retry when GitHub refuses anonymous submodule clones.
- `aracne3` keeps a finished network when its temporary folder cannot be deleted: on the cluster's BeeGFS
  home one deletion failed with `EBUSY` after a successful ARACNe3 run, and the network was lost
  (EXP-20261019-GB-1, issue #125). The network is now returned, `attrs["temporary_folder_left"]` (the run's
  provenance) names the folder left behind and a `RuntimeWarning` says so; a run that failed still
  reports its own error. In a bench job neither is visible (`hpc/engine_bench.sbatch` sets
  `PYTHONWARNINGS=ignore` and `real_bench.py` keeps no provenance), so the folder stays silently in `TMPDIR`;
  `hpc/README.md` says when to put `TMPDIR` on the node's local disk instead.
- `aracne3` no longer takes the engine's generic thread count (independent review of #106): `grnbench infer`
  and `grnbench run` pass `--threads` (4 by default; `hpc/grnbench.sbatch` the job's CPU count) to every
  method, and with more than one thread ARACNe3's null model does not repeat from the seed
  (EXP-20261018-GB-1). ARACNe3 now gets `--threads 1` unless the aracne3-specific `aracne3_threads` asks for
  more; `method_info.threads` in the run's provenance is the count it got (`threads_not_used` names a generic
  count set aside). A failed run's error writes the temporary folder as `<tmp>` and the program's path as its
  file name (the error reaches `inference_manifest.json`), and a keyword the adapter does not take is refused
  instead of dropped. `benchmarks/aracne3_smoke.py` passes its `--threads` entries as `aracne3_threads`, so
  its 4-thread runs still get 4 threads; EXP-20261018-GB-1 has a dated note (its result ran from `6927b9f`).
- Candidate screening now carries the diagnosis' raw-droplet flag into its rebuilt profile. Raw
  10x inputs therefore keep knee cell calling instead of reclassifying called cells as already
  filtered and then applying QC to hundreds of thousands of empty barcodes (issue #30).
- Ingest aggregates gene identifiers that collide under grnbench's case-insensitive matching
  contract, retaining the first spelling and recording case-fold merges separately. This prevents
  one duplicate symbol from blocking every TF-resolved pipeline while preserving strict rejection
  for ambiguous matrices passed directly to inference (issue #30).
- Real-benchmark rows retain a portable structured summary of candidate/context failures and report
  scoreless rows with screening failures explicitly instead of hiding the cause behind `completed`.
- `grnbench report`: record keys containing commas or backticks were read as continuation text and
  fenced code was appended to the key above, garbling the Methods section; a note after the
  primary comparison containing `;` was read as a second hypothesis. LaTeX of EXP-20260925-LM-2
  and EXP-20260926-LM-1 regenerated from unchanged rows (numbers identical).
- `hpc/engine_bench.sbatch` imports grnbench from the checkout it runs (`PYTHONPATH`), so
  `CODE_COMMIT` always names the code that ran, not the conda env's editable install.
- RegDiffusion adapter: genes that are constant in the scored cells (possible after the 3,000-cell
  subsample) are dropped before training instead of making RegDiffusion refuse the whole context
  (`1 genes have 0 variance`; 1/20 datasets in EXP-20260926-LM-1, issue #13). They get no edges.
- `grnbench report --paper`: every experiment section defined the same macro names, so a
  second confirmed experiment would redefine the first one's numbers. Macros are now prefixed per
  experiment (test with two experiments).
- `real_bench._model_matrix` truncated dataset ids to 45 characters; two datasets with a common
  prefix collided and `compare_units` refused the table. Full ids now.
- Doublet calling silently fell back to a crude heuristic because scanpy's scrublet needs
  scikit-image, which was not installed (issue #2). scikit-image is now a dependency (pyproject +
  lock). A fallback now raises a `RuntimeWarning`, is recorded in the manifest step
  (`fallback`, `fallback_reason`) and in real_bench rows (`<arm>_doublets`) and reports.
- Per-batch scrublet refused batches of 1-30 cells and the whole dataset fell back to the
  heuristic (4/20 datasets in EXP-20260925-LM-2, issue #6). Batches under 100 cells
  (`hygiene.SCRUBLET_MIN_CELLS`) are now pooled and scored together; a pool still under 100 cells
  is kept unscored; missing batch labels are one level. The manifest step records
  `scrublet_groups`. On those four datasets every cell is now scored by scrublet.
- `test_list_methods_reports_unavailability` assumed java on PATH; aracne3 has two
  documented prerequisites.
- Texts that said something false, no behaviour change (issue #112; no rule, option id, score or
  default changed): the `heuristic` evidence level now says "not yet confirmed by a confirmatory
  experiment on the grnbench bench", like the module docstring; the `knee` cell-calling option says it
  keeps barcodes at or above the inflection after the knee (what `hygiene.knee_cell_threshold` does),
  not those above the knee, and when it stops with an error or finds the wrong cliff; that function's
  docstring describes the A-017 chord knee, what `None` means and how it differs from each DropletUtils
  knee method instead of claiming `barcodeRanks`' landmarks; ImageDoubler is cited as 2025 (Crossref),
  key `imagedoubler2024` kept; the interface docstring says the `grnbench prep` commands reproduce a
  cleaning and `plan.json` is a record of the choices that no command or screen reads back.
  `KB_VERSION` 2026.10.2, `docs/knowledge/preprocessing_kb.md` regenerated.

## 0.7.0 — the ranking is not real, and neither was the test that said so (2026-09-15)

### Retracted

The 0.6.0 "significance" layer treated **gold edges** as independent samples.
With ~4,500 gold edges per dataset that made 80% of pairwise method comparisons
look "resolved", and 47% of the resolved orderings appeared to contradict each
other across ground truths. Both numbers were pseudo-replication: the only
independent replicates in a BEELINE-style design are the **datasets** (n = 7),
and a paired test that knows this resolves almost nothing (see below). The
0.6.0 entry is kept for the record and marked retracted. Neither number should
be quoted.

### Removed

- `eval.significance.paired_bootstrap`, `significant_tiers`,
  `contradiction_report` and the `grnbench-eval --significance*` flags.
  Removed rather than deprecated: a deprecated function that still prints
  "significant" is a trap, not a courtesy.

### Added

- **`eval.comparison.compare_units`** and `grnbench compare`: paired Student t
  on declared independent units, Holm over both directions of every pair,
  Bonferroni simultaneous intervals. Refuses fewer than three units, never
  reads "unresolved" as "equivalent", and requires the caller to state what a
  unit is. This is the reference procedure, not a new estimator.
- `benchmarks/beeline_backtest.py` now ends with **`unit_comparison`** —
  `compare_units` with datasets as units, one family per ground truth × metric
  (`epr`, `auprc_ratio`) — and **`regime_check`**, the specific-chip scores
  against the published best (AUPRC-ratio 1.10 / EPR 1.20, factor 3,
  descriptive). Both land in `beeline_backtest.json` and `summary.md`;
  `--summarize existing.json` recomputes them on a finished run.
- `eval.universe`: an explicit, fixed candidate universe. Missing predictions
  get one bottom tie and stay in every denominator, so a method that emits
  fewer edges is not rewarded for it.
- `eval.significance.gold_thinning_sensitivity`: what remains of the old
  layer, renamed for what it is — annotation-removal *scenarios* with fixed
  `k`, reported as quantiles, not confidence intervals, and never a winner.
  `reference_ordering_differences` reports order reversals between references
  as differences: ChIP binding, STRING association and lof/gof response are
  different relations, and disagreeing about them is not a contradiction.
- `eval.metrics.metric_from_labels(metric, weights, y, k)`.

### Changed

- **`null_metrics` is ~30× faster** on real edge lists. A permutation of the
  scores over fixed pairs is the same draw as a permutation of the labels over
  the fixed, already-ranked score vector — same distribution, same tie blocks —
  so the `random` and `regulator` modes no longer re-validate 370k identifier
  strings on every draw (6.5 s → 0.2 s per draw on hESC). Pinned by a test that
  compares both routes on a heavily tied ranking. Draws for a given seed differ
  from 0.6.0; `degree` mode is unchanged because it does move the pairs.
- `tfs.resolve_tf_names` raises `TFListError` when a TF list matches nothing,
  instead of silently promoting every gene to regulator.
- `infer.classical` equal-frequency binning assigns a bin per distinct value
  (first rank), so tied expression values are no longer split by cell order.

### What the corrected inference says

9 methods (`pearson_signed`, `spearman_signed`, `mutual_info`, `clr`, `ppcor`,
`lasso`, `random_forest`, `grnboost2`, `genie3`) × 7 BEELINE datasets, pinned
BEELINE selection (significant TFs + top-500 significant genes), datasets as
units, α = 0.05, Holm:

| metric | resolved pairs (3 references × 36) |
|---|---|
| EPR | **0 / 108** |
| AUPRC-ratio | **0 / 108** |

GENIE3 and GRNBoost2 are not distinguishable from Pearson correlation on any
reference. Meanwhile the point-estimate winner changes with the reference on
7 of 7 datasets. Every ordering the point estimates suggest — including every
"winner flips between ground truths" — is within what seven paired
observations cannot distinguish. That is the finding: not that the methods
are equal, but that this design cannot rank them, and a leaderboard that does
is reporting noise. Archived in `benchmarks/results/beeline-2026-09-17-9methods/`.

The only resolved comparisons ever seen (4 / 45 on AUPRC-ratio, `pearson` /
`spearman` > `clr` / `mutual_info`) came from an earlier run that kept every
TF instead of the Bonferroni-significant ones, which BEELINE's own script does
not do. Fixing the selection removed them: the gene-selection rule alone moved
the only "significant" result the design had.

### Fixed

- `benchmarks/beeline_backtest.py` kept every TF present in the expression
  matrix; BEELINE's `generateExpInputs.py` keeps only TFs passing the
  Bonferroni p-value filter. hESC's candidate universe was 2.9 M pairs instead
  of 373 k. The selection is pinned to the official script's SHA-256 and tested
  against its output on a fixture (`test_subset_agrees_with_pinned_official_fixture`).
- `benchmarks/beeline_backtest.py` `regime_check` prints, for every EPR, the
  hit count behind it against the count expected at random. mDC has 756
  reachable ChIP edges in 263 k candidates: `clr`'s EPR of 4.55 there is 8 hits
  against 1.8 expected, and `pearson`'s 0.00 is 0 hits. Both are now labelled
  small-count instead of being read as a leak or a loss.
- **`run_prep` could write a 0-cell `processed.h5ad` and report success.**
  `--strategy pseudobulk --min-group-cells N` above every group's size (or
  `--force` past a QC gate on a gene-poor fixture) filtered every cell out
  *after* the gate check, and nothing looked at the strategy's output shape
  before writing it and exiting 0. Preprocessing now refuses an empty result
  the same way ingest refuses to guess an orientation: loudly, as a
  `PrepError`, before any output is written.
- **A strategy's `warnings.warn()` (e.g. pseudobulk dropping tiny groups) went
  only to stderr.** Nothing that only reads `manifest.json`/`report.md` — the
  documented run artifacts — could see it. Captured into `manifest["warnings"]`
  like every other pipeline warning.
- **`grnbench-prep --min-genes-per-cell 0` / `--min-cells-per-gene 0` silently
  reapplied the default (200 / 3).** `args.x or Thresholds.x` reads an explicit
  `0` as falsy. This CLI entry point had zero direct test coverage (every
  other preprocessing test calls `run_prep` itself, bypassing argument
  marshalling) — added `tests/test_cli_prep.py`.
- **`--group-key` and `--label-key` together audited only the group key.**
  `qc_group = group_key or label_key`: a 500/90/6 label split came back
  "balanced" because the four donors were. Now `class_imbalance` covers the
  labels and `group_imbalance` the group key, each naming its column.
- **Missing `--label-key` labels became a literal `"nan"` stratum** in
  stratified subsampling, with a proportional quota like any real class. They
  are now excluded from stratification, counted in the step and warned about;
  the cells themselves stay in the matrix (only `--group-key` drops rows, and
  the two help texts now say which does what).
- **Duplicated cell barcodes were reported and then carried through.** They
  are made unique with numeric suffixes; the original barcode is kept in
  `obs['barcode_as_loaded']` and the gate still warns (pooled libraries).

### Added — preprocessing

- **`--drop-doublets`**: scanpy's built-in scrublet (per batch when a batch
  column exists), scores kept in `obs['doublet_score']`, removal logged as a
  step. Falls back to the joint-extreme heuristic *with a manifest warning*
  when scrublet cannot run. Never on by default. **Refuses when the call rate
  exceeds `--max-doublet-rate` (0.20)**: on a homogeneous test set scrublet
  called 497 of 596 cells (83%) doublets, which is a threshold landing inside
  the singlet mode, not a doublet population — dropping it would have deleted
  the dataset and reported success.
- **`--strategy cpm_log1p_combat`**: ComBat on the detected/declared batch
  column after `cpm_log1p`. Never auto-recommended: it removes every
  batch-aligned covariance, including biology that was run one batch per
  condition. Verified on a synthetic two-batch set with gene-wise shifts: the
  mean per-gene batch gap drops below 20% of the uncorrected one. Raw counts
  survive in `layers['counts']`.
- `grnbench-prep` prints `[PREP REFUSED]` (no `--force` hint) for refusals
  that `--force` cannot fix — an empty result, a missing batch column, an
  implausible doublet call rate — and `[QC GATE FAILURE]` only for gates.

## 0.6.0 — how much of the ranking is real? (2026-09-11)

### Added

- **`eval.significance` — the layer a leaderboard cannot provide about itself.**
  *Retracted in 0.7.0: gold edges are not independent units; see above.*
  `grnbench-eval --significance` resamples the gold standard (subsampling without
  replacement, since the metrics are defined over a *set* of gold pairs and a
  with-replacement bootstrap would be silently collapsed), re-scores every method
  on the *same* draw so the comparison is paired, and reports:
  - `P(A > B)` and a 95% interval on the paired difference, per pair;
  - `fraction_resolved` — of all the pairwise comparisons a ranking implicitly
    claims, how many the data actually supports;
  - **tiers**: methods the gold standard cannot separate are grouped, instead of
    being printed in an order the reader will believe.

  Resampling the gold rather than the predictions is deliberate: confidence that
  A beats B is limited above all by which true edges happen to be in the
  ChIP-seq network, and those networks are partial, cell-line-specific and biased
  toward well-studied TFs.

  Cost: each method's gold-hit identity and tie-block structure are computed once
  and a draw is then a boolean mask over them, so 200 draws over a million-edge
  list take seconds rather than the tens of minutes a naive re-scoring needs.

- Six inference methods in `infer/classical.py`, numpy/scipy/scikit-learn only:
  `pearson_signed`, `mutual_info`, `clr`, `ppcor`, `lasso`, `random_forest`.
  The registry goes from 4 methods (of which 2 needed arboreto **and** a live
  dask cluster, and 1 needed a Java jar) to 10, of which 9 run in a plain
  `pip install grnbench[infer]` environment. A benchmark whose only tree-based
  method is arboreto-backed cannot run at all on a login node or in a
  reviewer's fresh venv.
  - `random_forest` computes what GENIE3 computes — per-target feature
    importance over the regulator set — with scikit-learn alone. On a 200-gene
    problem it took 24s against arboreto GENIE3's 171s, and the two agree on
    the top-20 edges (Jaccard > 0.4, pinned by a test that skips when arboreto
    is absent).
  - `clr` is Faith et al., *PLoS Biology* 5(1):e8 (2007); `ppcor` uses
    Ledoit-Wolf shrinkage because scRNA-seq is always in the p > n regime where
    R's `ppcor` inverts a singular covariance.
- `tests/test_classical.py` — 29 tests. Beyond the contract checks (canonical
  schema, descending sort, no self-loops, regulator whitelist honoured,
  determinism), each method is tested against **the thing it exists to do**:
  `mutual_info` must rank a U-shaped target that Pearson misses; `clr` must
  demote a broadcast hub that raw MI promotes; `ppcor` must break an indirect
  A->B->C edge that correlation keeps. A method that returns well-formed
  garbage passes a smoke test and fails the user.

### Changed

- The HTML report gained an **"Is the ranking real?"** section, and the README
  now positions grnbench against geneRNIB honestly: if you want a leaderboard,
  use geneRNIB.

### Audit of published harnesses

The tie-order defect fixed in 0.5.1 was checked against the field rather than
assumed to be general. Reading the actual sources:

- **BEELINE** (`BLEval/EarlyPrecision.py`) is **tie-safe**: it expands the
  selection to every edge tied at the cutoff and divides by the count actually
  selected. `BLEval/AUPRC.py` delegates to `precision_recall_curve` + `auc`.
  Its trapezoidal integration differs from average precision by at most ~8% in
  the GRN regime, and in the *conservative* direction — not a defect.
- **BEAR-GRN** (`R/reproduce_early_metrics.R`) does `arrange(desc(score))` then
  `head(n_edges)`. `arrange` is a stable sort, so where the cutoff falls inside
  a tied block the result depends on the input file's row order. Real, but
  measured at ~1.05x under uniformly distributed gold — a caveat, not a scandal.

The conclusion is the honest one: the published harnesses are largely fine, and
grnbench was the one with the severe version of the bug.

## 0.5.1 — what the BEELINE replication found (2026-09-07)

Running `benchmarks/beeline_backtest.py` against the real BEELINE corpus
(Zenodo 3378975, md5-verified) rather than self-authored synthetic data. Every
entry below is a defect the real data exposed and synthetic data had hidden.

### Fixed

- **Gene symbols were compared with exact string equality**, so an expression
  matrix and a ground truth that disagree on case shared *nothing*. BEELINE
  ships mESC expression in MGI case (`Pou5f1`) and every mouse network in upper
  case (`POU5F1`): 64,557 genuinely reachable gold edges scored as **0 hits**,
  every metric returned `NaN`, and not one line was printed. A wrong number
  wearing the costume of an honest null result — the exact failure the package's
  "unavailability is data, not a crash" rule exists to prevent. Six of the seven
  datasets were unaffected only because BEELINE happened to ship them already
  upper-cased, which is why no synthetic test had ever caught it.
  - `eval.metrics.label_edges` / `evaluate_ranking` / `eval.gold.coverage_report`
    now fold case by default; `grnbench-eval --case-sensitive` opts out.
  - New `eval.metrics.identifier_overlap()` classifies every edge-list/gold pair
    as `ok`, `case-mismatch` or `no-overlap`, and `grnbench-eval` prints
    `[GOLD CASE]` / `[GOLD MISMATCH]` with example symbols from **both** sides.
    A gold standard in a different namespace (Ensembl IDs vs symbols) or for the
    wrong organism now says so instead of silently reporting `NaN`.
- `benchmarks/beeline_backtest.py` applied the published cell-type-specific
  ChIP-seq ceiling (AUPRC-ratio 1.10 / EPR 1.20) to **every** ground truth, and
  so flagged six correct mHSC results as "above the published regime". The
  ceiling is now keyed by ground truth, only `specific-chip` is a falsification
  target, and the generic networks are reported with the reason their numbers
  legitimately run higher — including that **STRING contains co-expression
  channels**, which makes scoring a correlation method against it partly
  circular.

### Fixed — reporting defects found auditing the fix above

Chasing the identifier bug through the report surfaced four more ways a number
could come out wrong and *look* fine. Each was reproduced by running the code
before it was touched, and each now has a regression test.

- **A method that matched no gold edge at all was reported as statistically
  significant.** `null_metrics` computed `hits = sum(null_scores >= observed)`,
  and `>= NaN` is elementwise `False` in NumPy, so an undefined observation
  collected zero hits and got the *smallest* p-value the estimator can emit —
  `1/(n+1) = 0.022` — which `eval_report.html` then painted as a green **pass**
  badge beside a row of empty metric cells. The report simultaneously said "this
  method scored nothing" and "this method beat the null at p = 0.022".
  `null_metrics` now reports `observed_undefined: true` and a `NaN` p-value, and
  the HTML renders `n/a` in red.
- **`eval_report.html` never rendered the identifier diagnostic.** The verdict,
  the `--case-sensitive` state and the method-name collisions all existed in
  `eval_report.json` and the Markdown, but the HTML — the file `grnbench run`
  advertises and the one people actually forward — dropped them. A vacuous run
  now opens with a red banner *above* the verdict table, plus a
  **Gene-identifier matching** section; a renamed method says so in its own note.
- **`top_k_overlap` compared edges case-sensitively**, so two byte-identical
  networks differing only in `Pou5f1` vs `POU5F1` scored Jaccard **0.000** under
  a heading asserting that methods sharing no edges are not confirming each
  other. It now folds case like gold matching, with `case_sensitive=True` to opt
  out.
- **The HTML provenance block could not display the preprocessing environment.**
  `report["environment"]` is always set at scoring time, so the `or` fallback to
  the prep manifest was unreachable: a report could state `arboreto: not
  installed` directly beside the `genie3` edge list arboreto had produced on a
  cluster weeks earlier. Both environments now render, each labelled.

### Fixed — ranking metrics were measuring their own sort order

- **AUPRC, precision@k and EPR depended on the arbitrary order of edges that
  scored *identically*.** Both walked the stored row order, so for any method
  emitting coarse or repeated scores (thresholded output, integer scores, a
  large block of zeros) the headline number was partly noise. Six orderings of
  the **same** scores gave AUPRC 0.319–0.478 and EPR 3.0–5.0, while the
  tie-safe AUROC stayed at 0.9167 throughout — proof the ranking was identical
  and only the tie-breaking moved.
  - `average_precision` now reads precision/recall at distinct-score boundaries
    (the standard tie-safe definition; identical to the old result when scores
    are unique), and `pr_curve` draws the same points instead of the sawtooth
    the within-block order happened to trace.
  - `precision_at_k` returns the expectation under random tie-breaking when the
    cut at `k` lands inside a tied block.
  - `evaluate_ranking` additionally reports `tie_block_at_k` and `epr_range`,
    the worst and best EPR reachable by reordering tied edges alone. A wide
    interval means the headline EPR is a coin flip, and now says so.
  - Re-running the BEELINE backtest, this moves AUPRC-ratio by at most 0.027 and
    EPR not at all for `spearman_signed` and `ridge`, which emit continuous
    scores — the defect was real but those two methods never triggered it.

### Fixed — ingest and preprocessing

- **A genes×cells table was silently loaded transposed.** Orientation was
  decided by gene-likeness alone, but a 10x barcode (`TGGCCAAAATGTGGTG-1`)
  matches the gene-symbol pattern perfectly, so on the standard GEO/BEELINE
  layout both axes scored ~1.0, the 0.1 margin never cleared, and a
  4000×600 matrix was ingested as 4000 cells × 600 genes — recording
  `transposed: false` as though that were a determination. Every QC metric was
  then computed on the wrong axis: median genes/cell 331 instead of 2204, and
  `n_mito_genes` **0 instead of 2**, which silently disables the mitochondrial
  gate. Detection now keys on barcode shape and on the presence of mito/ribo
  markers, and **refuses to guess** when neither decides;
  `--orientation genes_x_cells|cells_x_genes` states the layout outright.
- **Stratified subsampling deleted whole strata.** Every zero-quota class was
  bumped to one cell, overshooting the budget, and the `picked[:n_keep]` slice
  that repaired it cut in alphabetical class order. With 200 singleton classes
  and one class holding half the cells, the majority class kept **zero** cells
  while the manifest still read `stratified by 'ct'`. Allocation is now purely
  largest-remainder (that class now gets its proportional 10 of 20), and any
  stratum that cannot be represented is counted in the manifest and raised as a
  run warning.
- **`filter_cells` removal counts did not add up.** Zero-count cells are
  necessarily also low-gene cells, but both were reported as separate figures,
  so "removed 25 cells with < 200 genes, 10 cells with zero counts" described 25
  actual removals. The step now reports the union plus `n_cells_removed`.

### Added

- `eval.metrics.GoldIndex` — the gold standard normalised once and reused. Null
  models re-score the same set `n_nulls` times per method; on a ~10^6-pair
  ChIP-seq network, re-normalising per draw was the entire runtime.
- The backtest records an `id_match` verdict per row and a `ceiling_verdict`
  (`in-published-regime` / `above-published-regime` / `no-published-ceiling`).

## 0.5.0 — plugin release (2026-09-05)

Closes the v0.4 roadmap: custom-model plugin contract, HTML comparison reports,
stability integrated into evaluation.

### Added

- **Plugin contract** (`grnbench.plugins`). Bring your own GRN method three ways,
  all landing in the same registry, edge schema, manifests and evaluation as the
  built-ins:
  - a `grnbench.methods` **entry point** (auto-discovered, no flags);
  - `--plugin path/to/model.py:MyModel` for a one-off script (no packaging);
  - `--plugin spec.json` describing a **Docker/CLI** command that reads
    `expr.parquet` + `tfs.csv` + `params.json` and writes `edges.parquet`
    (`"format": "tsv"` for pyarrow-less environments).
  A plugin cannot silently shadow a built-in name; a plugin whose import,
  binary or image is missing stays listed with its reason instead of vanishing.
- **`grnbench run`** — preprocess + infer + evaluate in one command, with a
  `run_manifest.json` recording every stage, its exit code and why a stage was
  skipped. Also a `grnbench` umbrella command (`run|prep|infer|eval|methods|
  strategies|version`).
- **HTML comparison report** (`grnbench.html_report`) — self-contained, no CDN,
  no JavaScript, no plotting dependency: PR curves and bar charts are inline SVG,
  so it opens on a compute node with no network. Sections: verdict table, PR
  curves, nulls (degenerate draws surfaced, not hidden), cross-method top-k
  Jaccard heatmap, stability, gold reachability, preprocessing QC gates,
  provenance.
- **Stability in `grnbench-eval`** — `--stability-data processed.h5ad` re-runs
  each scored method on cell subsamples; `--stability-{n,frac,top-k,methods,tf-list}`.
- **Cross-method overlap** — `eval.metrics.top_k_overlap`, reported in Markdown
  and as an HTML heatmap.
- `eval.metrics.pr_curve`; `infer.prepare_adata`; `infer.register_method`;
  `MethodSpec.probe` (availability re-evaluated per listing, so a jar appearing
  on disk is picked up without a restart), `MethodSpec.takes`, `MethodSpec.origin`.
- `examples/plugins/` — `ridge_model.py`, a real scikit-learn method usable as a
  plugin, plus a Docker spec template.
- `hpc/` — SLURM job scripts and notes.
- `benchmarks/beeline_backtest.py` — replicates the BEELINE protocol (Pratapa
  et al., Nature Methods 2020) on BEELINE's own data and ground truths, and
  checks the numbers against the published regime. Because the literature
  reports a *ceiling* of AUPRC-ratio 1.10 / EPR 1.20 on real data, this is a
  falsification test: a result far above that means the harness is leaking, not
  that the method is good. Ships with `hpc/fetch_beeline.sh` and
  `hpc/beeline_backtest.sbatch`.
- 48 new tests (115 total).

### Fixed

- **10x `.h5` loader silently split duplicated genes.** The `.h5` path called
  `var_names_make_unique()` before `_clean_gene_names`, renaming CellRanger's own
  duplicated symbols (e.g. `TBCE`) to `TBCE-1` and leaving the aggregation branch
  dead. The same biological data therefore produced a different matrix than the
  MTX path, the manifest recorded `n_duplicates_merged: 0`, and the renamed copy
  was invisible to TF matching — so a duplicated TF could be dropped by HVG
  selection, violating the "HVG never drops TFs" rule. Counts are now aggregated
  by sum on every loader path. Regression-tested against a real CellRanger-v3 file.
- **`pip install '.[infer]'` was unsatisfiable**: the pin was `arboreto>=1.1`, but
  arboreto's latest PyPI release is 0.1.6. Now `>=0.1.6`, with `dask`/`distributed`
  pinned alongside.
- `environment_block()` no longer reads the deprecated `scanpy.__version__` /
  `anndata.__version__` (FutureWarning on every run); it uses
  `importlib.metadata` and also records the arboreto version.
- `register_plugins` is idempotent for the same `--plugin` argument, so
  `grnbench run` passing it to both the inference and the evaluation stage is no
  longer mistaken for a name collision.
- Null models no longer compute a PR curve per draw (`evaluate_ranking(...,
  with_curve=False)`).
- `run_method` rejects a method returning a non-DataFrame or fewer than three
  columns with a clear contract error instead of an opaque `IndexError`.
- ARACNe3 availability is now a `probe` on its spec rather than a hardcoded
  special case in `list_methods()`.

Found by replicating the BEELINE benchmark on real published data
(`benchmarks/beeline_backtest.py`):

- **Every BEELINE ground-truth network was unreadable.** BEELINE ships its
  ChIP-seq / STRING / lof-gof networks as `Gene1,Gene2`, and that convention
  propagated to most published GRN ground truths. The alias table in
  `eval/gold.py` accepted `gene2` as a target but not `gene1` as a source, so
  all ten shipped networks raised "need source/regulator + target columns" —
  grnbench could not read the reference benchmark of its own field. `gene1`,
  `g1`, `g2` and the symbol variants are now accepted, and the error message
  lists what *is* accepted. Regression-tested in the real format.
- `load_gold` read `net.csv.gz` as TSV, because the separator was chosen from
  the `.gz` suffix rather than the name underneath it, silently yielding one
  wide column. The suffix is now resolved with `.gz` stripped.

Found by the pre-release audit:

- **`grnbench-eval` silently dropped an edge list when two inputs derived the
  same method name.** The name came from `path.name.split(".")[0]`, so scoring
  the same method across two runs (`runs/a/genie3.edges.tsv.gz` and
  `runs/b/genie3.edges.tsv.gz`) fed two files in and reported one method, with
  no warning — a provenance lie. Colliding names are now qualified with the
  parent directory (`runB/genie3`), announced on stderr, and recorded in the
  report under `name_collisions`.
- `canonical_edge_frame` resolved columns by iteration order, so a plugin
  emitting BOTH `source` and `regulator` (or `weight` and `score`) could have
  its regulator column chosen by luck. An exact canonical name now always wins
  over an alias.
- `hpc/grnbench.sbatch` split the `PLUGINS` variable on `:` — but every plugin
  reference grnbench accepts contains a colon (`pkg.mod:Class`,
  `file.py:Class`), so each reference was torn in half. The separator is now
  `;`, and the documented example in `hpc/README.md` was itself broken.
- `hpc/grnbench.sbatch` hardcoded `--stability`, an N-fold runtime multiplier
  with no way to switch it off on exactly the machine where runs cost hours.
  Now `STABILITY=0` / `STABILITY_N=...`.
- `pyyaml` was imported for YAML plugin specs but declared in no extra: a
  documented capability with no supported way to install it. Added to
  `[plugins]`, `[dev]` and `[all]`, and covered by a test.
- **A misspelled method name was reported as an unavailable method.**
  `--methods geni3` printed `[SKIP] geni3: unknown` — the same channel that says
  "arboreto not installed" — so a typo looked like a missing dependency. Unknown
  names now fail the run with `[UNKNOWN METHOD]`, a close-match suggestion
  (`Did you mean: genie3?`) and the list of registered methods. A known method
  that simply cannot run here still skips loudly, and a run where *nothing* can
  run now exits 2 instead of reporting success over zero methods.
- **`grnbench-infer` crashed writing its manifest when no method ran.** The
  output directory was only created as a side effect of `save_edges`, so a run
  with zero successful methods died with `FileNotFoundError:
  inference_manifest.json` instead of failing cleanly. The directory is now
  created up front.

### Changed

- `list_methods()` reports an `origin` (`builtin` / `entry_point` / `python` /
  `command`) and triggers entry-point discovery.
- `grnbench-eval` writes `eval_report.html` by default (`--no-html` to skip) and
  accepts `--prep-manifest` to embed the preprocessing QC gates in it.
- `inference_manifest.json` records registered plugins and the reason each
  skipped method was skipped.

## 0.4.0 — data-hygiene release

Preprocessing (`grnbench-prep`), inference adapters (`grnbench-infer`),
evaluation (`grnbench-eval`). Counts-verified ingest, loud QC gates, strategy
registry with auto-recommendation, HVG ∪ TF feature selection, canonical edge
schema, AUPRC/EPR/AUROC with degree-preserving nulls, full provenance manifests.
