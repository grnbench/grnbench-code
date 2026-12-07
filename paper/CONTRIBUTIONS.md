# Contribution log (CRediT)

Add a row in the PR that does the work. Roles (CRediT): Conceptualization, Data curation, Formal
analysis, Funding acquisition, Investigation, Methodology, Project administration, Resources,
Software, Supervision, Validation, Visualization, Writing - original draft, Writing - review & editing.
Agents are tools, not contributors: log the person who directed the agent.

| date | person | roles | what (PR / EXP / issue) |
|---|---|---|---|
| 2026-09-25 | LM | Software, Investigation, Formal analysis | motif-prior / cisTarget / RegDiffusion models; EXP-20260925-LM-1 |
| 2026-09-25 | LM | Project administration | GitHub repo, experiment registry, paper/ standard |
| 2026-09-25 | LM | Investigation, Formal analysis, Data curation | EXP-20260925-LM-2 confirmatory run (pre-registration, 20 datasets) |
| 2026-10-01 | LD | Conceptualization, Methodology, Software, Validation, Investigation, Formal analysis, Data curation, Visualization | context-specific simulator, controlled worst-case stress design and complete resumable synthetic + real benchmark; issues #22/#23, EXP-20261001-LD-1 |
| 2026-10-02 | GB | Validation, Software | post-merge reviews of #3 and #7 (tests on the PR heads, independent re-derivation of the LM-2 statistics); `benchmarks/compare_runs.py`; LM-2 human reproduction claimed (#24) |
| 2026-10-03 | GB | Software | ingest count-plausibility warning, specific refusal advice and `benchmarks/count_plausibility.py`; issue #42 |
| 2026-10-05 | GB | Methodology, Software, Formal analysis | motif-prior lift decomposition (stage 1, Pearson): registration and `benchmarks/motif_sensitivity.py`; EXP-20261003-GB-1, issue #52 |
| 2026-10-06 | GB | Software | eleven literature GRN methods (bicor, WGCNA, propr, ARACNe-style, MRNET, TIGRESS, BBSR, pcNet, extra-trees, boosting, community), extra-method registry flag, `docs/models_catalog.md`; branch `gb/more-models` |
| 2026-10-07 | GB | Software, Visualization | interface: quick run, model picker, data and results explorers (`grnbench ui`); branch `gb/ui-explorer` |
| 2026-10-08 | LD | Software, Validation | one validated portable-diagnostics reader and consistent Markdown, HTML and LaTeX report rendering; issue #59 |
| 2026-10-08 | GB | Validation, Investigation | second-person rerun of EXP-20260925-LM-2 on the Bocconi HPC (record section 4b; verdict DIFFERENT); issue #24 |
| 2026-10-09 | GB | Software, Visualization | interface redesign: screens, menu, theme and plain-language summaries (`grnbench ui`); branch `gb/ui-explorer` |
| 2026-10-09 | GB | Software, Validation | end-to-end test of the integrated tool and fixes of the input-guard, CLI, ingest and viz defects it found; issue #74 |
| 2026-10-17 | GB | Software, Methodology | official gene nomenclature (fingerprinted HGNC/MGI snapshot) and name convergence across data, TF lists, references and motif databases; D-030 proposed, issue #107 |
| 2026-10-15 | LD | Software | wheel install resource safety: project root discovery, canonical DECLARED_PAIRS packaging, and standalone reporting; issue #101 |
| 2026-10-09 | LM | Visualization, Software | main figures for C4-C7 (`paper/figures/fig_motif_lift`, `fig_reference_free`, `paper/make_figures.py`); PR #62 |
| 2026-10-22 | LD | Conceptualization, Software, Validation | executable, snapshotted regulator-source decision across preprocessing, screening, inference and scoring; issue #131, D-033 |
| 2026-10-10/11 | LD | Methodology, Software, Validation | identifier provenance, organism-aware collision-refusal guards and exact-snapshot approved-data calibrations; issue #58, EXP-20261010-LD-1/2, EXP-20261011-LD-1 |
| 2026-10-18 | LD | Conceptualization, Methodology, Software, Validation, Investigation, Formal analysis | official pySCENIC 0.12.1 reference comparison design, isolated runner, execution and analysis; EXP-20261018-LD-1, issue #110 |
| 2026-10-16 | LM | Methodology, Writing - review & editing | decision records D-026 (two-level reproduction rule), D-029 (claims a preprint may carry), D-018 (licence); one-sided p wording errata on the C4-C7 records, the template and the reporting checklist; PR #103 |
| 2026-10-22 | LD | Software, Validation | preprocessing plan/runtime truthfulness and regression coverage; issue #132 |
| 2026-10-27 | LM | Software, Validation | portable-diagnostics redaction of absolute paths glued after a colon or dot (done by an agent for LM); issue #179 |
| 2026-10-22 | GB | Data curation, Methodology, Software | 200-dataset never-used pool, one per study, seeded split (D-057; `fetch_cellxgene.py --one-per-collection`, `split_pool.py`); registration of EXP-20261022-GB-1 and EXP-20261022-GB-2; issues #139-#141 |
| 2026-10-28 | GB | Investigation, Formal analysis | EXP-20261022-GB-1 run on the HPC (jobs 720251, 722096) and its results (report, subgroup breakdown, record section 3); agent-prepared; issue #139 |
| 2026-10-18 | GB | Software, Investigation | ARACNe3 build on the HPC and smoke run of the `aracne3` adapter against the real program (`benchmarks/aracne3_smoke.py`, `hpc/aracne3_build.sbatch`, `hpc/aracne3_smoke.sbatch`); EXP-20261018-GB-1, issue #109 |
| 2026-10-25 | LD | Software, Validation | R-bridge path normalization and restoration of the cross-platform full-suite baseline; issue #167 |
| 2026-10-25 | LD | Software, Validation | context/batch compatibility and loud all-gene HVG fallback; issue #164 |
| 2026-10-24 | GB | Software, Validation | silent preprocessing behaviours made loud (Ensembl mito QC, missing-label contexts, small contexts after QC, no --n-hvg, organism from casing, knee without a cliff) with an A/B against main; issues #149, #116 |
| 2026-10-24 | GB | Methodology, Software, Validation | three planner defaults changed (D-034 missing-label groups are not cell types, D-035 one HVG default `--n-hvg auto`, D-036 organism from curated metadata) with registered-row impact lists and an A/B against #162; issue #149 |
| 2026-10-26 | LD | Software, Validation | method/plugin registry isolation across the test suite; issue #183 |
| 2026-10-25 | LD | Software, Validation | replay-safe per-context commands for labels beginning with a dash; issue #172 |
| 2026-10-20 | GB | Formal analysis, Methodology, Software | power of the paired t over datasets (`grnbench.eval.power`) and C4's EPR comparison re-read from its committed rows (`benchmarks/epr_power.py`); EXP-20261020-GB-1, issue #127 |
| 2026-10-22 | GB | Software | the knowledge base sees R packages through the R bridge when `GRNBENCH_R_BRIDGE=1` (step 2c; off by default, R never started by planning); issue #135 |
| 2026-10-21 | GB | Software | optional R bridge (`grnbench.rbridge`, `grnbench env`, R env in `requirements/`); issue #135 |
| 2026-10-20 | GB | Software | an option is available only if grnbench can run it (`executors.py`, `kb.DecisionPoint.availability`; forcing an unrunnable option fails loudly); issue #128 |
| 2026-10-20 | GB | Software | `grnbench.seeds`: master seed, named child seeds and the frozen table of the seeds each entry point uses today, with a test tying it to the code; issue #126 |
| 2026-10-18 | GB | Software | a user override keeps the engine's value, reason and source in the plan record and the interface caption; issue #113 |
| 2026-10-18 | GB | Software | reproduction command records the seed and --force, interface shows every context shell-quoted, seed-discipline ratchet test; issues #111, #117 |
| 2026-10-18 | GB | Software, Writing - review & editing | knowledge-base and docstring text corrections (heuristic evidence level, knee cell calling vs DropletUtils, ImageDoubler year, interface reproducibility); issue #112 |
| 2026-10-18 | GB | Software, Validation | registry smoke run over every registered model with declared skip reasons (`tests/test_registry_smoke.py`); issue #114 |
| 2026-10-15 | GB | Validation, Investigation, Software | second-person rerun of EXP-20261003-LM-1 on the Bocconi HPC (record section 4b; primaries MATCH, row check DIFFERENT on timings); `compare_confirm.py`, `diff_rows_nested.py`; issue #95 |
| 2026-10-15 | GB | Validation, Investigation | second-person rerun of EXP-20261002-LM-1 on the Bocconi HPC (record section 4b; primaries MATCH, one warning counter differs); issue #94 |
| 2026-10-15 | GB | Validation, Investigation | second-person rerun of EXP-20260926-LM-1 on the Bocconi HPC (record section 4b; verdict MATCH); issue #93 |
| 2026-10-10 | GB | Investigation, Formal analysis, Data curation | EXP-20261003-GB-1 run on the HPC, results and record section 3; issue #52 |
| 2026-10-25 | LD | Software, Validation | all-missing stratification pools fail per context without aborting the remaining contexts; issue #169 |
| 2026-10-30 | LM | Software | knockdown truth step runs under pandas 3 (read-only array in `usable_cells`) |
| 2026-10-30 | GB | Software | quiet the scanpy "already log-transformed" false alarm in feature selection (the stale `uns['log1p']` marker on the scratch copy; cleaned matrix and manifest unchanged); issue #202 |
| 2026-10-31 | LD | Conceptualization, Methodology, Software, Validation | explicit schema-v1 pooled/per-cell-type scientific goal contract across planning, screening, truth validation, provenance, reports and interface; issue #60, D-058 |
| 2026-10-25 | GB | Investigation, Validation, Software | EXP-20261025-GB-1 plan A/B of main vs #161-#163 on the HPC (job 718092), results and record section 3; `plan_ab.py compare` classifier extended after the run; issue #165 |
| 2026-10-27 | GB | Formal analysis, Software | per-pair report intervals labelled "not adjusted for multiplicity" and supplementary Bonferroni simultaneous intervals for C4-C7 (`comparison.directed_bonferroni_interval`, `make_figures.bonferroni_supplement`); D-039, issue #178 |
| 2026-10-24 | LM | Software, Writing - review & editing | paper draft v0.2: fill 49 placeholders from main, C4-C7 statuses, T_dataset_sets and T_comparisons_c4_c6 tables; PR #160 |
| 2026-10-31 | LM | Investigation, Writing - review & editing | paper draft citation verification: CITATION_CHECK.md, 06_references.md, and five sentence corrections; PR #208 |
| 2026-11-01 | LD | Writing - review & editing, Software | paper draft integration and audit: clean integration of #160/#208, deterministic narrative assembler, and claim/source-path checker; issue #210 |
| 2026-10-15 | GB | Writing - original draft | preprint skeleton (a256678, 2026-10-08) and draft v0 (ac93b6a, 2026-10-15) on `gb/preprint-skeleton`, written by agent sessions GB directed; announced on #73 |
| 2026-11-01 | LD | Software, Validation | engineering release readiness: packaging exclusions, documentation quickstart, usability kit, release hygiene audit, and decision-gated release checker; issue #211 |
| 2026-11-03 | GB | Investigation, Formal analysis, Software | EXP-20261022-GB-2 run on the HPC (jobs 722599, 726989, 726990) and its accounting under rule (e): `task_accounting.py`, `MISSING.tsv`, record section 3; agent-prepared; issue #140; PR #228 |
| 2026-11-06 | LD | Validation, Writing - review & editing | C4 claim-ledger promotion after the signed D-026 Level 2 reproduction; issue #239 |
| 2026-11-06/08 | LD | Validation, Investigation, Formal analysis | registration, direction, terminal accounting and signed D-026 Level 2 verdict for the independent C8 second-person reproduction, including quota-safe immutable data staging; EXP-20261022-GB-1 section 4, issue #242, PR #243 |
| 2026-10-31 | LM | Investigation, Formal analysis, Software | EXP-20261031-LM-1 (exploratory): D-030 name convergence on vs off, Pearson motif lift on C6's kept artifacts, human and mouse arms, `benchmarks/d030_onoff.py` (done by an agent for LM); issue #107, PR #205 |
| 2026-11-05 | LM | Investigation, Formal analysis, Software | EXP-20261105-LM-1 and EXP-20261105-LM-2 (exploratory): degree floor and per-TF AUPRC ratio (`grnbench.eval.degree`, `benchmarks/degree_floor.py`) on C6, C4 and C5; labelled-universe motif pairs added after GB's review on 2026-11-06 (done by an agent for LM); issues #229, #231, PR #230 |
| 2026-11-07 | GB | Methodology, Software | C7 Level 2 reproduction rule (section 4c of EXP-20261003-LM-1, fixed before the run) and the equivalence script `benchmarks/c7_level2_equivalence.py` with its tests; issue #246 |
| 2026-11-12 | GB | Validation, Writing - review & editing | C7 claim-ledger promotion after the signed D-026 Level 2 reproduction that GB directed on 2026-11-08 (section 4c of EXP-20261003-LM-1), and the manuscript sentences that state C7's status (typed by an agent session GB directed); issue #246, PR #255 |
| 2026-11-16 | GB | Validation, Writing - review & editing | C8 claim-ledger promotion after LD's signed D-026 Level 2 reproduction; agent-typed under GB's direction; EXP-20261022-GB-1, issue #242, PR #243 |
| 2026-11-03 | GB | Validation, Investigation | second-person rerun of EXP-20260925-LM-2 under D-026 Level 2 on the Bocconi HPC (record section 4c, signed 2026-11-03; job 733271, 20 rows, `benchmarks/results/EXP-20260925-LM-2-repro-GB-L2/`) and the Level 2 equivalence script `benchmarks/lm2_level2_equivalence.py` with its tests (done by an agent for GB); issues #224, #239, PR #226 |
| 2026-09-27 | LM | Validation, Formal analysis, Methodology | independent audit of `main` at 13106b1 (`audit/2026-09-27/`): C4 and C5 numbers recomputed from the committed rows, two design effects in the motif-prior lift (TF-level reweighting, cisTarget membership), the sensitivity-analysis draft in `proposal/` (done by an agent for LM); issue #41, PR #45 |
| 2026-11-17 | GB | Software, Visualization | interface redesign: research-instrument theme, quick-run Run panel, clearer labels and tooltips (done by an agent for GB); issue #274 |
| 2026-11-20 | GB | Software, Validation, Investigation | tool validation on never-used simulated data: harness `benchmarks/tool_validation.py`, pre-registered record, run and post hoc checks (done by an agent for GB); EXP-20261120-GB-1, issue #280 |
| 2026-11-18 | GB | Writing - review & editing | preprint V1 text cleanup to the reproduced claims C4-C7 and resolution of the decided placeholders (decisions 4 and 5 of #247; done by agent sessions GB directed); issue #247 |
| 2026-10-29/11-15 | LM | Conceptualization, Methodology, Software, Formal analysis, Investigation, Writing - original draft | EXP-20261016-LM-1 (confirmatory): CRISPRi knockdown validation on RPE1 and K562, design and pre-registration, scoring code, HPC run (job 727090) and results, all 12 hypotheses inconclusive (done by agent sessions LM directed); issue #192, PR #200 |
| 2026-11-23 | LM | Software, Visualization | manuscript PDF route `python -m grnbench.manuscript --pdf` for co-author reading and the bioRxiv upload |
| 2026-11-23 | LM | Software, Validation | the paper tables, `epr_power.py` and `motif_sensitivity.py` use the comparison family recorded for a run; committed outputs unchanged; issue #180 |
| 2026-11-23 | LM | Investigation, Writing - review & editing | source of the CollecTRI and DoRothEA references checked in the installed decoupler; labels and D-020 corrected; fresh human CollecTRI fetch reproduces the registered sha256; issue #207 |
| 2026-11-23 | GB | Conceptualization | proposed the original task of the project, reconstruction of gene regulatory networks from single-cell RNA-seq; expanded with LD and LM into the current design (equal contribution of the three authors) |
| 2026-11-23 | GB | Methodology, Software | biologically informed design of the pipeline: decomposition of the motif-prior lift (EXP-20261003-GB-1), official gene nomenclature and name convergence (D-030), planner rules for organism and missing labels (D-034, D-036), and extensions of the knowledge base (R packages, #135; availability checks; text fixes, #112) |
| 2026-11-23/25 | GB | Software, Validation, Writing - review & editing | release checks and fixes before the V1 deposit: inference adapters, evaluation edge cases, interface and reports, export builder, packaging and documentation (done by agent sessions GB directed); issues #211, #247 |
| 2026-11-26 | GB | Software | the release export leaves out its own builder, manifest and tests, which spelled the cluster's host names; test that no kept file carries them (done by an agent session GB directed); issue #308 |
| 2026-11-26 | LD | Software, Validation | make the release-export fixture clean on filemode-aware hosts and verify the export tests on macOS; issue #310 |
| 2026-11-26 | GB | Writing - review & editing | changelog correction: the gate H9 entry no longer says a copy of a GPL-3.0 BEELINE script is tracked (done by an agent session GB directed); issue #247 |
| 2026-11-27 | GB | Software | HTML report escapes the null counters read back from report.json; plugin command strings split by the plugin module's own splitter; tests (done by an agent session GB directed); issue #308 |
| 2026-11-27 | GB | Software | R bridge on Windows: a timeout no longer reports a possibly running process when the whole process tree is gone; tests (done by an agent session GB directed); issue #313 |
| 2026-11-27 | LD | Software, Validation | preserve carriage-return-prefixed text as one quoted cell in interface CSV downloads and add regression coverage; issue #322 |
| 2026-11-27 | GB | Writing - review & editing | README: removed the old version label ahead of the 0.8.0 deposit (done by an agent session GB directed); issue #247 |
| 2026-11-27 | GB | Software | `grnbench run` evaluates the finished edge lists when another method fails and records the run as a partial failure; tests (done by an agent session GB directed); issue #313 |
| 2026-11-27 | GB | Software | reference-network loader: tab separator written as an escape instead of a raw tab (done by an agent session GB directed); issue #308 |
| 2026-11-27 | GB | Software | preprocessing report: clearer cell-filter text and a warning for a subsample target that does nothing; tests (done by an agent session GB directed); issue #308 |
| 2026-11-26 | GB | Writing - review & editing | agent reviews and reruns named again in the preprint and the manuscript kept out of the release export (done by an agent session GB directed); issue #247 |
| 2026-11-27 | A. Tangherloni | Conceptualization, Formal analysis, Resources, Supervision, Writing - review & editing | preprint authorship: roles confirmed by A. Tangherloni, as reported by GB on 2026-11-27 (row added by an agent session GB directed); issue #247 |
| 2026-11-27 | GB | Writing - review & editing | A. Tangherloni's affiliation, funding, competing interests and CRediT roles, and the four authors' ORCIDs, filled in the preprint; contribution list put in alphabetical order (done by an agent session GB directed); issue #247 |
| 2026-11-28 | LD | Validation, Software | final macOS 0.8.0 source qualification, package and privacy audit, isolated wheel-install smoke, documentation quickstart and source-fingerprinted engineering evidence refresh; issue #211 |
| 2026-11-28 | LD | Validation | final Linux x86_64 0.8.0 qualification on the Bocconi HPC: clean-checkout full suite, package build, isolated wheel install, entry-point smokes and documentation quickstart; issue #211 |
| 2026-11-28 | LM | Validation | final Windows x64 0.8.0 qualification on LM's workstation: clean-checkout full suite, package build, isolated wheel install, entry-point smokes and documentation quickstart; issue #211 |
| 2026-11-28 | LD | Validation | verification and release-gate recording of the external usability evidence, followed by the final source-fingerprinted macOS qualification on the post-H3 tree; issues #325 and #211 |
| 2026-11-29 | GB | Software, Data curation | signed tag v0.8.0, release and historical-snapshot archives, Zenodo deposit and their checks (done with an agent session GB directed); issues #326, #327 |
| 2026-11-29 | GB | Writing - review & editing | all three code authors named as corresponding authors in the preprint author note, and the code-availability text updated to the published archive (done by an agent session GB directed); issues #247, #327 |
| 2026-11-29 | LM | Writing - review & editing | preprint usability sentences updated to the outside-user test of gate H3 (done by an agent session LM directed); issues #73, #325 |
| 2026-11-29 | GB | Writing - review & editing | the product name written GRNBench in the reader text of the preprint, the documentation and the interface, as D-062 says (done by an agent session GB directed); issue #333 |
| 2026-11-29 | GB | Writing - review & editing | the introduction's description of the BEELINE and CausalBench designs corrected after a check passed on by GB and an agent search of the two full texts (done by an agent session GB directed); a person's read is still open |
| 2026-11-29 | GB | Writing - review & editing | the manuscript's contribution list aligned with GB's logged Conceptualization row (done by an agent session GB directed) |
| 2026-11-30 | GB | Writing - review & editing | preprint descriptions corrected against the code and the lock, Figure 1 regenerated (done by an agent session GB directed); issue #336 |
| 2026-12-03 | GB | Investigation, Formal analysis, Software | EXP-20261202-GB-1: the 28 built-in inference methods on the 40 datasets of sets A and B, registered, run on the cluster and analysed, with its analysis scripts and tests (done by agent sessions GB directed; not reproduced as of this date, no claim); issue #342 |
| 2026-12-03 | LD | Validation, Data curation | archived the registered failed candidate-study memory qualifications and their checksum-verified HPC accounting; issue #262 |
| 2026-12-06 | LD | Validation, Investigation | independently reran EXP-20261202-GB-1 on his Bocconi HPC account, directed and checked the task/data/output comparison, and personally signed section 4 with the missing-delta registration gap disclosed; commands typed by Codex under LD's direction; issue #345 |
| 2026-12-06 | GB | Writing - review & editing | claims-ledger row C9 for EXP-20261202-GB-1 set to `reproduced` after LD's signature (D-026 Level 2, registration gap disclosed, Level 1 not claimed), with the blindness count corrected to ten methods from items 13 and 14 of the record, the experiments index row and the status words of the C9 manuscript text updated (done by an agent session GB directed); issue #345 |
