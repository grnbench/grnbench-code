# GRNBench — context-aware cleaning and model comparison for gene regulatory network inference

GRNBench takes raw single-cell RNA-seq counts to a comparison of gene regulatory network (GRN) models: it profiles
the data, chooses and applies a cleaning pipeline for each cellular context and records the reasons, runs the built-in
models and your own on the same cleaned input, and compares them with calibrated statistics.
This archive holds the code, the registered experiment records ([`experiments/`](experiments/README.md)) and the
paper material ([`paper/`](paper/README.md)).

New here? [`docs/tutorial.md`](docs/tutorial.md) goes from install to a model comparison report, in the interface and on the command line.

**Documentation:** [`docs/tutorial.md`](docs/tutorial.md) (install to report) ·
[`docs/models_catalog.md`](docs/models_catalog.md) (every built-in model) ·
[`docs/models_that_work.md`](docs/models_that_work.md) (what the literature and our runs say about which models work) ·
[`docs/related_work.md`](docs/related_work.md) · [`docs/DIAGNOSTICS.md`](docs/DIAGNOSTICS.md) (the portable
diagnostics file) · [`docs/HPC.md`](docs/HPC.md) (cluster runs) · [`docs/R_BRIDGE.md`](docs/R_BRIDGE.md) (optional R tools).

## New in 0.8: interface and context-aware cleaning

```
grnbench ui            # graphical interface in the browser (installed with the lock file, see Install)
grnbench demo --out d  # synthetic dataset with a known network to try it on
grnbench kb            # the preprocessing knowledge base: every option, availability
```

The interface walks one dataset from raw counts to a model comparison. The menu has three groups. **Quick run**
does it in one click (choose the data and the models, press Run; the results come first and the form folds
away). **Step by step** (1-7 below) is the same path one decision at a time, with Back / Continue buttons and a
tick on every step that produced something. **Explore data** (cell maps before and after cleaning, genes and
TFs) and **Explore results** (top edges, network, agreement between models, precision-recall, per-TF recovery)
open on whatever has run. A screen that has nothing to show yet says why and offers the way forward.
`grnbench ui` hands the look (accent colour, radii, chart colours) to Streamlit as command-line options, so any
`--theme.*` option you add after `ui` wins; the interface follows the browser's light or dark setting.
Streamlit 1.54 or newer is needed (the lock file has it; without the lock, `pip install -e '.[ui]'`).

1. **Data** - any format, plus README files, download pages (GEO/Zenodo/...) and notes.
2. **Profile** - what the data are: protocol (from text *and* from the count values),
   organism, batches, cell types, batch x cell-type confounding, QC distributions.
3. **Pipeline** - one choice per decision point (14 stages, 15 decisions, 57 options), chosen
   by rules from a cited knowledge base (`docs/knowledge/preprocessing_kb.md`); every choice
   shows its reasons, evidence level and references and can be changed.
4. **Compare pipelines** - the recommended pipeline and alternatives are run and measured
   (retention, depth/batch leakage, edge stability, recovery of the *selection half* of a
   reference network); pros and cons; the data pick the final pipeline.
5. **Clean** - one run per cellular context, with the exact `grnbench prep` command.
6. **Models** - pick from a table (fast, recommended, everything, or tick by hand) of the built-in methods
   and **your own model** (a `.py` file), same cleaned input.
7. **Benchmark** - scores on the *evaluation half* of the reference, never used to choose
   the pipeline.

The same engine is scriptable: `grnbench.autoprep.diagnose`, `plan_preprocessing`,
`execute_plan`, `grnbench.screen.screen_candidates`.

**The ranking is not real, and neither was the test that said so.** One command takes raw scRNA-seq counts to a
comparison report: `preprocess → infer → evaluate → report`, every step logged,
every method interchangeable.

```
grnbench run --data d.h5ad --out runs/today --tf-list my_tfs.txt \
             --gold dorotheaABC --plugin my_model.json --stability
```

```
any format ──▶ counts-verified ingest ──▶ QC gates (fail loudly) ──▶ filters
            ──▶ normalization strategy (auto-recommended) ──▶ HVG ∪ TF features
            ──▶ processed.h5ad + qc_metrics.json + manifest.json + diagnostics.json + report.md

processed.h5ad ──▶ inference adapters ──▶ <method>.edges.tsv.gz  [source,target,weight(,direction)]
                   built-in: genie3, grnboost2, spearman_signed, aracne3*
                   yours:    Python entry point OR Docker/CLI image

edges + gold ────▶ evaluation ─────────▶ eval_report.json/.md/.html
                   AUPRC, AUPRC-ratio, EPR, AUROC, PR curves,
                   score-permutation nulls, cross-method overlap,
                   subsample stability, gold reachability
(*aracne3 needs the native ARACNe3 program: GRNBENCH_ARACNE3_BIN or ARACNe3_app_release on
 PATH; reported as unavailable otherwise)
```

## Why this and not BEELINE, or geneRNIB

BEELINE (Pratapa et al. 2020) is the canonical GRN benchmark and its evaluation
code is sound — its early-precision handles score ties correctly and its AUPRC
delegates to scikit-learn. But its method list is fixed, its glue is Docker+R,
and it has no story for "score *my* model".

[geneRNIB](https://github.com/openproblems-bio/task_grn_inference) (Open
Problems, 2025) is the live successor: 11 datasets, 12 methods, 11 metrics, a
public leaderboard and CI that re-scores everything when a new component lands.
If what you want is a leaderboard, use geneRNIB. GRNBench will not out-scale it
and does not try to.

GRNBench asks the question a leaderboard cannot ask about itself:

> **How much of this ranking is real?**

A leaderboard asserts a total order over methods. That assertion goes untested,
and on real data it does not hold up. Three things this harness reports that a
ranking cannot:

- **Null-calibrated scores.** Every metric is also expressed against a
  score-permutation null on the *same* fixed candidate universe (global or
  within-regulator), with a conservative `(hits+1)/(n+1)` p-value. A method
  can lead the table and still be indistinguishable from its own null; both
  facts get printed.
- **Resolved vs unresolved comparisons — with the right units.** `grnbench
  compare` runs a paired t test with Holm correction over *independent
  experimental units* — datasets, not gold edges or cells — and refuses to
  call an unresolved pair "equivalent". On 9 methods × 7 BEELINE datasets
  (six classical, plus GENIE3, GRNBoost2 and a scikit-learn random forest) it
  resolves **0 of 216** pairs — none on EPR, none on AUPRC-ratio, on any
  reference; GENIE3 is not distinguishable from Pearson correlation. The
  lasso columns come from a run that its own record
  (`experiments/EXP-20260917-PRE-1.md`, section 3) says used a lasso fitted on
  uncentred data; without them the count is 0 of 168. An
  earlier version of this package resampled gold edges instead and reported
  80% resolved; that was pseudo-replication and is retracted (`CHANGELOG.md`,
  0.7.0).
- **Ordering differences across ground truths, reported as differences.**
  Scored against every ground truth an organism has, the point-estimate
  winner changes between references on 7 of 7 BEELINE datasets for
  AUPRC-ratio and on 6 of 7 for EPR. The harness
  says so — and also says that none of those reversals is resolved at n = 7,
  so they are not evidence of contradiction, only of a design that cannot
  rank.

Plus the parts that make those numbers trustworthy: a stable edge schema, a
two-line plugin contract, counts-verified preprocessing with hard QC gates, and
a report that tells you when a good-looking AUPRC is an artifact.

It is also checked *against* BEELINE rather than only compared to it:
`benchmarks/beeline_backtest.py` replicates the BEELINE protocol on BEELINE's
own corpus, and the pass condition is that no result is grossly outside the
published regime (best AUPRC-ratio ~1.10, best EPR ~1.20 against cell-type-specific
ChIP-seq); beating it is not the aim. An EPR of 20 on real data means the harness is leaking, not
that biology was discovered. The tolerance is 3 times the published best: 83 of 84
cell-type-specific results land inside it (125 of 126 with the tree methods), and the one that does not
is eight gold hits against two expected on a 756-edge reference — the report
says so in the same row; see `benchmarks/README.md`. That band is a check for gross errors, not
a replication of the published numbers: 36 of the 63 AUPRC-ratio and 38 of the 63 EPR results are above the
published best itself (counted on unrounded values; the two-decimal tables print 35 to 37 and 36 to 38).
The run has so far found eight defects in GRNBench
itself, each listed in `CHANGELOG.md` with a regression test.

## Install

One way to install, the same as in [`docs/tutorial.md`](docs/tutorial.md): Python 3.11, the
pinned lock file (the interface, the tree-based methods and `.loom` input are in it), then the package itself.

```bash
cd grnbench
python3.11 -m venv .venv                            # Windows: py -3.11 -m venv .venv
source .venv/bin/activate                           # Windows: .venv\Scripts\activate
python -m pip install -r requirements/lock-py311.txt
python -m pip install --no-deps -e .
grnbench version
pytest                                              # full suite; sanity: pytest tests/test_engine.py tests/test_context.py tests/test_simulate.py tests/test_ui.py
```

Without the lock (another Python version, or only part of the tool): `pip install -e ".[dev]"` is the core plus tests,
and the extras add the rest: `infer` (arboreto/GENIE3/GRNBoost2 + dask), `dorothea` (DoRothEA gold
standards via decoupler), `plugins` (pyarrow, pyyaml), `ui` (streamlit, plotly,
scikit-learn), `loom` (loompy), `plot` (matplotlib), `dev` (pytest, hatchling, loompy), `all`. The lock is the environment of the cluster and the reference one for the tests.

> On network drives where hardlinking fails (Google Drive, some NFS mounts),
> use `uv pip install --link-mode=copy ...` or plain `pip`.

### Platform Support

- **macOS (Darwin arm64)**: a full test-suite run, a package build and a non-editable install smoke test were
  recorded on an earlier commit of 0.8; any later source change makes that record stale until the three are
  repeated on the final clean commit.
- **Linux (x86_64)**: The engine runs on the Bocconi HPC Slurm cluster; a full-suite qualification and the
  non-editable install smoke test on a Linux host remain pending.
- **Windows (x64)**: Unit tests cover path normalization and Windows environment handling; a full-suite
  qualification on a Windows host remains pending.

## Quickstart

### Self-contained demo (first run)

```bash
# 1. Generate sample synthetic assets in demo_data/ (a counts file, a TF list and a gold network)
grnbench demo --out demo_data

# 2. Run the complete pipeline in one go, with three models that finish in seconds
grnbench run --data demo_data/counts.h5ad --out runs/mydata \
  --tf-list demo_data/tfs.txt --gold demo_data/gold.tsv \
  --methods spearman_signed,pearson_signed,mutual_info
```

This takes about 15 seconds on a laptop. Without `--methods` the run uses every available default model: nine in the
environment of the lock file, seven without the tree-method packages (`genie3` and `grnboost2` need arboreto). GENIE3
alone took 22 and 31 minutes in our two measurements on this demo, on 4 cores and under load (it depends on the
number of cores). The interface's model table shows a rough speed for each model; `grnbench methods` lists what can
run here and why the rest cannot.

Produces `runs/mydata/{prep,infer,eval}/` plus `run_manifest.json` and the portable
`diagnostics.json` described in [`docs/DIAGNOSTICS.md`](docs/DIAGNOSTICS.md); open
`runs/mydata/eval/eval_report.html`. Markdown, HTML and LaTeX reports render the same validated
pipeline outcomes from that artifact; historical runs explicitly show that diagnostics are unavailable.

### Or stage by stage

```bash
grnbench prep  demo_data/counts.h5ad --out runs/stage_prep --tf-list demo_data/tfs.txt
grnbench infer runs/stage_prep/processed.h5ad --out runs/stage_infer --tf-list demo_data/tfs.txt --methods spearman_signed
grnbench eval  runs/stage_infer/spearman_signed.edges.tsv.gz --gold demo_data/gold.tsv --out runs/stage_eval
grnbench methods       # what can run here, and why the rest cannot
```

`--n-hvg` (prep and run): `auto` by default, the rule the planner and the interface use (the TFs plus 1,000
highly variable genes; 500 under 500 cells; every gene under 1,500 genes or when the matrix has at most 1.5x the
HVG count); `all` keeps every filtered gene; a number keeps that many. Commands written before 0.8.0 without
`--n-hvg` meant every gene: replay them with `--n-hvg all`.

The interface and the command line do not start from the same cell filters. The interface's **Quick run** uses the
fixed baseline pipeline: at least 200 genes and at most 20% mitochondrial counts per cell, no doublet removal. The
**Step by step** plan instead sets the cut-offs from the data (median plus a multiple of the median absolute
deviation) and removes doublets with scrublet; its plan page shows every cut-off and lets you change it.
`grnbench prep` and `grnbench run` apply no mitochondrial cap unless you give `--max-pct-mito`. On the demo the
three start from 1,500 cells and keep 1,441 (command line), 1,380 (Quick run) and 1,328 (Step by step). To
reproduce an interface run from the command line, copy the exact command shown on its Clean page.

Python API: `from grnbench import run_prep`; `from grnbench.infer import
run_method, register_method`; `from grnbench.eval import evaluate_ranking,
null_metrics, subsample_stability`; `from grnbench.html_report import render_html`.

## Bring your own model

A plugin is one object with one method. `adata` arrives already normalized
(`grnbench.infer.prepare_adata`), so `obs`, `var` and `layers["counts"]` are all
reachable.

```python
class MyGRNModel:
    name = "my-model"
    def infer(self, adata, tf_list, **params) -> "pd.DataFrame":
        # -> columns [source, target, weight]  (+ optional direction ∈ {-1,0,1})
        ...
```

Three ways to plug it in:

| how | when | command |
|---|---|---|
| entry point | you ship a package | `[project.entry-points."grnbench.methods"]`<br>`my-model = "my_pkg.models:MyGRNModel"` → auto-discovered |
| file reference | a one-off script | `--plugin path/to/model.py:MyGRNModel` |
| spec file | Docker / any CLI | `--plugin my_model.json` |

Container/CLI spec — GRNBench writes `expr.parquet` (cells × genes), `tfs.csv`
and `params.json` into a work dir, runs your command, reads back `edges.parquet`:

```json
{
  "name": "my-docker-model",
  "format": "parquet",
  "command": ["docker", "run", "--rm", "-v", "{workdir}:/data",
              "my-registry/my-model:1.0",
              "--expr", "/data/{expr_name}", "--tfs", "/data/{tfs_name}",
              "--out", "/data/{out_name}", "--threads", "{threads}", "--seed", "{seed}"]
}
```

Placeholders: `{workdir} {expr} {tfs} {out} {params}` (absolute host paths) and
`{expr_name} {tfs_name} {out_name} {params_name}` (basenames as seen inside a
container mount), plus `{threads}` and `{seed}`. Set `"format": "tsv"` where
pyarrow is unavailable.

Working examples ship in [`examples/plugins/`](examples/plugins/):
`ridge_model.py` is a real scikit-learn method (not a stub) usable as
`--plugin examples/plugins/ridge.json`.

Plugins go through the same registry, edge schema, manifests and evaluation as
the built-ins — and cannot silently shadow a built-in name.

## Data-hygiene coverage (what breaks in real datasets → what we do)

| real-world problem | GRNBench behavior |
|---|---|
| broken `layers["counts"]` (transposed, negative, non-integer) | validated at ingest; `IngestError` with the exact defect |
| NaN/Inf anywhere in the matrix | rejected loudly (no silent cleaning) |
| cells with zero total counts | QC gate + dropped before normalization (logged) |
| duplicate gene symbols (incl. CellRanger's own, e.g. `TBCE`) | aggregated by sum on **every** loader path — `.h5ad`, 10x `.h5`, MTX, loom, tables |
| messy labels (" Tumor ", "tumor", "TUMOR", "?", "unknown") | `--label-key --label-mapping`: whitespace/case/synonym normalization with per-change report |
| missing `--group-key` labels | rows dropped before pseudobulk/stratification, logged |
| missing `--label-key` labels | rows kept, counted in a warning, **excluded from stratified subsampling** (never a literal `"nan"` stratum) |
| **class imbalance** (max/min ratio, tiny classes) | `class_imbalance` gate on `--label-key` **and** `group_imbalance` on `--group-key` when both are given; stratified subsampling via `--stratify-key` |
| batch effects | auto-detection of batch-like columns + presence gate; `--strategy cpm_log1p_combat` corrects on request, never by default |
| doublets | heuristic gate always; `--drop-doublets` calls scrublet (per batch) and drops them, **refusing above a 20% call rate** (`--max-doublet-rate`) because that is a failed threshold, not a doublet population |
| duplicated barcodes | made unique with suffixes, originals kept in `obs['barcode_as_loaded']`, gate reports the count |
| Ensembl-only / mixed gene IDs | maps from an input symbol column or `--gene-mapping`; records the table SHA256 and every source-to-representative change; refuses unresolved Ensembl-only or unsafe collision sets |
| mouse vs human symbols | organism hint recorded; mismatch warning vs TF list |
| TF list barely matching the data (<30%) | explicit warning in report + manifest |
| huge dense matrices | auto-sparsify at >=80% zeros (CSR) |
| wasteful float64 | downcast to float32 (logged step) |
| pseudobulk micro-groups | kept+flagged by default, or dropped loudly with `--min-group-cells`; a strategy that empties the matrix is refused, not written |

## Hard rules (non-negotiable by design)

1. **Counts or nothing.** Ingest rejects anything that does not look like raw
   integer counts (normalized/log inputs raise `IngestError`).
2. **No imputation.** The strategy registry cannot contain smoothing/imputation
   methods — a test enforces this.
3. **HVG never drops TFs.** Kept features = `HVGs ∪ TFs detected in data`.
4. **QC gates fail loudly.** Extreme mito fraction / low complexity abort the
   run (exit code 2) unless `--force`, which is recorded in the manifest and named, gate by gate, in every
   report of that run. Other refusals exit 1. In the interface, page 5 (Clean) offers the same choice after a
   refusal, off by default.
5. **Full provenance.** Steps, params, thresholds, environment versions and an
   input fingerprint land in `manifest.json` / `inference_manifest.json` /
   `run_manifest.json`.
6. **Unavailability is data, not a crash.** Methods with missing external deps
   (arboreto, java/jar, a Docker image, a broken plugin import) stay listed with
   their reason and are skipped loudly.

## Inference adapters (canonical edge schema)

| method | engine | notes |
|---|---|---|
| `spearman_signed` | numpy/scipy | deterministic baseline; emits sign as direction |
| `genie3` | arboreto RF | one regression per target gene in a thread pool; no dask cluster, no open network port |
| `grnboost2` | arboreto GBM early-stop | same |
| `aracne3` | ARACNe3 program (native C++) | command, input files and output parser follow upstream's source (commit `3d8791a`), tested with a stand-in and run against the real program on the HPC, where it works as written (EXP-20261018-GB-1) |
| *yours* | Python or container | see **Bring your own model** |

`grnbench methods` lists every built-in method (classical, motif prior, RegDiffusion and the literature
methods added later: bicor, WGCNA, propr, ARACNe-style, MRNET, TIGRESS, BBSR, pcNet, extra-trees,
gradient boosting, community) with what can run here. 29 methods are registered, 17 of them in the default
set; 21 of the 29 run without external resources (ARACNe3, RegDiffusion and the cisTarget-based methods need an
external program, torch or the cisTarget files). What each one is, how it differs from the
original, and what is left out and why: [`docs/models_catalog.md`](docs/models_catalog.md).

Implementation note: this arboreto release crashes with modern dask when its
wrappers run with default settings (empty meta delayed-list), and a dask client
opens network ports; we call arboreto's per-target function
`arboreto.core.infer_partial_network` directly and never start `dask.distributed`.
ARACNe3 is a native program: build it (`hpc/README.md`) and export
`GRNBENCH_ARACNE3_BIN=/path/to/ARACNe3_app_release` to enable it.

## Evaluation

- **Metrics** — AP/AUPRC, AUPRC-ratio vs prevalence, precision@k, EPR
  (k = #gold hits by default), tie-safe rank-based AUROC, PR curves.
- **Nulls** — score permutation on the fixed candidate universe (`random`),
  within each regulator (`regulator`), or an uncalibrated degree-rewiring
  diagnostic (`degree`, never a p-value); conservative `(hits+1)/(n+1)`
  p-values; degenerate nulls counted, never hidden.
- **Comparison** — `grnbench compare scores.csv --out compare_out --unit-description ...
  --assume-independent-units`: paired t + Holm over declared independent
  units, Bonferroni simultaneous intervals; `unresolved_is_equivalent: False`.
- **Gold-thinning sensitivity** — `grnbench-eval --gold-thinning-sensitivity`:
  descriptive annotation-removal scenarios at fixed `k`. Quantiles, not
  confidence intervals; no winner.
- **Cross-method overlap** — pairwise top-k Jaccard. Two methods with equal
  AUPRC and no shared edges are not two confirmations of the same biology.
- **Stability** — `--stability-data processed.h5ad` re-runs each method on cell
  subsamples and reports the mean pairwise Jaccard of top-k edges.
- **Gold reachability** — how much of the gold each method's candidate space
  could even contain, so a filter-imposed ceiling is not read as a bad algorithm.
- **Gold standards** — any file with regulator/target columns, or DoRothEA via
  the optional `decoupler` extra (`--gold dorotheaABC`).

## Preprocessing strategies

| name | recipe | notes |
|---|---|---|
| `cpm_log1p` | CPM/1e4 → log1p | safe default |
| `pearson_residuals` | analytic Pearson residuals | variance-stable across depths |
| `pseudobulk` | sum per group (+ optional cpm_log1p) | needs `--group-key`; tiny groups kept but flagged |
| `raw_counts` | pass-through | for methods normalizing internally |
| `cpm_log1p_combat` | cpm_log1p → ComBat on `--batch-key` | never auto-recommended; removes *all* batch-aligned covariance, including biology confounded with batch; values are residuals, can be negative |
| `cpm_log1p_center_batch` | cpm_log1p → per-batch gene centering (needs `--batch-key`) | removes between-batch shifts only |
| `metacells` | sum counts of kNN-similar cells (k-means on PCA, per batch), then cpm_log1p | reduces dropout |
| `scran_pooled` | — | planned (R interop) |
| `scvi_latent` | — | planned |

`grnbench strategies` lists all nine with what each needs; the last two are not available yet.

## Input formats

`.h5ad` (counts in X or `layers["counts"]`), 10x `.h5`, 10x MTX directory,
`.loom`, `.csv`/`.tsv`/`.txt` tables with automatic orientation detection.
Duplicate gene names are aggregated by sum (never silently dropped or renamed);
human and mouse Ensembl version suffixes are stripped. Exact duplicate sums and
distinct-spelling case-fold groups are recorded. For confidently identified human/mouse
inputs, case-only spellings are summed and collision sets above the D-028 safety limits are
refused. For another or unknown organism, distinct spellings are preserved and warned about. An
optional two-column Ensembl-to-symbol mapping can be supplied with `--gene-mapping`, with the
Python API's `gene_mapping_path`, or by uploading it in either interface workflow; the same
fingerprinted mapping then follows diagnosis, candidate screening and final cleaning.

## HPC

`hpc/grnbench.sbatch` is a ready SLURM job: it activates the conda environment built by `hpc/setup_env.sh`, runs the
full loop (`grnbench run`) and drops the HTML report in the run directory.
See [`hpc/README.md`](hpc/README.md) and [`docs/HPC.md`](docs/HPC.md).

## Roadmap

- **v0.8** — Interactive graphical interface in the browser (`grnbench ui`), automated context-aware preprocessing knowledge base (`grnbench kb`), and side-by-side model comparison.
- **Future** — SERGIO/BoolODE synthetic ground truth, `scran_pooled` (R, through the R bridge), results store (sqlite+parquet) with a dashboard over it, PIDC and CellOracle adapters.

## Contributing

See [`CONTRIBUTING.md`](CONTRIBUTING.md).
