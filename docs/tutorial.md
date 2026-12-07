# Tutorial: from install to a model comparison report

This walks one dataset from raw counts to a side-by-side comparison of GRN models, first in the
interface, then with the same steps on the command line, then with a model of your own. It uses the
built-in synthetic demo dataset, so you need no data of your own. Every command below was run on that
dataset; output is abbreviated and labelled as the demo's output.

This page is for using the tool. How the experiments were registered and run is in
[`experiments/README.md`](../experiments/README.md).

## 1. Install

You need Python 3.11. From the repository root:

```bash
python -m venv .venv                      # Windows: py -3.11 -m venv .venv
. .venv/bin/activate                      # Windows Git Bash: . .venv/Scripts/activate
python -m pip install -r requirements/lock-py311.txt
python -m pip install --no-deps -e .
grnbench version
```

The lock file pins the dependencies, including Streamlit and Plotly for the interface and `loompy` for `.loom`
files. If you install without the lock, `pip install -e '.[ui]'` adds the interface, `'.[all]'` adds the tree-based methods
(arboreto) and plots, and `'.[dorothea]'` the DoRothEA reference network.

Optional pieces. A method that cannot run on your machine stays listed with the reason; it is skipped,
not a crash (`grnbench methods`).

| you want | what to do |
|---|---|
| RegDiffusion | install torch, then `pip install regdiffusion` (the install line is at the top of `requirements/lock-py311.txt`) |
| motif-prior and cisTarget methods (`motif_prior`, `pearson_motif`, `*_cistarget`, ...) | download the cisTarget rankings (`*.rankings.feather`) and motif annotations (`*.tbl`) from resources.aertslab.org/cistarget and set `GRNBENCH_CISTARGET_DIR` to their folder; `experiments/datasets.tsv` records the files used in registered runs |
| ARACNe3 | build the native program ([`hpc/README.md`](../hpc/README.md)) and set `GRNBENCH_ARACNE3_BIN` |
| R-based cleaning options | `grnbench env` lists what is found and the command to install what is missing; guide in [`R_BRIDGE.md`](R_BRIDGE.md) |

Check what is available here:

```bash
grnbench methods
```

On the demo machine this prints two lines per method (its name, origin and availability, then its description),
for example `spearman_signed  builtin  available` and `regdiffusion  builtin  UNAVAILABLE (regdiffusion not
installed ...)`, each followed by the description line.

## 2. The interface

```bash
grnbench ui
```

This opens the interface in your browser. It listens on your own computer only. To run it from a
checkout without the command, `streamlit run src/grnbench/ui/app.py` works too.

The sidebar has three groups: **Quick run**, **Step by step** (1 to 7) and **Explore** (data, results).
A tick marks each step that produced something. Runs are written under `~/grnbench_runs` (change it
under Settings in the sidebar). Your own files are never changed. The sidebar also holds a Glossary and
an Environment panel (the optional tools of section 1).

### Quick run with the demo

1. In card 1 choose **Demo dataset** and press **Create the demo dataset**. It is synthetic: two batches,
   three cell types, and deliberately damaged cells, empty droplets and doublets, with a planted network
   of known transcription factor (TF) to gene links. The demo brings its own TF list and reference
   network.
2. In card 3 keep the preset **Fast (seconds)**. Open **Choose individual models** to tick models by hand.
3. Press **Run**. The form folds away and the results come first: cells used, genes, models run, a score
   chart, and three tabs (Scores, Cleaning, Models). **Where are my files?** shows the run folder and
   offers the whole run as a zip.

With your own data, choose **Upload a file** or **File or folder path** (h5ad, 10x `.h5` or folder, loom,
CSV/TSV/TXT, each also gzipped, with rows as cells or as genes). The TF list and the reference network are optional. Without a
reference network the models run but are not scored.

### Step by step

Use these when you want to see or change a decision. Each page has Back and Continue buttons.

| page | what it shows | what you can change |
|---|---|---|
| 1 Data | load the counts; optionally a TF list, a reference network, README files, GEO/Zenodo accessions and notes | **Analyse dataset** reads the data and the notes |
| 2 Profile | protocol, organism, batches, cell types, quality-control plots and checks, and what each source of information said | nothing; it is the evidence for step 3 |
| 3 Pipeline | one choice per decision point of the cleaning, each with reasons, evidence level and references; "Worth a look" lists the close calls | pick another option in any decision, edit thresholds (minimum genes per cell, mitochondrial limit, subsample size, ...), then **Apply changes**. **Download plan.json** keeps the choices |
| 4 Compare pipelines (optional) | the recommended pipeline and alternatives are each cleaned and measured on your data: retention, depth and batch leakage, edge stability, recovery of the selection half of the reference network | add your own alternative; **Use this pipeline** replaces the current plan |
| 5 Clean | one cleaning run per cellular context; what each step removed; the exact `grnbench prep` commands. When a QC gate fails, the cleaning is refused and the page names the failed gates and why the plan refuses | **Run cleaning**; after a refusal, **Proceed past the failed QC gate(s) anyway** (off by default, the same as `grnbench prep --force`), then **Run cleaning** again. Every report of that run names the gates it went past |
| 6 Models | pick models from a table; add your own (section 4). Without cleaned data (cleaning refused) Run models and Continue stay off | **Run models** |
| 7 Benchmark | scores of every model on the evaluation half of the reference | choose another reference file, then **Score models** |

To override a cleaning choice: open page 3, expand the decision, change **Option**, press **Apply**.
Anything downstream that depended on the old plan is cleared, so you re-run Clean and Models.

On page 7 the score table lists, per model and context, AUPRC ratio, EPR, AUROC, AUPRC and the number
of reference edges in the candidate universe. Hover a column header for its meaning; **How to read these
scores** explains them. **Download scores (CSV)** saves the table, **Download the whole run (zip)** saves
the run folder.

For a reference floor, tick `random_baseline` in the model table (it is off by default). It gives every
TF-gene pair a random weight, so its score is the level a model with no information gets on the same
data (section 5).

The **Explore results** pages open on whatever has run: top links (downloadable), the network drawn, the
agreement between models, precision-recall curves, and recovery per TF. **Explore data** shows the cells
before and after cleaning (PCA or UMAP), genes and TFs.

## 3. The same flow on the command line

The interface shows the commands that reproduce it (page 5, "Exact commands"). By hand:

```bash
grnbench demo --out demo
```

Demo output: `counts`, `readme`, `tfs`, `gold` paths. The folder must be new or empty.

### One command

```bash
grnbench run --data demo/counts.h5ad --out runs/demo \
  --tf-list demo/tfs.txt --gold demo/gold.tsv \
  --methods spearman_signed,random_baseline --n-nulls 20
```

This runs prep, infer, eval and the report. Demo output (abbreviated):

```
| method | AUPRC | AUPRC-ratio | EPR | AUROC | null p (AUPRC) | stability |
| random_baseline | 0.0147 | 0.99 | 0.61 | 0.4905 | 0.571 | - |
| spearman_signed | 0.4354 | 29.32 | 29.51 | 0.9722 | 0.048 | - |
...
prep   1,500 cells x 2,000 genes -> 1,441 cells x 1,000 genes
run complete -> runs/demo
```

These are numbers of this synthetic demo, which has a planted network. They say nothing about how the
methods behave on real data. The last printed digit can differ between platforms (for example AUPRC
0.4354 on Windows, 0.4353 on macOS). With `--n-nulls 20` the smallest possible null p is 1/21 = 0.048.

The run folder holds `prep/` (cleaned `processed.h5ad`, `qc_metrics.json`, `manifest.json`, `report.md`),
`infer/` (one `<method>.edges.tsv.gz` per model: columns source, target, weight), `eval/`
(`eval_report.md`, `.json`, `.html`) and `run_manifest.json`. **Open `runs/demo/eval/eval_report.html`**
for the report.

Useful options: `--methods` takes names, `available` (the default set) or `all`; `--group-key` and
`--stratify-key` for cell types; `--stability` re-runs each method on cell subsamples; `--null-mode`
(`random`, `regulator`, `degree`); `--n-hvg` (`auto` by default). `grnbench run --help` lists the rest.
With real data, `--gold dorotheaABC` uses DoRothEA (needs the `dorothea` extra and internet).

### Stage by stage

```bash
grnbench prep  demo/counts.h5ad --out runs/prep --tf-list demo/tfs.txt
grnbench infer runs/prep/processed.h5ad --out runs/infer --tf-list demo/tfs.txt --methods spearman_signed
grnbench eval  runs/infer/*.edges.tsv.gz --gold demo/gold.tsv --out runs/eval
```

Use this form when you want to score edge lists made elsewhere, or add a model to an earlier run.

### Comparing across datasets

Within one dataset the contexts are not independent replicates, so a table from one run is a
description, not a ranking. For a claim about models you need several independent datasets:

```bash
grnbench compare scores.csv --out cmp --unit-description "one row per dataset" --assume-independent-units
```

`scores.csv` has the columns `unit,method,score`. It runs a paired t test with Holm correction over the
units and refuses to call an unresolved pair equivalent. This command needs scores from several real
datasets, so it is not run in this tutorial. Registered experiments are described in
[`experiments/README.md`](../experiments/README.md).

## 4. Bringing your own model

A model is a class with an `infer` method that returns the edge table. The code that loads it is
`src/grnbench/plugins.py`; the interface calls it from `src/grnbench/ui/logic.py` (`register_user_model`).

```python
class MyGRNModel:
    name = "my-model"
    def infer(self, adata, tf_list, **params):
        ...   # return a DataFrame with columns source, target, weight (optional: direction in {-1, 0, 1})
```

`adata` arrives already normalised, with `obs`, `var` and `layers["counts"]` available. A working
example that uses scikit-learn is `examples/plugins/ridge_model.py`.

In the interface: page 6, **Add your own model**, upload the `.py` file, type the class (or function)
name, press **Register**. Your model then appears in the table (tier "yours") and runs on exactly the same
cleaned data as the built-in models; it is scored on page 7 with a "your model" label.

On the command line, give `--plugin path/to/file.py:ClassName` (repeatable) to `infer`, `eval`
or `run`, and name the model in `--methods` (it is not added to an explicit list by itself):

```bash
grnbench infer runs/prep/processed.h5ad --out runs/own --tf-list demo/tfs.txt \
  --methods ridge --plugin examples/plugins/ridge_model.py:RidgeGRN
grnbench eval runs/infer/spearman_signed.edges.tsv.gz runs/own/ridge.edges.tsv.gz \
  --gold demo/gold.tsv --out runs/side_by_side --n-nulls 20
```

The second command scores both edge lists in one report, side by side. Demo output (the first
columns; one synthetic dataset, so it is a format example and not a result):

```
| method          | AUPRC  | AUPRC-ratio | EPR   | AUROC  | null p (AUPRC) |
| spearman_signed | 0.4354 | 29.32       | 29.51 | 0.9722 | 0.048          |
| ridge           | 0.8482 | 57.12       | 53.42 | 0.9868 | 0.048          |
```

Other ways in:

- a package: declare an entry point `[project.entry-points."grnbench.methods"]` and GRNBench finds it
  without flags;
- a Docker image or any command-line program: a JSON spec file, `--plugin my_model.json`. GRNBench writes
  the expression table and TF list to a work folder, runs your command and reads back the edges. The
  placeholders are listed in the README section "Bring your own model".

A plugin goes through the same registry and edge schema as the built-ins, and cannot take the name of a
built-in.

## 5. Reading the outputs

- **AUPRC ratio.** Area under the precision-recall curve divided by what a random ranking gets on the
  same candidate pairs. 1 means no better than random; 10 means ten times better at putting
  reference links first. It depends on how many reference links exist, so compare it only between
  models scored on the same reference and data.
- **EPR (early precision ratio).** Look at the top k predictions, where k is the number of reference
  links in the candidate universe; the share that are in the reference, divided by the random share.
  It measures the head of the ranking, which is what people read.
- **AUROC.** 0.5 is random, 1 is perfect. It is dominated by the long tail of unlabelled pairs, so it
  often looks good when the head of the ranking is poor.
- **Per-TF recovery.** Explore results, tab "Per TF": for each regulator, how many of its reference
  targets land in its top k predictions, against the share a random ranking would get. One TF has few
  reference targets, so a single TF is an anecdote. Per-TF AUPRC ratios for registered runs are written by
  `src/grnbench/explore.py`.
- **Floors (what a model with no information scores).** Three are available. The `random_baseline`
  model (negative control, D-037; [`models_catalog.md`](models_catalog.md)) should score near 1 on both
  ratios; with few reference links it is higher and noisier, so it checks for a gross error and is not a
  test against 1. The permutation null in the report (`null p`) is the chance of a score at least as
  high when the weights are shuffled on the same candidate pairs (`--null-mode random` or `regulator`).
  `--null-mode degree` rewires edges keeping each gene's degree; it is a diagnostic with no calibrated
  p-value, because a model that only ranks hub genes high can score well without using any signal.
- **Gold reachability.** The share of reference links a method could contain at all. A low value caps
  every score and is not the algorithm's fault.
- **Cross-method overlap.** Top-k Jaccard between models. Two models with equal scores and no shared
  edges are not two confirmations of the same finding.
- **Reference caveats.** Pairs missing from the reference are unlabelled, not proven negatives. Reference
  networks are incomplete and biased towards well-studied TFs.

More: the glossary in the interface sidebar, `eval_report.md` (which prints these caveats under the
table), [`DIAGNOSTICS.md`](DIAGNOSTICS.md) for the run's diagnostics file, and the README section
"Evaluation".

## 6. Where to go next

- [`HPC.md`](HPC.md): running on the cluster. Laptops edit and dispatch; long runs go to the cluster.
- [`../experiments/README.md`](../experiments/README.md): how a run is registered, what must be written
  before it starts, and how results are recorded.
- [`models_catalog.md`](models_catalog.md): what each built-in model is, and what was left out.
- [`knowledge/preprocessing_kb.md`](knowledge/preprocessing_kb.md): every cleaning option with its
  evidence and references (`grnbench kb` prints it).
- [`../paper/README.md`](../paper/README.md): how claims are tracked.
