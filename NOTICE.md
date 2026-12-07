# Notice: third-party material and attributions

GRNBench's own code, documentation and registered result files are released under the MIT licence (`LICENSE`). This file
lists what else the repository contains or relies on, where it comes from and under which licence. It was written from
what the repository itself records (`experiments/datasets.tsv`, `benchmarks/`, `hpc/`, `requirements/`, `pyproject.toml`,
the experiment records). Where the repository does not say, or a statement was not checked against the upstream source,
the entry says **to be confirmed by the authors**: nothing marked so should be read as verified.

## 1. Third-party data redistributed in this repository

A few small tables under `benchmarks/results/EXP-20261016-LM-1/` are derived from genome-scale Perturb-seq data of
Replogle et al. and are redistributed under their licence, **CC BY 4.0**:

| file (per cell line `k562` and `rpe1`) | what it is |
|---|---|
| `benchmarks/results/EXP-20261016-LM-1/<line>/truth/responders.tsv.gz` (2 files, about 1.7 MB together) | for each knocked-down transcription factor, the genes whose expression changed (columns `tf`, `gene`, `log2fc`, `q`, `n_cells`, `kd`), computed by `benchmarks/knockdown_score.py` from the published count matrices |
| `benchmarks/results/EXP-20261016-LM-1/<line>/truth/truth_half.txt.gz` (2 files) | the identifiers (barcode and sample number) of the control cells assigned to the truth half of the control-cell split |
| `benchmarks/results/EXP-20261016-LM-1/<line>/truth/units.tsv`, `total_shift.tsv` | per-factor tables derived from the same data |

- Source: the scPerturb collection (Zenodo record 7041849, version 1.0, licence CC BY 4.0 as recorded in
  `benchmarks/fetch_perturb.py` and `benchmarks/data_manifest.py`), files `ReplogleWeissman2022_rpe1.h5ad` and
  `ReplogleWeissman2022_K562_gwps.h5ad`. The count matrices themselves are NOT in this repository;
  `benchmarks/fetch_perturb.py` fetches them.
- Changes: the tables are computed values (selection of responders, q-values, fold changes); no raw counts are included.
- Please cite: Replogle JM, et al., "Mapping information-rich genotype-phenotype landscapes with genome-scale
  Perturb-seq", Cell 185:2559-2575 (2022); and the collection: Peidli S, et al., "scPerturb: harmonized single-cell
  perturbation data", Nature Methods 21:531-540 (2024). *Citation details to be confirmed by the authors.*
- The two CC BY 4.0 attributions above were added to this file at release preparation; whether the cell identifiers may be
  redistributed in this form is **to be confirmed by the authors** with the data owners' terms.

## 2. Third-party material fetched at run time, not shipped

Nothing below is stored in the repository (no `*.h5ad`, `*.loom`, `*.mtx` or feather file is tracked). Scripts download
it into a folder the person chooses; `experiments/datasets.tsv` records its source address, size and SHA-256.

| material | used for | where it comes from | licence |
|---|---|---|---|
| BEELINE benchmark datasets and reference networks (Pratapa et al., Nature Methods 2020) | the backtest `benchmarks/beeline_backtest.py` | Zenodo record 19009603, version 4 (BEELINE v1.1), fetched by `hpc/fetch_beeline.sh`, archives verified by MD5 | to be confirmed by the authors |
| BEELINE script `utils/generateExpInputs.py` | pinned reference for the gene selection (test `tests/test_provenance_reliable.py`) | Murali-group/Beeline, commit 37464085eb8a95d6cc6a3d3a3c649d36db6052ed | **GPL-3.0**: it is not shipped. The test skips when the file is absent; to run it, download the file from that commit (git blob id 950b0d6b893f5fbbeb12b286d1c68483f5afd9a1) and put it at the path the skip message gives, or set `GRNBENCH_BEELINE_REFERENCE` |
| SERGIO simulated data sets DS1, DS2 and DS4 to DS8 (Dibaeinia and Sinha, Cell Systems 2020) | the tool validation `benchmarks/tool_validation.py` | the person's own download; where it comes from is to be confirmed by the authors | to be confirmed by the authors; no SERGIO code is included |
| CELLxGENE datasets (53 data sets, each with a `truth.json`) | the real-data experiments | the addresses in `experiments/datasets.tsv` (`datasets.cellxgene.cziscience.com`), fetched by `benchmarks/fetch_cellxgene.py` | each dataset carries its own licence on CELLxGENE; the team's notes record CC BY 4.0 (`paper/README.md`), and `experiments/datasets.tsv` has no licence column yet: to be confirmed by the authors, dataset by dataset |
| 10x Genomics raw matrices of `benchmarks/fetch_10x_raw.py` (Cell Ranger 3.x public datasets) | the candidate study | `cf.10xgenomics.com`, fetched by `benchmarks/fetch_10x_raw.py` | 10x Genomics dataset terms, CC BY 4.0 (as stated in that script) |
| 10x Genomics PBMC 3k (`10x_pbmc3k`, Cell Ranger 1.1.0) | demonstration and the ARACNe3 smoke run | `cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/` as recorded in `experiments/datasets.tsv`; the script that fetched it is not named in the repository | to be confirmed by the authors |
| scPerturb / Replogle Perturb-seq count matrices | the knockdown experiment | Zenodo record 7041849, fetched by `benchmarks/fetch_perturb.py` | CC BY 4.0 (see section 1) |
| DoRothEA (ABC levels) and CollecTRI regulon tables, human and mouse | gold standards and the motif prior | OmniPath through the Python package `decoupler`, downloaded by `grnbench.tfs.decoupler_network` | per resource; to be confirmed by the authors |
| cisTarget v10 motif rankings and annotations (`hg38`, `mm10`) | the motif models (`GRNBENCH_CISTARGET_DIR`) | `resources.aertslab.org/cistarget/` | the repository records "not stated" for the database files (`docs/models_that_work.md`): to be confirmed by the authors |
| HGNC complete set (human) and MGI reports (mouse) | gene-nomenclature checks, `grnbench nomenclature fetch` | genenames.org and informatics.jax.org | HGNC CC0; MGI CC BY 4.0 (as recorded in `src/grnbench/nomenclature.py`) |

## 3. Software the code uses or can call (not redistributed here)

| software | how GRNBench uses it | licence |
|---|---|---|
| arboreto (GENIE3 and GRNBoost2 implementations) | runtime dependency of the `infer` extra (`pip install .[infer]`) | BSD-3-Clause |
| pySCENIC 0.12.1 | optional, in a separate environment only (`requirements/pyscenic-0.12.1-py310.txt`, `hpc/setup_pyscenic_env.sh`, `benchmarks/pyscenic_compare.py`); GRNBench calls it as an external program and imports none of it | GPL-3.0. No pySCENIC code was copied into GRNBench: a comparison of five-line shingles of the two code bases found no common line sequence (checked during release preparation) |
| ARACNe3 | an external native program, built from its upstream source (`hpc/aracne3_build.sbatch`) and called through `GRNBENCH_ARACNE3_BIN`; the command line and the output parser follow upstream's source | not shipped; licence to be confirmed by the authors |
| RegDiffusion | optional model (`grnbench/infer/regdiffusion_adapter.py`) | Apache-2.0 (as recorded in the adapter and in `docs/models_that_work.md`) |
| anndata, scanpy, numpy, pandas, scipy, scikit-image, scikit-learn, dask, decoupler, matplotlib | dependencies declared in `pyproject.toml`, installed by the person | each under its own licence, installed from PyPI; none is copied into this repository |
| R packages used by the optional R bridge (for example SoupX) | `requirements/r-bridge.R`, `docs/R_BRIDGE.md` | each under its own licence, installed by the person |

The statistical and modelling ideas the code reimplements (association measures, regression models, the BEELINE protocol)
are cited in the docstrings and in `README.md`; the reimplementations were written from the published descriptions, not
from the original source code (see `src/grnbench/infer/regression.py`).

## 4. Who decides what is open in this file

Every line marked "to be confirmed by the authors" needs a person who has read the upstream terms. Until then, treat the
licence of that item as unknown and do not redistribute it.
