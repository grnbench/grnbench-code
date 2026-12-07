# Licences of the data, references and tools GRNBench uses

Gate H9 (decided on #247, 25/11/2026): the deposit redistributes no third-party database or dataset file, and the licence status of every source is stated. This page states it. It is a record of what each source says, not legal advice, and it was not checked file by file.

**What the deposit holds.** Code (MIT, `LICENSE`), the preprint (CC BY 4.0), manifests (path, size, SHA-256, source URL; no data), result tables and figures, small tables derived from a public dataset (below), and model-predicted edge lists. It holds no reference-network file, no cisTarget ranking and no dataset file: `.gitignore` excludes `data/`, `*.h5ad`, `*.feather` and `cistarget/`. Everything below is downloaded by the reader from the source, and `experiments/datasets.tsv` gives the URL, version and SHA-256 of each file.

**No third-party code file is tracked.** The one copy there was, BEELINE's `utils/generateExpInputs.py` (GPL-3.0, GitHub licence field), is out of the tree since #307: the test that pins it (`tests/test_provenance_reliable.py`) skips when the file is absent, and `NOTICE.md` (section 2) says where to download it (Murali-group/Beeline commit 37464085, git blob 950b0d6b893f5fbbeb12b286d1c68483f5afd9a1). `NOTICE.md` also lists the Replogle attribution for the tables derived from that dataset.

| Source | Used for | Licence as the source states it | Where we checked |
|---|---|---|---|
| CZ CELLxGENE Discover datasets | confirmatory sets C4 to C8 | CC BY 4.0 per the source, **not checked per dataset** (`experiments/datasets.tsv` has no licence column) | `paper/README.md` item 6, D-018 |
| 10x Genomics public datasets (PBMC 3k, `raw10x/`) | examples, tests, some runs | CC BY 4.0 per the source, **not checked per dataset**; the 10x pages refused automated reads (#154), and on 26/11/2026 the PBMC 3k dataset page, opened in a browser, showed no licence text and sent the visitor to a sign-in form | `benchmarks/fetch_10x_raw.py` docstring |
| scPerturb v1.0, Zenodo 7041849 (Replogle et al. 2022 K562 and RPE1 files) | perturbation truth for EXP-20261016-LM-1 | CC BY 4.0 | Zenodo record metadata, read 25/11/2026 |
| CollecTRI, Zenodo 8192729 (human); mouse by HGNC HCOP translation | reference network | CC BY 4.0 | Zenodo record metadata, read 25/11/2026 |
| DoRothEA through OmniPath (live query, decoupler) | reference network | OmniPath lists the DoRothEA collection as "Constituting databases carry their own licenses" and DoRothEA-A as "Informal license"; no single licence. The DoRothEA R package (saezlab/dorothea, GPL-3 plus file LICENSE) says in its README that it is "intended only for academic use" because some of its resources do not permit commercial use | omnipathdb.org/info, read 25/11/2026; README of github.com/saezlab/dorothea, read 26/11/2026 |
| BEELINE v1.1 data, Zenodo 19009603 | BEELINE backtest | **CC BY-NC 4.0** (non-commercial) | Zenodo record metadata, read 25/11/2026 |
| BEELINE `generateExpInputs.py` | pinned reference for the BEELINE subset test | GPL-3.0 (upstream repository) | not shipped: fetched on demand, see the paragraph above and `NOTICE.md` |
| paul15 (scanpy loader, Paul et al. 2015) | example and tests | not stated by the loader; the data are Paul et al. 2015, Cell | `benchmarks/data_manifest.py` |
| cisTarget v10 rankings, resources.aertslab.org | motif prior | not stated on the resource pages; not bundled | `docs/models_that_work.md` item 1 |
| HGNC complete set | gene nomenclature | CC0 1.0 | `src/grnbench/nomenclature.py` `LICENCES` |
| MGI reports | gene nomenclature | CC BY 4.0 | `src/grnbench/nomenclature.py` `LICENCES` |
| ARACNe3 (Califano lab program) | one inference method; its edge lists are in `benchmarks/results/EXP-20261018-GB-1/` | "ARACNE/ARACNe3 Software Non-Commercial License Agreement" (Copyright 2025 Califano Laboratory): the grant is limited to non-commercial academic and educational research by non-profit entities | `LICENSE` of github.com/califano-lab/ARACNe3, read 26/11/2026 |

**Derived files in the deposit**
- `benchmarks/results/EXP-20261016-LM-1/{k562,rpe1}/truth/responders.tsv.gz`, `truth_half.txt.gz`, `units.tsv`, `total_shift.tsv` and `truth.json`: computed from the Replogle 2022 files in scPerturb (CC BY 4.0). Attribution: `benchmarks/results/EXP-20261016-LM-1/README.md`.
- Edge lists predicted by ARACNe3 on PBMC 3k (`benchmarks/results/EXP-20261018-GB-1/runs/*/aracne3_out/`) and the `viz/tf_recovery_*_false_positives.tsv` tables (for example in `benchmarks/results/EXP-20260925-LM-2/`): outputs of a run, not of a database. The ARACNe3 licence (row above) has no clause on outputs or derived files that we found. Open question: whether it puts conditions on the edge lists in `benchmarks/results/EXP-20261018-GB-1/`. It needs the licence holder or a lawyer; nobody has asked.

**Not decided here:** whether the two derived truth files stay in the snapshot (CC BY 4.0 allows it with attribution); a source-by-source check of the 144 rows of `experiments/datasets.tsv`; the non-commercial term of BEELINE data for anyone reusing the BEELINE results.
