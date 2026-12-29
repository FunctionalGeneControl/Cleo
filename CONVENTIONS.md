# Cleo conventions

The rules every file in Cleo follows. If code and this file disagree, fix the code (or change this file on purpose).

## 1. Modules
Pipeline stages are numbered in the order they run. The number is used in the rule file name, the scripts folder and the results folder.

| # | module | rule prefix | what it does |
|---|---|---|---|
| 00 | inputs | `input_` | check the user's inputs before anything heavy runs; the `h5mu_qc` entry check and peak set |
| 01 | preprocessing | `prep_` | ambient RNA, RNA QC, doublets, RNA embedding, cell-type selection, ATAC Arrow files and QC |
| 02 | metacells | `mc_` | SEACells; RNA and peak counts per metacell; peak calling; metacell MuData; metacell fragments |
| 03 | features | `feat_` | variable genes / peaks per sample and combined |
| 04 | prior | `prior_` | motif scan, TSS layer, prior network, TFs, restriction to the data (+ the opt-in `prior_seed_*` side rules) |
| 05 | cleo | `cleo_` | feature selection, calibration, ridge, fusion, networks, permutation null, calling, PageRank, comparisons |
| 10 | reports | `report_` | the run, group and sample HTML reports (`report_run`, `report_group`, `report_sample`) and the run summary (`report_run_summary`) |
| 12 | network_summary | `ns_` | tables on the called networks: TF labels, expression / accessibility, value of the prior, value of fusion, network modules |
| 13 | figures | `sfig_` | summary figures of a finished run (off by default; `docs/FIGURES.md`) |
| – | common | – | errors, config, metadata, paths, resources, entry points |

Module numbers 06-09 and 11 are not part of v0.1.0 (the numbers are kept so that results folders stay stable).

## 2. Names
- **Rules:** `<prefix>_<verb>_<object>`, in snake_case, e.g. `prep_remove_ambient_rna`, `cleo_fit_fusion`, `ns_value_of_prior`. Verbs come from a small set: check, convert, remove, qc, select, embed, build, call, search, assign, aggregate, count, rank, combine, subset, scan, identify, restrict, prepare, calibrate, choose, tune, fit, replicate, list, map, propagate, make, summarise, hash, run.
- **Scripts:** `workflow/scripts/<NN_module>/<rule name without prefix>.{R,py}`, e.g. `scripts/05_cleo/fit_fusion.R`. Each rule has one script, and helpers live in `scripts/common/`.
- **Wildcards:** `{sample}` (= `Sample_ID`), `{group}` (a group of `cleo.group_by`), `{prior}` (`real`, `identity`, `daie`), `{level}` (a grouping level), `{call}` (e.g. `perm0.15`), `{network}` (e.g. `fused_<sample>`, `average`). Never use dataset-specific names in code.
- **Config keys:** snake_case and nested by module (`preprocessing.rna_qc.min_genes`). Every key is in `workflow/schemas/config.schema.yaml` with a description. There are no undocumented keys and no hidden defaults that change results.
- **Metadata columns:** `Sample_ID, Condition, Donor, Batch, Timepoint, Expected_Cells`, spelled exactly. Extra columns are allowed. The headers keep the capitalisation of the existing sample sheets.
- **Env files:** lower_snake_case, one per tool family, referenced with the exact same spelling (see `workflow/envs/README.md`).

## 3. Output layout
```
<output_dir>/
├── results/<NN_module>/<level>/<id>/<file>
├── logs/<NN_module>/<level>/<id>/<rule>.log          (mirrors results; never inside the code folder)
└── benchmarks/<NN_module>/<level>/<id>/<rule>.tsv
level = global | sample/{sample} | group/{group}[/{prior}]
```
Examples:
- `results/01_preprocessing/sample/S1/rna/S1.qc.h5ad`
- `results/02_metacells/sample/S1/S1.metacells.h5mu`
- `results/05_cleo/group/Control/real/network/edges.tsv.gz`
- `results/05_cleo/group/Control/real/called/perm0.15/average/called_edges.tsv.gz`
- `results/10_reports/run_summary/run_summary.html`
- `results/10_reports/index.html` (the run report; `docs/REPORTS.md`)

**File names** start with the sample ID where there is one (`{sample}.<stage>.<ext>`), so files stay identifiable after being copied elsewhere.

## 4. File formats
| what | format | why |
|---|---|---|
| single-cell objects (cells or metacells × features) | **`.h5mu`** (MuData), **`.h5ad`** per modality | an open HDF5 standard, readable from Python (muon/anndata) and R (MuDataSeurat / zellkonverter); one object holds RNA + ATAC; it's the documented entry format |
| user-facing tables (edges, summaries, QC metrics) | **`.tsv`**, **`.tsv.gz`** when large | opens in Excel, R and pandas with no special libraries; easy to diff and inspect |
| large internal numeric tables (feature matrices, motif hits) | **`.parquet`** | columnar, fast, typed, compact; arrow in R and pyarrow in Python |
| networks for viewers | **`.graphml`** (plus the edge `.tsv.gz`) | Cytoscape, igraph, networkx |
| peaks / regions | **`.bed`** (sorted), fragments `.tsv.gz` + `.tbi` | genomics standards |
| small structured results (chosen prior strength, run settings) | **`.yaml`** | human-readable |
| R-only internal objects (ArchR project, rags2ridges fusion fit) | `.rds` **internal only** | unavoidable for these tools; never a user-facing output, never an entry format |

## 5. Errors: fail hard, with a code
- Every deliberate failure uses a registered code **`CLEO-Exxx`** from `workflow/scripts/common/error_registry.yaml` (message + fix).
  - Workflow side: `cleo_fail(code, detail)` (`rules/common/errors.smk`)
  - Python: `from cleo_errors import cleo_fail`
  - R: `source(.../cleo_errors.R); cleo_fail(code, detail)`
- **Ranges:** E0xx config/metadata · E1xx inputs/entry · E2xx preprocessing · E3xx metacells · E4xx features/prior · E5xx Cleo fit/networks/network summary/summary figures (E59x) · E8xx resources/env · E9xx internal (E6xx / E7xx are not used in v0.1.0).
- **Forbidden:** silent fallbacks (`tryCatch → default`, `|| true`, `suppressWarnings` around results), sentinel values standing in for failures (e.g. 1e15 for a failed fit), dummy features, runtime package installs.
- When something is skipped or estimated on purpose (e.g. `Expected_Cells = NA`), print a `[CLEO] NOTE:` line.
- `docs/ERRORS.md` is **generated** from the registry (`python docs/make_errors_md.py`); `docs/CONFIG.md` from the schema (`python docs/make_config_md.py`).

## 6. Logging
Every script prints, in this order (helpers: `cleo_log.py`, `cleo_log.R`):
1. a header: rule, wildcards
2. `INPUT` lines: every input path
3. `PARAM` lines: every parameter value
4. `COUNT` lines: key numbers as they change, as `before -> after` (cells, genes, peaks, metacells, features, edges…)
5. `OUTPUT` lines: every output path
6. `FINISHED in N s`

Logs go to `logs/` (mirroring `results/`). Workflow-level notices go to stderr as `[CLEO] …` lines.

## 7. Randomness
Every random step has a documented, fixed seed:
- every script: the config `seed` (default 42)
- CV folds: `42` (`make_folds`, `workflow/scripts/05_cleo/cleo_common.R`)
- permutation nulls: `seed` + a fixed hash of the network key (`perm_seed`, `perm_lib.R`; written to `null_summary.tsv`)
- prior effect bootstrap: `seed` + the sample's index in the sorted sample list
- network-module stability re-runs: `seed + 1` … `seed + n_seeds`
