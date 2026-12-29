# Input data and metadata

Cleo needs two things from you: a **sample sheet** (`metadata.csv`, one row per sample) and the **data files** of the
chosen entry point. Both are checked before anything heavy runs; every problem stops with a coded message
([Error and warning codes](../ERRORS.md)).

## The sample sheet

Path: the config key `metadata` (default `config/metadata.csv`). Start from `config/metadata.example.csv`:

```csv
Sample_ID,Condition,Donor,Batch,Timepoint,Expected_Cells
donorA_ctrl,Control,A,1,0,8000
donorB_ctrl,Control,B,1,0,7500
donorA_stim,Stimulated,A,2,16,NA
donorB_stim,Stimulated,B,2,16,6800
```

### Columns

| column | required | rule (checked) | used for |
|---|---|---|---|
| `Sample_ID` | yes | unique, not blank; letters, digits, `.` `_` `+` `-` only (CLEO-E004) | the `{sample}` wildcard: the prefix of the input files (entry `raw`) and of every per-sample output |
| `Condition` | yes | not empty | biological condition; the default grouping column of `cleo.group_by` |
| `Donor` | yes | not empty | donor of origin; written into the cell / metacell objects, the per-donor comparisons and the module 12 tables |
| `Batch` | yes | letters, digits, `.` `_` `-` | technical batch; recorded, never used for grouping |
| `Timepoint` | yes | a number (e.g. `0`, `16`, `-1.5`) | ordering of the groups in comparisons; groups whose samples all have Timepoint 0 are the reference (a non-numeric value stops with a schema error that names the row). Use `0` for every sample if the study is not a time course. |
| `Expected_Cells` | yes | a whole number or `NA` | CellBender's expected cells; `NA` lets CellBender estimate it (a note is printed) |
| `RNA_raw_h5` | no | a path | entry `raw`: this sample's `raw_feature_bc_matrix.h5` (used when `preprocessing.ambient_rna_removal: true`) |
| `RNA_filtered_h5` | no | a path | entry `raw`: this sample's `filtered_feature_bc_matrix.h5` (used when `ambient_rna_removal: false`) |
| `ATAC_fragments` | no | a path | entry `raw`: this sample's `atac_fragments.tsv.gz`; the `.tbi` index must sit next to it |

A filled path column wins over the folders in `inputs.raw`; an empty cell falls back to the folder
(`_raw_path()` in `workflow/rules/00_inputs.smk`). Extra columns are allowed, for example a column you name in
`cleo.group_by`.

### How the sheet is read

In this order (`workflow/rules/common/metadata.smk`):

1. The file must exist (CLEO-E001). It is read as plain UTF-8 text with every value as a string; an Excel byte-order
   mark at the start is removed with a `[CLEO] NOTE` line.
2. Header names are exact: a header with a leading or trailing space stops with CLEO-E003, a missing required column
   with CLEO-E002.
3. `Sample_ID` values are checked (CLEO-E004), then every row against `workflow/schemas/metadata.schema.yaml`.
4. The groups of `cleo.group_by` are built from the sheet (CLEO-E005 to E007) and the comparison design from
   `Timepoint` (CLEO-E008, E009). The groups, levels and kept comparison pairs are printed as `[CLEO]` lines at the
   start of every `snakemake` command, including a dry run, so check them there.

!!! tip "Edit CSV files in a text editor"
    Excel can add a byte-order mark (removed with a note), and can turn values such as a cluster fingerprint into
    numbers. Save as plain UTF-8 CSV.

### Groups

Samples of one group are fitted jointly (fused ridge). With the default `cleo.group_by` the groups are the
`Condition` values (level `condition`) and the `Condition` + `Timepoint` combinations (level `replicate`). How the
names are formed and how levels share groups is described on the [Configuration](configuration.md#groups-and-levels)
page. A group with one sample is allowed: it gets a ridge-only network (no fusion), and a note is printed.

## Data files

### Entry point `raw` (the full pipeline)

Per sample, the Cell Ranger ARC outputs, either in the folders of `inputs.raw` under `Sample_ID`-based names or at the
paths given in the sample sheet:

```
<inputs.raw.matrix_h5_dir>/<Sample_ID>_raw_feature_bc_matrix.h5        # used when preprocessing.ambient_rna_removal: true
<inputs.raw.matrix_h5_dir>/<Sample_ID>_filtered_feature_bc_matrix.h5   # used when it is false
<inputs.raw.fragments_dir>/<Sample_ID>_atac_fragments.tsv.gz
<inputs.raw.fragments_dir>/<Sample_ID>_atac_fragments.tsv.gz.tbi
```

These are the files Cell Ranger ARC writes in each sample's `outs/` folder (`raw_feature_bc_matrix.h5`,
`filtered_feature_bc_matrix.h5`, `atac_fragments.tsv.gz` and its `.tbi`). Either rename / link them into the two
folders, or point the three path columns of the sample sheet at the `outs/` files.

What is checked, by `input_check_raw_sample` (`workflow/scripts/00_inputs/check_raw_inputs.py`), before any GPU step:

| check | code |
|---|---|
| the file exists | CLEO-E101 |
| the file is not empty and starts with the right signature: HDF5 for the matrix, gzip / bgzip for the fragments (only the first bytes are read) | CLEO-E102 |
| the fragments file has a non-empty `.tbi` next to it (make one with `tabix -p bed <file>.tsv.gz`) | CLEO-E103 |
| at least one RNA barcode of the sample occurs in its fragments file (checked later, in `prep_build_atac_arrow`, before ArchR runs; it catches swapped or wrong files) | CLEO-E104 |

The `.h5` matrix contains the ATAC peak counts as well; CellBender is run on the RNA features only
(`preprocessing.cellbender.exclude_feature_types: [Peaks]`). Cleo calls its own peaks from the fragments
(`peaks.source: call`) unless you give a BED (`peaks.source: user`, `peaks.user_bed`: 0-based, hg38 UCSC names).

### Entry point `h5mu_qc` (one object of QC'd cells)

ONE multi-sample MuData `.h5mu` (written by mudata / muon), split into samples by an obs column. Settings, all six
required when the block is set:

```yaml
entry_point: h5mu_qc
inputs:
  raw: null
  h5mu_qc:
    file: /path/to/object.h5mu
    sample_column: batch                    # obs column naming each cell's sample (global obs or the rna modality's obs)
    sample_map: {S1: donorA, S2: donorB}    # object value -> metadata Sample_ID (null = the values are the Sample_IDs)
    rna_layer: counts                       # layer of 'rna' with raw counts
    atac_layer: counts                      # layer of 'atac' with raw per-cell peak counts
    atac_features: precounted_peaks         # the only option
```

What the object must hold (rule `input_check_h5mu_qc`, `workflow/scripts/00_inputs/h5mu_qc_entry.py`):

| requirement | code |
|---|---|
| readable as MuData, with modalities `rna` and `atac` | CLEO-E114, E110 |
| the named layers exist in both modalities | CLEO-E111 |
| the layers hold raw counts: whole numbers >= 0, no NaN / inf, not normalised (any storage type) | CLEO-E112 |
| `rna` and `atac` hold the same cells (same names, any order, each once) | CLEO-E115 |
| `sample_column` exists and has a value for every cell | CLEO-E116 |
| every value maps to exactly one metadata `Sample_ID`, every map entry exists in the object, every metadata sample has cells | CLEO-E117 |
| peak names read as `chr-start-end` (also `chr_start_end`, `chr:start-end`), whole-number start < end, UCSC chromosome names, each region once; gene names unique and not empty | CLEO-E118 |

The cells are used as they are: no CellBender, cell QC, SOLO, ArchR or peak calling; the gene QC of the raw route
(mitochondrial and ribosomal genes) is applied. Not available with this entry (CLEO-E013): `peaks.source: user`,
cell-type selection, `metacells.rna_cells` other than `all`, and `metacell_fragments_all`. The sample sheet is still
required (one row per `Sample_ID` the map produces); `Expected_Cells` can be `NA`.

### Entry point `matrices` (start at the network fit)

From ready inputs, e.g. the demo data ([Recreate our paper figures](../tutorials/recreate_paper_figures.md)): Cleo
skips modules 01-04 and starts at module 05.

```yaml
entry_point: matrices
inputs:
  raw: null
  matrices:
    dir: demo_data/monocytes/matrices          # <Sample_ID>.feature_matrix.parquet, one per sample of the sheet
    values: zscored                            # zscored | log1p
    features: demo_data/monocytes/selected_features.tsv
    prior_edges: demo_data/monocytes/prior_edges.tsv   # null = no prior: then cleo.arms.priors: [identity]
```

| file | format | checked (rule `input_check_matrices`) |
|---|---|---|
| feature table | TSV, columns `feature`, `type` (`TF`, `HVG` or `Enhancer`; enhancers named `chr_start_end`), one row per feature in matrix column order; other columns are kept (the `selected_features.tsv` of a Cleo run) | CLEO-E121 |
| feature matrix, per sample | parquet: first column `metacell` (unique names), then one numeric column per feature of the table (any order; written in table order), metacells as rows (a Cleo run's `feature_matrix.parquet`) | CLEO-E122 |
| prior edge list | TSV, columns `node_1`, `node_2` (features of the table), optional `sources`, `n_sources`; one row per pair, no self pairs (a Cleo run's `prior/real/prior_edges.tsv`) | CLEO-E123 |
| any of them missing or empty | | CLEO-E120 |

`values: zscored` means every column is already centred and scaled within its sample (mean 0, SD 1, as a Cleo run
writes it): the values are used exactly as given, which is what an exact reproduction needs. `values: log1p` means
log1p-normalised values (e.g. log1p CP10k, >= 0): Cleo centres and scales every column within the sample (SD with
n - 1), exactly as `cleo_build_feature_matrix` does on a full run. The sample sheet is required as for every entry
point (its `Condition` and `Timepoint` make the groups); `Expected_Cells` can be `NA`. Not available on this route:
the module 12 feature summaries (they read the metacell objects) and the summary-figure feature panels unless
`feature_panel.atac_h5ad` / `rna_h5ad` point to metacell files (CLEO-E592). The order of the samples in the sheet sets
the order of the permutation shuffles within a group, so keep it for an exact reproduction.

## Reference files

The features, the prior and the networks also need external reference files (ENCODE cCREs, JASPAR 2024 PWMs, the
Lambert 2018 TF list, a RefSeq GTF, a TSS table, a general prior of the tissue, a TF annotation). Cleo downloads
them from the Cleo resources record on Zenodo on the first run (md5-checked, into `resources.cache_dir`); without
internet copy them into `resources.cache_dir` or set `resources.base_url` to a mirror. The monocyte and islet general priors are
fetched too; the skin prior and your own prior are supplied by you: see [Install, section 5](../INSTALL.md#5-resource-files).
