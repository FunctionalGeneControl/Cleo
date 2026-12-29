# Quick start

This page takes you from your files to a dry run and a run. Install conda and the launch environment first
([Install](INSTALL.md)); the reference files
are downloaded on the first run (the skin prior and your own prior excepted: [Install, section 5](INSTALL.md#5-resource-files)).

!!! tip "Already have QC'd cells, feature matrices or your own prior?"
    [Start from your own data](manual/own_data.md) lists every way in; [Build your own prior](manual/own_prior.md)
    explains the prior file.

!!! tip "No data yet? Recreate our paper figures"
    The demo data record holds the paper's feature matrices, features and priors. One command downloads it (first run
    only, md5-checked) and makes the networks:
    `snakemake --configfile config/demo/demo_monocytes.yaml --cores 4 --use-conda --conda-frontend conda`
    ([Recreate our paper figures](tutorials/recreate_paper_figures.md); offline, add a
    mirror file, see
    [Use a local or mirrored copy of the Zenodo records](tutorials/recreate_paper_figures.md#use-a-local-or-mirrored-copy-of-the-zenodo-records)).

## 1. The sample sheet (`config/metadata.csv`)

One row per sample, plain UTF-8 CSV. Copy `config/metadata.example.csv`:

```csv
Sample_ID,Condition,Donor,Batch,Timepoint,Expected_Cells
donorA_ctrl,Control,A,1,0,8000
donorB_ctrl,Control,B,1,0,7500
donorA_stim,Stimulated,A,2,16,NA
donorB_stim,Stimulated,B,2,16,6800
```

The six columns are required and spelled exactly; `Sample_ID` is the prefix of the input files. The rule for each
column, the optional per-sample path columns and the order of the checks are on the
[Input data and metadata](guide/inputs.md#the-sample-sheet) page.

## 2. The input files

**entry_point: raw** (the full pipeline). Per sample, in the folders of `inputs.raw` (or at the paths of the sample
sheet's path columns):

```
data/rna/<Sample_ID>_raw_feature_bc_matrix.h5          # used when preprocessing.ambient_rna_removal: true
data/rna/<Sample_ID>_filtered_feature_bc_matrix.h5     # used when it is false
data/atac/<Sample_ID>_atac_fragments.tsv.gz
data/atac/<Sample_ID>_atac_fragments.tsv.gz.tbi
```

**entry_point: h5mu_qc**: ONE multi-sample MuData `.h5mu` of QC'd cells with modalities `rna` and `atac` holding the
same cells, raw counts in the layers named in the config (`inputs.h5mu_qc`), and peaks named `chr-start-end`.

**entry_point: matrices** starts at the network fit (module 05) from per-sample feature matrices, a feature table and
a prior edge list, e.g. the demo data ([Recreate our paper figures](tutorials/recreate_paper_figures.md)).

What each entry point needs exactly, and what is checked (CLEO-E101 to E104, E110 to E118), is on the
[Input data and metadata](guide/inputs.md#data-files) page.

## 3. A minimal config

`config/config.yaml` holds every key with the default value; edit what applies to you. For a first run of raw data:

```yaml
run_name: "my_run"
output_dir: "output"
metadata: "config/metadata.csv"
entry_point: raw
inputs:
  raw:
    matrix_h5_dir: "data/rna"
    fragments_dir: "data/atac"
prior:
  tissue_preset: monocyte        # REQUIRED (no default): monocyte | islet | skin (your licensed copy), or source: user
cleo:
  group_by: Condition            # one column, or named levels, e.g. {condition: [Condition], replicate: [Condition, Timepoint]}
```

Other keys you are likely to look at: `preprocessing.rna_qc` (cell / gene filters, mito filter), `metacells.requested_metacells`,
`features.n_hvg` and `features.max_features`, `preprocessing.celltype_selection`, `cleo.arms.priors`. Every key is in
[Config keys](CONFIG.md). The config is validated against `workflow/schemas/config.schema.yaml` before anything runs; an
unknown or misspelled key stops the run.

To keep the default file untouched, put only your changes in another file and pass it with
`--configfile my_config.yaml`: Snakemake merges it over `config/config.yaml` (nested keys are merged).

## 4. Dry run

```bash
snakemake -n
```

Nothing runs. Snakemake reads the config and the sample sheet, checks both (any problem stops with a CLEO-E code, see
[Error and warning codes](ERRORS.md)) and prints every job it would run, with a count per rule.

## 5. Run

```bash
snakemake --profile profiles/local --cores 16       # inside one allocation
snakemake --profile profiles/slurm                  # one Slurm job per rule
```

The default target `all` builds the input checks, every network of module 05 for every prior arm in
`cleo.arms.priors`, and module 12 (when `network_summary.enabled`). Results go to `<output_dir>/results/`, logs to
`<output_dir>/logs/` (same layout), run times to `<output_dir>/benchmarks/`.

### Stage targets

Put the target name at the end of the command; Snakemake runs what the stage needs and nothing after it.

| target | runs up to |
|---|---|
| `ambient_rna_all` | CellBender |
| `rna_qc1_all` | RNA conversion + RNA QC part 1 (look at the mito cuts and QC plots before SOLO) |
| `rna_qc_all` | + SOLO doublets |
| `rna_embed_all` | + RNA QC part 2 and the RNA embedding |
| `atac_qc_all` | ArchR Arrow files and ATAC QC, doublet calls |
| `metacells_rna_all`, `metacells_atac_all`, `metacells_all` | module 02 |
| `features_all` | module 03 |
| `prior_all` | module 04 |
| `cleo_all` | module 05: features, matrices, every network, calls, PageRank, comparisons |
| `network_summary_all` | module 12 |
| `summary_figures_all` | module 13 summary figures (on by default, `figures.enabled`; [Summary figures](FIGURES.md)) |
| `run_summary_all` | the run summary page only (never plans another step) |
| `reports_all` | the HTML reports (run, group, sample; [Reports](REPORTS.md)) |
| `metacell_fragments_all` | per-metacell fragment files and bigWigs (not part of `all`) |
| `prior_seed_sensitivity_all` | the opt-in seed check of the motif cap's random tie-break (not part of `all`; reads a finished main run, writes only `results/04_prior/seed_sensitivity/`; needs `prior.seed_sensitivity.enabled`) |

### Cell-type selection (optional)

With `preprocessing.celltype_selection.enabled: true` and no `clusters_file`, the first run stops normally after one
cluster PDF and a template in `results/01_preprocessing/global/rna/`. Copy the template, keep the clusters you want
(do not edit `Clusters_Fingerprint`; CLEO-E212 if the clusters changed), set `clusters_file`, and run again.

### The run summary

```bash
snakemake --profile profiles/local run_summary_all --forcerun report_run_summary
```

writes `results/10_reports/run_summary/run_summary.html` (+ `.tsv` tables) from the logs written so far: every sample
through every stage, plain-language flags (thresholds in `run_summary.flags`), the settings used and every CLEO code
found in the logs. `--forcerun` makes it refresh, because the summary has no inputs.

### The reports

The default target ends with the HTML reports (`reports.enabled: true`): open
`results/10_reports/index.html`, the run report, which links to one report per group and per sample. Each page is one
self-contained file built only from the saved tables. `snakemake reports_all ...` rebuilds only the reports; with
`reports.results_root: <results folder of a finished run>` it reports on that run without planning anything upstream.
See [Reports](REPORTS.md).
