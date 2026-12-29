# Vignette: a walk through Cleo with the bundled test files

Cleo ships no real multiome data. This walk-through uses what is in the repository:

1. the **dry-run configuration** in `.test/` (six empty placeholder samples): the whole pipeline is planned, nothing
   runs;
2. a **synthetic multi-sample `.h5mu`** made by `.test/make_synthetic_h5mu_qc.py`: a real run of the `h5mu_qc` entry
   point up to the metacells.

The later modules (features, prior, networks) need the reference resources ([Install](INSTALL.md), "Resource files") and
real data, so this vignette stops at the metacells for real computation and uses dry runs for the rest.

Run every command from the repository root. Part 1 needs only the launch environment ([Install](INSTALL.md)); Part 2 also
needs the Python packages of the RNA / metacell steps (see "Environments" in Part 2).

## Part 1 — plan the whole pipeline (dry run)

```bash
bash .test/make_dryrun_inputs.sh
snakemake -n --configfile .test/config/config.yaml
```

`make_dryrun_inputs.sh` creates empty placeholder files for the six samples of `.test/config/metadata.csv`
(`.test/data/rna/<sample>_{raw,filtered}_feature_bc_matrix.h5`, `.test/data/atac/<sample>_atac_fragments.tsv.gz` + `.tbi`).
The sample sheet has two conditions with three donors each:

```csv
Sample_ID,Condition,Donor,Batch,Timepoint,Expected_Cells
S1_ctrl,Control,D1,1,0,5000
S2_ctrl,Control,D2,1,0,4800
S3_ctrl,Control,D3,2,0,NA
S1_stim,Stimulated,D1,1,16,5200
S2_stim,Stimulated,D2,2,16,4100
S3_stim,Stimulated,D3,2,16,4600
```

`.test/config/config.yaml` is merged over `config/config.yaml`; it groups the samples at two levels (`condition` and
`replicate` = Condition + Timepoint; the replicate groups have the same samples as the condition groups, so they are
reused, not refitted).

The dry run checks the config and the sample sheet, builds the job graph and prints one line per rule with its job
count. With v0.1.0 the counts are:

| target | jobs |
|---|---|
| `all` (default) | 278 |
| `metacells_all` | 92 |
| `features_all` | 113 |
| `prior_all` | 117 |
| `cleo_all` | 240 |
| `network_summary_all` | 252 |
| `run_summary_all` | 2 |

(`all` ends with the HTML reports: 6 sample reports, 2 group reports and the run report; `reports_all` plans the same
jobs without the `all` rule itself.)

Useful variations:

```bash
snakemake cleo_all -n --configfile .test/config/config.yaml                 # stop after module 05
snakemake -n -r --configfile .test/config/config.yaml | less                # why each job would run
snakemake --rulegraph --configfile .test/config/config.yaml | dot -Tpdf > rulegraph.pdf   # the rule graph (needs graphviz)
```

Put the target **before** `--configfile` (or end the file list with `--`): `--configfile` takes every following word as
a config file.

Try a mistake to see a coded error: add a space to a header of a copy of the sample sheet (`"Donor "`) and point the
config at it; the dry run stops with `CLEO-E003` and tells you what to fix ([CLEO-E003](ERRORS.md#e003)).

## Part 2 — a real run of the h5mu_qc entry point on synthetic data

`make_synthetic_h5mu_qc.py` writes one `.h5mu` with two samples (`batch` = S1 / S2), modalities `rna` and `atac` with the
same cells, raw counts in `layers['counts']` and peaks named `chr-start-end`. The cells carry three planted states, so
the embedding and SEACells have structure to find. It is not real data.

**Environments.** The data maker imports anndata, mudata, numpy and scipy, which the launch environment does not have.
Use the release environment that holds them, `workflow/envs/scanpy_embed.yaml` (anndata 0.11.4, mudata 0.3.10,
numpy 1.26.4, scipy 1.15.2, scanpy 1.11.5):

```bash
conda env create -n cleo-scanpy-embed -f workflow/envs/scanpy_embed.yaml     # once (Linux; conda, not mamba)
```

The Snakemake commands run in the launch environment with `--use-conda`, so Snakemake builds the `scanpy_embed` and
`seacells` environments itself. (Snakemake 8 needs Python >= 3.11 and `scanpy_embed` pins Python 3.10, so they cannot
share one environment.)

```bash
mkdir -p vignette_run/config
conda run -n cleo-scanpy-embed python .test/make_synthetic_h5mu_qc.py vignette_run/synthetic.h5mu 300 2500 3000 7
cp config/config.yaml vignette_run/config/config.yaml        # the full default config (the Snakefile reads config/config.yaml of the run folder)

cat > vignette_run/config/metadata.csv <<'CSV'
Sample_ID,Condition,Donor,Batch,Timepoint,Expected_Cells
donor1,Healthy,1,1,0,NA
donor2,Healthy,2,1,0,NA
CSV

cat > vignette_run/config/vignette.yaml <<'YML'
run_name: "vignette"
entry_point: h5mu_qc
inputs:
  raw: null
  h5mu_qc:
    file: synthetic.h5mu
    sample_column: batch
    sample_map: {S1: donor1, S2: donor2}
    rna_layer: counts
    atac_layer: counts
    atac_features: precounted_peaks
metacells:
  requested_metacells: 20          # the synthetic samples have 300 cells each
YML

snakemake -s workflow/Snakefile -d vignette_run metacells_all -n --configfile "$PWD/vignette_run/config/vignette.yaml"
snakemake -s workflow/Snakefile -d vignette_run metacells_all --cores 4 --use-conda --conda-frontend conda \
    --configfile "$PWD/vignette_run/config/vignette.yaml"
```

`-d vignette_run` makes Snakemake work in that folder: the Snakefile reads `vignette_run/config/config.yaml`, and
relative paths in the config are read from there. `-s` points at the Snakefile of the repository, and `--configfile`
merges the overlay over the default settings (an absolute path, because of `-d`).

**Without conda** (as `tests/h5mu_qc/test_e2e.py` does): use ONE Python >= 3.11 environment with Snakemake 8.20.5 and
the versions of `scanpy_embed.yaml` (scanpy 1.11.5, anndata 0.11.4, mudata 0.3.10, numpy 1.26.4, kneed 0.8.6,
python-igraph, leidenalg) plus SEACells 0.3.3 and palantir 1.4.5 (`seacells.yaml`). Activate it, run the data maker
with plain `python`, and leave out `--use-conda --conda-frontend conda` from the Snakemake commands.

What runs: `input_check_h5mu_qc` (the object is checked once: modalities, the same cells in both, whole-number counts,
the sample column and map, peak and gene names), `prep_split_h5mu_qc` (per sample: the gene QC, X = log1p CP10k, the
per-cell peak counts), `prep_embed_rna` (HVGs, PCA, elbow, kNN, UMAP, Leiden), `mc_assign_metacells` (SEACells),
`mc_aggregate_rna`, `mc_embed_metacells_rna`, `mc_aggregate_atac` (the per-cell peak counts summed per metacell) and
`mc_build_multiome`. CellBender, cell QC, SOLO, ArchR and peak calling are skipped with this entry point.

Look at:

```
vignette_run/output/results/00_inputs/global/h5mu_qc/h5mu_qc_check.tsv     # every check: PASS
vignette_run/output/results/00_inputs/global/h5mu_qc/peaks.bed             # the object's peak set
vignette_run/output/results/01_preprocessing/sample/donor1/rna/plots/      # embedding and elbow plots
vignette_run/output/results/02_metacells/sample/donor1/plots/              # SEACells convergence, sizes, assignments
vignette_run/output/results/02_metacells/sample/donor1/donor1.metacells.h5mu   # the metacell object
vignette_run/output/logs/02_metacells/sample/donor1/mc_aggregate_atac.log  # INPUT / PARAM / COUNT / OUTPUT lines
```

Each log starts with the rule and wildcards, then `INPUT`, `PARAM` and `COUNT` (`before -> after`) lines and the
outputs, as described in [code conventions](https://github.com/FunctionalGeneControl/Cleo/blob/main/CONVENTIONS.md#6-logging) §6. Then:

```bash
snakemake -s workflow/Snakefile -d vignette_run run_summary_all --forcerun report_run_summary --cores 1 \
    --use-conda --conda-frontend conda --configfile "$PWD/vignette_run/config/vignette.yaml"
```

writes `vignette_run/output/results/10_reports/run_summary/run_summary.html`, which follows both samples through every
stage that has run so far.

## Part 3 — from metacells to networks (with your resources)

With the resource files in `resources.cache_dir` (relative to the run folder; set an absolute path in the config to
share one cache), the same run folder continues with:

```bash
snakemake -s workflow/Snakefile -d vignette_run cleo_all -n --configfile "$PWD/vignette_run/config/vignette.yaml"
```

The synthetic peaks are not real enhancers, so the module 03 enhancer filter, the motif scan and the feature selection
are not meaningful on this object; use your own data for networks. [Output files and columns](OUTPUTS.md) describes what `cleo_all` and
`network_summary_all` write, and [Methods](METHODS.md) how it is computed.

## Part 4 — the HTML reports

A finished run ends with its reports (`reports.enabled: true`, the default); open
`<run folder>/output/results/10_reports/index.html` in a browser. To see them without a full run, build a small
synthetic FINISHED run (made-up numbers; modules 01-03 tables, module 05 networks, a module 12 table and logs) and
report on it with `reports.results_root`, which plans only the report jobs. The generator needs a Python with numpy,
pandas and pyarrow (e.g. the `figures_summary` environment) and `Rscript`:

```bash
mkdir -p vignette_reports/config
python tests/reports/make_synthetic_report_run.py "$PWD/vignette_reports/finished"
cp config/config.yaml vignette_reports/config/config.yaml
cp vignette_reports/finished/metadata.csv vignette_reports/config/metadata.csv
cat > vignette_reports/config/reports.yaml <<YML
run_name: "vignette_reports"
cleo: {group_by: Condition, comparisons: {pairs: rule, k_vs_rest: true}}
reports: {enabled: true, results_root: "$PWD/vignette_reports/finished/results"}
YML

snakemake -s workflow/Snakefile -d vignette_reports reports_all --cores 1 --use-conda --conda-frontend conda \
    --configfile "$PWD/vignette_reports/config/reports.yaml"
open vignette_reports/output/results/10_reports/index.html      # macOS; xdg-open on Linux
```

(Without conda, leave out `--use-conda --conda-frontend conda`; the launch Python then needs pandas and pyyaml.)
The run report links to the 4 group reports and 9 sample reports. Sections that need something this run does not have
(the module 13 figures, the module 04 prior table, module 12 tables of most groups) show a **Not found under the results root**
box with the setting that makes them. [Reports](REPORTS.md) explains every section.
