# Start from your own data

Most projects already have QC'd cells, metacells or a prior from earlier work. Cleo can start from them: you give the
files of one stage, and Cleo runs everything after it. This page lists every way in, what you provide, how it is
checked and a worked example for each. Start with a dry run (`snakemake -n`): it lists the jobs and stops early, with
a coded error, when a file is not what Cleo expects.

| you have | start with | Cleo runs |
|---|---|---|
| Cell Ranger ARC output (`.h5` matrices + ATAC fragments) per sample | `entry_point: raw` ([Quickstart](../QUICKSTART.md)) | everything |
| one MuData `.h5mu` of QC'd cells (RNA + ATAC counts of the same cells) | `entry_point: h5mu_qc` (section 1) | embedding, metacells, features, prior, networks |
| feature matrices per sample + a feature table + a prior edge list | `entry_point: matrices` (section 2) | the networks and everything after them |
| your own prior knowledge (any links between TFs, enhancers and genes) | `prior.source: user` (section 3) | used with any entry point that runs module 04 |
| genes that must be in every network | `features.force_include` (section 4) | |
| only part of the pipeline | a stage target (section 5) | up to that stage |
| a finished run whose later steps you want to redo | `--forcerun <rule>` (section 6) | that step and everything after it |

## 1. Your QC'd cells (`entry_point: h5mu_qc`)

**You provide** one multi-sample MuData file with modalities `rna` and `atac` holding the same cells (any order), raw
counts in a layer of each (whole numbers >= 0), an obs column that names each cell's sample, and peaks named
`chr-start-end` (also `chr_start_end` or `chr:start-end`), plus the usual sample sheet (one row per sample;
`Expected_Cells` can be `NA`).

```yaml
entry_point: h5mu_qc
inputs:
  raw: null
  h5mu_qc:
    file: data/my_cells.h5mu
    sample_column: batch                 # obs column with each cell's sample
    sample_map: {S1: donor1, S2: donor2} # value -> Sample_ID of the sample sheet (null = the values are the IDs)
    rna_layer: counts
    atac_layer: counts
    atac_features: precounted_peaks      # the per-cell peak counts are the ATAC input
```

**Checked** before anything heavy runs (rule `input_check_h5mu_qc`): CLEO-E110 to E118 (modalities, layers, whole
counts, the sample column, samples = sample sheet, readable peak names); every check is listed on
[Input data and metadata](../guide/inputs.md#entry-point-h5mu_qc-one-object-of-qcd-cells). The cells are used as they are (the
gene QC of the raw route is applied); Cleo makes its own embedding and SEACells metacells and sums the peak counts
per metacell. Options that need fragments or ArchR stop with CLEO-E013 (`peaks.source: user`, cell-type selection).

## 2. Your feature matrices (`entry_point: matrices`)

**You provide**, per sample, a metacells x features matrix as parquet (first column `metacell`, then one numeric
column per feature), one feature table (columns `feature` and `type` = `TF`, `HVG` or `Enhancer`; enhancers named
`chr_start_end`) and, for the prior-informed networks, a prior edge list (columns `node_1`, `node_2`, optional
`sources`). `values: zscored` = already centred and scaled within each sample (a Cleo run's own
`feature_matrix.parquet`); `values: log1p` = log1p-normalised values that Cleo centres and scales itself.

```yaml
entry_point: matrices
inputs:
  raw: null
  matrices:
    dir: my_matrices                     # my_matrices/<Sample_ID>.feature_matrix.parquet
    values: log1p
    features: my_features.tsv
    prior_edges: my_prior_edges.tsv      # null = no prior: then cleo.arms.priors: [identity]
```

**Checked** by `input_check_matrices` before any fit (CLEO-E120 to E123; the table of checks is on
[Input data and metadata](../guide/inputs.md#entry-point-matrices-start-at-the-network-fit)). **Worked example:** the demo data
record is exactly this ([Recreate our paper figures](../tutorials/recreate_paper_figures.md)); a small Python sketch
that writes the three files from your own objects:

```python
import pandas as pd
feats = pd.DataFrame({"feature": ["TF1", "GENE1", "chr1_1000_1500"], "type": ["TF", "HVG", "Enhancer"]})
feats.to_csv("my_features.tsv", sep="\t", index=False)
for sample, X in my_log1p_matrices.items():          # X: DataFrame, rows = metacells, columns = feats.feature
    X.reset_index(names="metacell").to_parquet(f"my_matrices/{sample}.feature_matrix.parquet", index=False)
pd.DataFrame({"node_1": ["TF1"], "node_2": ["chr1_1000_1500"], "sources": ["my_ChIP"]}) \
  .to_csv("my_prior_edges.tsv", sep="\t", index=False)
```

## 3. Your own prior knowledge (`prior.source: user`)

Any knowledge that links two kinds of features can be used: TF binding (ChIP-seq, motifs), enhancer-gene contacts
(PCHi-C, Hi-C, ABC scores, eQTLs), or your own curated links. Give it as one parquet file with `node_1`, `node_2`,
`method`, every row one region `chr-start-end` and one gene or TF; Cleo maps the regions onto your peaks and adds its
own motif and TSS layers. Check the file first with `python tools/check_prior.py my_prior.parquet`. The full guide,
with the builder script and a worked example, is [Build your own prior](own_prior.md). With `entry_point: matrices`
give the pairs directly as the prior edge list (section 2).

```yaml
prior:
  source: user
  user_parquet: my_prior.parquet
```

## 4. Genes that must be in every network (`features.force_include`)

```yaml
features:
  force_include: [INS, GCG]             # kept by module 03 and by the network feature selection
```

Each gene must be detected in every sample (else CLEO-E403).

## 5. Only part of the pipeline (stage targets)

Put a stage target at the end of the command: `snakemake --profile profiles/local features_all` (up to module 03), `prior_all` (04),
`cleo_all` (the networks), `network_summary_all`, `summary_figures_all`, `reports_all`. The full list is on
[Quickstart, stage targets](../QUICKSTART.md#stage-targets). `reports.results_root` makes reports of a finished run
elsewhere ([Reports](../REPORTS.md)).

## 6. Redo a step of a finished run

The profiles rerun a job only when an input file is newer (`rerun-triggers: mtime`): an edited setting alone reruns
nothing. Use `snakemake --profile profiles/local --forcerun <rule>` to redo that rule and everything after it, e.g.
`--forcerun cleo_fit_fusion` to refit the fused networks and redo every step after them. Settings that change an
output name (e.g. `cleo.calling.network_fdr`, which names the call folder `perm<fdr>`) make new jobs by themselves;
the prior-strength calibration also uses the FDR, so redo it too (`--forcerun cleo_calibrate_prior`).
`snakemake -n -r` shows why each job would run. Do not use `--forceall` / `-R` on the preprocessing steps (module 01):
it would redo the GPU steps.
