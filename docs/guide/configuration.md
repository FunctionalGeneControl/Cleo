# Configuration

Every setting of a run is one key of `config/config.yaml`. This page explains how the file is read and the settings
that shape a run; every key, with its default and allowed values, is in [Config keys](../CONFIG.md).

## How the config is read

- The Snakefile loads `config/config.yaml` of the folder Snakemake works in (the launch folder, or the folder given
  with `-d`). Extra files given with `--configfile my_config.yaml` are merged over it, nested keys included, so an
  overlay file needs to hold only your changes.
- Before any rule runs, the merged config is validated against `workflow/schemas/config.schema.yaml`
  (`workflow/rules/common/config.smk`). Unknown or misspelled keys are rejected, and a missing required key stops the
  run. A few blocks are filled with schema defaults when they are missing (`run_summary`, `metacell_fragments`,
  `prior.seed_sensitivity` and keys marked in the schema).
- Relative paths (`metadata`, `output_dir`, `inputs.*`, `resources.cache_dir`) are read from the folder Snakemake
  works in.
- Put a target name **before** `--configfile` (or end the file list with `--`): `--configfile` takes every following
  word as a config file.

```bash
snakemake -n --configfile my_config.yaml                 # dry run with an overlay
snakemake -n --configfile my_config.yaml -- cleo_all     # "--" ends the file list, then the target
```

## The blocks

| block | module | what it controls |
|---|---|---|
| `run_name`, `output_dir`, `metadata`, `organism`, `seed` | all | names and paths; `organism` is `hg38` only; `seed` (default 42) is the one seed of every script |
| `entry_point`, `inputs` | 00 | where the run starts ([Input data](inputs.md)) |
| `preprocessing`, `archr` | 01 | CellBender, RNA QC, SOLO, the RNA embedding, cell-type selection, ATAC QC and doublets |
| `peaks` | 02 | peak calling (`source: call`) or your own BED (`source: user`) |
| `metacells`, `metacell_fragments` | 02 | SEACells settings, the cells used for RNA metacells, ATAC coverage; optional fragment files |
| `features` | 03, 05 | variable genes and peaks (module 03) and the network feature budget (module 05) |
| `prior` | 04 | the general prior (`tissue_preset` or `source: user`), motif scan, TSS layer, extra TFs |
| `cleo` | 05 | grouping, calibration, ridge, fusion, calling, comparisons, prior arms |
| `network_summary` | 12 | the module 12 tables and network modules |
| `figures` | 13 | the summary figures (on by default; [Summary figures](../FIGURES.md)) |
| `reports`, `run_summary` | 10 | HTML reports (on by default; `results_root` to report on a finished run) and the run summary flags |
| `resources` | all | `cache_dir`, where the reference files live |

## The settings most runs change

| key | default | why you would change it |
|---|---|---|
| `entry_point`, `inputs.*` | `raw`, `data/rna`, `data/atac` | where your files are |
| `prior.tissue_preset` | none: you choose (CLEO-E416 if not set) | the general prior of your tissue: `monocyte`, `islet` (downloaded) or `skin` (your copy of the file); for other tissues `prior.source: user` with `prior.user_parquet` |
| `cleo.group_by` | levels `condition`, `replicate` | which samples are fused together (below) |
| `preprocessing.ambient_rna_removal` | `true` | `false` uses Cell Ranger's filtered matrix and skips CellBender (no GPU needed for that step) |
| `preprocessing.rna_qc.*` | see [Config keys](../CONFIG.md#preprocessing) | cell and gene filters, mitochondrial cut |
| `metacells.requested_metacells` | `150` | metacells per sample; lower it for small samples |
| `features.n_hvg`, `features.max_features` | `1000`, `250` | variable genes kept in module 03; the network size budget (TFs + target genes + enhancers) in module 05 |
| `cleo.arms.priors` | `[real, identity]` | the prior-informed and the data-only arm |

!!! note "Tissue presets in v0.1.0"
    `monocyte` and `islet` are downloaded from the Cleo resources record (md5-checked). `skin` needs your own copy of
    `General_Skin_PN_Sept2026.parquet` (it has a GeneHancer layer and is not redistributed). For any other tissue,
    build a prior and use `prior.source: user` ([Build your own prior](../manual/own_prior.md)).

The defaults of the statistical settings (`cleo.calibration`, `cleo.ridge`, `cleo.fusion`, `cleo.calling`) are the
settings the method was developed with; [Methods](../METHODS.md) explains each.

## Groups and levels

`cleo.group_by` decides which samples are fitted jointly (one fused ridge per group) and which groups are compared.
It is either one metadata column, or named **levels**, each a list of columns (`workflow/scripts/common/grouping.py`):

```yaml
cleo:
  group_by: Condition                      # one level, named after the column

cleo:
  group_by:                                # the default: two levels
    condition: [Condition]
    replicate: [Condition, Timepoint]
```

- The groups of a level are the distinct combinations of its columns. A group's **name** is the values joined by `_`;
  a later column is added only where it splits a group of the earlier columns (the first column always names the
  group). With the default levels and samples at Control / 0 h, Stimulated / 16 h and Stimulated / 65 h, the
  `condition` groups are `Control`, `Stimulated` and the `replicate` groups `Control`, `Stimulated_16`,
  `Stimulated_65`.
- A group with the **same samples** as a group of an earlier level is not fitted again; it is shared by both levels.
- Two different sample sets with the same name stop the run (CLEO-E006; e.g. values that contain `_`).
- Level names use letters, digits and `.` `_` `+` `-`; every column must exist in the sample sheet (CLEO-E005).
- A group with one sample gets a ridge-only network (`ridge_<sample>`): no fusion and no replication.

The groups and levels are printed as `[CLEO]` lines at the start of every `snakemake` command.

## Comparisons between groups

Comparisons are made **within** a level only, on the called networks (nothing is refitted). The reference is the
group(s) whose samples all have `Timepoint` 0; groups are ordered reference first, then by `Timepoint`, then by
`Condition`.

| key | default | meaning |
|---|---|---|
| `cleo.comparisons.pairs` | `rule` | `rule`: a pair is compared if one group is the Timepoint-0 reference, or the level has one column, or the two groups share the value of a level column; `all`: every pair |
| `cleo.comparisons.k_vs_rest` | `true` per level | edges called with the same sign in exactly a subset of the groups and in none of the rest |

The kept and dropped pairs, with the reason, are printed at the start of every `snakemake` command and written to
`comparison_pairs.tsv` ([Output files](../OUTPUTS.md#comparisons)).

## Prior arms and fits

`cleo.arms.priors` lists the prior arms fitted for every group: `real` (your prior, prior strength calibrated per
group), `identity` (data-only: target I, prior strength 0) and optionally `daie` (the data-driven target of
rags2ridges). `cleo.arms.single_sample: true` (default) also fits a single-sample ridge network for every sample, next
to the fused ones, which gives the per-donor fusion effect. Together these make the 2 x 2 table prior arm x fit
(`arms_summary.tsv`).

## Calling

| key | default | meaning |
|---|---|---|
| `cleo.calling.mode` | `perm_noprior` | permutation FDR against the no-prior null; `global_fdr` (fdrtool) and `local_p` remain available |
| `cleo.calling.network_fdr` | `0.15` | the FDR of each network, over all its pairs; it names the call folder (`perm0.15`) |
| `cleo.calling.n_perm` | `500` | shuffles of the null per network |
| `cleo.calling.block_null` | on, 500 shuffles, `downstream: false` | the supplementary block-null call of the direct-regulatory pairs |
| `cleo.calling.pagerank_damping` | `0.85` | PageRank on every called network |
| `cleo.consensus_min_samples` | `all` | an edge is in the consensus when called with the same sign in at least k samples: `all`, `majority` or a whole number |

## Reproducibility

`seed` (default 42) is the one seed of every script; derived seeds are listed in [Methods](../METHODS.md#randomness).
The GPU steps (CellBender, SOLO) are not bit-for-bit reproducible. Both profiles set `rerun-triggers: mtime`, so
editing the config does not by itself rerun finished jobs: delete the outputs you want redone, or use
`--forcerun <rule>`.
