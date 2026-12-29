# Troubleshooting / FAQ

## Issues using Cleo?

If you have questions about using Cleo, please first check the searchable [Manual](INSTALL.md), the
[Troubleshooting](#my-run-stopped-where-do-i-start) page (every error and warning code has its own explanation and fix) and the
[preprint](https://doi.org/PREPRINT_DOI_TODO). You can also give your AI assistant the [Cleo assistant pack](downloads/assistant.md), so it can answer questions
about the pipeline, its settings and its error codes.

If you think the documentation, or a message from Cleo, is unclear, please post in
[GitHub Discussions](https://github.com/FunctionalGeneControl/Cleo/discussions) using the [Q&A](https://github.com/FunctionalGeneControl/Cleo/discussions/categories/q-a) category. If a feature you need is missing and you
have already searched the Manual and the [Roadmap](https://github.com/FunctionalGeneControl/Cleo/blob/main/ROADMAP.md), post it in GitHub Discussions under
[Ideas](https://github.com/FunctionalGeneControl/Cleo/discussions/categories/ideas). If you have found a bug, please open a [GitHub issue](https://github.com/FunctionalGeneControl/Cleo/issues) with your config, the
error code and the log file.

If none of these help, email us at [sa23@ic.ac.uk](mailto:sa23@ic.ac.uk). We will do our best to answer questions
not already covered in the documentation.


## My run stopped. Where do I start?

Every deliberate stop prints a coded message in the job's log and on the console:

```
[CLEO-E211] <what went wrong>
  Detail : <the sample and the numbers involved>
  Fix    : <what to do>
  Docs   : docs/ERRORS.md#e211
```

Read the `Detail` and `Fix` lines first; every code is explained in [Error and warning codes](ERRORS.md). A job that
failed without a `CLEO-` code (for example out of memory or time on a cluster) shows the reason in its log under
`<output_dir>/logs/` and in the scheduler's log. `snakemake --profile profiles/local run_summary_all --forcerun report_run_summary` lists every
code found in the logs of the run.

## The dry run already fails

- **An unknown key or a wrong type:** the config is validated against `workflow/schemas/config.schema.yaml` and
  unknown keys are rejected. Check the spelling against [Config keys](CONFIG.md). A config written for a development
  version before v0.1.0 may still have removed blocks ([Changelog](changelog.md), "Migrating a config").
- **A `CLEO-E00x` code:** the sample sheet ([Input data and metadata](guide/inputs.md#the-sample-sheet)).
- **`CLEO-E010`:** the entry point has no input location (e.g. `entry_point: raw` but `inputs.raw` is `null`).
- **`CLEO-E101`:** a raw input file does not exist where Cleo looks for it: `<folder>/<Sample_ID>_<suffix>` or the
  path in the sample sheet ([Input data](guide/inputs.md#entry-point-raw-the-full-pipeline)). The Detail line names
  the sample and the path. (The example sheet `config/metadata.example.csv` names samples whose files you do not
  have: replace its rows with your own samples.)
- **`CLEO-E809` or `CLEO-E807` in a demo or paper run:** no source for the demo data or for the reference files,
  usually because Zenodo cannot be reached (offline, or a cluster without internet): set both `demo_data.base_url`
  and `resources.base_url`
  ([Use a local or mirrored copy of the Zenodo records](tutorials/recreate_paper_figures.md#use-a-local-or-mirrored-copy-of-the-zenodo-records)).

## A resource file cannot be downloaded (CLEO-E807 or CLEO-E801)

`resources_download` fetches the reference files. CLEO-E807: the URL could not be read (no network, or Zenodo
cannot be reached); set `resources.base_url` to a reachable copy (a mirror, or
`file:///folder` with the files; example in
[Use a local or mirrored copy of the Zenodo records](tutorials/recreate_paper_figures.md#use-a-local-or-mirrored-copy-of-the-zenodo-records))
or copy the file into `resources.cache_dir`. CLEO-E801: the file arrived but its md5
is not the manifest's; nothing was kept ([Install, section 5](INSTALL.md#5-resource-files)).

## A download fails with an HTTP timeout or 5xx error (CLEO-E807 or CLEO-E810)

An HTTP timeout or 5xx error (e.g. `HTTP Error 504: Gateway Time-out`) means Zenodo was briefly busy: run the same
command again. For CLEO-E807, files already downloaded are kept and only the missing ones are fetched; for CLEO-E810
(demo data), nothing partial was kept, so the download starts afresh. Cleo does not retry on its own.

## A step stops with CLEO-E014

The step is a placeholder in v0.1.0. The usual cases:


## I have no GPU

CellBender (`prep_remove_ambient_rna`) needs a CUDA GPU; `preprocessing.ambient_rna_removal: false` uses Cell
Ranger's filtered matrix instead. SOLO (`prep_remove_rna_doublets`) needs a GPU by default
(`preprocessing.rna_doublets.require_gpu: true`: it stops with CLEO-E804 when none is visible);
`require_gpu: false` uses a GPU if one is visible and the CPU otherwise (slower). With `profiles/local`, set
`resources: gpu=` to the number of GPUs you have. With entry point `h5mu_qc` neither step runs.

## I changed the config but nothing is rerun

Both profiles use `rerun-triggers: mtime`: only newer input files make a job rerun, not edited parameters, code or
environments. Delete the outputs of the step you want redone, or use `--forcerun <rule>` (that rule and everything
downstream of it is redone). `snakemake -n -r` shows why each planned job would run.

## Why does a feature have no edges?

A feature in `selected_features.tsv` can end up with degree 0 in a called network (`pagerank.tsv`, column `degree`).
This is a result, not an error. In order of how often it happens:

1. **None of its partial correlations passes the network's cut-off.** The call is a threshold on $\lvert\rho\rvert$
   (`cutoff_abs_pcor` in `summary.tsv`). Look the feature up in `pairs_q.tsv.gz` of the same network: it lists every
   pair with its `pcor`, `q_perm` and `called`, so you can see how far its strongest pair is from the cut.
2. **Partial correlations are conditional on every other feature.** A gene that is strongly correlated with an
   enhancer can still have a small partial correlation with it when a third feature (for example another enhancer or
   a TF) explains the same variation.
3. **The network is small or empty for that sample.** Samples with few metacells have less power; compare
   `n_called` across networks in `calling_summary.tsv`. An empty network is still written (the empty-table line, see
   [Outputs](guide/outputs.md#reading-the-tables)).
4. **The prior floor removed it.** A called prior pair whose $\lvert\rho\rvert$ is not above the built-in prior pcor
   is removed (`n_floored` in `summary.tsv`, CLEO-W511).
5. **It is in one arm or network but not another.** Check the same feature in the other prior arm (`real` vs
   `identity`) and in the fused, single-sample and average networks.

A feature that is **not in `selected_features.tsv` at all** was not selected: it was not a variable gene or
enhancer-like peak of module 03, was not detected in every sample, its enhancer was further than
`features.window_bp` from every target TSS or within `features.min_tss_dist_bp` of a TSS, or the budget
`features.max_features` was reached ([Methods](METHODS.md#feature-selection-and-matrices-module-05)). To keep a gene,
add it to `features.force_include` (it must be detected in every sample, else CLEO-E403).

## My own prior stops with CLEO-E407

The general prior file is not in the expected format: every row must link one region `chr-start-end` to one gene or
TF, columns `node_1`, `node_2`, `method`. Run `python tools/check_prior.py <file>` (the same checks, with the first bad
row) and see [Build your own prior](manual/own_prior.md#3-the-file-format).

## An output table is empty: is that a warning?

A table that can have no rows is still written when its step ran; its first line is
`# CLEO: this step ran; 0 rows passed (<reason>)`, then the header ([Output files](OUTPUTS.md)). Only some empty
results are also flagged with a coded warning in the log and the run report:

| empty result | coded warning |
|---|---|
| a called network with no edge (`called/<call>/<network>/called_edges.tsv.gz`) | [CLEO-W512](ERRORS.md#w512) |
| the paths table of a network (`paths.tsv.gz`) with no path | none (the marker line only) |
| the paths table cut at `cleo.calling.max_paths` (not empty, but incomplete) | [CLEO-W513](ERRORS.md#w513) |
| `k_vs_rest_*` comparison tables with no edge in a pattern | none (the marker line only) |

A network that was not built because the prior floor failed (only with `calling.mode: global_fdr` / `local_p`) is a
stub whose first line starts `# CLEO WARNING W561` ([CLEO-W561](ERRORS.md#w561)).

## What does q ≤ 0.15 mean?

Each network is called at one false discovery rate over all its pairs (`cleo.calling.network_fdr`, default 0.15). The
called network is the largest set of strongest pairs for which the expected number of pairs as strong under the
**no-prior permutation null**, divided by the number of real pairs called, is at most 0.15
([Methods](METHODS.md#calling-permutation-fdr-against-the-no-prior-null)). Put simply: of the edges in a called
network, about 15 % or fewer are expected to be as strong as edges in data without any dependence between features,
fitted without the prior.

- It is a property of the **network**, not a p-value of one edge. `q_perm` of an edge is the lowest FDR at which that
  edge would be called.
- The null is fitted **without** the prior, with the same penalties as the real fit, so the prior cannot make an edge
  look significant by itself; the calibration's safety rule and the prior floor add to that.
- For a consensus, `q_perm` is the k-th smallest member q of its sign, and its `realised_fdr` is the highest member
  value: "every member network was called at an estimated FDR at or below this".
- The value names the call folder: `called/perm0.15/`. Changing `network_fdr` gives a new folder next to the old one.

## Single-sample, fused, average or consensus: which network should I use?

They answer different questions ([Methods](METHODS.md#sample-level-and-fused-networks)):

| question | network |
|---|---|
| what is the network of a group (one value per pair)? | `average` (the mean of the fused per-sample partial correlations) |
| which edges does every sample (or k samples) of a group show with the same sign? | `consensus` |
| what is each sample's network, using the group to stabilise it? | `fused_<sample>` |
| what does one sample show on its own; does an edge replicate between samples? | `single_<sample>` |
| a group with one sample | `ridge_<sample>` |

The between-group comparisons give the per-donor view (the Jaccard of the single-sample networks of each donor of one
group against each donor of the other; the headline, because it does not depend on group size) and the fused average
/ consensus views side by side (`comparisons_summary.tsv`). The per-donor fusion effect
(`comparison/fusion_effect.tsv`, module 12 `value_of_fusion/`) shows how much fusion changes each sample's network.
The chosen fusion penalty itself tells you how similar the samples of a group are: a large $\lambda_F$ means the data
supported pulling them close together.

## The prior strength chosen is 0

`prior_strength.yaml` has `a: 0` when no larger value is both safe in every sample of the group and better on held-out
data. The log of `cleo_choose_prior_strength` says which: "held-out prediction is best WITHOUT the prior" or the safe
set. The `real` arm then equals the data-only arm for that group. Look at `calibration_summary.tsv` (mean CV loss and
`safe_all_samples` per value of a), or at the `tuning_alpha` summary figure.

## The summary figures are not made, or look off

- **Not planned at all:** `figures.enabled` must be `true` (the default; an old `figures.summary.enabled: false` also
  turns them off); `snakemake summary_figures_all --profile profiles/local` draws them after a finished `cleo_all`.
- **Some figures are missing:** the module figures (`module_edges`, `module_pair_edges`), the network wheels and the
  module colours of the PageRank figure are planned only when `figures.summary.modules.table` is set; ego networks,
  link strength and feature panels only when their lists (`ego.nodes`, `link_strength.pairs`,
  `feature_panel.features`) are set. Each figure can also be switched off with `figures.summary.<figure>.enabled`.
- **Groups in the wrong order, wrong labels or colours:** set `figures.summary.groups` (`id`, `label`, `colour`, in
  plotting order); empty means every group in metadata order with its id as label.
- **A one-sample group is missing from the tuning figures:** it has no fusion; its values are written to
  `*_one_sample_groups.tsv` (`tuning.plot_one_sample_groups`).
- **CLEO-W594:** the configured font (default Arial) is not installed where the rules run; the figures were drawn with
  a fallback font (named in the warning). Install Arial for the approved look and rerun `summary_figures_all`.
- **CLEO-E591 from a feature panel:** the metacell files given do not belong to the run of the networks.
- **Figures from an older run:** the figures read `figures.summary.network_root` (default `results/05_cleo`) and the
  call `figures.summary.call`; check that they point to the run you mean.

Details: [Summary figures](FIGURES.md).

## How do I choose the highlight lists for the figures?

The highlight lists (`ego.nodes`, `link_strength.pairs`, `feature_panel.features`, `pagerank_movers.highlight`) only
decide what is drawn; they change no number. Some practical points:

- Use node names **exactly** as in `results/05_cleo/global/features/selected_features.tsv` (genes as symbols, enhancers
  as their region name). In `ego.nodes` and `link_strength.pairs`, a name that is not a selected feature stops the
  figure with CLEO-E592.
- Pick from the run's own tables, and write down the rule you used, so that the choice can be reported: for example
  the top PageRank movers between two groups (`pagerank_all.tsv.gz`, or the `pagerank_movers` figure without a
  highlight list first), the edges called in one group only (`k_vs_rest_edges.tsv.gz`, `between_group_edges.tsv.gz`),
  or the TFs of a module (`communities_membership.tsv`).
- Keep lists short (a few nodes or pairs per figure) and give display labels with `label` / `node_labels` rather than
  renaming features.
- For an enhancer, a feature panel (accessibility per metacell and sample) next to its link-strength panel shows
  whether a difference in an edge goes with a difference in accessibility.
- Network modules for the module figures are **your** input (`figures.summary.modules.table`): Cleo v0.1.0 does not
  pick them for the figures. You can start from the module 12 communities and name them.

## The reports: where they are, and why a report stops

The default target ends with the HTML reports (`reports.enabled: true`, the default): open
`results/10_reports/index.html`, which links to one report per group and per sample. `snakemake reports_all ...`
rebuilds only the reports; set `reports.enabled: false` to leave them out of the default target. A report stops with
[CLEO-E015](ERRORS.md#e015) when a module 05 file it needs is missing (run `cleo_all` first, or point
`reports.results_root` at the results folder of a finished run) and with [CLEO-E016](ERRORS.md#e016) when a table lacks
a column. Optional parts that are missing show a note in the page instead. See [Reports](REPORTS.md).

## Conda environment creation fails

- Use `conda-frontend: conda` (both profiles do; without a profile add `--use-conda --conda-frontend conda`):
  mamba 2.x breaks environment creation with Snakemake 8.20.5. With `--use-conda` but without
  `--conda-frontend conda`, Snakemake 8.20.5 stops at once with
  `CreateCondaEnvironmentException: The 'mamba' command is not available`. Without `--use-conda` (and without a
  profile) no environments are built at all, and the steps fail later in your own Python / R.
- **Snakemake warns `Your conda installation is not configured to use strict channel priorities`:** safe to ignore
  for Cleo. Its environments were built and tested with conda's default (flexible) priority; you do not need to
  change the setting ([Install, section 3](INSTALL.md#3-the-rule-environments-conda)).
- **The first run seems stuck at `Creating conda environment ...`:** building the environments takes a while (for
  the demo about 35 min and 5 GB, with little output); it is not stuck ([Install, section 3](INSTALL.md#3-the-rule-environments-conda)).
- `cleo.yaml` needs internet once for its post-deploy step (rags2ridges, gRbase from CRAN).
- `archr.yaml` and `solo.yaml` are Linux-only; on macOS only the steps that do not need them can run.
- `figures_summary.yaml` was not yet dry-solved for linux-64 when v0.1.0 was made; if it does not solve on your
  system, report it.
