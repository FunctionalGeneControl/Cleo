# Reports (module 10)

Cleo writes three kinds of HTML report at the end of a run (`reports.enabled: true`, the default):

```
<output_dir>/results/10_reports/index.html                          the run report (landing page)
<output_dir>/results/10_reports/group/<group>/<group>_report.html    one per group (every grouping level)
<output_dir>/results/10_reports/sample/<sample>/<sample>_report.html one per sample
```

Each page is **one self-contained file**: the CSS is inline, images are embedded (base64 PNG), there is no
JavaScript and nothing is loaded from the internet, so a page can be e-mailed or opened offline. Font: Arial /
Helvetica (sans-serif fallback). The pages follow the system's light or dark mode; the
System / Light / Dark switch in the page header changes it without any script (CSS only: the choice is not kept from
one page to the next, and a browser without CSS `:has()` shows the light version).

**Reports only.** Every number is read from a table the pipeline already wrote; nothing is refitted or re-tested.
Each section names its source file, and the end of each page lists every file read. Values are rounded for display
only (whole numbers with thousands separators, other numbers to four significant digits).

The run summary page (`results/10_reports/run_summary/run_summary.html`, target `run_summary_all`) is a separate,
earlier page that follows the samples through modules 01-03 from the logs; the reports reuse its log parser.

## Running

| what | command |
|---|---|
| with the run (default) | `snakemake ...` (the default target builds the reports after every other output) |
| the reports only | `snakemake reports_all ...` |
| on a finished run elsewhere | set `reports.results_root: <that run's results folder>` and run `snakemake reports_all ...` |

With `reports.results_root` the report rules declare no upstream inputs, so Snakemake plans only the report jobs (no
upstream step and no module 13 figure job, even with figures on); the scripts check the files themselves. The figures
shown are then the finished run's own `13_figures/summary/` (when it has one), and the run's logs are read from the
`logs/` folder next to that results folder when it is there. The reports are written into this run's
`results/10_reports/`; the finished run is only read.

**Figures.** A figure PNG up to `reports.max_embed_mb` (default 2 MB) is embedded; a larger one (e.g. a big network
wheel) is copied to `results/10_reports/linked_figures/` and linked by a path relative to the page, with a note, so
the pages stay small and the `10_reports/` folder can be moved or shared as a whole. Each caption is the figure's own
`<name>_caption.txt`. The group pages show that group's figures (the tuning figures, its network wheel, the ego
network, link strength and feature panels).

**Sample names.** Every page shows a sample by its display name with the ID after it in small grey, e.g.
GM_16h_B1 (id): from `figures.summary.sample_labels` / `sample_label_pattern` when set (so figures and reports
agree), else from `reports.sample_labels` (sample ID -> name); without labels the IDs are shown.

Settings ([Config keys](CONFIG.md)): `reports.enabled`, `reports.results_root` (default `null` = this run's results),
`reports.top_pagerank` (nodes per network in the PageRank tables, default 10), `reports.max_embed_mb` (largest
embedded PNG, default 2), `reports.sample_labels`.

**Before you share a report.** The run report shows the full config of the run, as given: paths you set (input
folders, `resources.base_url`, `demo_data.base_url`, e.g. a `file:///...` mirror) appear in it as you wrote them.

## What each report contains

### Run report (`index.html`)

| section | source |
|---|---|
| How to read this report | — |
| Group and sample reports: a link to every report, the grouping levels | the config + sample sheet |
| Input and QC summary: every sample through every stage (cells kept, doublets, ATAC QC, metacells, detection) and the plain-language flags | the rule logs (the run summary's parser, thresholds `run_summary.flags`) |
| Metacells per sample | the `mc_build_multiome` log; otherwise `05_cleo/.../sample_network/<sample>/network_summary.tsv` (`n_metacells`) |
| Selected features: TF / HVG / enhancer counts, forced features, the full table | `05_cleo/global/features/selected_features.tsv` |
| The prior: pairs among the network features by source, by source combination and by node types; module 04 rows by method | `05_cleo/global/prior/real/prior_edges.tsv`; `04_prior/global/prior_network.data.tsv.gz` |
| Hyperparameters: chosen a per group and prior arm, lambda_F per group, lambda_R per sample; the module 13 tuning figures | `calibration/prior_strength.yaml`, `fusion/fusion_cv.tsv`, `ridge/<sample>.ridge.tsv`; `13_figures/summary/tuning_*` |
| Networks: every network of every group (edges, cut-off, prior-supported edges, edge classes, estimated FDR) | `called/<call>/calling_summary.tsv` |
| PageRank top nodes of each group's group-level network | `called/<call>/pagerank_all.tsv.gz` |
| Summary figures (module 13) | `13_figures/summary/<figure>/*.png` + captions |
| Warnings and errors in the logs; networks not built (prior floor) | the rule logs; `05_cleo/global/WARNINGS_prior_floor.tsv` |
| Software versions: Cleo version, code commit, Snakemake, the report job's Python / pandas, the pinned versions of every rule environment | `CITATION.cff`, git, `workflow/envs/*.yaml` |
| Key settings and the full config (with the schema defaults) | the config |

### Group report (`group/<group>/<group>_report.html`)

| section | source (under `05_cleo/group/<group>/` unless noted) |
|---|---|
| The group: grouping level, samples (links), fused or single sample, prior arms, call | `05_cleo/global/grouping/grouping_levels.tsv` |
| Hyperparameters: per prior arm the chosen a, target, choice rule, safety mode, the safe a values, the smallest edge cut and the built-in prior pcor at the chosen a; lambda_F; lambda_R per sample | `<arm>/calibration/prior_strength.yaml`, `<arm>/fusion/fusion_cv.tsv`, `<arm>/ridge/<sample>.ridge.tsv` |
| Networks: one row per network (single-sample, fused per sample, fused average, consensus, or a one-sample group's ridge network) with edges, cut-off, prior-supported edges, edge classes, estimated FDR; edges by type | `<arm>/called/<call>/calling_summary.tsv` |
| The 2 x 2 arms: edges of every network per prior arm x fit (a one-sample group: its single-sample fits only) | `comparison/arms_summary.tsv` |
| Fusion effect per donor: fused vs single-sample network (gained, lost, Jaccard, prior pairs gained, held-out loss gain) | `12_network_summary/group/<group>/<arm>/value_of_fusion/summary.tsv`, else `<arm>/comparison/fusion_effect.tsv` |
| Prior effect: real prior vs data-only for every network (shared, only-real, only-data-only, Jaccard, prior pairs called, prior enrichment); per sample, the paired bootstrap summary | `12_network_summary/group/<group>/value_of_prior/summary.tsv` (else the prior enrichment rows of `arms_summary.tsv`); `12_network_summary/group/<group>/prior_effect_sample/<sample>/summary.tsv` |
| Edge overlap between samples: edges shared by the separately fitted networks of every pair of samples, and the overlap expected by chance | `<arm>/network/replication.tsv` |
| PageRank top nodes of every network | `<arm>/called/<call>/pagerank_all.tsv.gz` |
| Network modules: modules per network as `M1: NAME (nodes)` | `12_network_summary/group/<group>/<arm>/communities/communities_{summary,modules}.tsv` |
| Figures (module 13, when made): the tuning figures (one panel per group), the group's network wheel, the ego network, link strength and feature panels | `13_figures/summary/` |

### Sample report (`sample/<sample>/<sample>_report.html`)

| section | source |
|---|---|
| The sample: its metadata row and groups (links) | the sample sheet |
| QC: cells kept at each step (CellBender, RNA QC, SOLO, ATAC QC, ArchR doublets, metacells, detection), flags, coded warnings of its logs | the rule logs (run summary parser) |
| RNA QC part 1 metrics (entry point `raw`) | `01_preprocessing/sample/<sample>/rna/<sample>.qc_metrics.tsv` |
| Metacells: number, cells assigned, cells per metacell (min, quartiles, max) | `02_metacells/sample/<sample>/<sample>.metacell_assignments.tsv` |
| Variable genes and peaks: ranked, passing detection, the sample's own top list | `03_features/sample/<sample>/<sample>.{gene,peak}_ranks.tsv` |
| Networks of this sample in every group, prior arm and call | `called/<call>/calling_summary.tsv`, `sample_network/<sample>/network_summary.tsv` |

## How to read a report

- **Network names.** `single_<sample>`: the sample alone; `fused_<sample>`: that sample within the fused fit of its
  group; `average`: the mean of the fused partial correlations; `consensus`: edges called with the same sign in enough
  fused members (`cleo.consensus_min_samples`); `ridge_<sample>`: the network of a one-sample group.
- **Prior arms.** `real`: fitted with the prior (strength a); `identity`: data only (a = 0).
- **edges** are the pairs called at the network FDR of the call (`cleo.calling.network_fdr`); **cut-off |pcor|** is
  the weakest called partial correlation; **prior-supported** edges are called pairs that are in the arm's prior.
  In the data-only arm prior-supported edges are shown as a dash (it has no prior); the real-prior pairs its networks
  call are in the Prior effect table. Edge classes: direct regulatory = enhancer-gene + enhancer-TF; indirect regulatory = TF-gene, gene-gene, TF-TF;
  co-accessibility = enhancer-enhancer.
- **Counts are descriptive.** With few donors per group, compare groups through per-donor agreement (the fusion effect,
  the edge overlap between samples, the consensus network) rather than as tests; the reports show no test statistics.
- **Flags** (QC) are prompts to look, not verdicts; their thresholds are `run_summary.flags`.
- Hover a column header for its meaning where a tooltip is given.

## Missing inputs

| case | what happens |
|---|---|
| an **optional** input is not there (module 01-04 tables, module 12 tables, the module 13 figures, the logs) | the section shows a **Not produced in this run** box (with `reports.results_root`: **Not found under the results root**) with the setting or target that makes it (e.g. "Set `figures.enabled: true` and `figures.summary.enabled: true`") |
| a **required** module 05 file is missing or empty (per group and prior arm: `calibration/prior_strength.yaml`, `network/network_summary.tsv`, `ridge/<sample>.ridge.tsv`, `fusion/fusion_cv.tsv` for fused groups, `called/<call>/calling_summary.tsv` and `pagerank_all.tsv.gz`; `global/features/selected_features.tsv`; `global/prior/real/prior_edges.tsv` with a real-prior arm) | the report stops with **CLEO-E015** naming the file |
| a table cannot be read or lacks a column the report needs | the report stops with **CLEO-E016** naming the file and the column |

See [Error and warning codes](ERRORS.md) for the codes.
