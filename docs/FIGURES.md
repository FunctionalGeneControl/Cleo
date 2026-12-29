# Summary figures (module 13)

Module 13 draws summary figures of a **finished run** from its saved tables. It is **on by default** (one switch: `figures.enabled`); a figure whose inputs the run does not have (for example the module figures without a module table or module 12 modules, ego networks without nodes) is simply not planned.

- **Figures only.** Every number comes from the saved module 05 outputs under one network root
  (`figures.summary.network_root`; default `results/05_cleo`, i.e. `group/<group>/<arm>/{calibration,ridge,fusion,network,called/<call>/<network>}/`
  and `global/`). Nothing is refitted. Any folder with this layout can be used.
- **Generic.** No dataset, group, sample or gene is written in the code: group order, labels, colours, sample labels,
  the module table, highlight lists, sizes and the font are config keys of `figures.summary`.
- **Fail hard.** A missing file (CLEO-E590), a missing column or tables that disagree with each other (E591), unusable
  settings (E592), an unusable module table (E593), a failed internal check (E595),
  a Python package missing from the figures' environment (E596).
  Every script re-checks the run's tables against each other (for example the chosen alpha recomputed from the
  calibration tables = `prior_strength.yaml`; `n_called` = the number of edge rows).
- **Output.** Each figure writes `<name>.{pdf,svg,png}` (`style.formats`), the plotted values as `<name>_*.tsv` and a
  caption, into `results/13_figures/summary/<figure>/`. PDFs embed the configured font (Arial by default); a font that
  is not installed gives the warning CLEO-W594 and a fallback font (the figures are still made).

Rules: `workflow/rules/13_figures.smk` (`sfig_*`); scripts: `workflow/scripts/13_figures/summary/` (`sf_*.py`, two R
helpers). Every Python rule uses `workflow/envs/figures_summary.yaml` (the `scanpy_embed.yaml` pins + pyarrow, to read
module 05's feature matrices), the two R steps `workflow/envs/cleo.yaml` (data.table). `tests/summary_figures/check_rule_envs.py`
checks that each rule's env file pins every package its script imports.

## Running

```yaml
figures:
  enabled: true
  summary:
    enabled: true
    groups:                      # plotting order and look (empty = every group in metadata order, label = id)
      - {id: Control, label: Control, colour: "#8C8C8C"}
      - {id: Stimulated, label: Stimulated, colour: "#D55E00"}
```

```bash
snakemake summary_figures_all --profile profiles/local     # only the figures (needs a finished cleo_all)
```

With `figures.enabled: true` (the default), the figures are also part of the default target `all`
(`figures_targets()` in `workflow/rules/10_reports.smk`). With it off, no figure job is planned and the rest of the job
graph is unchanged.

A figure script can also be run by hand on any network root:

```bash
python workflow/scripts/13_figures/summary/sf_venn.py --config my_figures.yaml --root output/results/05_cleo --out venn/
```

(each `--config` file has a top-level `summary:` block; later files override earlier ones key by key).

## The figures

| figure | rule (script) | output folder under `results/13_figures/summary/` | plotted values |
|---|---|---|---|
| Prior strength (alpha) selection per group: CV objective over the grid, each sample's own best safe alpha, zoom, safety rule | `sfig_tuning_alpha` (`sf_tuning_alpha.py`) | `tuning_alpha/` | `alpha_selection_per_sample`, `_per_group`, `_own_best_per_sample`, `_one_sample_groups` |
| Ridge penalty (lambda_R) CV curve per sample, lambda_min marked | `sfig_tuning_lambda_ridge` (`sf_tuning_lambda_ridge.py`) | `tuning_lambda_ridge/` | `_per_sample`, `_curves`, one-sample-group tables |
| Fusion penalty (lambda_F): every value the optimiser tried + zoom around the chosen one | `sfig_fusion_cv_trace` (`sf_extract_cv_trace.R`, reads `fusion_fit.rds`) → `sfig_tuning_lambda_fusion` (`sf_tuning_lambda_fusion.py`) | `tuning_lambda_fusion_trace/`, `tuning_lambda_fusion/` | `_evaluated_points`, `_distinct_points` |
| Networks called with vs without the prior: prior pairs called (n and % of the prior) and non-prior edges, per per-sample network and fused average, both arms | `sfig_prior_with_without` (`sf_prior_with_without.py`) | `prior_with_without/` | `_table` |
| Venn of the fused average networks of 2-3 groups; optionally one group's single-sample networks + its fused average | `sfig_venn` (`sf_venn.py`) | `venn/` | `venn_fused_counts`, `venn_singles_vs_fused_counts` |
| Shared and group-specific edges touching each module's members (fused averages) | `sfig_module_edges` (`sf_module_edges.py`) | `module_edges/` | `module_edges_counts`, `_partial_not_shown` |
| The same with the partially shared edges drawn (3+ groups) | `sfig_module_pair_edges` (`sf_module_pair_edges.py`) | `module_pair_edges/` | `_counts`, `_any_counts`, `_patterns`, `_sign_differs` |
| Table S1: statistics of every single-sample and fused average network and their overlaps, as a vector table | `sfig_table_s1` (`sf_table_s1.py`) | `table_s1/` | `table_s1_network_summary` |
| PageRank movers: ranks among all nodes of each group's called network, a local robust noise band per pair of groups (loess of 1.4826 x MAD), slope chart (2+ groups) or 2-group scatter | `sfig_pagerank_noise` (`sf_pagerank_noise.R`) → `sfig_pagerank_movers` (`sf_pagerank_movers.py`) | `pagerank_noise/<name>/`, `pagerank_movers/<name>/` | `*_plotted` or `*_scatter_values`, `*_all_nodes` |
| Network wheels: one wheel per group's called network (modules on a circle) + the shared network | `sfig_network_wheels` (`sf_network_wheels.py`) | `network_wheels/<name>/` | `network_wheels_module_counts`, `_shared_counts` |
| Ego network of each listed node: one panel per group, every partner of the node in any group on a ring at fixed positions (faded when absent in that group), sign colours, prior pairs outlined, links among ring nodes underneath; optional note on one partner pair | `sfig_ego_network` (`sf_ego_network.py`; planned only when `ego.nodes` is set) | `ego_network/` | `<name>_edges` |
| Link strength of each listed node pair, sample by sample: every sample's fused pcor (filled = called in that sample's network) with its own cut-off, the group's fused average and its cut-off, "k/n" sample networks calling it; plus the raw co-variation of the two features in the feature matrix | `sfig_link_strength` (`sf_link_strength.py`; planned only when `link_strength.pairs` is set) | `link_strength/` | `<name>_link_strength`, `_per_sample`, `_raw_correlation_per_sample`, `_raw_correlation_per_group`, `_per_metacell_z` |
| Feature panel of each listed peak (accessibility, log1p CPM of the module 02 metacell ATAC counts) or gene (expression, log1p CP10k): metacell dots, sample means, median of the sample means, % open / % expressing per group; only the networks' own metacells | `sfig_feature_panel` (`sf_feature_panel.py`; planned only when `feature_panel.features` is set) | `feature_panel/` | `<name>_per_metacell`, `_per_sample_depth`, `_per_condition_summary` |

A group with one sample has no fusion: its tuning values are written to `*_one_sample_groups.tsv` and not plotted
(`tuning.plot_one_sample_groups`), and its ridge-only network `ridge_<sample>` is used as its per-sample network.

## Modules: your table, or the run's own module 12 modules

Without a module table the module figures use the pipeline's **own network modules**: the module 12 communities
(Leiden, `network_summary.communities`) of one network, by default the first plotted group with more than one sample,
its `average` network, the `with` prior arm and the figure call (`figures.summary.modules.from_group`,
`figures.summary.modules.network` choose another one). Rule `sfig_module_table` writes them as
`results/13_figures/summary/modules/module_table.tsv` (the same format as a user table, every feature listed,
`unassigned` outside a module) with a caption; the modules are labelled by their ids (`M1`, `M2`, ...) unless a
`modules.names` file is given. With `network_root` set, the module 12 folder next to it is read when it holds that
network's communities. **The paper's modules differ** from these (they were chosen across the groups and named by
hand); they come with the paper figure configs (`config/demo/paper_figures_*.yaml`, module tables in the demo data).

A user table always wins:

- `figures.summary.modules.table`: TSV with columns `node`, `module` (one row per node; `node` = a feature name exactly
  as in `results/05_cleo/global/features/selected_features.tsv`; module `unassigned`, or a node missing from the table,
  = no module).
- `figures.summary.modules.names` (optional): TSV with `module`, `name` [, `colour`, `text_colour`]; row order = the
  module order in the figures; labels are drawn as `S1: Name`.
- `figures.summary.modules.colours` (optional): module -> colour, overriding the names file.

The module figures (`module_edges`, `module_pair_edges`), the network wheels and the module colours of the PageRank
figure are planned when a module table is set or made from module 12.

**Group colours.** A group of `figures.summary.groups` without a `colour` gets the next colour of the Okabe-Ito palette
(colour-blind safe; black left out), in group order: #E69F00, #56B4E9, #009E73, #F0E442, #0072B2, #D55E00, #CC79A7.

## Highlight lists and labels

- `ego.nodes`: one ego figure per entry: `{node, name, label, key, marker, title, note_partner}` (a node name exactly as
  in `selected_features.tsv`; `note_partner` = a partner whose pair is noted per group); `ego.node_labels` = TSV `node`,
  `label` [, `marker`] for ring nodes (e.g. marked enhancers).
- `link_strength.pairs`: `{node_1, node_2, label_1, label_2, name}`; `link_strength.ylim` / `ytick_step` share one y
  scale between panels.
- `feature_panel.features`: `{feature, assay (atac | rna; default atac for a chr_start_end name), name, title}`. The panels
  read the module 02 metacell files (`feature_panel.atac_h5ad` / `rna_h5ad`, patterns with `{sample}`; default
  `results/02_metacells/sample/{sample}/{sample}.metacell_{atac,rna}.h5ad`) and stop with CLEO-E591 when those files do
  not belong to the run of the networks (their metacells must match the feature matrices).

- `pagerank_movers.highlight`: nodes coloured instead of all movers (others grey); `middle_labels`: nodes also labelled
  next to the middle column of a 3+ column slope chart; `node_labels`: a TSV `node`, `label` for display names.
- `sample_labels` (sample id -> shown label) wins over `sample_label_pattern` (a regex with one capture group applied to
  the sample ids); `sample_colours` sets per-sample colours (default: shades of the group colour, `groups[].shade_range`).
- `groups[].tag` names a group in TSV column names (default: the label without non-alphanumerics).

## Config keys

Every key is in `config/config.yaml` (block `figures`, with defaults and one-line comments) and in [Config keys](CONFIG.md)
(section `figures`). Main ones:

| key | default | meaning |
|---|---|---|
| `figures.enabled` | `true` | module 13 on / off: the one switch (`figures.summary.enabled` is deprecated; `false` there still turns the figures off) |
| `figures.summary.network_root` | `null` | folder with `group/<group>/<arm>/` and `global/`; `null` = `results/05_cleo` |
| `figures.summary.call` | `perm0.15` | the called-network folder `called/<call>/` |
| `figures.summary.arms` | `{with: real, without: identity}` | the prior-informed and the data-only arm |
| `figures.summary.groups` | `[]` | plotting order and look: `id`, `label`, `colour`, `text_colour`, `samples`, `tag`, `shade_range` |
| `figures.summary.style` | Arial, 16 / 14 pt, pdf + svg + png, 300 dpi | font (not installed: W594 and a fallback), sizes, formats |
| `figures.summary.modules` | `table: ""`, `names: ""` | the user-supplied module table and names |
| `figures.summary.<figure>.enabled` | `true` | per figure: `tuning`, `prior_with_without`, `venn`, `module_edges`, `module_pair_edges`, `table_s1`, `pagerank_movers`, `network_wheels`, `ego`, `link_strength`, `feature_panel` |
| `figures.summary.ego` | `nodes: []`, `network: average` | ego figures (planned only when `nodes` is set) |
| `figures.summary.link_strength` | `pairs: []`, `unit_word: sample`, 110 x 90 mm | link-strength panels (planned only when `pairs` is set) |
| `figures.summary.feature_panel` | `features: []`, `atac_h5ad` / `rna_h5ad: null` (= the module 02 files), 110 x 90 mm, `seed: 42` (jitter) | feature panels (planned only when `features` is set) |
| `figures.summary.pagerank_movers.noise` | `k: 41, band: 2, span: 0.5, sd_eval: at_nodes, neighbour_order: node` | the noise band of the movers |

## Notes

- **Font.** The figures use the configured font (default Arial) when it is installed where the rules run (matplotlib
  finds system fonts). If it is missing, each figure logs CLEO-W594 and uses Helvetica / Arial if one is installed,
  else DejaVu Sans (shipped with matplotlib); the run goes on.
- `pagerank_movers` and `network_wheels` draw one named variant each per run (`name`).
- `network_wheels.variant_seeds` marks nodes whose `selected_features.tsv` `set_role` is `variant_seed`; Cleo v0.1.0
  core does not write that column, so leave it `false`.
- Tests: `tests/summary_figures/` (`tests/README.md`).
