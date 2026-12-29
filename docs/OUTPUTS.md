# Outputs

Everything is written under `output_dir` (default `output/`):

```
<output_dir>/results/<NN_module>/<level>/<id>/<file>
<output_dir>/logs/<NN_module>/<level>/<id>/<rule>.log        (the same layout as results/)
<output_dir>/benchmarks/<NN_module>/<level>/<id>/<rule>.tsv  (run time and memory of each job)
level = global | sample/<sample> | group/<group>[/<prior>]
```

`<sample>` = a `Sample_ID`; `<group>` = a group of `cleo.group_by`; `<prior>` = a prior arm of `cleo.arms.priors`
(`real` = prior-informed, `identity` = data-only); `<call>` = the network calling, `perm0.15` with the defaults
(`perm<network_fdr>`; `fdr<network_fdr>` with `calling.mode: global_fdr`; `p0.5`, `p0.9` with `local_p`).

**Empty tables.** A table that can have no rows (e.g. `called_edges.tsv.gz`, `paths.tsv.gz`, `k_vs_rest_*`) is still
written when the step ran and nothing passed: its first line is `# CLEO: this step ran; 0 rows passed (<reason>)`, then
the header. Read such files with `cleo_read_table()` (R) or `read_table()` (Python) in
`workflow/scripts/common/cleo_tables.*`, or skip that first line. A network that was **not built** because the prior
floor failed (only in `global_fdr` / `local_p` mode) is a stub whose first line starts `# CLEO WARNING W561`.

## 00 inputs — `results/00_inputs/`

| file | what |
|---|---|
| `sample/<sample>/<sample>.input_check.tsv` | entry point raw: one row per input file (exists, size, format, index) |
| `global/h5mu_qc/{h5mu_qc_check.tsv, h5mu_qc_samples.tsv, peaks.bed, peaks.tsv}` | entry point h5mu_qc: the checks, cells per sample, the object's peak set |
| `global/matrices/matrices_check.tsv` | entry point matrices: one row per checked file (`item`, `file`, `status`, `detail`) |

## 01 preprocessing — `results/01_preprocessing/sample/<sample>/`

With cell-type selection on, `results/01_preprocessing/global/rna/` holds the cluster PDF and the selection template.

| file | what |
|---|---|
| `rna/ambient/<sample>.ambient_removed*.{h5,pdf,csv}` | CellBender output (when `ambient_rna_removal: true`) |
| `rna/<sample>.raw.h5ad`, `.qc.h5ad`, `.singlets.h5ad`, `.qc_genes.h5ad`, `.embedded.h5ad` | the RNA object after conversion, cell QC, SOLO, gene QC, embedding |
| `rna/<sample>.qc_metrics.tsv`, `.qc_genes_metrics.tsv`, `qc_plots/` | cells and genes after each filter, the mito cut used |
| `rna/<sample>.valid_barcodes.txt` | RNA QC part 1 cells (the ArchR valid barcodes) |
| `rna/<sample>.doublet_calls.tsv`, `solo_models/` | SOLO calls and models |
| `rna/<sample>.pca_elbow.tsv`, `.leiden_clusters.tsv`, `plots/` | the embedding (elbow PCs, Leiden clusters) |
| `atac/<sample>.arrow`, `atac/<sample>.atac_qc_cells.tsv`, `atac/QualityControl/` | ArchR Arrow file and ATAC QC per cell |
| `<sample>.cell_calls.tsv`, `<sample>.rna_metacell_barcodes.txt` | SOLO + ArchR doublet calls per cell; the cells the RNA metacells use |

## 02 metacells — `results/02_metacells/`

| file | what |
|---|---|
| `sample/<sample>/<sample>.metacells.h5mu` | **the metacell object**: modalities `rna` and `atac`, raw counts in `layers['counts']`, X = log1p(CP10k) |
| `sample/<sample>/<sample>.cell_to_metacell.tsv`, `.metacell_assignments.tsv` | cell -> metacell (SEACells) |
| `sample/<sample>/<sample>.seacells_fit.tsv`, `plots/` | SEACells convergence, sizes, embedding |
| `sample/<sample>/<sample>.metacell_atac_coverage.tsv` | ATAC cells per metacell and which metacells were kept |
| `global/atac/peaks.bed`, `peaks.tsv`, `peak_groups.tsv` | the run's peak set (0-based BED) and the peak-calling groups |
| `sample/<sample>/fragments/` | only with `metacell_fragments_all`: per-metacell fragments (bgzip + tabix) and bigWigs |

## 03 features — `results/03_features/`

| file | what |
|---|---|
| `global/variable_genes.tsv`, `global/variable_peaks.tsv` | the run's variable genes and enhancer-like peaks, with their combined score |
| `global/genes_ranking_all.tsv.gz`, `global/peaks_ranking_all.tsv.gz` | every ranked feature with per-sample percentiles and detection |
| `sample/<sample>/<sample>.gene_ranks.tsv`, `.peak_ranks.tsv` | per-sample rankings |
| `sample/<sample>/<sample>.variable.h5mu` | the metacell object restricted to the variable features |

## 04 prior — `results/04_prior/global/`

| file | what |
|---|---|
| `motif_hits.parquet` | JASPAR hits after the centre filter and the promiscuity cap |
| `tss_links.tsv.gz` | the TSS±25kb layer |
| `prior_network.tsv.gz` | the full prior on all peaks (`node_1`, `node_2`, `method`) |
| `tfs.tsv`, `tf_selection.tsv` | the run's TFs, and why each candidate was kept or not |
| `prior_network.data.tsv.gz` | the prior restricted to the variable genes and peaks |
| `seed_sensitivity/` | only with `prior_seed_sensitivity_all`: per-seed priors and comparisons (`prior_comparison.tsv`, `tie_counts.tsv`, `refit_plan.tsv`, `network_comparison.tsv`, `seed_sensitivity_summary.txt`) |

## 05 cleo — `results/05_cleo/`

### Features, prior, matrices

| file | what |
|---|---|
| `global/features/selected_features.tsv` | the network features in matrix column order: `feature`, `type` (TF / HVG / Enhancer), `order`, `is_target`, `forced`, `combined` (module 03 score), `n_enhancers`, `n_targets`, `chr`, `start0`, `end` |
| `global/features/enhancer_gene_pairs.tsv`, `candidate_pairs.tsv.gz` | the selected (and candidate) enhancer-gene pairs: `gene`, `gene_is_tf`, `peak`, `dist`, `peak_score`, one column per prior layer, `support` |
| `global/prior/<prior>/prior_edges.tsv` | the prior among the selected features (empty for the data-only arms) |
| `sample/<sample>/<sample>.feature_matrix.parquet` | metacells x features, centred and scaled within the sample |
| `global/grouping/grouping_levels.tsv` | every group: level, samples, n, fused or single-sample, labels |

### Per group and prior arm — `group/<group>/<prior>/`

| file | what |
|---|---|
| `calibration/<sample>.calibration.tsv` | one row per a: `best_lambda`, CV loss, `builtin_prior_pcor_max`, `edge_cut`, `safe` (and the perm / lfdr detail columns) |
| `calibration/calibration_summary.tsv`, `prior_strength.yaml` | the group's choice: per a the means over samples and `safe_all_samples`; the yaml holds the chosen `a`, `b` = 1 - a, `target_type` |
| `ridge/<sample>.ridge.tsv`, `<sample>.folds.tsv` | `lambda_min`, `lambda_1se`; the CV fold of every metacell |
| `fusion/fusion_cv.tsv`, `fusion_cv_per_sample.tsv`, `fusion_fit.rds` | fusion penalty search and fit (groups with >= 2 samples; the .rds is internal) |
| `network/edges.tsv.gz` | every feature pair of the group table: `node_1`, `node_2`, `type_1`, `type_2`, `prior`, `pcor_<sample>` (fused, per sample), `pcor_average`, `consensus_same_sign` (perm_noprior mode) |
| `network/network_summary.tsv` | one row per network (each sample, average, consensus): `calling_mode`, `mode`, `n_pairs`, `n_prior_pairs`, `n_members`, `builtin_prior_pcor` |
| `network/replication.tsv`, `ridge_edges.tsv.gz` | replication between separately fitted samples (per call and edge set) |
| `network/network.graphml` | the feature nodes (the called edges are under `called/`) |
| `sample_network/<sample>/edges.tsv.gz`, `network_summary.tsv` | the single-sample network: every pair with `pcor`; summary with metacells, features, lambda, a |
| `null/null.tsv.gz`, `null/null_summary.tsv` (and `sample_network/<sample>/null/`) | the no-prior permutation null: per pair `null_exp_<network>` (expected null count at its |pcor|; `block_null_exp_*` for the block null); per network `n_perm`, `seed`, `seed_offset`, `seed_key`, penalties, mean null |pcor| |
| `comparison/fusion_effect.tsv` | per donor: fused vs single-sample network (gained, lost, Jaccard, pcor distances) |

### The called networks — `group/<group>/<prior>/called/<call>/<network>/`

`<network>` = `fused_<sample>`, `average`, `consensus`, `single_<sample>` (groups with >= 2 samples) or `ridge_<sample>`
(a group with one sample). These are the networks every comparison and module 12 read.

**`called_edges.tsv.gz`** — the called pairs (perm_noprior), sorted by |pcor|:

| column | meaning |
|---|---|
| `network`, `node_1`, `node_2`, `type_1`, `type_2` | the pair and its node types (TF / HVG / Enhancer) |
| `edge_type` | `enh-gene`, `enh-TF`, `enh-enh`, `TF-gene`, `gene-gene`, `TF-TF` |
| `edge_class` | `direct_regulatory` (enh-gene, enh-TF), `indirect_regulatory` (TF-gene, gene-gene, TF-TF), `conditional_coaccessibility` (enh-enh) |
| `prior` | the pair is in the prior of this arm |
| `pcor` | partial correlation (average: `pcor_average`; single / fused: the network's own) |
| `q_perm` | permutation q-value against the no-prior null (consensus: the k-th smallest member q of its sign) |
| `null_exp` | expected null count at this |pcor| (NA for a consensus) |
| `consensus_sign`, `n_samples_called`, `n_samples_called_opposite`, `sign_conflict`, `k` | consensus only; readers take the sign from `consensus_sign` |

**`pairs_q.tsv.gz`** — every pair of the network: the columns above up to `pcor`, then `q_perm` and `called`.

**`pagerank.tsv`** — every feature node of the network: `network`, `node`, `node_type`, `pagerank`, `degree`,
`strength` (sum of |pcor|), sorted by PageRank.

**`summary.tsv`** — one row: `group`, `prior`, `call`, `mode`, `threshold`, `network`, `kind`, `n_samples`, `k`,
`n_pairs`, `fdr_pairs`, `n_perm`, `seed`, `seed_offset`, `cutoff_abs_pcor` (weakest called |pcor|), `n_above_cutoff`,
`expected_null`, `estimated_fdr`, `n_floored` (prior pairs removed by the prior floor), `n_called`, `realised_fdr`
(consensus: the highest member value), `member_realised_fdr`, `member_realised_fdr_mean`, `member_n_floored`, counts
per edge class and edge type (`n_direct_regulatory`, ..., `n_enh_gene`, ...), `n_prior_called`, `n_direct_prior`,
`share_prior_in_direct`, `min_abs_pcor`, `builtin_prior_pcor`, `n_paths`, `paths_capped`, `paths_complete_to_length`,
`block_n_called`, `block_cutoff_abs_pcor`, `block_n_both_with_main`.

**`paths.tsv.gz`** — TF -> enhancer -> TF / gene paths: `network`, `path`, `start_tf`, `end_node`, `end_type`,
`length`, `signs`, `prior_status`, `supported_both_ways` (capped at `cleo.calling.max_paths`, CLEO-W513).

**`block_edges.tsv.gz`, `block_null.tsv`** — the block-null direct call next to the main call (`q_block`, `q_perm`,
`block_called`, `main_called`, `overlap`) and its summary row.

Per group, arm and call (`called/<call>/`): `calling_summary.tsv` (every network's `summary.tsv` row + `status`),
`pagerank_all.tsv.gz` (every network's PageRank in one table), `block_null_summary.tsv`.

### Comparisons

| file | what |
|---|---|
| `group/<group>/comparison/arms_summary.tsv` | the 2 x 2 table of a group (prior arm x fit), long format with sections |
| `global/comparison/<level>/comparisons_summary.tsv` | per grouping level: every group, and the between-group overlaps of the kept pairs (headline: per-donor Jaccard) |
| `global/comparison/<level>/between_group_edges.tsv.gz` | one row per pair x group x view with the call (+1 / -1 / 0) and values |
| `global/comparison/<level>/comparison_groups.tsv`, `comparison_pairs.tsv` | the design: groups in order (reference first) and every pair with `kept` and `reason` |
| `global/comparison/<level>/k_vs_rest_edges.tsv.gz`, `k_vs_rest_summary.tsv` | edges called in exactly a subset of the groups, and sign-flip patterns |
| `global/comparison/<level>/donor_matrix.tsv`, `donor_recurrence.tsv.gz` | donors of each group vs each other; per edge, the donors calling it with each sign |
| `global/comparison/<level>/README_comparisons.txt` | every column of the files above |
| `global/WARNINGS_prior_floor.tsv` | always written: networks not built because of the prior floor (CLEO-W561; global_fdr / local_p only) |

With a one-column `cleo.group_by`, the comparison files are directly in `global/comparison/`.

## 12 network summary — `results/12_network_summary/`

Every column of every table is described in `README_columns.tsv` (written by the run from
`workflow/scripts/12_network_summary/columns.tsv`).

| file | what |
|---|---|
| `global/tf_annotation.tsv` | every TF of the networks: Lambert 2018 family, UniProt annotation (`not_in_table` + CLEO-W551 when missing) |
| `sample/<sample>/feature_summary.tsv`, `global/feature_summary_by_sample.tsv.gz`, `global/feature_summary_by_group.tsv.gz` | expression (genes / TFs) and accessibility (enhancers) of every network feature per sample and per group |
| `group/<group>/value_of_prior/{summary,breakdown}.tsv`, `edges.tsv.gz` | real vs data-only arm for every network, call and edge set; per prior source and edge type; per pair |
| `group/<group>/<prior>/value_of_fusion/{summary,recurrence}.tsv`, `edges.tsv.gz` | per donor: fused vs single-sample network; recurrence over donors |
| `group/<group>/prior_effect_sample/<sample>/{edges.tsv.gz, summary.tsv}`, `global/prior_effect_sample_summary.tsv` | paired bootstrap: real vs identity single-sample fit, delta pcor and its 95 % CI per pair |
| `group/<group>/<prior>/communities/communities_{membership,modules,module_enhancers,summary,stability_runs}.tsv` | network modules of every called network |
| `global/value_of_prior_*.tsv`, `value_of_fusion_*.tsv`, `communities_*.tsv` | every group in one table |
| `global/communities_matching.tsv` | module matching between the groups of every kept comparison pair |

The column `network_set` is `cleo` (module 05's networks) in every table; the `variant_sets` column of the TF and
feature tables is always empty in v0.1.0.

## 13 figures — `results/13_figures/summary/`

With `figures.enabled` (the default). One folder per figure
(`tuning_alpha/`, `tuning_lambda_ridge/`, `tuning_lambda_fusion/`, `prior_with_without/`, `venn/`, `module_edges/`,
`module_pair_edges/`, `table_s1/`, `pagerank_movers/<name>/`, `network_wheels/<name>/`, `ego_network/`, `link_strength/`,
`feature_panel/`), each with the figure as
pdf / svg / png, its plotted values as TSV and a caption; `modules/module_table.tsv` when the module table is made from
the run's module 12 communities. See [Summary figures](FIGURES.md).

## 10 reports — `results/10_reports/`

| file | what |
|---|---|
| `index.html` | the run report (landing page): links to every report, QC, features, prior, hyperparameters, networks, PageRank, figures, warnings, versions, settings |
| `group/<group>/<group>_report.html` | one report per group: tuning, networks by edge class / type, 2 x 2 arms, fusion and prior effects, edge overlap between samples, PageRank, modules |
| `sample/<sample>/<sample>_report.html` | one report per sample: QC trace, metacells, variable genes / peaks, its networks |
| `run_summary/run_summary.html` | `snakemake --profile profiles/local run_summary_all --forcerun report_run_summary`: every sample through every stage, flags, settings used, every CLEO code in the logs |
| `run_summary/run_summary.tsv`, `run_summary_stages.tsv` | the same numbers as tables |
| `linked_figures/<figure>/...` | copies of the figure PNGs larger than `reports.max_embed_mb`, linked from the pages by relative paths |

The HTML reports are built last by the default target (`reports.enabled: true`) or by `reports_all`; each is one
self-contained file. What each shows and how to read it: [Reports](REPORTS.md).
