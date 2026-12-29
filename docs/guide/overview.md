# Pipeline overview

Cleo is one Snakemake workflow (`workflow/Snakefile`). Each module is one rule file
(`workflow/rules/<NN>_<module>.smk`), one scripts folder (`workflow/scripts/<NN>_<module>/`) and one results folder
(`<output_dir>/results/<NN>_<module>/`). Rule names start with the module's prefix (`input_`, `prep_`, `mc_`, `feat_`,
`prior_`, `cleo_`, `ns_`, `sfig_`, `report_`; see the [code conventions](https://github.com/FunctionalGeneControl/Cleo/blob/main/CONVENTIONS.md)). Module numbers 06-09
and 11 are not part of v0.1.0; the numbers are kept so that the results folders stay stable.

This page lists, per module, what it reads, what it writes and its **stage target**: the rule name you put at the end
of a `snakemake` command to run the pipeline up to and including that module, and nothing after it. The full file
lists and columns are in [Output files and columns](../OUTPUTS.md); the statistics in [Methods](../METHODS.md).

## The job graph

![The job graph of the default target, by module](../assets/diagrams/job_graph.svg){ .cleo-diagram }

With `entry_point: h5mu_qc` the CellBender, cell QC, SOLO, ArchR and peak-calling steps are skipped: the object's cells
and per-cell peak counts are used as they are (`prep_split_h5mu_qc`; the gene QC of the raw route is applied). The run
summary (`report_run_summary`, module 10) is not in this graph: it has no inputs and reads whatever logs exist.

To draw the exact rule graph of your own configuration (needs graphviz):

```bash
snakemake --rulegraph | dot -Tpdf > rulegraph.pdf
```

## 00 inputs

| | |
|---|---|
| what | cheap checks of the user's inputs before any heavy (GPU) step |
| reads | entry `raw`: each sample's RNA matrix and ATAC fragments (+ `.tbi`); entry `h5mu_qc`: the one `.h5mu` |
| writes | `results/00_inputs/sample/<sample>/<sample>.input_check.tsv`; for `h5mu_qc`: `results/00_inputs/global/h5mu_qc/` (checks, cells per sample, the object's peak set) |
| rules | `input_check_raw_sample` (CLEO-E101 to E103), `input_check_h5mu_qc` (CLEO-E110 to E118) |
| stage target | none of its own: the checks are part of every target that needs them |

## 01 preprocessing

| | |
|---|---|
| what | ambient RNA removal (CellBender, optional), RNA cell QC, SOLO doublets, gene QC, RNA embedding, optional manual cell-type selection; ArchR Arrow files, ATAC QC and ArchR doublet calls |
| reads | the checked raw files of each sample |
| writes | `results/01_preprocessing/sample/<sample>/rna/` (h5ad after each step, QC metrics and plots, SOLO calls, embedding), `.../atac/` (Arrow file, ATAC QC per cell), `<sample>.cell_calls.tsv` |
| main rules | `prep_remove_ambient_rna` (GPU), `prep_convert_rna_to_h5ad`, `prep_rna_qc1_cells`, `prep_remove_rna_doublets` (GPU), `prep_rna_qc2_genes`, `prep_embed_rna`, `prep_build_atac_arrow`, `prep_combine_doublet_calls`; with cell-type selection `prep_summarise_rna_clusters`, `prep_select_celltypes`, `prep_embed_rna_selected`; with `h5mu_qc` `prep_split_h5mu_qc` |
| stage targets | `ambient_rna_all`, `rna_qc1_all`, `rna_qc_all`, `rna_embed_all`, `atac_qc_all` |
| settings | `preprocessing.*`, `archr.threads` |

`rna_qc1_all` stops after RNA QC part 1 so that the mitochondrial cuts and QC plots can be checked before SOLO runs.
With `preprocessing.celltype_selection.enabled: true` and no `clusters_file`, the run stops normally after a cluster
PDF and a selection template ([Quickstart](../QUICKSTART.md#cell-type-selection-optional)).

## 02 metacells

| | |
|---|---|
| what | SEACells metacells per sample on the RNA embedding; RNA counts summed per metacell; one peak set per run (ArchR / MACS2 on sample x metacell-cluster groups, blacklist removed); per-cell peak counts summed per metacell; minimum ATAC coverage per metacell |
| reads | the embedded RNA object and (entry `raw`) the Arrow files and doublet calls |
| writes | `results/02_metacells/sample/<sample>/<sample>.metacells.h5mu` (modalities `rna`, `atac`; raw counts in `layers['counts']`, X = log1p CP10k), cell → metacell tables, SEACells plots; `results/02_metacells/global/atac/peaks.bed` |
| main rules | `mc_assign_metacells`, `mc_aggregate_rna`, `mc_embed_metacells_rna`, `mc_call_peaks`, `mc_count_peaks`, `mc_aggregate_atac`, `mc_build_multiome` |
| stage targets | `metacells_rna_all`, `metacells_atac_all`, `metacells_all`; `metacell_fragments_all` (per-metacell fragment files and bigWigs; not part of `all`, entry `raw` only) |
| settings | `metacells.*`, `peaks.*`, `metacell_fragments.*` |

## 03 features

| | |
|---|---|
| what | per sample: detection filter and Seurat VST ranking of genes and peaks; across samples: combination of the per-sample percentiles (minimum by default), top genes and top peaks, ENCODE enhancer-like (pELS / dELS) filter; optional identity TFs |
| reads | the metacell objects; the ENCODE cCRE file (resource) |
| writes | `results/03_features/global/variable_genes.tsv`, `variable_peaks.tsv`, full rankings; per sample the rankings and `<sample>.variable.h5mu` |
| main rules | `feat_rank_genes`, `feat_rank_peaks`, `feat_combine_genes`, `feat_combine_peaks`, `feat_subset_metacells`; identity TFs `feat_gene_expression`, `feat_tf_candidates` |
| stage target | `features_all` |
| settings | `features.*` |

## 04 prior

| | |
|---|---|
| what | JASPAR 2024 motif scan of the variable enhancer-like peaks; TSS±25kb layer; the prebuilt general prior of the tissue (or your own); the run's TF list; the prior restricted to the variable features |
| reads | the variable peaks and genes; resources (JASPAR PWMs, Lambert 2018 TF list, RefSeq GTF, general prior) |
| writes | `results/04_prior/global/` (`motif_hits.parquet`, `tss_links.tsv.gz`, `prior_network.tsv.gz`, `tfs.tsv`, `prior_network.data.tsv.gz`) |
| rules | `prior_scan_motifs`, `prior_tss_links`, `prior_build_network`, `prior_identify_tfs`, `prior_restrict_to_data` |
| stage target | `prior_all`; opt-in side target `prior_seed_sensitivity_all` (never part of `all`; needs `prior.seed_sensitivity.enabled`) |
| settings | `prior.*` |

## 05 cleo

| | |
|---|---|
| what | network features and per-sample matrices; prior-strength calibration with the safety rule; ridge penalty by CV; fused ridge across the samples of a group; single-sample, fused per-sample, average and consensus networks for every prior arm; no-prior permutation null; called networks with edge types, paths and PageRank; replication, fusion effect, the 2 x 2 arms table and between-group comparisons |
| reads | module 03 features, module 04 prior, the metacell objects, the TSS annotation (resource) |
| writes | `results/05_cleo/global/` (features, prior per arm, grouping table, comparisons) and `results/05_cleo/group/<group>/<prior>/` (calibration, ridge, fusion, network, null, `called/<call>/<network>/`) |
| main rules | `cleo_select_features`, `cleo_build_feature_matrix`, `cleo_prepare_real_prior`, `cleo_calibrate_prior`, `cleo_choose_prior_strength`, `cleo_tune_ridge`, `cleo_fit_fusion`, `cleo_build_network`, `cleo_build_sample_network`, `cleo_perm_null_group`, `cleo_perm_null_sample`, `cleo_call_network`, `cleo_collect_calls`, `cleo_replicate_edges`, `cleo_fusion_effect`, `cleo_compare_arms`, `cleo_compare_groups` |
| stage target | `cleo_all` |
| settings | `cleo.*`, and `features.window_bp`, `n_targets`, `max_features`, `min_tss_dist_bp`, `tf_target_mode` (read by `cleo_select_features`) |

The [Methods](../METHODS.md) page describes each step.

## 12 network summary

| | |
|---|---|
| what | tables on the called networks: TF annotation, expression / accessibility of every network feature, value of the prior (real vs data-only arm), value of fusion (fused vs single-sample), paired bootstrap of the prior effect per sample, network modules with a stability check, module matching between groups |
| reads | the called networks of module 05; metacell objects; the TF annotation resource |
| writes | `results/12_network_summary/` (every column described in `README_columns.tsv`) |
| rules | `ns_annotate_tfs`, `ns_summarise_sample_features`, `ns_summarise_group_features`, `ns_value_of_prior`, `ns_value_of_fusion`, `ns_prior_effect_sample`, `ns_collect_prior_effect`, `ns_collect_values`, `ns_communities`, `ns_match_modules`, `ns_collect_communities` |
| stage target | `network_summary_all` (part of `all` when `network_summary.enabled: true`, the default) |
| settings | `network_summary.*` |

## 13 summary figures

On by default. Figures of the run, drawn from its saved tables only (nothing is refitted). Stage target
`summary_figures_all`; on by default (`figures.enabled`). See [Summary figures](../FIGURES.md).

## 10 reports and run summary

| | |
|---|---|
| run summary | `run_summary_all` (rule `report_run_summary`): one self-contained HTML page and two tables from the logs written so far; never plans another step. Use `--forcerun report_run_summary` to refresh it. |
| HTML reports | `report_run` (`results/10_reports/index.html`), `report_group`, `report_sample` (`reports.enabled`, default `true`): self-contained pages built last from the saved tables; target `reports_all`; `reports.results_root` reports on a finished run elsewhere. See [Reports](../REPORTS.md). |

## The default target

`snakemake` with no target builds `all`: the input checks, every network of module 05 for every prior arm in
`cleo.arms.priors`, module 12 (when `network_summary.enabled`), module 13 (when `figures.enabled`, the default) and
the HTML reports (when `reports.enabled`, the default) (`final_targets()` in `workflow/rules/10_reports.smk`). While a
cell-type selection is pending, `all` stops at the cluster PDF and the template.
