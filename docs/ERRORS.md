# Error and warning codes

Every deliberate stop in Cleo prints a coded message in the rule's log (and on the console):

```
[CLEO-E211] <what went wrong>
  Detail : <the sample and the numbers involved>
  Fix    : <what to do>
  Docs   : docs/ERRORS.md#e211
```

An **E** code stops the run. A **W** code is a warning: the run goes on, but read it (the run summary,
`snakemake --profile profiles/local run_summary_all --forcerun report_run_summary`, lists every code found in
the logs).

This page is written by `python docs/make_errors_md.py` from `workflow/scripts/common/error_registry.yaml`
(message and fix) and a text search of `workflow/` ("Raised in"). A code with no file under "Raised in"
is registered but not raised by any v0.1.0 code.

## Config and sample sheet

### CLEO-E001 <a id="e001"></a>

**The sample metadata file was not found.**

Fix: Check the 'metadata' path in config/config.yaml (relative paths are from the folder you run snakemake in).

Raised in: `workflow/rules/common/metadata.smk`

### CLEO-E002 <a id="e002"></a>

**The sample metadata is missing required columns.**

Fix: Required columns: Sample_ID, Condition, Donor, Batch, Timepoint, Expected_Cells (exact spelling). See config/metadata.example.csv.

Raised in: `workflow/rules/common/metadata.smk`

### CLEO-E003 <a id="e003"></a>

**A metadata column name has leading or trailing spaces.**

Fix: Remove the spaces in the header row (e.g. 'Donor ' -&gt; 'Donor'). Spreadsheet programs add these silently.

Raised in: `workflow/rules/common/metadata.smk`

### CLEO-E004 <a id="e004"></a>

**Sample IDs are blank, duplicated or contain invalid characters.**

Fix: Sample_ID must be unique and use only letters, digits, '.', '_', '+', '-'.

Raised in: `workflow/rules/common/metadata.smk`

### CLEO-E005 <a id="e005"></a>

**The grouping for fusion (cleo.group_by) is not valid for this metadata.**

Fix: cleo.group_by is either one metadata column (default: Condition) or a mapping level name -&gt; list of metadata columns, e.g. {condition: [Condition], replicate: [Condition, Timepoint]}. Every column must exist in the metadata; level names use letters, digits, . _ + - only.

Raised in: `workflow/scripts/common/grouping.py`

### CLEO-E006 <a id="e006"></a>

**Two different groups of samples got the same group name.**

Fix: Group names are the metadata values joined by '_' (a column is added only where it splits a group of the earlier columns). Two different sample sets gave the same name (e.g. values that contain '_'). Rename the metadata values (e.g. 'A_B' -&gt; 'AB') so every group name is unique across the levels of cleo.group_by.

Raised in: `workflow/scripts/common/grouping.py`

### CLEO-E007 <a id="e007"></a>

**A fusion group mixes samples with different labels at its grouping level.**

Fix: Every sample of a group must share the values of that level's metadata columns (cleo.group_by; e.g. replicate = Condition + Timepoint, condition = Condition only; Batch is never used). The Detail line names the level, the group and the samples with their labels. Check the metadata values (spelling, spaces) or the level's columns. Cleo builds groups from these columns, so this check guards against an internal change; please report it if the metadata looks right.

Raised in: `workflow/rules/05_cleo.smk`, `workflow/rules/common/metadata.smk`, `workflow/scripts/common/grouping.py`

### CLEO-E008 <a id="e008"></a>

**The comparison design needs a numeric Timepoint for every sample.**

Fix: Cleo orders the groups of every comparison by the metadata column Timepoint and uses the group(s) whose samples all have Timepoint 0 as the reference (cleo.comparisons). The Detail line names the sample or the missing column. Use numbers only (e.g. 0, 16, 65; a proxy order such as 0 / 1 / 2 is fine); use 0 for every sample if the study is not a time course.

Raised in: `workflow/scripts/common/grouping.py`

### CLEO-E009 <a id="e009"></a>

**cleo.comparisons is not valid for this grouping.**

Fix: cleo.comparisons.pairs is rule (default: a pair of groups is compared if one is the Timepoint-0 reference, or the level has one column, or the two groups share the value of a level column) or all. cleo.comparisons.k_vs_rest is true / false for every level, or a mapping level -&gt; true / false whose names are levels of cleo.group_by (with a one-column group_by the level is named after the column, e.g. Condition). The Detail line names the value.

Raised in: `workflow/scripts/common/grouping.py`

### CLEO-E010 <a id="e010"></a>

**The chosen entry point has no matching input location.**

Fix: entry_point=raw needs inputs.raw.*; h5mu_qc needs inputs.h5mu_qc (with file); matrices needs inputs.matrices (and inputs.matrices.prior_edges for a prior-informed arm).

Raised in: `workflow/rules/common/config.smk`

### CLEO-E011 <a id="e011"></a>

**An option was switched on without the file it needs.**

Fix: See the 'Detail' line: the option and the missing setting are named there.

Raised in: `workflow/rules/01_preprocessing.smk`, `workflow/rules/common/config.smk`, `workflow/scripts/01_preprocessing/combine_doublet_calls.py`

### CLEO-E012 <a id="e012"></a>

**A pipeline stage was requested that does not exist for this entry point.**

Fix: Internal routing error; please report it with your config.

Raised in: `workflow/rules/00_inputs.smk`, `workflow/rules/common/entry.smk`

### CLEO-E013 <a id="e013"></a>

**This part of Cleo, or this option, is not available for the chosen entry point.**

Fix: The Detail line names the part or the option. With entry_point h5mu_qc the object's cells and peak counts are used as they are, so options that need fragments, ArchR or Cleo's RNA QC (peaks.source: user, cell-type selection, metacells.rna_cells other than all, metacell fragment files) cannot be used: change the option as the Detail line says, or use entry_point: raw.

Raised in: `workflow/rules/01_preprocessing.smk`, `workflow/rules/02_metacells.smk`, `workflow/rules/common/config.smk`, `workflow/rules/common/entry.smk`, `workflow/scripts/00_inputs/h5mu_qc_entry.py`, `workflow/scripts/04_prior/scan_motifs.R`

### CLEO-E014 <a id="e014"></a>

**This step is not ported yet: it is a placeholder in this version of Cleo, so it stops instead of making empty output files.**

Fix: Run only the stages that are ported: ambient_rna_all, rna_qc1_all, rna_qc_all, atac_qc_all, rna_embed_all, metacells_all, metacell_fragments_all, features_all, prior_all, cleo_all, network_summary_all, reports_all (e.g. snakemake cleo_all ...); the run summary page any time: run_summary_all.

Raised in: `workflow/rules/common/paths.smk`

### CLEO-E015 <a id="e015"></a>

**A file a report needs does not exist (module 10 reports).**

Fix: The Detail line names the file(s). The reports read the saved outputs of module 05 (calibration, ridge, fusion, called networks and PageRank of every group and prior arm, selected features, the real prior) under the results root: this run's results/ folder, or reports.results_root. Run module 05 first (snakemake cleo_all ...), or point reports.results_root at the results folder of a finished run (the folder that holds 05_cleo/). Optional inputs (modules 01-04, 12 and 13, the logs) never cause this error: the report shows a note instead.

Raised in: `workflow/rules/10_reports.smk`, `workflow/scripts/10_reports/report_group.py`, `workflow/scripts/10_reports/report_lib.py`, `workflow/scripts/10_reports/report_run.py`

### CLEO-E016 <a id="e016"></a>

**A table a report reads cannot be read or lacks a column (module 10 reports).**

Fix: The Detail line names the file and the missing column(s). The reports read the tables by column name as module 05 / 12 write them; a table from another version of Cleo, or an edited / truncated file, can lack them. Rerun the step that writes the table (its rule is in docs/OUTPUTS.md), or report on a run made with this version.

Raised in: `workflow/scripts/10_reports/report_lib.py`

## Inputs and entry points

### CLEO-E101 <a id="e101"></a>

**An expected raw input file is missing.**

Fix: Files must be named {Sample_ID}_raw_feature_bc_matrix.h5, {Sample_ID}_filtered_feature_bc_matrix.h5, {Sample_ID}_atac_fragments.tsv.gz (+ .tbi).

Raised in: `workflow/rules/00_inputs.smk`, `workflow/scripts/00_inputs/check_raw_inputs.py`

### CLEO-W101 <a id="w101"></a>

**WARNING: Expected_Cells is NA for this sample, so CellBender estimates the number of cells itself.**

Fix: Usually fine. Check the CellBender report (.pdf) for that sample; if the cell call looks wrong, put the expected number of cells in the metadata and rerun that sample.

Raised in: `workflow/rules/01_preprocessing.smk`

### CLEO-E102 <a id="e102"></a>

**A raw input file is empty or unreadable.**

Fix: Re-copy the file from Cell Ranger ARC output; check disk quota.

Raised in: `workflow/scripts/00_inputs/check_raw_inputs.py`, `workflow/scripts/01_preprocessing/build_atac_arrow.R`

### CLEO-E103 <a id="e103"></a>

**The fragments file has no tabix index (.tbi).**

Fix: Copy the .tbi produced by Cell Ranger ARC next to the fragments file, or run: tabix -p bed &lt;file&gt;.tsv.gz

Raised in: `workflow/rules/00_inputs.smk`, `workflow/scripts/00_inputs/check_raw_inputs.py`, `workflow/scripts/01_preprocessing/build_atac_arrow.R`, `workflow/scripts/02_metacells/make_metacell_fragments.py`

### CLEO-E104 <a id="e104"></a>

**Cell barcodes in RNA and ATAC files do not match.**

Fix: Make sure both files come from the same Cell Ranger ARC run for this sample.

Raised in: `workflow/rules/00_inputs.smk`, `workflow/rules/01_preprocessing.smk`, `workflow/scripts/01_preprocessing/build_atac_arrow.R`, `workflow/scripts/02_metacells/call_peaks.R`

### CLEO-E110 <a id="e110"></a>

**A provided .h5mu file lacks a required modality (rna/atac).**

Fix: The required structure (modalities rna and atac, raw counts in the configured layers) is in docs/QUICKSTART.md, section 2 (the input files).

Raised in: `workflow/rules/00_inputs.smk`, `workflow/scripts/00_inputs/h5mu_qc_entry.py`, `workflow/scripts/03_features/subset_metacells.py`, `workflow/scripts/common/read_h5mu.R`

### CLEO-E111 <a id="e111"></a>

**A provided .h5mu file lacks the raw-counts layer Cleo reads.**

Fix: Store raw counts (whole numbers) in a layer of both modalities: layers['counts'] for a metacell object; for h5mu_qc the layer named by inputs.h5mu_qc.rna_layer / atac_layer. The Detail line names the layer and modality.

Raised in: `workflow/rules/00_inputs.smk`, `workflow/scripts/00_inputs/h5mu_qc_entry.py`, `workflow/scripts/01_preprocessing/qc_rna_genes.py`, `workflow/scripts/common/read_h5mu.R`

### CLEO-E112 <a id="e112"></a>

**A provided .h5mu has counts that are not whole numbers &gt;= 0.**

Fix: The counts layer (layers['counts'], or inputs.h5mu_qc.rna_layer / atac_layer) must hold raw counts: whole numbers &gt;= 0, no NaN / inf, not normalised (any storage type). The Detail line names the layer and gives examples.

Raised in: `workflow/rules/00_inputs.smk`, `workflow/scripts/00_inputs/h5mu_qc_entry.py`, `workflow/scripts/02_metacells/aggregate_atac.py`, `workflow/scripts/common/read_h5mu.R`

### CLEO-E113 <a id="e113"></a>

**Provided .h5mu files do not share the same peak set.**

Fix: All samples must use one peak set; re-count on a common set or set peaks.source=user.

Raised in: `workflow/rules/00_inputs.smk`, `workflow/scripts/03_features/combine_peaks.R`

### CLEO-E114 <a id="e114"></a>

**The h5mu_qc input file is missing or cannot be read as MuData.**

Fix: Check inputs.h5mu_qc.file in the config (relative paths are from the folder you run snakemake in). The file must be a MuData .h5mu (written by mudata / muon) with the modalities rna and atac; the Detail line gives the reader's message.

Raised in: `workflow/rules/00_inputs.smk`, `workflow/scripts/00_inputs/h5mu_qc_entry.py`

### CLEO-E115 <a id="e115"></a>

**The rna and atac modalities of the h5mu_qc file do not hold the same cells.**

Fix: entry_point h5mu_qc needs a multiome object: every cell in both modalities, with the same cell names (any order), each name once. The Detail line gives how many cells differ, with examples. Subset both modalities to the shared cells before giving the file to Cleo.

Raised in: `workflow/rules/00_inputs.smk`, `workflow/scripts/00_inputs/h5mu_qc_entry.py`

### CLEO-E116 <a id="e116"></a>

**The sample column of the h5mu_qc file is missing or has empty values.**

Fix: inputs.h5mu_qc.sample_column must name an obs column (global obs, or the rna modality's obs) that gives every cell its sample (e.g. batch). The Detail line lists the columns found or the cells without a value.

Raised in: `workflow/rules/00_inputs.smk`, `workflow/scripts/00_inputs/h5mu_qc_entry.py`

### CLEO-E117 <a id="e117"></a>

**The samples in the h5mu_qc file and the samples in the metadata do not match.**

Fix: Every value of inputs.h5mu_qc.sample_column must be mapped by inputs.h5mu_qc.sample_map (or, with sample_map: null, be a Sample_ID itself) to exactly one metadata Sample_ID, every map entry must exist in the object, and every metadata sample must have cells. The Detail line names the values or samples that do not match.

Raised in: `workflow/rules/00_inputs.smk`, `workflow/scripts/00_inputs/h5mu_qc_entry.py`

### CLEO-E118 <a id="e118"></a>

**Feature names in the h5mu_qc file cannot be used.**

Fix: Peak names (atac var_names) must read as chr-start-end (also chr_start_end or chr:start-end) with whole-number start &lt; end and a UCSC chromosome name (chr1, ...), each region once; gene names (rna var_names) must be unique and not empty. The Detail line shows examples.

Raised in: `workflow/rules/00_inputs.smk`, `workflow/scripts/00_inputs/h5mu_qc_entry.py`

### CLEO-E120 <a id="e120"></a>

**An input file of entry_point matrices is missing or empty.**

Fix: The Detail line names the file. inputs.matrices needs: dir (one &lt;Sample_ID&gt;.feature_matrix.parquet per sample of the metadata), features (the feature table) and prior_edges (or null for no prior). Relative paths are from the folder you run snakemake in; with the demo data, unpack the record as demo_data/.

Raised in: `workflow/rules/00_inputs.smk`, `workflow/scripts/00_inputs/import_matrices.R`

### CLEO-E121 <a id="e121"></a>

**The feature table of entry_point matrices is not usable.**

Fix: inputs.matrices.features must be a tab-separated table with the columns feature and type: one row per feature, each name once, type TF, HVG or Enhancer, enhancers named chr_start_end, and both genes and enhancers present (the selected_features.tsv format). The Detail line names the problem.

Raised in: `workflow/rules/00_inputs.smk`, `workflow/scripts/00_inputs/import_matrices.R`

### CLEO-E122 <a id="e122"></a>

**A feature matrix of entry_point matrices is not usable.**

Fix: Each &lt;Sample_ID&gt;.feature_matrix.parquet must have the first column metacell (unique names), then exactly the features of the feature table as numeric columns (any order), no NA / infinite values, no constant column, at least 3 metacells. values: zscored needs every column centred and scaled (mean 0, SD 1); values: log1p needs values &gt;= 0. The Detail line names the sample and the problem.

Raised in: `workflow/rules/00_inputs.smk`, `workflow/scripts/00_inputs/import_matrices.R`

### CLEO-E123 <a id="e123"></a>

**The prior edge list of entry_point matrices is not usable.**

Fix: inputs.matrices.prior_edges must be a tab-separated table with the columns node_1 and node_2 (optional: sources, n_sources): both nodes in the feature table, no self pairs, each pair once (in either order; list every source of a pair in sources). Without a prior set prior_edges: null and cleo.arms.priors: [identity].

Raised in: `workflow/rules/00_inputs.smk`, `workflow/scripts/00_inputs/import_matrices.R`

## Preprocessing (module 01)

### CLEO-E201 <a id="e201"></a>

**Too few cells left after RNA QC.**

Fix: Inspect the sample report; relax preprocessing.rna_qc thresholds or exclude the sample.

Raised in: `workflow/scripts/01_preprocessing/convert_rna_to_h5ad.py`, `workflow/scripts/01_preprocessing/qc_rna_cells.py`, `workflow/scripts/01_preprocessing/qc_rna_genes.py`, `workflow/scripts/01_preprocessing/remove_rna_doublets.py`, `workflow/scripts/01_preprocessing/select_celltypes.py`, `workflow/scripts/common/cleo_errors.py`

### CLEO-W201 <a id="w201"></a>

**WARNING: no mitochondrial genes were found by name prefix, so every cell has 0 % mito (manual mode: the mito filter removes nothing; auto mode: stops with CLEO-E211).**

Fix: Check that the gene names are symbols (e.g. MT-CO1) and that config 'organism' matches the data.

Raised in: `workflow/scripts/01_preprocessing/qc_rna_cells.py`

### CLEO-E202 <a id="e202"></a>

**Too few cells left after joint RNA+ATAC filtering.**

Fix: Check that RNA and ATAC barcodes match and ATAC QC thresholds are sensible.

Raised in: `workflow/scripts/01_preprocessing/build_atac_arrow.R`, `workflow/scripts/02_metacells/aggregate_atac.py`, `workflow/scripts/02_metacells/call_peaks.R`, `workflow/scripts/02_metacells/make_metacell_fragments.py`

### CLEO-E203 <a id="e203"></a>

**The RNA matrix has no 'Gene Expression' features.**

Fix: Use the Cell Ranger (ARC) filtered_feature_bc_matrix.h5 or the CellBender output made from it; the Detail line lists the feature types found.

Raised in: `workflow/rules/01_preprocessing.smk`, `workflow/scripts/01_preprocessing/convert_rna_to_h5ad.py`

### CLEO-E204 <a id="e204"></a>

**No genes left after RNA QC.**

Fix: Lower preprocessing.rna_qc.min_cells, or check that the sample is not almost empty (see the QC plots).

Raised in: `workflow/scripts/01_preprocessing/qc_rna_cells.py`, `workflow/scripts/01_preprocessing/qc_rna_genes.py`

### CLEO-E205 <a id="e205"></a>

**An RNA object is missing required information or is not raw counts.**

Fix: Internal or upstream problem: rerun the previous preprocessing rule for this sample; the Detail line names what is missing.

Raised in: `workflow/scripts/01_preprocessing/build_atac_arrow.R`, `workflow/scripts/01_preprocessing/convert_rna_to_h5ad.py`, `workflow/scripts/01_preprocessing/embed_rna.py`, `workflow/scripts/01_preprocessing/qc_rna_cells.py`, `workflow/scripts/01_preprocessing/qc_rna_genes.py`, `workflow/scripts/01_preprocessing/remove_rna_doublets.py`, `workflow/scripts/02_metacells/aggregate_rna.py`, `workflow/scripts/02_metacells/assign_metacells.py`

### CLEO-E206 <a id="e206"></a>

**The ribosomal gene list is missing, unreadable or empty.**

Fix: preprocessing.rna_qc.ribosomal_genes_file: use builtin (Cleo's list: KEGG_RIBOSOME (MSigDB) plus RPS14) or a path to a text file with one gene symbol per line (relative paths are from the folder you run snakemake in).

Raised in: `workflow/rules/01_preprocessing.smk`, `workflow/scripts/00_inputs/h5mu_qc_entry.py`, `workflow/scripts/01_preprocessing/qc_rna_genes.py`

### CLEO-E207 <a id="e207"></a>

**The cell-type selection file is not usable for this sample.**

Fix: The file needs the columns Sample_ID,Select_Clusters,Clusters_Fingerprint and one row per sample, with the clusters to keep comma-separated (e.g. "2,5"). Start from the template next to the cluster PDF (results/01_preprocessing/global/rna/).

Raised in: `workflow/rules/01_preprocessing.smk`, `workflow/scripts/01_preprocessing/select_celltypes.py`

### CLEO-E208 <a id="e208"></a>

**A cluster listed in the cell-type selection file does not exist in this sample.**

Fix: Check the cluster numbers against this sample's page in the cluster PDF (results/01_preprocessing/global/rna/rna_clusters_for_selection.pdf).

Raised in: `workflow/rules/01_preprocessing.smk`, `workflow/scripts/01_preprocessing/select_celltypes.py`

### CLEO-W209 <a id="w209"></a>

**WARNING: a marker gene from the config is not in this sample's data, so it is skipped.**

Fix: Check the spelling in preprocessing.celltype_selection.marker_genes. The gene may also have been removed by RNA QC (e.g. expressed in fewer than min_cells cells). The other markers are still shown.

Raised in: `workflow/scripts/01_preprocessing/select_celltypes.py`, `workflow/scripts/01_preprocessing/summarise_rna_clusters.py`

### CLEO-E210 <a id="e210"></a>

**The PCA elbow could not be found, or a PCA is not possible for this sample.**

Fix: Look at the elbow plot if there is one. To skip the automatic elbow, set preprocessing.rna_embedding.n_pcs to a whole number (e.g. 40). Very small samples (few cells or genes) cannot be embedded.

Raised in: `workflow/scripts/01_preprocessing/embed_rna.py`, `workflow/scripts/02_metacells/embed_metacells_rna.py`

### CLEO-E211 <a id="e211"></a>

**The automatic mito % cut could not be computed: the MAD of the mito % is 0 (or the cut is not a number).**

Fix: The mito % barely varies in this sample (e.g. no MT- genes, or very few cells); the Detail line gives median and MAD. Look at the QC plots, then set preprocessing.rna_qc.mito.mode: manual (with manual_max_percent), or fix the gene names / organism.

Raised in: `workflow/scripts/01_preprocessing/qc_rna_cells.py`

### CLEO-E212 <a id="e212"></a>

**The clusters of this sample changed since the cell-type selection file was written.**

Fix: The embedding was re-run (e.g. new software or settings), so the cluster numbers in your file may now mean other cells. Look at the NEW cluster PDF, update Select_Clusters if needed, and copy the new Clusters_Fingerprint from the new template (same folder as the PDF).

Raised in: `workflow/rules/01_preprocessing.smk`, `workflow/scripts/01_preprocessing/select_celltypes.py`, `workflow/scripts/01_preprocessing/summarise_rna_clusters.py`

### CLEO-E221 <a id="e221"></a>

**The doublet tables of SOLO and ArchR do not describe the same cells.**

Fix: Internal or upstream problem: rerun prep_remove_rna_doublets and prep_build_atac_arrow for this sample; the Detail line says which barcodes differ.

Raised in: `workflow/scripts/01_preprocessing/combine_doublet_calls.py`

### CLEO-E222 <a id="e222"></a>

**ArchR returned a mix of real doublet scores and -1 (ArchR's 'not scored' value) in one sample.**

Fix: This should not happen (ArchR scores a whole sample or none of it). Please report it with the prep_build_atac_arrow log.

Raised in: `workflow/scripts/01_preprocessing/build_atac_arrow.R`

### CLEO-W222 <a id="w222"></a>

**WARNING: no chrM/MT fragments found in the fragments file; chrM fraction reported as NA.**

Fix: Report-only: chrM_fraction is NA (not 0) in {sample}.atac_qc_cells.tsv. Nothing else changes.

Raised in: `workflow/scripts/01_preprocessing/build_atac_arrow.R`

### CLEO-E223 <a id="e223"></a>

**Cleo could not read the chromosome names of the fragments file: it counted 0 fragments on the chromosomes ArchR reads, for every cell, while ArchR read fragments.**

Fix: Cleo accepts chr1-chr22, chrX, chrY (mito chrM) and the Ensembl style 1-22, X, Y (mito MT), as ArchR reads both. Look at the first column of the fragments file (Linux: zcat &lt;file&gt; | grep -v '^#' | head -3 | cat -A; the Detail line shows the first name) and report it with the prep_build_atac_arrow log.

Raised in: `workflow/scripts/01_preprocessing/build_atac_arrow.R`, `workflow/scripts/common/atac_helpers.R`

### CLEO-W223 <a id="w223"></a>

**WARNING: ArchR did not score doublets for this sample (UMAP re-projection correlation r &lt; 0.9). ArchR's message: "Correlation of UMAP Projection is below 0.9 (normally this is ~0.99). This means there is little heterogeneity in your sample and thus doubletCalling is inaccurate."**

Fix: Doublets for this sample come from SOLO only. DoubletScore / DoubletEnrichment are NA (not ArchR's -1) and archr_doublets_scored is FALSE in {sample}.atac_qc_cells.tsv. Cleo keeps ArchR's default (force = FALSE, as the earlier analyses).

Raised in: `workflow/scripts/01_preprocessing/build_atac_arrow.R`, `workflow/scripts/01_preprocessing/combine_doublet_calls.py`, `workflow/scripts/02_metacells/call_peaks.R`, `workflow/scripts/10_reports/run_summary_lib.py`

## Metacells (module 02)

### CLEO-E301 <a id="e301"></a>

**Metacell assignment failed or produced too few metacells.**

Fix: Lower metacells.requested_metacells or check cell numbers in the sample report.

Raised in: `workflow/scripts/02_metacells/assign_metacells.py`

### CLEO-W301 <a id="w301"></a>

**WARNING: 5 % or more of this sample's metacells contain only one cell.**

Fix: Usually too many metacells for the number of cells. Look at the metacell size plot; consider lowering metacells.requested_metacells (the Detail line gives the numbers).

Raised in: `workflow/scripts/02_metacells/assign_metacells.py`

### CLEO-E302 <a id="e302"></a>

**SEACells did not converge within metacells.max_iter iterations.**

Fix: Raise metacells.max_iter, or check the sample (very few cells, or too many metacells requested). The convergence plot is in the sample's metacell plots folder.

Raised in: `workflow/rules/02_metacells.smk`, `workflow/scripts/02_metacells/assign_metacells.py`, `workflow/scripts/10_reports/run_summary_html.py`, `workflow/scripts/10_reports/run_summary_lib.py`

### CLEO-E303 <a id="e303"></a>

**Metacell assignments are inconsistent with the cells.**

Fix: Internal or upstream problem: rerun mc_assign_metacells for this sample; the Detail line says which cells or metacells do not match.

Raised in: `workflow/scripts/02_metacells/aggregate_atac.py`, `workflow/scripts/02_metacells/aggregate_rna.py`, `workflow/scripts/02_metacells/build_multiome.py`, `workflow/scripts/02_metacells/call_peaks.R`, `workflow/scripts/02_metacells/count_peaks.R`, `workflow/scripts/02_metacells/embed_metacells_rna.py`, `workflow/scripts/02_metacells/make_metacell_fragments.py`

### CLEO-E320 <a id="e320"></a>

**Peak calling produced no usable peak set.**

Fix: Check the group table (peak_groups.tsv): groups may be too small (peaks.calling.min_cells), or the ATAC QC kept too few cells.

Raised in: `workflow/scripts/02_metacells/call_peaks.R`

### CLEO-W320 <a id="w320"></a>

**WARNING: some metacells have no (or too little) ATAC and were dropped from the ATAC side.**

Fix: Look at {sample}.metacell_atac_coverage.tsv. Metacells with 0 ATAC cells or 0 ATAC counts are always dropped (as the old code); the other minimums are metacells.atac.min_atac_cells / min_atac_fraction.

Raised in: `workflow/rules/02_metacells.smk`, `workflow/scripts/02_metacells/aggregate_atac.py`, `workflow/scripts/02_metacells/build_multiome.py`, `workflow/scripts/10_reports/run_summary_lib.py`

### CLEO-E321 <a id="e321"></a>

**Peak names and peak-count rows do not line up.**

Fix: Internal problem; the Detail line names the first mismatch. entry_point raw: rerun mc_call_peaks and mc_count_peaks. entry_point h5mu_qc: rerun input_check_h5mu_qc (and then prep_split_h5mu_qc), e.g. after the .h5mu file changed. Never paste peak names on by position.

Raised in: `workflow/scripts/00_inputs/h5mu_qc_entry.py`, `workflow/scripts/02_metacells/aggregate_atac.py`, `workflow/scripts/02_metacells/count_peaks.R`

### CLEO-W321 <a id="w321"></a>

**WARNING: some peak-calling groups (sample x metacell cluster) have fewer cells than peaks.calling.min_cells, so ArchR calls no peaks from them.**

Fix: Usually fine (their cells still get counted on the shared peak set). If a whole cell state is missing, lower peaks.calling.min_cells or use fewer, larger metacell clusters.

Raised in: `workflow/scripts/02_metacells/call_peaks.R`

### CLEO-E322 <a id="e322"></a>

**The user peak BED file cannot be used.**

Fix: peaks.user_bed must be a readable BED file (0-based, tab-separated) with hg38 UCSC chromosome names (chr1, chr2, ...) and no duplicated regions.

Raised in: `workflow/scripts/02_metacells/call_peaks.R`

### CLEO-E330 <a id="e330"></a>

**The metacell fragments file could not be made or read.**

Fix: The Detail line says why: the Cell Ranger fragments file is not sorted by chromosome and start (re-sort it: zcat | sort -k1,1 -k2,2n | bgzip, then tabix -p bed), a line has fewer than 4 columns, a kept metacell got no fragments (the barcodes of the fragments file and the RNA side differ), or tabix / bgzip failed (disk space?). Rerun mc_make_metacell_fragments for the sample after fixing it.

Raised in: `workflow/rules/02_metacells.smk`, `workflow/scripts/02_metacells/make_metacell_bigwigs.py`, `workflow/scripts/02_metacells/make_metacell_fragments.py`

### CLEO-E331 <a id="e331"></a>

**The chromosome names of the metacell fragments are not hg38 chr1-chr22, chrX, chrY (or 1-22, X, Y).**

Fix: The bigWig tracks need the hg38 chromosomes, spelled either UCSC style (chr1) or Ensembl style (1), not both in one file. The Detail line shows the names found. Check that the fragments come from a GRCh38 / hg38 Cell Ranger ARC run.

Raised in: `workflow/scripts/02_metacells/make_metacell_bigwigs.py`

## Features and prior (modules 03, 04)

### CLEO-E401 <a id="e401"></a>

**Too few variable genes or peaks were found.**

Fix: Check feature settings (n_hvg, hvp_top_percent) and sample quality.

Raised in: `workflow/scripts/03_features/combine_genes.R`, `workflow/scripts/03_features/combine_peaks.R`, `workflow/scripts/03_features/rank_features.R`, `workflow/scripts/04_prior/scan_motifs.R`

### CLEO-W401 <a id="w401"></a>

**WARNING: a prior layer has no edges on this data.**

Fix: Not an error: the Detail line names the layer (method) and the step. Check that the general prior matches the tissue and genome (prior.tissue_preset) if a layer you expect is empty.

Raised in: `workflow/scripts/04_prior/build_network.R`, `workflow/scripts/04_prior/restrict_to_data.R`, `workflow/scripts/04_prior/tss_links.R`

### CLEO-E402 <a id="e402"></a>

**The prior network has no edges among the selected features.**

Fix: Check prior.tissue_preset / prior.user_parquet matches your organism and features.

Raised in: `workflow/scripts/00_inputs/check_raw_inputs.py`, `workflow/scripts/00_inputs/download_resource.py`, `workflow/scripts/00_inputs/h5mu_qc_entry.py`, `workflow/scripts/01_preprocessing/combine_doublet_calls.py`, `workflow/scripts/01_preprocessing/convert_rna_to_h5ad.py`, `workflow/scripts/01_preprocessing/embed_rna.py`, `workflow/scripts/01_preprocessing/qc_rna_cells.py`, `workflow/scripts/01_preprocessing/qc_rna_genes.py`, `workflow/scripts/01_preprocessing/remove_rna_doublets.py`, `workflow/scripts/01_preprocessing/select_celltypes.py`, `workflow/scripts/01_preprocessing/summarise_rna_clusters.py`, `workflow/scripts/02_metacells/aggregate_atac.py`, `workflow/scripts/02_metacells/aggregate_rna.py`, `workflow/scripts/02_metacells/assign_metacells.py`, `workflow/scripts/02_metacells/build_multiome.py`, `workflow/scripts/02_metacells/embed_metacells_rna.py`, `workflow/scripts/02_metacells/make_metacell_bigwigs.py`, `workflow/scripts/02_metacells/make_metacell_fragments.py`, `workflow/scripts/03_features/subset_metacells.py`, `workflow/scripts/04_prior/restrict_to_data.R`, `workflow/scripts/10_reports/report_group.py`, `workflow/scripts/10_reports/report_lib.py`, `workflow/scripts/10_reports/report_run.py`, `workflow/scripts/10_reports/report_sample.py`, `workflow/scripts/10_reports/run_summary.py`, `workflow/scripts/12_network_summary/communities.py`, `workflow/scripts/12_network_summary/summarise_features.py`, `workflow/scripts/13_figures/summary/sf_common.py`, `workflow/scripts/13_figures/summary/sf_ego_network.py`, `workflow/scripts/13_figures/summary/sf_feature_panel.py`, `workflow/scripts/13_figures/summary/sf_link_strength.py`, `workflow/scripts/13_figures/summary/sf_module_edges.py`, `workflow/scripts/13_figures/summary/sf_module_pair_edges.py`, `workflow/scripts/13_figures/summary/sf_module_table.py`, `workflow/scripts/13_figures/summary/sf_network_wheels.py`, `workflow/scripts/13_figures/summary/sf_pagerank_movers.py`, `workflow/scripts/13_figures/summary/sf_prior_with_without.py`, `workflow/scripts/13_figures/summary/sf_table_s1.py`, `workflow/scripts/13_figures/summary/sf_tuning_alpha.py`, `workflow/scripts/13_figures/summary/sf_tuning_lambda_fusion.py`, `workflow/scripts/13_figures/summary/sf_tuning_lambda_ridge.py`, `workflow/scripts/13_figures/summary/sf_venn.py`

### CLEO-W402 <a id="w402"></a>

**WARNING: a gene in prior.extra_tfs is ignored.**

Fix: An extra TF must be a Lambert 2018 TF AND one of this run's variable genes (module 03). Check the spelling, or add the gene to features.force_include so it becomes a variable gene.

Raised in: `workflow/rules/04_prior.smk`, `workflow/scripts/04_prior/identify_tfs.R`, `workflow/scripts/04_prior/prior_lib.R`

### CLEO-E403 <a id="e403"></a>

**A gene in features.force_include is not detected in every sample.**

Fix: A forced gene must be detected (count &gt; 0) in at least features.min_detected_fraction of the metacells of EVERY sample. Remove it from features.force_include, or check its spelling (gene symbols, as in the RNA object).

Raised in: `workflow/rules/03_features.smk`, `workflow/scripts/03_features/combine_genes.R`, `workflow/scripts/05_cleo/select_lib.R`

### CLEO-W403 <a id="w403"></a>

**WARNING: a capped motif's cut falls inside a tie of equal motif scores.**

Fix: Short motifs give one score for many hits, so 'the top 10 % by score' is not defined among the tied peaks. prior.motifs.cap_ties decides: summit_then_accessibility (default: distance of the motif hit to the peak summit, then the peak's mean accessibility, then random with the seed), random, keep_all (every tied peak kept, more than 10 %), legacy_order (keratinocyte reproduction tests only: genomic order, a chromosome bias). The Detail line and the log say how many tied peaks each step decided.

Raised in: `workflow/rules/04_prior.smk`, `workflow/scripts/04_prior/scan_motifs.R`, `workflow/scripts/04_prior/seed_compare_priors.R`

### CLEO-E404 <a id="e404"></a>

**Feature names do not match between module 03 inputs.**

Fix: The Detail line names the files. Peak names in the metacell objects must be the names (4th column) of the peak-set BED, exactly (chr1_100_600 is not chr1-100-600); every variable gene/peak must exist in every sample's metacell object.

Raised in: `workflow/rules/03_features.smk`, `workflow/scripts/03_features/combine_peaks.R`, `workflow/scripts/03_features/subset_metacells.py`, `workflow/scripts/04_prior/prior_lib.R`, `workflow/scripts/04_prior/restrict_to_data.R`, `workflow/scripts/04_prior/scan_motifs.R`, `workflow/scripts/05_cleo/select_lib.R`, `workflow/scripts/common/read_h5mu.R`

### CLEO-W404 <a id="w404"></a>

**WARNING: some TFs only just miss the identity-TF rule.**

Fix: Not an error (features.identity_tfs): the Detail line lists each TF and why: it is in the top mean_expression_top_fraction of mean expression in every sample but not variable (not ranked / percentile 0 / VST variance 0 / constant) in some sample, OR it passes in every sample but one (that sample and its rank are named; with 2 samples this means in one of the two). They are NOT added; identity_tfs.tsv lists every TF of the data with its per-sample ranks. To keep one anyway add it to features.force_include (it must still be detected in every sample, CLEO-E403); a sample that fails many TFs may be of lower quality.

Raised in: `workflow/rules/03_features.smk`, `workflow/scripts/03_features/combine_genes.R`, `workflow/scripts/03_features/features_lib.R`

### CLEO-E405 <a id="e405"></a>

**The ENCODE cCRE file is not usable.**

Fix: It must be the tab-separated 6-column registry file (chr, start, end, DHS id, cCRE id, class) with enhancer-like classes (pELS/dELS). Replace the file in resources.cache_dir with the checked copy (md5 in resources/manifest.yaml; the automatic download is not ported yet).

Raised in: `workflow/rules/03_features.smk`, `workflow/scripts/03_features/combine_peaks.R`, `workflow/scripts/03_features/features_lib.R`

### CLEO-W405 <a id="w405"></a>

**WARNING: this run's variable genes were made without the identity-TF rule, which is now on.**

Fix: Snakemake does NOT redo them on its own (rerun-triggers mtime). Run the module 03 gene step and everything after it once, e.g.  snakemake --profile profiles/slurm --forcerun feat_combine_genes -- cleo_all   (or prior_all). Modules 00-02 are not rerun. Without it the existing variable genes (no identity TFs) are kept.

Raised in: `workflow/rules/03_features.smk`

### CLEO-E406 <a id="e406"></a>

**A motif or TF resource file is not usable (JASPAR PWM file or the Lambert 2018 TF table).**

Fix: The Detail line names the file and the problem (missing, not a TFBSTools PWMatrixList, duplicated IDs, unnamed motifs, a fingerprint or md5 different from resources/manifest.yaml). Build the PWM files with workflow/scripts/04_prior/builders/build_jaspar_pwms.R from JASPAR2024.sqlite, or copy the checked Lambert file (DatabaseExtract_v_1.01.csv), into resources.cache_dir.

Raised in: `workflow/scripts/04_prior/builders/build_jaspar_pwms.R`, `workflow/scripts/04_prior/prior_lib.R`

### CLEO-W406 <a id="w406"></a>

**WARNING: the manifest records no md5 for this general prior, so the file was NOT checked.**

Fix: resources/manifest.yaml has md5: TODO for this tissue's general prior. The run continues with the file as it is; its md5 is printed in the prior_build_network log. Record the md5 in the manifest (md5sum of the right file) to have it checked (CLEO-E415 on a mismatch).

Raised in: `workflow/rules/04_prior.smk`, `workflow/scripts/04_prior/build_network.R`

### CLEO-E407 <a id="e407"></a>

**The general prior file is not usable.**

Fix: It must be a parquet file with columns node_1, node_2, method, where EVERY row links exactly one region written chr-start-end (plain whole numbers) to one gene or TF. Rebuild it with workflow/scripts/04_prior/builders/build_general_prior.R, or check prior.user_parquet / prior.tissue_preset (the Detail line shows the first bad row).

Raised in: `workflow/scripts/04_prior/build_network.R`, `workflow/scripts/04_prior/prior_lib.R`, `workflow/scripts/05_cleo/select_features.R`

### CLEO-W407 <a id="w407"></a>

**WARNING: a prior.drop_methods entry matches no layer of the general prior, so nothing was left out for it.**

Fix: The names must match the general prior's method labels exactly (case too); the Detail line lists the labels found. If you meant to leave a layer out (e.g. GeneHancer), correct the spelling: as it is, that layer is still IN the prior.

Raised in: `workflow/scripts/04_prior/build_network.R`

### CLEO-E408 <a id="e408"></a>

**No variable gene passes the TF rule (Lambert 2018 TF with a JASPAR CORE motif).**

Fix: Check that module 03 kept TF genes (features.n_hvg, features.force_include) and that gene names are HGNC symbols; prior.extra_tfs entries must also be Lambert TFs and variable genes.

Raised in: `workflow/scripts/04_prior/identify_tfs.R`

### CLEO-E410 <a id="e410"></a>

**The RefSeq gene annotation (for the TSS±25kb layer) is not usable.**

Fix: Copy hg38.ncbiRefSeq.gtf.gz (release tag ncbiRefSeq.2022-10-28; md5 in resources/manifest.yaml) into resources.cache_dir; the automatic download is not ported yet. To run without the in-pipeline TSS layer set prior.tss_layer.enabled: false (the general prior's own TSS rows are then used).

Raised in: `workflow/scripts/04_prior/tss_links.R`

### CLEO-E411 <a id="e411"></a>

**A selected feature is not detected in every sample.**

Fix: Module 05 checks the rule 'detected in every sample' at selection: the Detail line names the feature and the sample. With features.rank_method: min this cannot happen; with mean it can. Use rank_method: min, or remove that sample, or check module 03's outputs come from this run's samples.

Raised in: `workflow/rules/05_cleo.smk`, `workflow/scripts/05_cleo/select_features.R`, `workflow/scripts/05_cleo/select_lib.R`

### CLEO-E412 <a id="e412"></a>

**The feature selection cannot be made: no candidate enhancer-gene pairs, no target gene, or the forced genes alone exceed the budget.**

Fix: The Detail line says which. 0 candidate pairs: lower features.min_enhancer_score (default 0) or check features.window_bp / min_tss_dist_bp and module 03's variable peaks. Forced genes over budget: fewer features.force_include genes, or a larger features.max_features / n_targets.

Raised in: `workflow/scripts/05_cleo/select_lib.R`

### CLEO-E413 <a id="e413"></a>

**The TSS annotation table of module 05 is not usable.**

Fix: Copy tss_knownGene_hg38.tsv.gz (md5 and md5_unzipped in resources/manifest.yaml) into resources.cache_dir; the automatic download is not ported yet. Or rebuild it with workflow/scripts/05_cleo/builders/build_tss_annotation.R from the Bioconductor 3.22 TxDb.Hsapiens.UCSC.hg38.knownGene 3.22.0 + org.Hs.eg.db 3.22.0 tarballs (check: gzip -dc &lt;file&gt; | md5sum).

Raised in: `workflow/rules/05_cleo.smk`, `workflow/scripts/05_cleo/select_features.R`, `workflow/scripts/12_network_summary/communities.py`

### CLEO-E414 <a id="e414"></a>

**The identity-TF rule (features.identity_tfs) cannot be applied consistently.**

Fix: The Detail line says which check failed: a sample's gene expression table (feat_gene_expression) and gene rank table (feat_rank_genes) list different genes (rerun module 03 for that sample: both must come from the same metacell object), the TF candidate table (feat_tf_candidates) is not usable, or module 04 finds an identity TF of module 03 that is not a Lambert TF with a JASPAR CORE motif (modules 03 and 04 read different Lambert / PWM files: rerun feat_tf_candidates and feat_combine_genes with the run's resources).

Raised in: `workflow/scripts/03_features/combine_genes.R`, `workflow/scripts/03_features/features_lib.R`, `workflow/scripts/03_features/tf_candidates.R`, `workflow/scripts/04_prior/identify_tfs.R`, `workflow/scripts/04_prior/prior_lib.R`

### CLEO-E415 <a id="e415"></a>

**The general prior file is not the file recorded in resources/manifest.yaml (md5 differs).**

Fix: The file in resources.cache_dir under the manifest's name has another md5 than the manifest records (e.g. an older prior copied under the new name). The Detail line gives both md5s. Copy the right file (the manifest comment names its source), or, for your own prior, use prior.source: user with prior.user_parquet (no manifest md5 then).

Raised in: `workflow/rules/04_prior.smk`, `workflow/scripts/04_prior/build_network.R`

### CLEO-E416 <a id="e416"></a>

**Choose a prior: prior.tissue_preset is not set.**

Fix: Set prior.tissue_preset to monocyte or islet (downloaded), skin (your own licensed copy of its file), or use prior.source: user with your own file (prior.user_parquet) - see Build your own prior (docs/manual/own_prior.md).

Raised in: `workflow/rules/04_prior.smk`

## Cleo fit, networks, summaries and summary figures (modules 05, 12, 13)

### CLEO-E501 <a id="e501"></a>

**A selected feature is missing or constant in a sample.**

Fix: Features must be detected in every sample; Cleo never fills dummy columns.

Raised in: `workflow/rules/05_cleo.smk`, `workflow/scripts/03_features/features_lib.R`, `workflow/scripts/03_features/gene_expression.R`, `workflow/scripts/03_features/subset_metacells.py`, `workflow/scripts/05_cleo/build_feature_matrix.R`, `workflow/scripts/05_cleo/build_network.R`, `workflow/scripts/05_cleo/cleo_common.R`, `workflow/scripts/05_cleo/compare_arms.R`, `workflow/scripts/05_cleo/compare_groups.R`, `workflow/scripts/05_cleo/fit_fusion.R`, `workflow/scripts/05_cleo/fusion_effect.R`, `workflow/scripts/05_cleo/perm_null.R`, `workflow/scripts/05_cleo/prepare_real_prior.R`, `workflow/scripts/05_cleo/replicate_edges.R`, `workflow/scripts/05_cleo/tune_ridge.R`, `workflow/scripts/common/cleo_errors.R`, `workflow/scripts/common/read_h5mu.R`

### CLEO-E502 <a id="e502"></a>

**Model fits failed during cross-validation.**

Fix: The log lists failed folds and penalties; usually too few metacells for the number of features.

Raised in: `workflow/scripts/05_cleo/build_network.R`, `workflow/scripts/05_cleo/build_sample_network.R`, `workflow/scripts/05_cleo/calibrate_prior.R`, `workflow/scripts/05_cleo/cleo_common.R`, `workflow/scripts/05_cleo/fit_fusion.R`, `workflow/scripts/05_cleo/replicate_edges.R`

### CLEO-E504 <a id="e504"></a>

**cleo.consensus_min_samples is invalid for a group.**

Fix: Set it (it must not be null). Use "all", "majority" (strictly more than half of the group) or a whole number between 1 and the number of samples in the smallest group (see the Detail line for the group).

Raised in: `workflow/scripts/05_cleo/cleo_common.R`

### CLEO-E505 <a id="e505"></a>

**The wrong rags2ridges version was loaded (2.2.9 is needed).**

Fix: Usually an older rags2ridges in a personal R library (~/R/...) was found first. Rebuild the cleo env (delete .snakemake/conda/&lt;hash&gt;_ for cleo.yaml) so its activation script ignores the personal library, or remove the old copy.

Raised in: `workflow/scripts/05_cleo/cleo_common.R`

### CLEO-E510 <a id="e510"></a>

**The prior strength is unsafe: the prior alone could create edges.**

Fix: Internal safety rule violated; report it with the calibration table. A per-sample network (single-sample, fused per-sample, or a 1-sample group's ridge-only network) that fails this check is NOT BUILT (CLEO-W561 stub) instead of stopping the run; E510 now stops only when a group's AVERAGE or CONSENSUS network fails it after the W510 prior floor (impossible by construction) or when the calibration finds no a value at all.

Raised in: `workflow/rules/05_cleo.smk`, `workflow/rules/12_network_summary.smk`, `workflow/scripts/05_cleo/build_network.R`, `workflow/scripts/05_cleo/build_sample_network.R`, `workflow/scripts/05_cleo/calibrate_prior.R`, `workflow/scripts/05_cleo/call_lib.R`, `workflow/scripts/05_cleo/choose_prior_strength.R`, `workflow/scripts/05_cleo/cleo_common.R`, `workflow/scripts/05_cleo/prior_floor_warnings.R`, `workflow/scripts/common/cleo_tables.R`

### CLEO-W510 <a id="w510"></a>

**WARNING: some edges of a group's AVERAGE (and consensus) network were weaker than the prior's own partial correlation and were removed.**

Fix: Expected when donors agree weakly: averaging pulls partial correlations towards 0. The edges keep their raw P (p_nonnull_average_raw, p_nonnull_consensus_raw) and are flagged per network in edges.tsv.gz (prior_floor_average, prior_floor_consensus; prior_floor = either); per-sample networks are unaffected (they keep the hard stop E510).

Raised in: `workflow/scripts/05_cleo/build_network.R`, `workflow/scripts/05_cleo/call_network.R`, `workflow/scripts/05_cleo/compare_arms.R`

### CLEO-E511 <a id="e511"></a>

**A called network breaks a calling invariant (global_fdr or perm_noprior).**

Fix: perm_noprior: after the prior floor no called PRIOR pair may have |pcor| &lt;= the built-in prior pcor, and the estimated FDR at the cutoff must be &lt;= network_fdr (internal checks). With cleo.calling.mode global_fdr a network is called at an estimated network FDR (mean local FDR of the called edges) &lt;= cleo.calling.network_fdr, taking only pairs with P(non-null) &gt; cleo.calibration.lfdr_cut. Three invariants are checked, never assumed: no called edge with P(non-null) &lt;= lfdr_cut; the called set's mean local FDR &lt;= network_fdr; no called edge with |pcor| &lt;= the prior's own built-in partial correlation (the rule E510 uses). The first two hold by construction, so they only fire on an internal error; the third can fire if the prior strength is unsafe for this network. The Detail line names the network and which invariant failed. Do not loosen a cut: report it with the rule's log (it prints the null fit, the estimated FDR and the weakest called |pcor|).

Raised in: `workflow/rules/05_cleo.smk`, `workflow/scripts/05_cleo/call_lib.R`, `workflow/scripts/05_cleo/call_network.R`, `workflow/scripts/05_cleo/call_perm.R`

### CLEO-W511 <a id="w511"></a>

**WARNING: some edges of a group's AVERAGE or CONSENSUS network called at cleo.calling.network_fdr were weaker than the prior's own partial correlation and were removed.**

Fix: The same prior floor as CLEO-W510, for the global-FDR calling: averaging pulls partial correlations towards 0, so the average can keep edges the prior alone could explain. They are not in called_edges.tsv.gz; the count is n_floored in summary.tsv / calling_summary.tsv. Per-sample networks are unaffected (a weak called edge there stops the run, CLEO-E511).

Raised in: `workflow/rules/05_cleo.smk`, `workflow/scripts/05_cleo/call_network.R`, `workflow/scripts/05_cleo/call_perm.R`, `workflow/scripts/05_cleo/compare_arms.R`, `workflow/scripts/05_cleo/compare_views.R`, `workflow/scripts/common/cleo_errors.R`

### CLEO-E512 <a id="e512"></a>

**A network node has no usable type (TF, HVG or Enhancer).**

Fix: The strict eGRN (enhancer &lt;-&gt; TF / gene) needs every node's type from results/05_cleo/global/features/selected_features.tsv (columns feature, type). The Detail line lists the nodes: a node missing from the table, an empty or unknown type, a feature listed twice, or an edge table whose type_1 / type_2 disagree with the table (the network was built from a different feature selection: re-run module 05 from cleo_select_features).

Raised in: `workflow/rules/05_cleo.smk`, `workflow/scripts/05_cleo/call_lib.R`, `workflow/scripts/05_cleo/call_network.R`, `workflow/scripts/05_cleo/perm_lib.R`, `workflow/scripts/05_cleo/perm_null.R`

### CLEO-W512 <a id="w512"></a>

**WARNING: a called network is EMPTY: no edge is called at the estimated network FDR &lt;= cleo.calling.network_fdr.**

Fix: Not an error: no set of pairs with P(non-null) &gt; lfdr_cut has a mean local FDR &lt;= network_fdr (or, for a consensus, no edge is called with the same sign in &gt;= k members; or the prior floor removed every edge). The outputs are still written: called_edges.tsv.gz with a first line '# CLEO: this step ran; 0 rows passed (&lt;reason&gt;)' and the header (no rows; read it with cleo_read_table() in R or cleo_tables.read_table() in Python, or skip that line), pagerank.tsv with every node at degree 0, n_called 0 in summary.tsv. Downstream steps must handle the empty network; do not raise network_fdr just to fill it.

Raised in: `workflow/rules/05_cleo.smk`, `workflow/scripts/05_cleo/call_network.R`, `workflow/scripts/05_cleo/call_perm.R`, `workflow/scripts/05_cleo/compare_lib.R`, `workflow/scripts/12_network_summary/ns_lib.R`, `workflow/scripts/12_network_summary/value_of_fusion.R`, `workflow/scripts/12_network_summary/value_of_prior.R`

### CLEO-E513 <a id="e513"></a>

**A saved edge table cannot be called: it is not a complete all-pairs table.**

Fix: Network calling reads edges.tsv.gz of cleo_build_network / cleo_build_sample_network: every pair of the selected features once, with the pcor and P(non-null) columns named in the Detail line, no NA. A table from an older Cleo version or a different feature selection gives this; re-run the network rule (snakemake --forcerun cleo_build_network ...).

Raised in: `workflow/scripts/04_prior/seed_compare_networks.R`, `workflow/scripts/05_cleo/call_lib.R`, `workflow/scripts/05_cleo/call_network.R`

### CLEO-W513 <a id="w513"></a>

**WARNING: the paths table of a called network was cut at cleo.calling.max_paths.**

Fix: Not an error: paths are enumerated by length (2, 4, ... edges), so the table is complete up to the length given in the warning and in summary.tsv (paths_complete_to_length); raise cleo.calling.max_paths to list more.

Raised in: `workflow/scripts/05_cleo/call_perm.R`

### CLEO-E514 <a id="e514"></a>

**A saved network does not match what the calling step recomputes from it.**

Fix: The calling step refits only the empirical null of each network on the saved partial correlations; it must reproduce the saved P(non-null) (within text rounding: 1e-3), and with cleo.calling.mode local_p the called set must equal the network rule's own count (network_summary.tsv) and the consensus must be the one cleo.consensus_min_samples gives. The Detail line says which. Usually a config value (p_cuts, consensus_min_samples) changed after the networks were built: re-run cleo_build_network / cleo_build_sample_network.

Raised in: `workflow/rules/05_cleo.smk`, `workflow/scripts/05_cleo/call_lib.R`, `workflow/scripts/05_cleo/call_network.R`, `workflow/scripts/05_cleo/compare_views.R`

### CLEO-E515 <a id="e515"></a>

**A fit of the no-prior permutation null failed (perm_noprior calling).**

Fix: The null refits shuffled data with the identity target at the real fit's penalties (cleo_perm_null_group / cleo_perm_null_sample, perm_null.R). The log names the shuffle; a failure means the penalty cannot fit shuffled data of this size: report it with the log (the real fit's ridge / fusion tables).

Raised in: `workflow/scripts/05_cleo/perm_lib.R`, `workflow/scripts/05_cleo/perm_null.R`

### CLEO-E516 <a id="e516"></a>

**The permutation null does not match its network (perm_noprior calling).**

Fix: null.tsv.gz must hold the same pairs, in the same order, as the network's edges.tsv.gz, and the saved pcors must come from the penalties the null uses (fusion_fit.rds / ridge lambda_min). Usually an edge table or fit from another run: rerun cleo_perm_null_* and cleo_call_network for this group (--forcerun).

Raised in: `workflow/rules/05_cleo.smk`, `workflow/scripts/05_cleo/call_perm.R`, `workflow/scripts/05_cleo/perm_lib.R`, `workflow/scripts/05_cleo/perm_null.R`

### CLEO-E517 <a id="e517"></a>

**The calibration safety settings or tables are not usable (cleo.calibration.safety_mode).**

Fix: cleo.calibration.safety_mode must be perm (default: the calling rule, the no-prior permutation null at each a's best lambda, FDR &lt;= cleo.calling.network_fdr) or lfdr (the earlier local-FDR edge cut; keratinocyte reproduction tests). In perm mode cleo.calling.network_fdr must be in (0, 1), the null size (cleo.calibration.safety_n_perm if set, a test-only override, else cleo.calling.n_perm) a whole number &gt;= 1, and the seed a whole number. cleo_choose_prior_strength stops here when the calibration tables of one group were made with different safety modes (e.g. tables from an earlier Cleo version, which are lfdr tables), or in a mode other than the configured safety_mode (stale tables after a safety_mode change): rerun cleo_calibrate_prior for every sample of the group (--forcerun). The Detail line names the setting or the tables.

Raised in: `workflow/rules/05_cleo.smk`, `workflow/scripts/05_cleo/calibrate_prior.R`, `workflow/scripts/05_cleo/choose_prior_strength.R`

### CLEO-W517 <a id="w517"></a>

**WARNING: at some prior strengths nothing was called at the permutation FDR in a sample's calibration (safety_mode perm).**

Fix: The edge cut is then Inf and the strength counts as SAFE in that sample (the prior cannot put an edge into an empty network; the same convention as safety_mode lfdr). If it happens at a = 0 (no prior), the sample's own network is empty at cleo.calling.network_fdr, so it constrains no a: the group's choice is made by its other samples. In a 1-sample group there are none: nothing constrains the a values where nothing is called, and the safe-set decision rests on that sample's a values where something is called only. Check that sample's metacells and feature matrix (calibration/&lt;sample&gt;.calibration.tsv: perm_n_above = 0).

Raised in: `workflow/scripts/05_cleo/calibrate_prior.R`

### CLEO-W518 <a id="w518"></a>

**WARNING: fdrtool failed on a calibration fit; the local-FDR comparison columns are NA (safety_mode perm).**

Fix: In safety_mode perm the fdrtool columns (lfdr_edges, lfdr_prior_edges, lfdr_eta0, edge_cut_lfdr, safe_lfdr) are for comparison only, so the run goes on with the permutation safety. In safety_mode lfdr the same failure stops the run (the old behaviour). Report it with the log if it happens often.

Raised in: `workflow/scripts/05_cleo/calibrate_prior.R`

### CLEO-E519 <a id="e519"></a>

**The seed table (cleo.calling.seed_table) cannot be read.**

Fix: The Detail line names the file and line. The file is tab-separated with the header key&lt;TAB&gt;seed_offset and one line per key: &lt;root&gt;|&lt;group&gt;|&lt;arm&gt;|&lt;unit&gt;|&lt;null&gt;&lt;TAB&gt;&lt;integer 0-999999&gt;; each key once.

Raised in: `workflow/rules/05_cleo.smk`

### CLEO-W519 <a id="w519"></a>

**WARNING: the seed table does not match this run exactly.**

Fix: The warning lists the table keys that match no permutation null of this run and the nulls of this run that have no key in the table. Every network whose null has no table entry uses the normal (hash) seed and may not match the paper exactly. Usual causes: a renamed sample (Sample_ID), group or arm; expected when you run only some of the samples, groups or arms, or turn the block null off.

Raised in: `workflow/rules/05_cleo.smk`

### CLEO-E551 <a id="e551"></a>

**A network feature is missing from the metacell object, or its values are not usable (module 12 feature summaries).**

Fix: The metacell .h5mu (module 02) must hold every network gene / TF in its rna modality and every network enhancer (peak) in its atac modality, with X = log1p(CP10k) (non-negative; X is read, not a data layer). The Detail line names the sample, modality and features: check that module 02 and module 05 come from the same run.

Raised in: `workflow/rules/12_network_summary.smk`, `workflow/scripts/12_network_summary/summarise_features.py`

### CLEO-W551 <a id="w551"></a>

**WARNING: some TFs of the networks are missing from the TF annotation table.**

Fix: They are listed (not dropped) in results/12_network_summary/global/tf_annotation.tsv with is_tf_lambert = not_in_table and empty fields; the annotation table may predate a gene rename.

Raised in: `workflow/rules/12_network_summary.smk`, `workflow/scripts/12_network_summary/annotate_tfs.R`

### CLEO-E553 <a id="e553"></a>

**The TF annotation table is not in the expected format.**

Fix: Use the Cleo table from Zenodo (resources/manifest.yaml: tf_annotation; columns gene, is_tf_lambert, dbd_family_lambert, ..., one row per gene) or rebuild it with workflow/scripts/12_network_summary/build_tf_annotation.py.

Raised in: `workflow/rules/12_network_summary.smk`, `workflow/scripts/12_network_summary/annotate_tfs.R`

### CLEO-E557 <a id="e557"></a>

**A module 12 (network summary) input table is not usable.**

Fix: The Detail line names the table: a called network (module 05 cleo_call_network) or its saved all-pairs table lacks a needed column, holds a pair of no feature, or the two disagree (pcor differs, different pairs between prior arms or fits: the files come from different runs). Re-run the module 05 rules of that group (cleo_all), then module 12.

Raised in: `workflow/scripts/12_network_summary/ns_lib.R`, `workflow/scripts/12_network_summary/prior_effect_sample.R`, `workflow/scripts/12_network_summary/value_of_fusion.R`, `workflow/scripts/12_network_summary/value_of_prior.R`

### CLEO-E558 <a id="e558"></a>

**The config has a network_analysis section, but module 11 (network analysis) was removed.**

Fix: Delete the network_analysis: block from your config file (module 11 was removed). Its kept parts (TF labels, expression / accessibility summaries, value of the prior and of fusion on the called networks) are module 12, configured by network_summary: (see config/config.yaml).

Raised in: `workflow/rules/common/config.smk`

### CLEO-E559 <a id="e559"></a>

**Too many bootstrap refits failed for a sample (module 12 prior effect per sample).**

Fix: More than 10 % of the paired metacell bootstrap refits failed (a resample with a constant feature, or a failed ridge fit in the real or the identity arm). The Detail line names the sample and the count; the rule's log has the per-sample numbers. A sample with very few metacells or a feature detected in only a few metacells gives this: check the sample's metacell number and its feature matrix (module 05), or switch the step off (network_summary.prior_effect_sample.enabled: false). Do not lower n_boot to hide it.

Raised in: `workflow/rules/12_network_summary.smk`, `workflow/scripts/12_network_summary/prior_effect_sample.R`

### CLEO-E560 <a id="e560"></a>

**Module 12's refit of a sample's single-sample network differs from module 05's saved network.**

Fix: The prior effect per sample redoes module 05's single-sample fit (same feature matrix, lambda_min, prior strength and target, module 05's own code) and must give the same partial correlations (max |Fisher-z difference| &lt;= 1e-8). A difference means the module 05 files come from different runs (e.g. a feature matrix, ridge or prior_strength.yaml newer than the network): re-run module 05 for this group, then module 12.

Raised in: `workflow/rules/12_network_summary.smk`, `workflow/scripts/12_network_summary/prior_effect_sample.R`

### CLEO-E561 <a id="e561"></a>

**A NOT-BUILT network stub (CLEO-W561) reached a step that cannot handle it, or a stub is inconsistent.**

Fix: Internal guard: every reader of single-sample / group / called networks must detect a W561 stub (or a not-built network in a group's network_summary.tsv) (cleo_is_stub in common/cleo_tables.R, is_network_stub in cleo_tables.py), exclude the network and label it; a reader that does not, or a stub whose call / summary / PageRank disagree, stops here instead of silently reading the stub as '0 edges'. Please report it with the Detail line.

Raised in: `workflow/scripts/05_cleo/call_network.R`, `workflow/scripts/05_cleo/compare_arms.R`, `workflow/scripts/05_cleo/compare_groups.R`, `workflow/scripts/05_cleo/compare_lib.R`, `workflow/scripts/05_cleo/fusion_effect.R`, `workflow/scripts/05_cleo/perm_null.R`, `workflow/scripts/05_cleo/prior_floor_warnings.R`, `workflow/scripts/05_cleo/replicate_edges.R`, `workflow/scripts/12_network_summary/ns_lib.R`, `workflow/scripts/12_network_summary/prior_effect_sample.R`, `workflow/scripts/12_network_summary/value_of_fusion.R`, `workflow/scripts/common/cleo_tables.R`, `workflow/scripts/common/cleo_tables.py`

### CLEO-W561 <a id="w561"></a>

**WARNING: NETWORK NOT BUILT - a per-sample network (single-sample, fused per-sample, or a 1-sample group's ridge-only network) failed the prior floor (the CLEO-E510 condition); it is written as a labelled STUB, not as an empty network.**

Fix: The prior alone could pass an edge of this network (built-in prior pcor &gt;= the weakest kept |pcor| at a P(non-null) cut). This does not stop the run. Single-sample network (build_sample_network.R): every output exists, the edge tables have 0 rows and start with '# CLEO WARNING W561: NETWORK NOT BUILT - prior floor (E510): &lt;network&gt;, &lt;arm&gt;, &lt;numbers&gt;. This is NOT "0 edges called".'. Fused per-sample network fused_&lt;s&gt; (build_network.R, one job for the whole group): the donor's columns of the group's edges.tsv.gz are NA, network_summary.tsv says status not_built_prior_floor (+ not_built_reason), and the donor is EXCLUDED from the group's average and consensus (built from the other donors; consensus k = cleo.consensus_min_samples over the built donors; the consensus lists it as &lt;s&gt;:not_built_prior_floor_excluded in member_realised_fdr). When NO network of a group is built (a 1-sample group's ridge_&lt;s&gt;, or every fused donor: then also the average and consensus), the group's edges.tsv.gz / network_summary.tsv / network.graphml are stubs. The calling step writes a stub for every not-built network (status not_built_prior_floor in calling_summary.tsv, no PageRank), and every comparison EXCLUDES that network and LABELS it (never counted as an empty network). Every affected network is listed with the numbers in results/05_cleo/global/WARNINGS_prior_floor.tsv (column network_type: single | fused | one_sample_group | average | consensus). Look at the sample's metacells / calibration; the average and consensus networks keep their own floor (W510).

Raised in: `workflow/rules/04_prior_seed_sensitivity.smk`, `workflow/rules/05_cleo.smk`, `workflow/rules/12_network_summary.smk`, `workflow/scripts/04_prior/seed_compare_networks.R`, `workflow/scripts/05_cleo/build_network.R`, `workflow/scripts/05_cleo/build_sample_network.R`, `workflow/scripts/05_cleo/call_network.R`, `workflow/scripts/05_cleo/compare_arms.R`, `workflow/scripts/05_cleo/compare_groups.R`, `workflow/scripts/05_cleo/compare_lib.R`, `workflow/scripts/05_cleo/compare_views.R`, `workflow/scripts/05_cleo/fusion_effect.R`, `workflow/scripts/05_cleo/perm_null.R`, `workflow/scripts/05_cleo/prior_floor_warnings.R`, `workflow/scripts/05_cleo/replicate_edges.R`, `workflow/scripts/10_reports/report_group.py`, `workflow/scripts/10_reports/report_lib.py`, `workflow/scripts/10_reports/report_run.py`, `workflow/scripts/12_network_summary/collect_prior_effect.R`, `workflow/scripts/12_network_summary/ns_lib.R`, `workflow/scripts/12_network_summary/prior_effect_sample.R`, `workflow/scripts/12_network_summary/value_of_fusion.R`, `workflow/scripts/12_network_summary/value_of_prior.R`, `workflow/scripts/13_figures/summary/sf_common.py`, `workflow/scripts/common/cleo_tables.R`, `workflow/scripts/common/cleo_tables.py`

### CLEO-E562 <a id="e562"></a>

**A called network's file does not match its calling mode (strict network column).**

Fix: The calling mode comes from the call name (fdr&lt;network_fdr&gt; = global_fdr, p&lt;cut&gt; = local_p; built from cleo.calling in rules/05_cleo.smk) and is checked against the file: a global_fdr called_edges.tsv.gz always has the column strict_called (the strict network's own call, strict B), a local_p one never does. No strict_called in a global_fdr call = the file was called by an older Cleo version: rerun the calls with --forcerun cleo_call_network. The readers never fall back to the strict FILTER (strict A) silently.

Raised in: `workflow/scripts/04_prior/seed_compare_networks.R`, `workflow/scripts/05_cleo/compare_lib.R`, `workflow/scripts/12_network_summary/ns_lib.R`, `workflow/scripts/common/cleo_networks.R`

### CLEO-E563 <a id="e563"></a>

**A consensus called network has no usable consensus_sign column.**

Fix: The sign of a consensus edge is the sign its members agree on (consensus_sign, call_lib.R call_consensus), never the sign of the average pcor (they can differ when consensus_min_samples &lt; all, e.g. majority). The file lacks the column or has a value other than +1 / -1: it was called by an older Cleo version; rerun cleo_call_network for the consensus network.

Raised in: `workflow/scripts/12_network_summary/ns_lib.R`, `workflow/scripts/common/cleo_networks.R`

### CLEO-E564 <a id="e564"></a>

**A called network cannot be split into modules (module 12 communities): an input table is not usable.**

Fix: The Detail line names the network and the problem: called_edges.tsv.gz lacks a column (node_1, node_2, type_1, type_2, pcor), has duplicated pairs, a non-finite or zero pcor, an edge_class that disagrees with the node types, or a consensus without the column consensus_sign or with a value other than +1 / -1 (consensus files from before consensus_sign existed are not read); a called node is missing from (or has another type in) the network's pagerank.tsv; the real prior has no node_1 / node_2; or an enhancer id is not chr_start0_end. The called files come from different runs or an older Cleo: rerun cleo_call_network, then network_summary_all.

Raised in: `workflow/scripts/12_network_summary/communities.py`

### CLEO-E565 <a id="e565"></a>

**The module 12 community settings are not usable.**

Fix: network_summary.communities needs resolution &gt; 0, min_module_size a whole number &gt;= 2, stability.n_seeds a whole number &gt;= 1 and stability.resolutions a list of distinct numbers &gt; 0 and name_min_stability a number from 0 to 1 (defaults: 1.0, 6, 50, [0.8, 1.0, 1.2], 0.7). See config/config.yaml.

Raised in: `workflow/scripts/12_network_summary/communities.py`

### CLEO-E580 <a id="e580"></a>

**The seed sensitivity check (prior_seed_sensitivity_all) is not set up, or a seed needs the network refit under perm_noprior (not implemented yet).**

Fix: Set prior.seed_sensitivity.enabled: true and give at least one extra seed in prior.seed_sensitivity.seeds (whole numbers, no duplicates), and keep the real prior arm in cleo.arms.priors (the network check refits it). The Detail line names the setting. With cleo.calling.mode perm_noprior the prior comparison runs, but a seed that changes the prior among the selected features stops here ("seed n changes the prior; the perm-mode network refit is not implemented yet"): the side target has no no-prior permutation null rule. Its prior_comparison.tsv / refit_plan.tsv are written; for the network check of that seed run the side target with cleo.calling.mode global_fdr in a separate run folder.

Raised in: `workflow/rules/04_prior_seed_sensitivity.smk`

### CLEO-W580 <a id="w580"></a>

**WARNING: with this seed the feature selection would pick a different feature set.**

Fix: The seed changed prior edges that order a target's candidate enhancers, so module 05's selection (select_features.R) picks other features with this seed's prior (listed in prior_comparison.tsv, level selected_features). The network check still refits on the MAIN feature set (the main feature matrices and prior strengths), so it measures the effect of the changed prior edges only, not of the changed feature set. Report both numbers.

Raised in: `workflow/rules/04_prior_seed_sensitivity.smk`, `workflow/scripts/04_prior/seed_compare_priors.R`

### CLEO-E581 <a id="e581"></a>

**The seed sensitivity check cannot change anything with this motif-cap setting.**

Fix: The seed is used only by the last tie-break of the motif promiscuity cap, in prior.motifs.cap_ties summit_then_accessibility (default) or random, and only when the cap is on (prior.motifs.max_peak_fraction &gt; 0). With keep_all or legacy_order (the keratinocyte reproduction tests) or the cap off, every seed gives the same prior: do not run prior_seed_sensitivity_all for this run.

Raised in: `workflow/rules/04_prior_seed_sensitivity.smk`

### CLEO-E582 <a id="e582"></a>

**A seed's prior differs from the main prior in a way the random tie step cannot explain.**

Fix: Only the cap's random tie-break uses the seed, so another seed may change ONLY motif rows (JASPAR) of motifs whose cut left tied peaks to the random step, and the scan's tie counts must be the same for every seed. The Detail line names what differed (a non-motif prior row, a motif row of a motif with no random ties, different tie counts, or an unreadable scan log). This means the main prior and the side run do not come from the same inputs or code (e.g. the main prior was built by an older Cleo version or before module 02 / 03 changed): rebuild the main prior first, or add the run's own seed to prior.seed_sensitivity.seeds to see whether the side run reproduces it.

Raised in: `workflow/rules/04_prior_seed_sensitivity.smk`, `workflow/scripts/04_prior/seed_compare_priors.R`

### CLEO-E583 <a id="e583"></a>

**A main-run file that the seed sensitivity check reads does not exist.**

Fix: prior_seed_sensitivity_all reads the FINISHED main run (module 02 metacells, module 03 variable genes / peaks, module 04 prior, module 05 selected features, feature matrices, prior strengths and called networks) and never makes or rewrites a main file. Run the main pipeline first (prior_all, cleo_all), then snakemake prior_seed_sensitivity_all (it takes the main files as params, so it never plans a main job). The Detail line names the missing file.

Raised in: `workflow/rules/04_prior_seed_sensitivity.smk`, `workflow/scripts/04_prior/seed_side_inputs.R`

### CLEO-E584 <a id="e584"></a>

**A network of the seed sensitivity check cannot be compared.**

Fix: The refitted single-sample network of a seed and the main run's network must be the same kind of called table: the same calling mode (mode of the two call summaries), the same columns, both fitted on all of the main run's selected features (n_pairs of each call summary = nF (nF - 1) / 2 for the nF features of selected_features.tsv) and every called node one of those features. The Detail line names the files. Usually the main run's called networks are older than its prior or features (rerun cleo_call_network for the main run), or the side folder holds results of an earlier configuration: delete results/04_prior/seed_sensitivity/ and rerun prior_seed_sensitivity_all.

Raised in: `workflow/rules/04_prior_seed_sensitivity.smk`, `workflow/scripts/04_prior/seed_compare_networks.R`

### CLEO-E590 <a id="e590"></a>

**A file a summary figure needs does not exist (module 13 summary figures).**

Fix: The Detail line names the file. Summary figures read the saved outputs of a FINISHED run under the network root (figures.summary.network_root, default results/05_cleo): run the network module first (cleo_all), or point network_root at the folder that holds group/&lt;group&gt;/&lt;arm&gt;/ and global/.

Raised in: `workflow/scripts/13_figures/summary/sf_common.py`, `workflow/scripts/13_figures/summary/sf_extract_cv_trace.R`, `workflow/scripts/13_figures/summary/sf_pagerank_noise.R`

### CLEO-E591 <a id="e591"></a>

**A table a summary figure reads lacks a column, or the run's tables disagree with each other.**

Fix: The Detail line names the table, the file and the problem. The summary figures read tables by column name and check them against each other (e.g. a summary's n_called against the edge file); a mismatch means the files come from different runs or an older Cleo version: rerun the module that writes them.

Raised in: `workflow/scripts/13_figures/summary/sf_common.py`, `workflow/scripts/13_figures/summary/sf_ego_network.py`, `workflow/scripts/13_figures/summary/sf_extract_cv_trace.R`, `workflow/scripts/13_figures/summary/sf_feature_panel.py`, `workflow/scripts/13_figures/summary/sf_link_strength.py`, `workflow/scripts/13_figures/summary/sf_network_wheels.py`, `workflow/scripts/13_figures/summary/sf_pagerank_movers.py`, `workflow/scripts/13_figures/summary/sf_pagerank_noise.R`, `workflow/scripts/13_figures/summary/sf_tuning_alpha.py`

### CLEO-E592 <a id="e592"></a>

**The figures.summary settings are not usable.**

Fix: The Detail line names the key. See docs/FIGURES.md (figures.summary) for every key, its meaning and its default; groups must name group folders of the network root, in plotting order.

Raised in: `workflow/rules/13_figures.smk`, `workflow/scripts/13_figures/summary/sf_common.py`, `workflow/scripts/13_figures/summary/sf_ego_network.py`, `workflow/scripts/13_figures/summary/sf_extract_cv_trace.R`, `workflow/scripts/13_figures/summary/sf_link_strength.py`, `workflow/scripts/13_figures/summary/sf_module_edges.py`, `workflow/scripts/13_figures/summary/sf_module_pair_edges.py`, `workflow/scripts/13_figures/summary/sf_modules_lib.py`, `workflow/scripts/13_figures/summary/sf_network_wheels.py`, `workflow/scripts/13_figures/summary/sf_pagerank_lib.py`, `workflow/scripts/13_figures/summary/sf_pagerank_movers.py`, `workflow/scripts/13_figures/summary/sf_pagerank_noise.R`, `workflow/scripts/13_figures/summary/sf_prior_with_without.py`, `workflow/scripts/13_figures/summary/sf_table_s1.py`, `workflow/scripts/13_figures/summary/sf_venn.py`

### CLEO-E593 <a id="e593"></a>

**The module table given for the module figures is not usable.**

Fix: figures.summary.modules.table must be a TSV with the columns node and module (one row per node; node = a feature name exactly as in selected_features.tsv); modules.names (optional) a TSV with module and name. By default the module figures use the module 12 communities; a table of your own must have these columns.

Raised in: `workflow/scripts/13_figures/summary/sf_common.py`, `workflow/scripts/13_figures/summary/sf_module_edges.py`, `workflow/scripts/13_figures/summary/sf_module_table.py`, `workflow/scripts/13_figures/summary/sf_modules_lib.py`, `workflow/scripts/13_figures/summary/sf_pagerank_lib.py`

### CLEO-W594 <a id="w594"></a>

**WARNING: the configured figure font is not installed; the figures use a fallback font.**

Fix: figures.summary.style.font names a font matplotlib cannot find (the approved style is Arial; Helvetica is the alternative). The figures are drawn with the fallback named in the Detail line (Helvetica / Arial if one is installed, else DejaVu Sans, which matplotlib ships). For the approved look install Arial (e.g. conda-forge mscorefonts or a system TrueType font) and rerun summary_figures_all.

Raised in: `workflow/scripts/13_figures/summary/sf_common.py`

### CLEO-E595 <a id="e595"></a>

**A summary figure check failed.**

Fix: Internal consistency check of a summary figure (the Detail line says which). The plotted numbers would not match the saved outputs: please report it with the Detail line.

Raised in: `workflow/scripts/13_figures/summary/sf_common.py`

### CLEO-E596 <a id="e596"></a>

**A Python package a summary figure needs is missing from the figures' environment.**

Fix: The Detail line names the package. The summary-figure rules run in workflow/envs/figures_summary.yaml (the scanpy_embed pins + pyarrow); rebuild that env (snakemake --use-conda --conda-frontend conda) or install the package in the Python you run the script with.

Raised in: `workflow/scripts/13_figures/summary/sf_common.py`

## Resources and environments

### CLEO-E801 <a id="e801"></a>

**A downloaded resource failed its checksum.**

Fix: The downloaded copy was deleted (nothing is kept that failed the check). Rerun; if it fails again, the file at the source (Zenodo record or resources.base_url) is not the version in resources/manifest.yaml: check resources.base_url, or report it.

Raised in: `workflow/rules/common/resources.smk`, `workflow/scripts/00_inputs/download_resource.py`

### CLEO-E802 <a id="e802"></a>

**Unknown resource id.**

Fix: Internal: the id is not in resources/manifest.yaml.

Raised in: `workflow/rules/common/resources.smk`, `workflow/scripts/00_inputs/download_resource.py`

### CLEO-E803 <a id="e803"></a>

**A required software package has the wrong version.**

Fix: Rebuild the conda environments (snakemake --use-conda --conda-frontend conda --conda-create-envs-only).

Raised in: (not raised in v0.1.0)

### CLEO-E804 <a id="e804"></a>

**A GPU was required but none is visible.**

Fix: Run the rule on a GPU node (profile / sbatch --gres=gpu:1), or set preprocessing.rna_doublets.require_gpu: false to run on CPU (much slower).

Raised in: `workflow/rules/01_preprocessing.smk`, `workflow/scripts/01_preprocessing/remove_rna_doublets.py`

### CLEO-E805 <a id="e805"></a>

**MACS2 was not found in the rule's software environment.**

Fix: Rebuild the conda environments (snakemake --use-conda --conda-frontend conda --conda-create-envs-only). Cleo never uses a MACS2 from a personal path.

Raised in: `workflow/scripts/02_metacells/call_peaks.R`

### CLEO-E806 <a id="e806"></a>

**A file shipped with Cleo's code (workflow/resources) is not the recorded version.**

Fix: Its md5 must match workflow/resources/MD5SUMS (the Detail line names the file and both md5s). Restore it: git checkout -- &lt;file&gt; (or use a fresh copy of the Cleo code). Developers who changed it ON PURPOSE: update MD5SUMS, then force the steps that use it to rerun (e.g. snakemake -R prep_rna_qc2_genes ...): Cleo ignores the timestamps of these files, so it never reruns steps just because they changed.

Raised in: `workflow/rules/01_preprocessing.smk`, `workflow/rules/02_metacells.smk`, `workflow/rules/common/resources.smk`, `workflow/scripts/00_inputs/h5mu_qc_entry.py`

### CLEO-E807 <a id="e807"></a>

**A resource file could not be downloaded.**

Fix: The Detail line names the file and the URL. Check the network connection; set resources.base_url to a reachable copy (a mirror, or file:///folder holding the files); or copy the file into resources.cache_dir yourself under the name and with the md5 in resources/manifest.yaml. Offline, resources.base_url or a manual copy is needed (Cleo resources record, DOI 10.5281/zenodo.25751620; docs, Recreate the paper figures, 'Use a local or mirrored copy of the Zenodo records'). Demo and paper runs check this already in the dry run. An HTTP timeout or 5xx error (e.g. 504 Gateway Time-out) means Zenodo was briefly busy: run the same command again; files already downloaded are kept and only the missing ones are fetched.

Raised in: `workflow/rules/common/resources.smk`, `workflow/scripts/00_inputs/download_resource.py`

### CLEO-E808 <a id="e808"></a>

**This resource is not redistributed, so Cleo does not download it.**

Fix: The Detail line names the file. Copy your own licensed copy into resources.cache_dir under that name (its md5 is checked against resources/manifest.yaml), or use a prior without it: prior.tissue_preset monocyte or islet, or prior.source: user with your own prior file (docs: Build your own prior).

Raised in: `workflow/rules/common/resources.smk`, `workflow/scripts/00_inputs/download_resource.py`

### CLEO-E809 <a id="e809"></a>

**The demo data cannot be fetched: no source.**

Fix: The Detail line says why. Without a demo data record in resources/manifest.yaml (record placeholder), or offline, set demo_data.base_url to a copy (a mirror URL, or file:///folder holding cleo_demo_&lt;dataset&gt;.zip), or download the record by hand and unpack it as demo_data/ in the folder you run snakemake from. Offline, the run also needs resources.base_url (a copy of the Cleo resources record): docs, Recreate the paper figures, 'Use a local or mirrored copy of the Zenodo records'.

Raised in: `workflow/rules/common/demo_data.smk`

### CLEO-E810 <a id="e810"></a>

**The demo data download failed.**

Fix: The Detail line names the URL and the error. Check the network connection (or use demo_data.base_url with a reachable copy), or download the record by hand and unpack it as demo_data/ (docs: Recreate the paper figures). An HTTP timeout or 5xx error (e.g. 504 Gateway Time-out) means Zenodo was briefly busy: run the same command again; nothing partial was kept, so the download starts afresh.

Raised in: `workflow/rules/common/demo_data.smk`

### CLEO-E811 <a id="e811"></a>

**The demo data are not the recorded version (md5 mismatch or missing files).**

Fix: The Detail line names the files. A downloaded zip that fails the check is not kept. For demo_data/&lt;dataset&gt;/ that was changed or is incomplete: delete that folder and rerun (Cleo downloads it again), or unpack a fresh copy of the record. Cleo never runs on demo data that fail the check.

Raised in: `workflow/rules/common/demo_data.smk`

### CLEO-E812 <a id="e812"></a>

**demo_data.dir is not supported: the demo data are always read from demo_data/ in the folder you run snakemake from.**

Fix: Delete demo_data.dir from your config. The demo and paper configs (config/demo/) read the sample sheet and inputs.matrices from demo_data/&lt;dataset&gt;/, so the checked copy must be there. To keep the data on another disk, make demo_data/ a symbolic link to the folder that holds the unpacked datasets (monocytes/, t2d/).

Raised in: `workflow/rules/common/config.smk`, `workflow/rules/common/demo_data.smk`

## Internal checks

### CLEO-E901 <a id="e901"></a>

**An internal consistency check failed.**

Fix: This should not happen. Please report it with the rule's log file; the Detail line says which check failed.

Raised in: `workflow/rules/02_metacells.smk`, `workflow/rules/04_prior_seed_sensitivity.smk`, `workflow/rules/05_cleo.smk`, `workflow/rules/12_network_summary.smk`, `workflow/scripts/00_inputs/h5mu_qc_entry.py`, `workflow/scripts/00_inputs/import_matrices.R`, `workflow/scripts/01_preprocessing/build_atac_arrow.R`, `workflow/scripts/02_metacells/call_peaks.R`, `workflow/scripts/02_metacells/count_peaks.R`, `workflow/scripts/02_metacells/make_metacell_bigwigs.py`, `workflow/scripts/02_metacells/make_metacell_fragments.py`, `workflow/scripts/03_features/combine_genes.R`, `workflow/scripts/03_features/combine_peaks.R`, `workflow/scripts/03_features/features_lib.R`, `workflow/scripts/03_features/subset_metacells.py`, `workflow/scripts/04_prior/prior_lib.R`, `workflow/scripts/04_prior/seed_compare_networks.R`, `workflow/scripts/04_prior/seed_compare_priors.R`, `workflow/scripts/05_cleo/build_feature_matrix.R`, `workflow/scripts/05_cleo/call_lib.R`, `workflow/scripts/05_cleo/call_network.R`, `workflow/scripts/05_cleo/compare_groups.R`, `workflow/scripts/05_cleo/compare_lib.R`, `workflow/scripts/05_cleo/compare_views.R`, `workflow/scripts/05_cleo/fit_fusion.R`, `workflow/scripts/05_cleo/fusion_effect.R`, `workflow/scripts/05_cleo/perm_null.R`, `workflow/scripts/05_cleo/prior_floor_warnings.R`, `workflow/scripts/05_cleo/select_lib.R`, `workflow/scripts/12_network_summary/annotate_tfs.R`, `workflow/scripts/12_network_summary/collect_prior_effect.R`, `workflow/scripts/12_network_summary/collect_values.R`, `workflow/scripts/12_network_summary/communities.py`, `workflow/scripts/12_network_summary/ns_lib.R`, `workflow/scripts/12_network_summary/prior_effect_sample.R`, `workflow/scripts/12_network_summary/summarise_features.py`, `workflow/scripts/common/cleo_networks.R`, `workflow/scripts/common/cleo_tables.py`

### CLEO-E999 <a id="e999"></a>

**Unregistered error code.**

Fix: Internal: add the code to error_registry.yaml.

Raised in: `workflow/rules/common/errors.smk`, `workflow/scripts/00_inputs/import_matrices.R`, `workflow/scripts/common/cleo_errors.R`, `workflow/scripts/common/cleo_errors.py`
