# Configuration keys

Every key of `config/config.yaml`. The config is validated against `workflow/schemas/config.schema.yaml`
before any rule runs: unknown keys are rejected and a missing required key stops the run. Defaults below are
the values in `config/config.yaml`. A few blocks also have schema defaults (they are filled in when a block or
key is missing): `run_summary`, `metacell_fragments`, `prior.seed_sensitivity` and some keys marked in the schema.

This page is written by `python docs/make_config_md.py` from the schema descriptions (or the comment next to
the key in `config/config.yaml` when the schema has none).


## `run_name`

| key | default | allowed | description |
|---|---|---|---|
| `run_name` | `my_cleo_run` | string | Short name of this analysis (used in report titles). |

## `output_dir`

| key | default | allowed | description |
|---|---|---|---|
| `output_dir` | `output` | string | Where results/, logs/ and benchmarks/ are written. |

## `demo_data`

Demo / paper configs only (config/demo/): the demo dataset this run uses. Before the sample sheet is read, demo_data/&lt;dataset&gt;/ (in the folder you run snakemake from; fixed, because the demo configs read their inputs from there) is downloaded from the demo data record when it is missing (md5-checked, unpacked), and checked against its MD5SUMS.txt when present (CLEO-E809 / E810 / E811). null = not a demo run.

| key | default | allowed | description |
|---|---|---|---|
| `demo_data.dataset` | (not in the default config) | `monocytes` \| `t2d` | Which dataset of the demo data record. |
| `demo_data.base_url` | (not in the default config) | string or null | Where cleo_demo_&lt;dataset&gt;.zip is fetched from: null = the demo record of resources/manifest.yaml (Zenodo); or a mirror URL / file:///folder. The reference files have their own source key, resources.base_url (offline, set both). |

## `metadata`

| key | default | allowed | description |
|---|---|---|---|
| `metadata` | `config/metadata.csv` | string | Sample sheet (CSV, one row per sample). See config/metadata.example.csv. |

## `organism`

| key | default | allowed | description |
|---|---|---|---|
| `organism` | `hg38` | `hg38` | Genome build. v0.1.0 supports hg38 only (mm10 planned). |

## `seed`

| key | default | allowed | description |
|---|---|---|---|
| `seed` | `42` | integer (&gt;= 0) | The one random seed for every Cleo script (python random, numpy; torch via scvi-tools in SOLO). Required, no default inside the scripts. GPU steps are still not bit-for-bit reproducible. |

## `entry_point`

| key | default | allowed | description |
|---|---|---|---|
| `entry_point` | `raw` | `raw` \| `h5mu_qc` \| `matrices` | Where Cleo starts: raw Cell Ranger ARC files, ONE multi-sample .h5mu of QC'd cells (h5mu_qc, see inputs.h5mu_qc), or ready feature matrices (matrices: starts at module 05, the network fit; see inputs.matrices). |

## `inputs`

| key | default | allowed | description |
|---|---|---|---|
| `inputs.raw` | `{"matrix_h5_dir": "data/rna", "fragments_dir": "data/atac"}` | null or object |  |
| `inputs.h5mu_qc` | `null` | null or object | entry_point h5mu_qc: ONE multi-sample MuData of QC'd cells (e.g. a preprocessed object from another analysis), split into samples by an obs column. Cells are used as they are (no CellBender / cell QC / SOLO / ArchR; the raw route's gene QC, mito + ribosomal list, IS applied); Cleo makes its own RNA embedding + SEACells metacells and sums the per-cell peak counts per metacell. null (or left out) for every other entry point. All six keys are required when it is set. |
| `inputs.matrices` | `null` | null or object | entry_point matrices: start at module 05 (the network fit) from ready inputs: one feature matrix per sample, the feature table and the prior edge list (e.g. the Cleo demo data). Modules 01-04 are skipped. null (or left out) for every other entry point. |

## `preprocessing`

| key | default | allowed | description |
|---|---|---|---|
| `preprocessing.ambient_rna_removal` | `true` | boolean | Run CellBender on the raw matrix (true) or use Cell Ranger's filtered matrix (false). |
| `preprocessing.cellbender` | (block) | | CellBender settings; Peaks = the ATAC counts in the ARC .h5 (RNA-only model) |
| `preprocessing.cellbender.epochs` | `150` | integer (&gt;= 1) |  |
| `preprocessing.cellbender.fpr` | `0.01` | number (&gt;= 0, &lt;= 1) |  |
| `preprocessing.cellbender.exclude_feature_types` | `["Peaks"]` | array | Feature types CellBender leaves untouched and does not model (--exclude-feature-types). Default: the ATAC 'Peaks' stored in Cell Ranger ARC .h5 files, so the ambient model and cell calls use gene expression only. [] = model every feature type. |
| `preprocessing.celltype_selection` | (block) | | Optional manual cell-type selection before metacelling. Rules prep_summarise_rna_clusters, prep_select_celltypes, prep_embed_rna_selected. |
| `preprocessing.celltype_selection.enabled` | `false` | boolean | Keep only chosen Leiden clusters per sample before metacelling. true + no clusters_file (or a path that does not exist yet) = the run stops normally after clustering and writes ONE cluster PDF + a selection template in results/01_preprocessing/global/rna/. The selected cells are then embedded again on their own (new HVGs, PCA, elbow) before SEACells. |
| `preprocessing.celltype_selection.clusters_file` | `null` | string or null | CSV with columns Sample_ID,Select_Clusters,Clusters_Fingerprint: one row per sample; Select_Clusters = the Leiden clusters to keep, comma-separated (e.g. "2,5"). Start from the template next to the cluster PDF; the fingerprint stops the run (CLEO-E212) if the clusters changed since. See config/celltypes.example.csv. |
| `preprocessing.celltype_selection.marker_genes` | `[]` | array | Genes painted on the per-sample UMAPs in the cluster PDF and on the selection figure, and reported (kept vs removed cells) after selection. A gene that is not in a sample is skipped with warning CLEO-W209. |
| `preprocessing.rna_qc` | (block) | |  |
| `preprocessing.rna_qc.min_genes` | `100` | integer (&gt;= 1) | RNA QC part 1: keep cells with at least this many detected genes (&gt;=). |
| `preprocessing.rna_qc.min_cells` | `3` | integer (&gt;= 1) | RNA QC part 1: keep genes detected in at least this many cells (&gt;=). |
| `preprocessing.rna_qc.max_genes` | `4000` | integer (&gt;= 1) | RNA QC part 1: keep cells with FEWER detected genes than this (&lt;). Old pipelines: 4000 (hard-coded). |
| `preprocessing.rna_qc.mito` | (block) | | RNA QC part 1, mitochondrial % filter (applied after the min_genes / min_cells / max_genes filters, as before). |
| `preprocessing.rna_qc.mito.mode` | `auto` | `auto` \| `manual` | auto (default): per sample, cut = median + n_mads x MAD of the mito % of the cells entering the mito filter (MAD scaled x1.4826, as R mad() / scater isOutlier(type='higher'), upper side only); keep cells with mito % &lt;= cut. Stops with CLEO-E211 if MAD is 0. manual: keep cells with mito % &lt; manual_max_percent (the old operator). |
| `preprocessing.rna_qc.mito.n_mads` | `3` | number (&gt; 0) | number of scaled MADs above the median (scater default: 3). auto: sets the cut. manual: report only (what auto would give). |
| `preprocessing.rna_qc.mito.manual_max_percent` | `30` | number (&gt;= 0, &lt;= 100) | manual only: keep cells with mito % BELOW this (&lt;). Old pipelines: 30 (hard-coded). |
| `preprocessing.rna_qc.ribosomal_genes_file` | `builtin` | string | RNA QC part 2: ribosomal genes removed before normalisation, matched EXACTLY by gene name. builtin (default) = KEGG_RIBOSOME (MSigDB) plus RPS14, which KEGG_RIBOSOME lacks (89 genes, workflow/resources/ribosomal_genes_KEGG_RIBOSOME.txt); or a path to a text file, one gene symbol per line ('#' lines ignored). A missing file stops the run (CLEO-E206). |
| `preprocessing.rna_embedding` | (block) | | Single-cell RNA embedding, rules prep_embed_rna and prep_embed_rna_selected: HVGs -&gt; PCA -&gt; automatic elbow -&gt; neighbours -&gt; UMAP -&gt; Leiden (igraph). The elbow PCs also build the SEACells kernel. |
| `preprocessing.rna_embedding.n_hvg` | `2000` | integer (&gt;= 50) | Highly variable genes used for the PCA (scanpy highly_variable_genes n_top_genes; default 2000). |
| `preprocessing.rna_embedding.hvg_flavor` | `seurat` | `seurat` | scanpy flavour, computed on the log1p-normalised data (seurat only). |
| `preprocessing.rna_embedding.n_pcs_computed` | `50` | integer (&gt;= 2) | PCs computed before choosing the elbow (default 50; also capped at cells - 1 and HVGs - 1). |
| `preprocessing.rna_embedding.n_pcs` | `auto` | `auto` or integer (&gt;= 2) | auto (default) = per-sample kneedle elbow on the PCA variance ratio (kneed KneeLocator, convex, decreasing), clamped to [n_pcs_min, n_pcs_max]; a whole number = use exactly that many PCs (manual override, e.g. 40 if most samples clamp to the minimum). |
| `preprocessing.rna_embedding.n_pcs_min` | `10` | integer (&gt;= 2) | Lowest number of PCs the elbow may give (default 10). |
| `preprocessing.rna_embedding.n_pcs_max` | `50` | integer (&gt;= 2) | Highest number of PCs the elbow may give (default 50). |
| `preprocessing.rna_embedding.kneedle_sensitivity` | `1.0` | number (&gt; 0) | kneed KneeLocator S (default 1). |
| `preprocessing.rna_embedding.n_neighbors` | `10` | integer (&gt;= 2) | Neighbours of the single-cell kNN graph used for UMAP and Leiden (default 10, as the earlier analyses). |
| `preprocessing.rna_embedding.leiden_resolution` | `1.0` | number (&gt; 0) | Leiden resolution for the single-cell clusters (igraph flavour, 2 iterations; default 1). Higher = more, smaller clusters (more choice when selecting cell types). |
| `preprocessing.rna_doublets` | (block) | | SOLO (scvi-tools) doublet calling, rule prep_remove_rna_doublets. The seed is the top-level 'seed'. |
| `preprocessing.rna_doublets.require_gpu` | `true` | boolean | GPU switch for this step only. true (default) = stop with CLEO-E804 if no CUDA GPU is visible, as the old pipelines did. false = use the GPU if one is visible, otherwise run on CPU (much slower). The log says which device was used. |
| `preprocessing.rna_doublets.threads` | `8` | integer (&gt;= 1) | CPU threads for SOLO (the rule's threads; old pipelines: 8). On Slurm the profile asks for the same number of CPUs. |
| `preprocessing.rna_doublets.save_models` | `true` | boolean | true = keep the trained scVI and SOLO models in solo_models/ (reusable in other scvi-tools steps). false = do not write them. |
| `preprocessing.rna_doublets.scvi_max_epochs` | (not in the default config) | integer or null (&gt;= 1) | TEST ONLY. Leave out (or null) for real runs = scvi-tools default, as the earlier analyses. Only .test sets a small number. |
| `preprocessing.rna_doublets.solo_max_epochs` | (not in the default config) | integer or null (&gt;= 1) | TEST ONLY. Leave out (or null) for real runs = scvi-tools default (400, early stopping), as the earlier analyses. Only .test sets a small number. |
| `preprocessing.atac_qc` | (block) | | ArchR createArrowFiles cell filters, rule prep_build_atac_arrow (entry_point raw). |
| `preprocessing.atac_qc.min_tss_enrichment` | `4` | number (&gt;= 0) | ArchR minTSS: cells below are not written to the Arrow file (earlier analyses: 1.2). |
| `preprocessing.atac_qc.min_fragments` | `1000` | integer (&gt;= 1) | ArchR minFrags (earlier analyses: 1000). |
| `preprocessing.atac_qc.max_fragments` | `100000` | integer (&gt;= 1) | ArchR maxFrags (ArchR default 100000, used by the earlier analyses without saying so). |
| `preprocessing.atac_doublets` | (block) | | ArchR doublet calls (addDoubletScores + filterDoublets), rule prep_build_atac_arrow. Defaults = the earlier analyses (ArchR defaults). |
| `preprocessing.atac_doublets.k` | `10` | integer (&gt;= 1) | addDoubletScores k. |
| `preprocessing.atac_doublets.knn_method` | `UMAP` | `UMAP` \| `LSI` | addDoubletScores knnMethod. |
| `preprocessing.atac_doublets.lsi_method` | `1` | `1` \| `2` \| `3` | addDoubletScores LSIMethod. |
| `preprocessing.atac_doublets.filter_ratio` | `1` | number (&gt; 0) | filterDoublets filterRatio: removes up to filter_ratio x n^2 / 100000 cells per sample. |
| `preprocessing.atac_doublets.cut_enrich` | `1` | number | filterDoublets cutEnrich: only cells with DoubletEnrichment &gt;= this can be removed. |

## `archr`

| key | default | allowed | description |
|---|---|---|---|
| `archr.threads` | `4` | integer (&gt;= 1) | Threads for the ArchR steps prep_build_atac_arrow and mc_call_peaks (old GenerateArrows.R used 4). |

## `peaks`

| key | default | allowed | description |
|---|---|---|---|
| `peaks.source` | `call` | `call` \| `user` | Call peaks from the data (default) or use a user BED. Either way the peak set every later module reads is results/02_metacells/global/atac/peaks.bed (entry_point raw). entry_point h5mu_qc: must be call, read as 'the peaks of the object' (nothing is called; the peak set is results/00_inputs/global/h5mu_qc/peaks.bed); user stops with CLEO-E013. |
| `peaks.user_bed` | `null` | string or null | BED (0-based, tab-separated, hg38 UCSC chromosome names) used when source = user. Required then (CLEO-E011 at start-up). |
| `peaks.user_bed_remove_blacklisted` | `false` | boolean | source = user only. false (default) = use the BED as given and report how many peaks overlap the ArchR hg38 blacklist; true = remove those peaks. Called peaks (source = call) always lose every peak that overlaps the blacklist by at least 1 bp; a peak only adjacent to it (no shared base) is kept. |
| `peaks.count_ceiling` | `4` | integer (&gt;= 1) | addPeakMatrix ceiling: max insertions counted per cell per peak (ArchR default 4). |
| `peaks.calling` | (block) | | ArchR addGroupCoverages / addReproduciblePeakSet (MACS2), rule mc_call_peaks. Defaults = the ArchR 1.0.3 defaults the earlier analyses used. |
| `peaks.calling.extend_summits` | `250` | integer (&gt;= 1) | Peak half-width; peaks are 2 x this + 1 bp (250 -&gt; 501 bp). |
| `peaks.calling.reproducibility` | `2` | string | addReproduciblePeakSet reproducibility (ArchR syntax, e.g. "2"). |
| `peaks.calling.q_cutoff` | `0.1` | number (&gt; 0, &lt;= 1) | MACS2 q-value cut-off. |
| `peaks.calling.peaks_per_cell` | `500` | integer (&gt;= 1) | Cap on peaks per group = peaks_per_cell x cells in the group. |
| `peaks.calling.max_peaks` | `150000` | integer (&gt;= 1) | Cap on peaks per group. |
| `peaks.calling.min_cells` | `25` | integer (&gt;= 1) | addReproduciblePeakSet minCells: groups with fewer cells give no peaks (warning CLEO-W321). |
| `peaks.calling.coverage_min_cells` | `40` | integer (&gt;= 1) | addGroupCoverages minCells. |
| `peaks.calling.coverage_max_cells` | `500` | integer (&gt;= 1) | addGroupCoverages maxCells (cells sampled per pseudo-replicate). |
| `peaks.calling.min_replicates` | `2` | integer (&gt;= 1) | addGroupCoverages minReplicates. |
| `peaks.calling.max_replicates` | `5` | integer (&gt;= 1) | addGroupCoverages maxReplicates. |
| `peaks.calling.sample_ratio` | `0.8` | number (&gt; 0, &lt;= 1) | addGroupCoverages sampleRatio. |

## `metacells`

| key | default | allowed | description |
|---|---|---|---|
| `metacells.requested_metacells` | `150` | integer (&gt;= 10) | SEACells metacells per sample, a fixed number (default 150, tunable). Must be below the number of cells (CLEO-E301); warning CLEO-W301 when 5 % or more of the metacells hold a single cell. |
| `metacells.n_waypoint_eigs` | `10` | integer (&gt;= 1) | SEACells n_waypoint_eigs (earlier analyses: 10). |
| `metacells.kernel_n_neighbors` | `15` | integer (&gt;= 2) | SEACells n_neighbors (default 15 = the SEACells default). It sets the neighbours of SEACells' own kernel AND the number of diffusion components used to place the starting metacells. |
| `metacells.convergence_epsilon` | `1e-05` | number (&gt; 0) | SEACells convergence_epsilon (old: 1e-5): converged when one iteration changes the RSS by less than epsilon x the starting RSS. |
| `metacells.min_iter` | `10` | integer (&gt;= 1) | SEACells fit min_iter (old: 10). |
| `metacells.max_iter` | `100` | integer (&gt;= 1) | SEACells fit max_iter (old: 100). No convergence by then stops the run (CLEO-E302). |
| `metacells.extra_steps` | `5` | integer (&gt;= 0) | Extra SEACells update steps after the fit (default 5; they change the labels). |
| `metacells.embedding` | (block) | | Metacell RNA PCA / UMAP / Leiden, rule mc_embed_metacells_rna; the clusters are 'seacells_leiden' (the peak-calling groups); the earlier analyses' values. |
| `metacells.embedding.n_pcs` | `40` | integer (&gt;= 2) | Fixed cap on PCs, all genes (default 40, no elbow); also capped at metacells - 1. |
| `metacells.embedding.n_neighbors` | `10` | integer (&gt;= 2) | Neighbours of the metacell graph (old: 10). |
| `metacells.embedding.leiden_resolution` | `1.0` | number (&gt; 0) | Leiden resolution of seacells_leiden (igraph, 2 iterations; old: 1). |
| `metacells.rna_cells` | `all` | `all` \| `drop_atac_doublets` \| `paired_only` | Which cells the RNA metacells are built from. all (default, as the earlier analyses): every good RNA cell (SOLO singlets); ArchR doublets are removed from the ATAC side only, and cells without a usable ATAC profile stay. drop_atac_doublets: ArchR doublets also leave the RNA side. paired_only: only cells that count on both sides (ATAC QC passed, no doublet by SOLO or ArchR); smaller metacells. With a non-default value the RNA metacells wait for ArchR (prep_build_atac_arrow) and depend on the ATAC settings (TSS / fragment cuts, ArchR doublet calls). |
| `metacells.atac` | (block) | | Minimum ATAC coverage per metacell : report only (null) by default. |
| `metacells.atac.min_atac_cells` | `3` | integer or null (&gt;= 1) | Drop metacells with fewer ATAC member cells (null = report only; metacells with 0 ATAC cells or 0 ATAC counts are always dropped, as the old code). |
| `metacells.atac.min_atac_fraction` | `null` | number or null (&gt;= 0, &lt;= 1) | Drop metacells where a smaller fraction of members has ATAC (null = report only). |

## `features`

| key | default | allowed | description |
|---|---|---|---|
| `features.n_hvg` | `1000` | integer (&gt;= 1) | Module 03: the FINAL number of variable genes, ranked across samples by their combined percentile (rank_method), before force_include genes are added. Fewer are kept (with a NOTE) if fewer genes have a combined score &gt; 0. The per-sample top-n_hvg lists are diagnostics only. |
| `features.hvp_top_percent` | `10` | number (&gt;= 0, &lt;= 100) | Module 03: percentage of the peaks detected in EVERY sample that are kept (ceiling(n x p / 100), by combined percentile) BEFORE the ENCODE enhancer-like (pELS/dELS) filter . Default 10. |
| `features.rank_method` | `min` | `min` \| `mean` | Module 03: how the per-sample percentiles are combined. min (default) = a feature must be variable in every sample; mean = average percentile. |
| `features.min_detected_fraction` | `0.1` | number (&gt; 0, &lt;= 1) | Module 03: a gene or peak is ranked in a sample only if it is detected (count &gt; 0) in at least this fraction of that sample's metacells (default 0.10). Applied as a whole number of metacells: the smallest k with k / n &gt;= fraction. Must be &gt; 0 (0 would let features with no counts in a sample into the VST) and &lt;= 1. |
| `features.window_bp` | `250000` | integer (&gt;= 1000) | Module 05: an enhancer can be paired with a variable gene if the enhancer's midpoint lies within this many bp of one of the gene's TSSs (default 250000). |
| `features.n_targets` | `100` | integer (&gt;= 1) | Module 05: at most this many NON-TF target genes (TFs are always features; forced genes count toward it). |
| `features.min_enhancer_score` | `0` | number (&gt;= 0, &lt;= 1) | Module 05: lowest combined score (module 03) of a candidate enhancer. Default 0 = every variable ELS peak (module 03 already keeps only the top hvp_top_percent); a high value such as 0.8 can select no enhancer when there are many samples (min rule). 0 candidate pairs stops the run (CLEO-E412). |
| `features.max_features` | `250` | integer (&gt;= 10) | Module 05 budget: TFs + target genes + enhancers. |
| `features.min_tss_dist_bp` | `2000` | integer (&gt;= 0) | Module 05: an enhancer is distal if its midpoint is more than this many bp from ANY knownGene TSS (unstranded); closer peaks are removed before pairing. 0 = off. |
| `features.tf_target_mode` | `all_first` | `all_first` \| `ranked` \| `none` | Module 05: TFs as target genes. all_first (default) = TFs with candidate enhancers are taken first, then the other genes by score; ranked = TFs compete with the other genes by score; none = TFs are never targets (they are still features). |
| `features.exclude_targets` | `[]` | array | Module 05: genes never used as targets (a TF in this list is still a feature). |
| `features.force_include` | `[]` | array | Genes always kept (e.g. a key TF), in module 03 (added to the variable genes after ranking) AND module 05. Each must be detected in every sample (else CLEO-E403). |
| `features.identity_tfs` | (block) | | Identity TFs. Module 03 adds to the variable genes (flag identity_tf in variable_genes.tsv, NOT counted in n_hvg, like force_include) every gene that (1) is a Lambert 2018 TF with &gt;= 1 motif in the JASPAR CORE PWM file (module 04's TF criteria), (2) is in the top mean_expression_top_fraction of mean expression (log1p CP10k over the sample's metacells, ranked among the genes passing detection) in EVERY sample, and (3) passes detection, has percentile &gt; 0, VST variance &gt; 0 and is not constant in EVERY sample (no dummy features, CLEO-E501). They are TFs in module 04 (reason identity_tf) and always features in module 05. Per-sample counts and the final list are logged (feat_combine_genes); near misses give CLEO-W404; every TF of the data is listed in identity_tfs.tsv. |
| `features.identity_tfs.enabled` | `false` | boolean | false (default; the rule picks broad / long genes): no identity TFs (also the keratinocyte reproduction tests). true: apply the rule. |
| `features.identity_tfs.mean_expression_top_fraction` | `0.1` | number (&gt; 0, &lt;= 1) | Top fraction of mean expression a TF must reach in EVERY sample (0.10 = the top 10 %): rank &lt;= k with k the smallest whole number with k / n &gt;= fraction, n = genes passing detection in that sample; ties share the best rank. |

## `prior`

| key | default | allowed | description |
|---|---|---|---|
| `prior.source` | `zenodo` | `zenodo` \| `user` | Prebuilt per-tissue prior from Zenodo (default) or your own parquet. |
| `prior.tissue_preset` | `null` | `skin` \| `monocyte` \| `islet` \| `None` | No default: choose it (CLEO-E416 when prior.source is zenodo and it is not set). Which prebuilt general prior (PCHi-C and ChIP-Atlas layers are tissue-specific): monocyte and islet are downloaded; skin needs your copy of the file. For another tissue build your own and use prior.source: user. |
| `prior.user_parquet` | `null` | string or null | prior.source user: parquet with node_1, node_2, method; every row links one region chr-start-end to one gene/TF (CLEO-E407). |
| `prior.extra_tfs` | `[]` | array | Module 04: genes added to the TF list although they have no JASPAR CORE motif; each must be a Lambert 2018 TF and a variable gene, else ignored with CLEO-W402. |
| `prior.drop_methods` | `[]` | array | Layers (method labels) of the general prior to leave out, e.g. [Genehancer] (GeneHancer licence: LifeMap terms forbid use in a pipeline / statistical-learning tool without written consent). Default []: every layer of the file is used. |
| `prior.tss_layer` | (block) | | The TSS±25kb layer (strand-aware RefSeq transcript TSS +/- 25 kb) built in the pipeline (rule prior_tss_links). |
| `prior.tss_layer.enabled` | `true` | boolean | true (default): build it in the pipeline and drop the general prior's own TSS±25kb rows; false: use the general prior's TSS±25kb rows, if any. |
| `prior.motifs` | (block) | | Module 04 JASPAR 2024 scan of the variable ENCODE enhancer-like peaks (values fixed in advance). |
| `prior.motifs.p_cutoff` | `1e-05` | number (&gt; 0, &lt; 1) | motifmatchr p-value cut-off (default 1e-05). Write it as a float (1.0e-05). |
| `prior.motifs.centre_window_bp` | `150` | integer (&gt;= 0) | Keep hits whose centre is within +/- this many bp of the peak centre (default 150; 0 = off). |
| `prior.motifs.max_peak_fraction` | `0.1` | number (&gt;= 0, &lt; 1) | Promiscuity cap: a motif hitting more than this fraction of the scanned peaks keeps its ceiling(fraction x peaks) best-scoring peaks (default 0.10; 0 = off). |
| `prior.motifs.cap_ties` | `summit_then_accessibility` | `summit_then_accessibility` \| `random` \| `keep_all` \| `legacy_order` | Peaks tied at the cap's cut score. summit_then_accessibility (default) = exactly the 10 % slots: ties broken by the motif hit's distance to the peak centre (= summit for ArchR's fixed-width peaks), then by the peak's mean accessibility over all metacells of the run (log1p CP10k), then at random (seed; independent of the peak order); random = random among the tied peaks; keep_all = keep every tied peak (more than 10 %); legacy_order = the genomic-order choice of the original keratinocyte analysis (its reproduction tests only; a chromosome bias). CLEO-W403 names each motif whose cut falls in a tie. |
| `prior.motifs.legacy_coordinates` | (not in the default config) | boolean | Keratinocyte reproduction tests ONLY: read the peak BED start as a 1-based start (the original analysis's 501 bp GRanges). Default false = correct BED reading (start0 + 1). |
| `prior.motifs.unvalidated` | (block) | | JASPAR UNVALIDATED PWMs |
| `prior.motifs.unvalidated.use` | `true` | boolean | Also scan JASPAR 2024 UNVALIDATED. |
| `prior.motifs.unvalidated.species` | `["Homo sapiens", "Mus musculus"]` | array | Keep UNVALIDATED motifs with one of these species tags. |
| `prior.motifs.unvalidated.keep_dimers` | `false` | boolean | Keep UNVALIDATED heterodimer motifs. |
| `prior.motifs.unvalidated.only_genes_without_core` | `true` | boolean | UNVALIDATED edges only for genes WITHOUT a JASPAR CORE motif. |
| `prior.seed_sensitivity` | (block) | | Opt-in SIDE target prior_seed_sensitivity_all (not part of `all`). Re-runs the motif scan (the only step of the prior that uses the seed: the cap's last, random tie-break) once per extra seed into results/04_prior/seed_sensitivity/seed_&lt;n&gt;/, compares each seed's prior with the main one (seed: the run's seed) and, if a seed changes the prior among the selected features, refits the real-arm single-sample networks with it and compares the called edges. Never writes a main output: the side rules take the main-run files as params, not inputs, so the side target cannot plan a main job. |
| `prior.seed_sensitivity.enabled` | `true` | boolean | true: the side target can be run (snakemake prior_seed_sensitivity_all); false: requesting it stops with CLEO-E580. The keratinocyte reproduction tests keep it false. |
| `prior.seed_sensitivity.seeds` | `[1, 2, 3]` | array | Extra seeds, each compared with the run's seed (config seed, 42). Listing the run's own seed as well re-makes the main prior in the side folder (it must be identical: a check that the side run reproduces the main one). |

## `cleo`

| key | default | allowed | description |
|---|---|---|---|
| `cleo.group_by` | `{"condition": ["Condition"], "replicate": ["Condition", "Timepoint"]}` | string or object | Groups whose samples are fused into one network. EITHER one metadata column (old form: one level named after the column, e.g. Condition) OR a mapping level name -&gt; list of metadata columns, e.g. {condition: [Condition], replicate: [Condition, Timepoint]}: the groups of a level are the unique combinations of its columns; a group with the same samples as an earlier one is reused; comparisons are made within a level (CLEO-E005, CLEO-E006). |
| `cleo.consensus_min_samples` | `all` | `all` \| `majority` or integer (&gt;= 1) | Consensus network: an edge is called with the SAME sign in &gt;= k samples of a group (global_fdr: each sample called in its own fit; local_p: passes the P cut). 'all' (default) = every sample; 'majority' = strictly more than half (5 -&gt; 3, 6 -&gt; 4, 8 -&gt; 5); or an integer k &gt;= 1 (must not exceed the group size, else CLEO-E504). |
| `cleo.k_fold` | `10` | integer (&gt;= 3) | cross-validation folds (ridge lambda, calibration, fusion) |
| `cleo.calibration` | (block) | | prior strength a, per group |
| `cleo.calibration.a_grid` | `[0, 0.0025, 0.005, 0.01, 0.015, 0.02, 0.025, 0.03, 0.05, 0.1, 0.15, 0.2, 0.3]` | array | candidate values of a |
| `cleo.calibration.lfdr_cut` | `0.5` | number (&gt;= 0, &lt;= 1) | Lowest P(non-null) = 1 - local FDR (fdrtool) counted as an edge: the calibration's edge cut in safety_mode lfdr, and the candidate set of cleo.calling.mode global_fdr. Reported (lfdr_* columns) but not used for safety in safety_mode perm. |
| `cleo.calibration.safety_margin` | `0.9` | number (&gt; 0, &lt;= 1) | A prior strength a is SAFE in a sample if the largest \|pcor\| the prior target alone implies &lt; safety_margin x the edge cut (safety_mode). |
| `cleo.calibration.choice_rule` | `best` | `best` \| `plateau_centre` | the best-predicting SAFE value of a |
| `cleo.calibration.safety_mode` | `perm` | `perm` \| `lfdr` | The edge cut of the calibration's safety rule. perm (default) = the SAME rule as network calling: per sample and per a, the no-prior permutation null at that a's best lambda (every feature column shuffled independently across the metacells, identity target, same lambda; cleo.calling.n_perm shuffles; the seed of the calling null of the sample's called network: single_&lt;s&gt;, or ridge_&lt;s&gt; in a 1-sample group); REQUIRES cleo.calling.mode perm_noprior (else CLEO-E517) and ONE FDR over all pairs; edge cut = the lowest \|pcor\| called at FDR &lt;= cleo.calling.network_fdr (= cutoff_abs_pcor of calling_summary.tsv before the prior floor). One null per distinct best lambda (cost: distinct lambdas x n_perm ridge refits per sample). lfdr = the earlier local-FDR rule: smallest \|pcor\| with P(non-null) &gt; lfdr_cut (fdrtool); the keratinocyte reproduction tests use it. |
| `cleo.calibration.safety_n_perm` | `null` | integer or null (&gt;= 1) | TESTS ONLY: shuffles of the calibration's safety null in safety_mode perm. null (default) = cleo.calling.n_perm, so calibration and calling use the same null size. Logged as a TEST OVERRIDE when set. |
| `cleo.ridge` | (block) | |  |
| `cleo.ridge.lambda_grid` | (block) | | ridge penalty grid (log-spaced), chosen by CV |
| `cleo.ridge.lambda_grid.min` | `0.001` | number |  |
| `cleo.ridge.lambda_grid.max` | `10000000000.0` | number |  |
| `cleo.ridge.lambda_grid.n` | `100` | integer (&gt;= 5) |  |
| `cleo.fusion` | (block) | |  |
| `cleo.fusion.lambda_range` | (block) | | fusion penalty search range, chosen by CV |
| `cleo.fusion.lambda_range.min` | `0.01` | number |  |
| `cleo.fusion.lambda_range.max` | `10000.0` | number |  |
| `cleo.fusion.maxit` | `1000` | integer (&gt;= 10) | maximum iterations of the fused ridge fit |
| `cleo.fusion.threads` | `10` | integer (&gt;= 1) | CV folds of the fusion fit run in parallel on this many CPUs (at most k_fold are used; results identical; capped by --cores / the profile's cpus_per_task). |
| `cleo.network` | (block) | |  |
| `cleo.network.p_cuts` | `[0.5, 0.9]` | array | P(non-null) cuts, used by calling.mode local_p only |
| `cleo.calling` | (block) | | Which pairs are IN each network: a separate step on the saved all-pairs edge tables (rule cleo_call_network, nothing refitted). |
| `cleo.calling.mode` | `perm_noprior` | `perm_noprior` \| `global_fdr` \| `local_p` | perm_noprior (default) = each network is called at a permutation FDR &lt;= network_fdr against its NO-PRIOR PERMUTATION NULL: every feature column shuffled independently within each sample, refitted with the identity target and the real fit's penalties (n_perm shuffles); ONE FDR over all pairs (Storey & Tibshirani 2003 / SAM); edges labelled direct regulatory / indirect regulatory / conditional co-accessibility; global_fdr = the fdrtool mean-lfdr call (kept selectable); local_p = the earlier rule, P(non-null) &gt; each value of cleo.network.p_cuts (used by the keratinocyte reproduction tests). |
| `cleo.calling.network_fdr` | `0.15` | number (&gt; 0, &lt; 1) | perm_noprior: the permutation FDR allowed per network (q-value cut; 0.15). global_fdr: the estimated network FDR (mean local FDR of the called edges) allowed per network; 0.15. |
| `cleo.calling.n_perm` | `500` | integer (&gt;= 1) | perm_noprior: shuffles of the no-prior permutation null per network (500). |
| `cleo.calling.block_null` | (block) | | perm_noprior: the DIRECT-REGULATORY call against the BLOCK null (every enhancer column of a sample shuffled with one shared row order; no prior; the real penalties; FDR among the direct pairs only; prior floor on prior pairs), for every network. Tables per network: called/&lt;call&gt;/&lt;network&gt;/block_edges.tsv.gz (block-called direct edges with q_block, edge_type, prior, and their overlap with the main call) and block_null.tsv (cutoff, edges, expected false, FDR, n_perm, seed, overlap counts); per group / arm: block_null_summary.tsv. |
| `cleo.calling.block_null.enabled` | `true` | boolean | fit the block null and write its tables (default true). |
| `cleo.calling.block_null.n_perm` | `500` | integer (&gt;= 1) | shuffles of the block null. |
| `cleo.calling.block_null.downstream` | `false` | boolean | true: the block-null direct call is ALSO a call of its own (call name block&lt;network_fdr&gt;, next to perm&lt;network_fdr&gt;) with the full downstream: comparisons, module 12, PageRank. Needs enabled true. |
| `cleo.calling.max_paths` | `100000` | integer (&gt;= 1) | perm_noprior: at most this many TF -&gt; enhancer -&gt; TF / gene paths per network in paths.tsv.gz (enumerated by length; a cut table is flagged paths_capped in summary.tsv and CLEO-W513). |
| `cleo.calling.seed_table` | (not in the default config) | string or null | Advanced: a TSV (key, seed_offset) of permutation-null seed keys whose offset is taken from the table instead of the hash. null = none. The paper configs use it so that every null keeps the seed of the paper run. A malformed table stops with CLEO-E519; table keys no null of the run uses are listed (CLEO-W519). |
| `cleo.calling.seed_key_root` | `05_cleo` | string | Advanced: the first part of the fixed key from which every permutation null's seed is derived (seed = seed + a hash of '&lt;seed_key_root&gt;\|&lt;group&gt;\|&lt;prior&gt;\|...'). Keep 05_cleo. To give some nulls other seeds use cleo.calling.seed_table instead. |
| `cleo.calling.pagerank_damping` | `0.85` | number (&gt; 0, &lt; 1) | PageRank damping on every called network (perm_noprior: the whole called network, enhancers ranked too; global_fdr / local_p: the strict network; undirected, weights \|pcor\|); 0.85 = Brin & Page. |
| `cleo.comparisons` | (block) | | Between-group comparisons within a grouping level (rule cleo_compare_groups). Raw edge-set comparisons of the CALLED networks, never refits. The reference = the group(s) whose samples all have metadata Timepoint 0; groups are ordered by Timepoint, then Condition (CLEO-E008, CLEO-E009). |
| `cleo.comparisons.pairs` | `rule` | `rule` \| `all` | rule (default) = compare two groups of a level if one is a Timepoint-0 reference (always compared with every group), or the level has one column (every pair), or they share the value of a level column (replicate = [Condition, Timepoint]: same Condition or same Timepoint; never when they differ in both). all = every pair. Kept and dropped pairs are listed with the reason in comparison_pairs.tsv and the start-up log. |
| `cleo.comparisons.k_vs_rest` | `{"condition": true, "replicate": true}` | boolean or object | k groups vs the rest (C6-119 / C6-121 / C6-139): for every subset S of the level's groups, the edges called with the same sign in every group of S and in no other group, plus the sign-flip patterns (k_vs_rest_edges.tsv.gz, k_vs_rest_summary.tsv). true / false for every level, or a mapping level -&gt; true / false (a level not listed: true). |
| `cleo.arms` | (block) | | The 2 x 2 design per group: prior arms x fit arms, standard outputs. |
| `cleo.arms.priors` | `["real", "identity"]` | array | Prior arms: real = the user's prior (calibrated a per group); identity = data-only (target I, a = 0; default data-only arm); daie = rags2ridges' data-driven target (optional). |
| `cleo.arms.single_sample` | `true` | boolean | true = a single-sample ridge network for EVERY sample (the 'single' fit arm) + the per-donor fusion effect; false = fused networks only. Saves almost no compute: replication still builds the single-sample network of every sample in a fused group; only the fusion-effect jobs and the per-donor comparisons (headline, donor matrix and recurrence) go away. |

## `network_summary`

Module 12 network summary: TABLES ONLY, on the CALLED networks of module 05, nothing refitted: TF labels, expression / accessibility of the network features per sample and group (dot plots), value of the prior (real vs data-only arm) and value of fusion (fused vs single-sample, per donor). Stage target network_summary_all; part of the default target when enabled. Columns: results/12_network_summary/README_columns.tsv.

| key | default | allowed | description |
|---|---|---|---|
| `network_summary.enabled` | `true` | boolean | Run module 12 (default true). |
| `network_summary.tf_annotation` | `true` | boolean | Join the TF annotation table (resource tf_annotation: Lambert 2018 v1.01 + UniProt 2026_03, md5 in resources/manifest.yaml) to every TF of the networks (global/tf_annotation.tsv). Needs the file in resources.cache_dir. |
| `network_summary.prior_effect_sample` | (block) | | PRIOR EFFECT PER SAMPLE (rule ns_prior_effect_sample, one job per group x sample; module 05's networks only): each sample's single-sample fit of the real and the identity arm (= module 05's, checked) refitted on the SAME n_boot metacell resamples (seed = global seed + the sample's sorted index): per pair delta pcor, its bootstrap SE and 95 % CI, called status in both arms; summary per sample. The one refit of module 12. Needs both arms real and identity. |
| `network_summary.prior_effect_sample.enabled` | `true` | boolean | Run the paired bootstrap (default true). |
| `network_summary.prior_effect_sample.n_boot` | `2000` | integer (&gt;= 10) | Metacell bootstrap resamples per sample (default 2000, so q_boot can reach 0.05: the smallest p_boot is 1 / (n_boot + 1); the .test config uses 200; each = one ridge refit per arm). More than 10 % failed refits stops the run (CLEO-E559). |
| `network_summary.communities` | (block) | | NETWORK MODULES (rules ns_communities, one job per group x prior arm; ns_match_modules; ns_collect_communities): Leiden modules of every called network x call (leidenalg RBConfiguration, weights \|pcor\|, per connected piece, seed = config seed; the method of the network-drawing prototype), named by the top-PageRank TF / gene, with importance (PageRank share, module-graph PageRank), a stability check (re-runs over seeds x resolutions), per-module enhancers (nearest knownGene TSS) and module matching between compared groups (node-set Jaccard). Bad values: CLEO-E565. |
| `network_summary.communities.enabled` | `true` | boolean | Run the community step (default true). |
| `network_summary.communities.resolution` | `1.0` | number (&gt; 0) | Leiden resolution of the reported modules (default 1.0; higher = more, smaller modules). |
| `network_summary.communities.min_module_size` | `6` | integer (&gt;= 2) | Connected pieces with fewer nodes get no module; pieces below 2 x this are one module; Leiden communities below it merge into the community they share the most edges with (default 6). |
| `network_summary.communities.stability` | (block) | | Stability check: the whole partition is redone with seeds seed+1 .. seed+n_seeds at every resolution; node_stability / module_stability = mean co-assignment, median ARI vs the reference partition. |
| `network_summary.communities.stability.n_seeds` | `50` | integer (&gt;= 1) | Seeds per resolution (default 50). |
| `network_summary.communities.stability.resolutions` | `[0.8, 1.0, 1.2]` | array | Resolutions of the re-runs (default [0.8, 1.0, 1.2]). |
| `network_summary.communities.name_min_stability` | `0.7` | number (&gt;= 0, &lt;= 1) | Module display name = the top-PageRank TF / gene whose node_stability reaches this (default 0.7); no member reaches it -&gt; the top-PageRank node, flagged (name_reaches_min_stability FALSE). top_pagerank_node is always reported. Naming never changes membership. |

## `figures`

Module 13 summary figures of a finished run (rules sfig_*, stage target summary_figures_all; docs/FIGURES.md). On by default (one switch: figures.enabled). Figures only: every number comes from saved module 05 tables under figures.summary.network_root, nothing is refitted.

| key | default | allowed | description |
|---|---|---|---|
| `figures.enabled` | `true` | boolean | Module 13 on / off: the one switch of the summary figures (part of the default target when true). A figure whose inputs the run does not have (e.g. module figures without a module table or module 12 modules) is not planned. |
| `figures.summary` | (block) | |  |
| `figures.summary.enabled` | (not in the default config) | boolean | Deprecated (figures.enabled is the one switch): false still turns the figures off, with a note; true does nothing. |
| `figures.summary.network_root` | `null` | string or null | folder with group/&lt;group&gt;/&lt;arm&gt;/ and global/; null = results/05_cleo |
| `figures.summary.call` | `null` | string or null | The called-network folder (called/&lt;call&gt;/) the figures read. null = the run's own call (cleo.calling: perm&lt;network_fdr&gt;, fdr&lt;network_fdr&gt; or p&lt;cut&gt;). |
| `figures.summary.arms` | (block) | | prior arm ('with prior') and data-only arm ('without prior') |
| `figures.summary.arms.with` | `real` | string |  |
| `figures.summary.arms.without` | `identity` | string |  |
| `figures.summary.groups` | `[]` | array | PLOTTING ORDER + look, one entry per group folder; empty = every group, metadata |
| `figures.summary.sample_labels` | `{}` | object | sample id -&gt; shown label (e.g. donorA_ctrl: A ctrl); wins over the pattern |
| `figures.summary.sample_label_pattern` | `null` | string or null | regex with ONE capture group applied to sample ids (e.g. "^[^_]+_([^_]+)_") |
| `figures.summary.sample_colours` | `{}` | object | sample id -&gt; "#hex"; empty = samples take shades of their group colour |
| `figures.summary.style` | (block) | |  |
| `figures.summary.style.font` | `Arial` | string | Arial or Helvetica; if not installed: CLEO-W594 and a fallback font |
| `figures.summary.style.font_size` | `16` | number (&gt; 0) | titles, labels, legends (pt at native size) |
| `figures.summary.style.tick_size` | `14` | number (&gt; 0) | tick labels, in-panel notes |
| `figures.summary.style.formats` | `["pdf", "svg", "png"]` | array |  |
| `figures.summary.style.dpi` | `300` | integer (&gt;= 72) | png |
| `figures.summary.tuning` | (block) | | sfig_tuning_alpha / _lambda_ridge / _lambda_fusion |
| `figures.summary.tuning.enabled` | `true` | boolean |  |
| `figures.summary.tuning.sample_word` | `sample` | string | word used in labels: sample \| donor |
| `figures.summary.tuning.alpha_zoom_max` | `0.03` | number (&gt; 0) | panels c/d of the alpha figure: alpha &lt;= this |
| `figures.summary.tuning.lambda_ridge_xlim` | `[1, 1000]` | array | x range of the lambda_R curves (every lambda_min must be inside: E595) |
| `figures.summary.tuning.lambda_fusion_xlim` | `[1, 2000]` | array | x range of the lambda_F values tried (every value must be inside: E595) |
| `figures.summary.tuning.lambda_fusion_zoom` | `0.2` | number (&gt; 0, &lt;= 1) | zoom row: +- this fraction around the chosen lambda_F |
| `figures.summary.tuning.plot_one_sample_groups` | `false` | boolean | 1-sample groups (no fusion) are written to TSV, not plotted |
| `figures.summary.prior_with_without` | (block) | | sfig_prior_with_without |
| `figures.summary.prior_with_without.enabled` | `true` | boolean |  |
| `figures.summary.prior_with_without.top_axis` | `count` | `count` \| `pct` | count (n, right axis = % of the prior) \| pct (% of the prior, labels = n) |
| `figures.summary.prior_with_without.group_order` | `null` | array or null | null = groups order; e.g. put a 1-sample reference group first |
| `figures.summary.prior_with_without.width_mm` | `null` | number or null | null = from the number of networks (bar labels must not overlap: E595) |
| `figures.summary.prior_with_without.pct_tick_step` | `5` | number (&gt; 0) | right-axis tick step (%) |
| `figures.summary.prior_with_without.bar_label_size` | `12` | number (&gt; 0) |  |
| `figures.summary.modules` | (block) | | default: the module 12 communities of one group; or a table of your own |
| `figures.summary.modules.table` | `` | string | Module table (TSV: node, module) of the module figures. Empty = the pipeline's own module 12 communities of one network (modules.from_group / modules.network), labelled M1, M2, ... The paper's modules come with the paper figure configs (config/demo/). |
| `figures.summary.modules.names` | `` | string | Optional TSV (module, name [, colour, text_colour]): module names and order. |
| `figures.summary.modules.from_group` | (not in the default config) | string or null | No modules.table: the group whose network's module 12 communities are used (default: the first plotted group with more than one sample). |
| `figures.summary.modules.network` | (not in the default config) | string or null | No modules.table: that group's called network (default average; ridge_&lt;sample&gt; for a one-sample group). |
| `figures.summary.modules.colours` | `{}` | object | optional module -&gt; "#hex" (overrides the names file) |
| `figures.summary.modules.label_wrap` | `24` | integer (&gt;= 5) | wrap module names after this many characters |
| `figures.summary.venn` | (block) | | sfig_venn |
| `figures.summary.venn.enabled` | `true` | boolean |  |
| `figures.summary.venn.title` | `Fused eGRNs` | string |  |
| `figures.summary.venn.fused` | (block) | |  |
| `figures.summary.venn.fused.enabled` | `true` | boolean | Venn of the fused AVERAGE networks of 2 or 3 groups |
| `figures.summary.venn.fused.groups` | `[]` | array | group ids; [] = every group with &gt; 1 sample (must then be 2 or 3) |
| `figures.summary.venn.singles_vs_fused` | (block) | |  |
| `figures.summary.venn.singles_vs_fused.groups` | `[]` | array | groups (2 or 3 samples each) drawn as their single-sample networks + fused |
| `figures.summary.venn.singles_vs_fused.colours` | `{}` | object | optional group -&gt; list of colours (one per sample, then the fused average); |
| `figures.summary.module_edges` | (block) | | sfig_module_edges (+ sfig_module_pair_edges): needs modules.table |
| `figures.summary.module_edges.enabled` | `true` | boolean |  |
| `figures.summary.module_edges.groups` | `[]` | array | group ids (fused averages); [] = every group with &gt; 1 sample (&gt;= 2 needed) |
| `figures.summary.module_edges.sign_differs_rows` | `if_any` | `if_any` \| `always` | if_any: a 'sign_differs' row for the Shared bars only when a shared edge |
| `figures.summary.module_edges.title` | `Shared and group-specific links of each module's members` | string |  |
| `figures.summary.module_edges.subtitle` | `` | string |  |
| `figures.summary.module_edges.category_colours` | `{}` | object | optional category -&gt; [dark, light] ("Shared", "&lt;label&gt; only"); default: |
| `figures.summary.module_pair_edges` | (block) | | sfig_module_pair_edges: 3+ groups of module_edges.groups; partial patterns drawn |
| `figures.summary.module_pair_edges.enabled` | `true` | boolean |  |
| `figures.summary.module_pair_edges.category_colours` | `{}` | object | optional category -&gt; [dark, light, outline] ("Any two", "A + B", ...) |
| `figures.summary.table_s1` | (block) | | sfig_table_s1 |
| `figures.summary.table_s1.enabled` | `true` | boolean |  |
| `figures.summary.table_s1.group_order` | `null` | array or null | null = groups order (e.g. put a 1-sample reference group first) |
| `figures.summary.table_s1.condition_labels` | `{}` | object | group id -&gt; text of the Condition column / banner (default: the group label) |
| `figures.summary.table_s1.font_size` | `8` | number (&gt; 0) | the table is drawn at A4 width; 8 pt at native size (as the approved table) |
| `figures.summary.pagerank_movers` | (block) | |  |
| `figures.summary.pagerank_movers.enabled` | `true` | boolean | drawn when figures.enabled |
| `figures.summary.pagerank_movers.name` | `pagerank_movers` | string | output folder / file stem (13_figures/summary/pagerank_movers/&lt;name&gt;/) |
| `figures.summary.pagerank_movers.network` | `average` | string | called network whose pagerank.tsv is ranked (average \| consensus \| ...) |
| `figures.summary.pagerank_movers.groups` | `[]` | array | groups compared for movers (2+; every pair); default: every multi-sample group |
| `figures.summary.pagerank_movers.show_groups` | `[]` | array | groups drawn (subset of groups, in order); default = groups |
| `figures.summary.pagerank_movers.style` | `slope` | `slope` \| `scatter` | slope (2+ columns, log rank) \| scatter (exactly 2 groups, sqrt rank, band drawn) |
| `figures.summary.pagerank_movers.highlight` | `[]` | array | nodes coloured instead of all movers (e.g. a selected subset); others grey |
| `figures.summary.pagerank_movers.middle_labels` | `[]` | array | slope, 3+ columns: nodes also labelled on the segments next to the middle column |
| `figures.summary.pagerank_movers.size` | `full` | `full` \| `quarter_a4` | full (11 x 13.5 in, 16-22 pt) \| quarter_a4 (105 x 148 mm page, 7-8.5 pt; slope) |
| `figures.summary.pagerank_movers.node_labels` | `` | string |  |
| `figures.summary.pagerank_movers.title` | `null` | string or null | figure title (default: generated) |
| `figures.summary.pagerank_movers.note` | `` | string |  |
| `figures.summary.pagerank_movers.noise` | (block) | |  |
| `figures.summary.pagerank_movers.noise.k` | `41` | integer (&gt;= 3) | nearest-mean-rank nodes for the local robust SD (1.4826 x MAD) |
| `figures.summary.pagerank_movers.noise.band` | `2` | number (&gt; 0) | mover = \|rank difference\| &gt; band x local SD |
| `figures.summary.pagerank_movers.noise.span` | `0.5` | number (&gt; 0, &lt;= 1) | loess span of the SD smoothing |
| `figures.summary.pagerank_movers.noise.sd_eval` | `at_nodes` | `at_nodes` \| `rank_grid` | at_nodes (default) \| rank_grid (SD on a rank grid 1..n + interpolation) |
| `figures.summary.pagerank_movers.noise.neighbour_order` | `node` | `node` \| `mean_rank` | tie order of the k-NN: node (default) \| mean_rank |
| `figures.summary.pagerank_movers.scatter` | (block) | |  |
| `figures.summary.pagerank_movers.scatter.label_hubs_top` | `5` | integer (&gt;= 0) | scatter: label hubs inside the band ranked &lt;= this in either group |
| `figures.summary.pagerank_movers.scatter.label_enhancers_top` | `100` | integer (&gt;= 0) | scatter: label enhancers ranked &lt;= this in both groups |
| `figures.summary.network_wheels` | (block) | |  |
| `figures.summary.network_wheels.enabled` | `true` | boolean | drawn when a module table is set or made from module 12 |
| `figures.summary.network_wheels.name` | `network_wheels` | string | output folder / file stem (13_figures/summary/network_wheels/&lt;name&gt;/) |
| `figures.summary.network_wheels.groups` | `[]` | array | wheels drawn, in panel order (default: every group); a 1-sample group draws |
| `figures.summary.network_wheels.network` | `average` | string | called network of a multi-sample group (average \| consensus) |
| `figures.summary.network_wheels.shared` | `true` | boolean | + the shared network (pairs called in every drawn network, same sign) |
| `figures.summary.network_wheels.variant_seeds` | `false` | boolean | mark selected_features set_role == variant_seed as V1.. (column not written by v0.1.0 core) |
| `figures.summary.network_wheels.panel_inches` | `16` | number (&gt; 0) | width of one wheel panel |
| `figures.summary.network_wheels.fill_alpha` | `{}` | object | optional module -&gt; tint alpha (default 0.20) |
| `figures.summary.network_wheels.unassigned` | `unassigned` | string | module name in modules.table for nodes outside every module (drawn apart) |
| `figures.summary.link_strength` | (block) | | sfig_link_strength: planned only when pairs is non-empty |
| `figures.summary.link_strength.enabled` | `true` | boolean |  |
| `figures.summary.link_strength.pairs` | `[]` | array | node pairs to show, e.g. [{node_1: NFKB1, node_2: WWC1}]; node names exactly as |
| `figures.summary.link_strength.groups` | `[]` | array | group ids in plotting order; [] = every group with &gt; 1 sample |
| `figures.summary.link_strength.unit_word` | `sample` | string | word in the title / legend / caption: sample \| donor |
| `figures.summary.link_strength.ylim` | `null` | array or null | [lo, hi] shared by every pair (e.g. to compare panels); null = from the data |
| `figures.summary.link_strength.ytick_step` | `null` | number or null (&gt; 0) | y tick step (e.g. 0.01); null = automatic |
| `figures.summary.link_strength.width_mm` | `110` | number (&gt; 0) | designed at final print size (approved panel: 110 x 90 mm) |
| `figures.summary.link_strength.height_mm` | `90` | number (&gt; 0) |  |
| `figures.summary.link_strength.legend_loc` | `lower right` | `lower right` \| `lower left` \| `upper right` \| `upper left` | in-panel legend; moved to the next free corner (outside if none) when it |
| `figures.summary.link_strength.font_pt` | (block) | | pt at print size (approved panel) |
| `figures.summary.link_strength.font_pt.tick` | `9` | number |  |
| `figures.summary.link_strength.font_pt.group` | `10` | number |  |
| `figures.summary.link_strength.font_pt.ytitle` | `10` | number |  |
| `figures.summary.link_strength.font_pt.title` | `11` | number |  |
| `figures.summary.link_strength.font_pt.k` | `9` | number |  |
| `figures.summary.link_strength.font_pt.legend` | `8` | number |  |
| `figures.summary.ego` | (block) | |  |
| `figures.summary.ego.enabled` | `true` | boolean | drawn when nodes is non-empty |
| `figures.summary.ego.network` | `average` | string | called network of a multi-sample group (a 1-sample group: its ridge network) |
| `figures.summary.ego.groups` | `[]` | array | panels, in order (default: every group of figures.summary.groups) |
| `figures.summary.ego.node_labels` | `` | string |  |
| `figures.summary.ego.panel_inches` | `11` | number (&gt; 0) | width of one panel (height 14.5 in) |
| `figures.summary.ego.arc_label_radius` | `1.85` | number (&gt; 0) | module arc labels (pushed outward up to 2.10 if they touch a node label) |
| `figures.summary.ego.nodes` | `[]` | array | one figure per entry, e.g. |
| `figures.summary.feature_panel` | (block) | | sfig_feature_panel: planned only when features is non-empty |
| `figures.summary.feature_panel.enabled` | `true` | boolean |  |
| `figures.summary.feature_panel.features` | `[]` | array | one panel per entry: {feature: &lt;peak chr_start_end or gene symbol&gt;, |
| `figures.summary.feature_panel.groups` | `[]` | array | groups shown, in order; [] = every group |
| `figures.summary.feature_panel.atac_h5ad` | `null` | string or null | module 02 metacell ATAC files, pattern with {sample}; |
| `figures.summary.feature_panel.rna_h5ad` | `null` | string or null | module 02 metacell RNA files, pattern with {sample}; |
| `figures.summary.feature_panel.size_mm` | `[110, 90]` | array | final print size of one panel |
| `figures.summary.feature_panel.font_sizes` | (block) | |  |
| `figures.summary.feature_panel.font_sizes.tick` | `9` | number |  |
| `figures.summary.feature_panel.font_sizes.label` | `10` | number |  |
| `figures.summary.feature_panel.font_sizes.title` | `11` | number |  |
| `figures.summary.feature_panel.dot_alpha` | `{}` | object | optional group id -&gt; alpha of the metacell dots (default 0.35) |
| `figures.summary.feature_panel.seed` | `42` | integer | jitter of the metacell dots |

## `reports`

Module 10 HTML reports (docs/REPORTS.md): results/10_reports/index.html (run report), group/&lt;group&gt;/&lt;group&gt;_report.html, sample/&lt;sample&gt;/&lt;sample&gt;_report.html. Self-contained pages built only from tables the pipeline already wrote.

| key | default | allowed | description |
|---|---|---|---|
| `reports.enabled` | `true` | boolean | true (default) = the default target also builds the run report, one report per group and one per sample, after every other output. The run summary page is its own target (run_summary_all). |
| `reports.results_root` | `null` | string or null | null (default) = report on this run's results/ folder. A path = the results folder of a FINISHED run to report on (the folder holding 05_cleo/, 12_network_summary/, ...; its logs are read from the sibling logs/ folder when there); then the report rules plan only the report jobs (nothing upstream, no module 13 figure jobs) and only read; the figures shown are the finished run's own results_root/13_figures/summary/ when it has them. The reports are written into this run's results/10_reports/. |
| `reports.max_embed_mb` | `2` | number (&gt; 0) | Largest figure PNG (in MB) embedded in a report page; a larger PNG is copied to results/10_reports/linked_figures/ and linked by a relative path instead, with a note, so the pages stay small and the report folder holds everything it links to. |
| `reports.sample_labels` | `{}` | object | Sample ID -&gt; display name shown on every report page (the ID follows in small grey). Used only when figures.summary.sample_labels and sample_label_pattern are not set (those win, so figures and reports agree). |
| `reports.top_pagerank` | `10` | integer (&gt;= 1) | Nodes per network in the PageRank tables of the reports (highest PageRank first). |

## `run_summary`

Run summary page (target run_summary_all; results/10_reports/run_summary/run_summary.html + .tsv). Only the thresholds of its plain-language flags are settings; every key has a default, so a config without this block gets them. A flag is a prompt to look, not a verdict.

| key | default | allowed | description |
|---|---|---|---|
| `run_summary.flags` | (block) | |  |
| `run_summary.flags.small_sample_cells` | `1000` | integer (&gt;= 0) | Flag a sample with fewer cells going into SEACells than this. |
| `run_summary.flags.min_median_cells_per_metacell` | `10` | number (&gt;= 0) | Flag a sample whose median RNA cells per metacell is below this. |
| `run_summary.flags.max_found_to_expected` | `1.3` | number (&gt; 0) | Flag when CellBender's found cells / Expected_Cells is above this. |
| `run_summary.flags.max_solo_doublet_percent` | `30` | number (&gt;= 0, &lt;= 100) | Flag when SOLO calls more than this % of the QC part 1 cells doublets. |
| `run_summary.flags.min_atac_pass_percent` | `50` | number (&gt;= 0, &lt;= 100) | Flag when fewer than this % of the barcodes found in the fragments file pass ATAC QC. |
| `run_summary.flags.max_metacells_dropped_percent` | `10` | number (&gt;= 0, &lt;= 100) | Flag when more than this % of a sample's metacells are dropped for too little ATAC. |
| `run_summary.flags.min_peak_detection_percent` | `25` | number (&gt;= 0, &lt;= 100) | Flag a sample that detects less than this % of the peak set (module 03 detection rule). |
| `run_summary.flags.min_median_frip` | `0.2` | number (&gt;= 0, &lt;= 1) | Flag a sample whose median FRiP (ArchR) is below this. |

## `resources`

| key | default | allowed | description |
|---|---|---|---|
| `resources.cache_dir` | `resources/cache` | string | Where Zenodo resources are downloaded once and reused. |
| `resources.base_url` | `null` | string or null | Where resources_download fetches the files from: &lt;base_url&gt;/&lt;file name&gt;. null = the Zenodo record named in resources/manifest.yaml. A mirror URL or a local folder as file:///path also work. Every file is md5-checked (CLEO-E801). |

## `metacell_fragments`

Stage target metacell_fragments_all (module 02, entry_point raw): per sample the Cell Ranger fragments of the cells in kept metacells with usable ATAC (barcode column = &lt;sample&gt;#&lt;SEACell&gt;, bgzip + tabix), the cell -&gt; metacell table and one bigWig per metacell. Not part of the default target; changes no other output.

| key | default | allowed | description |
|---|---|---|---|
| `metacell_fragments.chrom_names` | `input` | `input` \| `ucsc` | Chromosome names in the metacell fragments and bigWigs. input (default): as in the Cell Ranger file (chr1 or 1). ucsc: 1-22, X, Y, MT renamed to chr1-chr22, chrX, chrY, chrM (= the names of Cleo's peak set); other contigs unchanged. |
| `metacell_fragments.bigwig` | `true` | boolean | Also write one bigWig per kept metacell (rule mc_make_metacell_bigwigs), chr1-22, X, Y. |
| `metacell_fragments.bigwig_coverage` | `insertions` | `insertions` \| `fragments` | insertions (default): Tn5 insertion sites, 1 bp each, 2 per fragment (BED start and end - 1) = the unit of Cleo's ATAC counts (ArchR PeakMatrix). fragments: every base each fragment covers. |
| `metacell_fragments.bigwig_normalisation` | `cpm` | `cpm` \| `none` | cpm (default): x 1e6 / the metacell's insertions (or fragments, with bigwig_coverage fragments) on chr1-22, X, Y. none: raw counts. |
| `metacell_fragments.bigwig_bin_bp` | `1` | integer (&gt;= 1) | 1 (default): exact per-base values. Larger: one value per bin of this many bases (insertions: the insertions in the bin; fragments: the mean coverage of the bin), for smaller files (about 36 bytes per insertion at 1 bp on random synthetic data). |
