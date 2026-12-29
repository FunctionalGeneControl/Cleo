# ═══════════════════════════════════════════════════════════════════════════
#  01 PREPROCESSING — raw Cell Ranger ARC outputs → QC'd multiome object per sample
#  results/01_preprocessing/sample/{sample}/{rna,atac}/  (ATAC peaks: module 02, after metacelling)
#  Only used when entry_point = raw, EXCEPT for entry_point h5mu_qc: prep_split_h5mu_qc (one sample's cells of
#  the multi-sample .h5mu) and prep_embed_rna (Cleo's own embedding of those cells, unchanged).
#  Ported from: Skin preprocessing/scRNA.smk + scATAC.smk, the earlier ambient
#  switch, T2D manual cluster selection.
# ═══════════════════════════════════════════════════════════════════════════

PP = config["preprocessing"]
SEL = PP["celltype_selection"]


AMB = "01_preprocessing/sample/{sample}/rna/ambient"  # CellBender writes several files + a checkpoint; own folder


rule prep_remove_ambient_rna:
    """CellBender remove-background on the raw feature-barcode matrix (GPU).
    Same command and CellBender version (0.3.0) as the T2D / monocyte pipelines it was ported from; epochs and
    fpr are passed explicitly (150 / 0.01 = CellBender's own defaults, so nothing changes, but the run log shows them).
    exclude_feature_types (default [Peaks]): ATAC peak counts in the ARC .h5 are NOT modelled (the old
    runs modelled them: 47,190 peaks alongside 39,587 genes); ATAC comes from the fragments files instead.
    Expected_Cells = NA → the flag is left out and CellBender estimates it (warning CLEO-W101 in the log).
    Outputs are marked protected(). NOTE (Snakemake 8.20.5, local run): the files were NOT made read-only
    (no 'Write-protecting' message). TODO(later): find out why before relying on it; until then, never use --forceall/-R here."""
    input:
        raw_h5=raw_rna_h5,
        check=RES("00_inputs/sample/{sample}/{sample}.input_check.tsv"),
    output:
        h5=protected(RES(AMB + "/{sample}.ambient_removed.h5")),
        filtered_h5=protected(RES(AMB + "/{sample}.ambient_removed_filtered.h5")),  # droplets with P(cell) > 0.5
        metrics=protected(RES(AMB + "/{sample}.ambient_removed_metrics.csv")),
        report=protected(RES(AMB + "/{sample}.ambient_removed.pdf")),
        ckpt=protected(RES(AMB + "/ckpt.tar.gz")),
    params:
        expected_cells=lambda w: META.loc[w.sample, "Expected_Cells"],
        epochs=PP["cellbender"]["epochs"],
        fpr=PP["cellbender"]["fpr"],
        exclude=" ".join(PP["cellbender"]["exclude_feature_types"]),
        # CellBender writes its checkpoint into the working directory, so the shell cd's into the output folder;
        # every path it needs is made absolute first (relative output_dir is allowed in the config).
        in_abs=lambda w, input: os.path.abspath(input.raw_h5),
        out_abs=lambda w, output: os.path.abspath(output.h5),
        log_abs=lambda w: os.path.abspath(LOG(f"01_preprocessing/sample/{w.sample}/prep_remove_ambient_rna.log")),
    resources:
        gpu=1,  # partition comes from the profile, never hard-coded in the rule (partition="gpu")
    conda:
        "../envs/cellbender.yaml"
    log:
        LOG("01_preprocessing/sample/{sample}/prep_remove_ambient_rna.log"),
    benchmark:
        BENCH("01_preprocessing/sample/{sample}/prep_remove_ambient_rna.tsv")
    shell:
        r"""
        set -euo pipefail
        exec > "{params.log_abs}" 2>&1
        echo "======== CLEO | rule prep_remove_ambient_rna | sample {wildcards.sample} | $(date) ========"
        echo "INPUT  raw_h5: {params.in_abs}"
        echo "PARAM  expected_cells: {params.expected_cells} | epochs: {params.epochs} | fpr: {params.fpr} | exclude_feature_types: {params.exclude}"
        echo "HOST   $(hostname) | CellBender $(cellbender --version 2>/dev/null || echo '?')"
        nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null || echo "WARNING: nvidia-smi not available"
        if [ "{params.expected_cells}" = "NA" ]; then
            echo "[CLEO-W101] WARNING: Expected_Cells is NA for {wildcards.sample}; CellBender will estimate it. Check the .pdf report."
            expected=""
        else
            expected="--expected-cells {params.expected_cells}"
        fi
        exclude=""
        if [ -n "{params.exclude}" ]; then exclude="--exclude-feature-types {params.exclude}"; fi
        cd "$(dirname "{params.out_abs}")"
        cellbender remove-background \
            --cuda \
            --input "{params.in_abs}" \
            --output "{params.out_abs}" \
            $expected \
            $exclude \
            --epochs {params.epochs} \
            --fpr {params.fpr}
        echo "OUTPUT metrics ($(basename {output.metrics})):"
        cat "$(basename {output.metrics})" || true
        echo "======== FINISHED $(date) ========"
        """


rule ambient_rna_all:
    """Stage target: CellBender for every sample in the metadata. Run with:  snakemake ambient_rna_all ..."""
    input:
        expand(RES(AMB + "/{sample}.ambient_removed.h5"), sample=SAMPLES),
    localrule: True


def rna_input_h5(w):
    """Ambient switch: ambient-removed matrix if enabled, else Cell Ranger's filtered matrix (the Skin pipeline bypassed it)."""
    if PP["ambient_rna_removal"]:
        return RES(f"01_preprocessing/sample/{w.sample}/rna/ambient/{w.sample}.ambient_removed_filtered.h5")
    return filtered_rna_h5(w)


RNA_DIR = "01_preprocessing/sample/{sample}/rna"
MITO_PREFIX = {"hg38": "MT-"}  # by config.organism (schema: hg38 only in v0.1.0). TODO(later): mm10 -> "mt-"
RNA_MITO = PP["rna_qc"]["mito"]  # mode auto | manual
SOLO = PP["rna_doublets"]


rule prep_convert_rna_to_h5ad:
    """CellBender filtered .h5 (or Cell Ranger filtered .h5 when ambient_rna_removal is off) -> .h5ad.
    Keeps 'Gene Expression' features only: the ARC .h5 also holds ATAC 'Peaks', and CellBender
    (--exclude-feature-types Peaks) passes them through unchanged. Gene names made unique; barcodes unchanged.
    Port of h5ad_conversion.py (identical in Skin / T2D / monocytes); fails with E203 if no Gene Expression features.
    Waits for the input check also when ambient removal is off."""
    input:
        h5=rna_input_h5,
        check=RES("00_inputs/sample/{sample}/{sample}.input_check.tsv"),
    output:
        h5ad=RES(RNA_DIR + "/{sample}.raw.h5ad"),
    params:
        seed=config["seed"],
    conda:
        "../envs/scanpy.yaml"
    log:
        LOG("01_preprocessing/sample/{sample}/prep_convert_rna_to_h5ad.log"),
    benchmark:
        BENCH("01_preprocessing/sample/{sample}/prep_convert_rna_to_h5ad.tsv")
    script:
        "../scripts/01_preprocessing/convert_rna_to_h5ad.py"


rule prep_rna_qc1_cells:
    """RNA QC part 1 (cells): n_genes >= min_genes, genes in >= min_cells cells, n_genes < max_genes, then the mito %
    filter, in that order (as RNA_QC_part1.py). Mito filter, set by rna_qc.mito.mode:
      auto   (default): per sample, cut = median + n_mads x MAD (MAD scaled x1.4826, as R mad() / scater isOutlier
                        type="higher"), computed on the cells entering the mito filter; keep pct <= cut.
      manual          : keep pct < manual_max_percent (the old operator; old pipelines: 30, hard-coded).
    Thresholds from the config (old script hard-coded 4000 / 30). Reports (no filter) ribo %
    and the mito distribution. .X stays raw counts.
    Also writes the VALID BARCODES for ArchR: cells passing this step, BEFORE doublet removal (by design: SOLO and
    ArchR flag doublets independently; a cell flagged by either is removed later). Plain text, one barcode per line,
    exactly as in the .h5 (e.g. AAACAGCCAAACAACA-1). ArchR compares them with column 4 of the fragments file:
        createArrowFiles(inputFiles = c(<sample> = frags), sampleNames = "<sample>",
                         validBarcodes = list(<sample> = readLines("<sample>.valid_barcodes.txt")), ...)"""
    input:
        h5ad=RES(RNA_DIR + "/{sample}.raw.h5ad"),
    output:
        h5ad=RES(RNA_DIR + "/{sample}.qc.h5ad"),
        metrics=RES(RNA_DIR + "/{sample}.qc_metrics.tsv"),
        valid_barcodes=RES(RNA_DIR + "/{sample}.valid_barcodes.txt"),
        violin_pre=RES(RNA_DIR + "/qc_plots/{sample}.qc_violin_pre.png"),
        violin_post=RES(RNA_DIR + "/qc_plots/{sample}.qc_violin_post.png"),
        scatter_pre=RES(RNA_DIR + "/qc_plots/{sample}.qc_scatter_pre.png"),
    params:
        seed=config["seed"],
        min_genes=PP["rna_qc"]["min_genes"],
        min_cells=PP["rna_qc"]["min_cells"],
        max_genes=PP["rna_qc"]["max_genes"],
        mito_mode=RNA_MITO["mode"],
        mito_n_mads=RNA_MITO["n_mads"],
        mito_manual_max_percent=RNA_MITO["manual_max_percent"],
        mito_prefix=MITO_PREFIX[config["organism"]],
    conda:
        "../envs/scanpy.yaml"
    log:
        LOG("01_preprocessing/sample/{sample}/prep_rna_qc1_cells.log"),
    benchmark:
        BENCH("01_preprocessing/sample/{sample}/prep_rna_qc1_cells.tsv")
    script:
        "../scripts/01_preprocessing/qc_rna_cells.py"


# the trained scVI + SOLO models are outputs only when rna_doublets.save_models is true (default). Decided when
# the workflow is parsed, so with save_models: false Snakemake neither expects nor checks the two folders.
SOLO_MODEL_OUTPUTS = (
    {
        "scvi_model": directory(RES(RNA_DIR + "/solo_models/scvi")),
        "solo_model": directory(RES(RNA_DIR + "/solo_models/solo")),
    }
    if SOLO["save_models"]
    else {}
)


rule prep_remove_rna_doublets:
    """SOLO (scvi-tools 1.3.3) doublet calls per sample on the part-1 cells; keeps the singlets.
    Same model and settings as RemoveRNADoublets.py; adds the seed (config `seed`).
    GPU: rna_doublets.require_gpu true = stop with E804 if no CUDA GPU; false = GPU if visible, else CPU.
    GPU training is not bit-for-bit reproducible even with a seed. Partition, CPUs, memory and runtime for Slurm come
    from profiles/slurm; retries: 1 = one automatic retry (the Slurm profile doubles the memory on it).
    calls.tsv covers ALL input cells (barcode, SOLO probabilities, call) for the later union with ArchR's calls."""
    input:
        h5ad=RES(RNA_DIR + "/{sample}.qc.h5ad"),
    output:
        h5ad=RES(RNA_DIR + "/{sample}.singlets.h5ad"),
        calls=RES(RNA_DIR + "/{sample}.doublet_calls.tsv"),
        **SOLO_MODEL_OUTPUTS,
    params:
        seed=config["seed"],
        require_gpu=SOLO["require_gpu"],
        save_models=SOLO["save_models"],
        scvi_max_epochs=SOLO.get("scvi_max_epochs"),  # test-only keys: absent/null = scvi-tools defaults
        solo_max_epochs=SOLO.get("solo_max_epochs"),
    threads: SOLO["threads"]  # old: 8
    retries: 1  # one automatic retry; on Slurm the profile gives it double memory
    resources:
        gpu=1,  # partition comes from the profile, never hard-coded in the rule (old: partition="gpu")
        attempt=lambda wildcards, attempt: attempt,  # exposes the attempt number to the script, for its log only
    conda:
        "../envs/solo.yaml"
    log:
        LOG("01_preprocessing/sample/{sample}/prep_remove_rna_doublets.log"),
    benchmark:
        BENCH("01_preprocessing/sample/{sample}/prep_remove_rna_doublets.tsv")
    script:
        "../scripts/01_preprocessing/remove_rna_doublets.py"


RNA_CELLS = config["metacells"]["rna_cells"]  # all | drop_atac_doublets | paired_only


def rna_metacell_barcodes(w):
    """with metacells.rna_cells != all, the RNA side keeps only the cells listed by prep_combine_doublet_calls
    (so RNA QC part 2, and with it the RNA metacells, waits for ArchR). Default 'all': no ATAC input (= old code)."""
    if RNA_CELLS == "all":
        return []
    return RES(f"01_preprocessing/sample/{w.sample}/{w.sample}.rna_metacell_barcodes.txt")


RIBO_FILE = PP["rna_qc"]["ribosomal_genes_file"]  # "builtin" = KEGG_RIBOSOME (MSigDB) + RPS14
RIBO_LIST = (os.path.join(workflow.basedir, "resources", "ribosomal_genes_KEGG_RIBOSOME.txt") if RIBO_FILE == "builtin"
             else RIBO_FILE)
if ENTRY in ("raw", "h5mu_qc") and not os.path.isfile(RIBO_LIST):  # h5mu_qc: same gene QC
    cleo_fail("E206", f"preprocessing.rna_qc.ribosomal_genes_file = {RIBO_FILE!r}: file not found ({RIBO_LIST})")
# Safety fix (mtime trap): the builtin list lives in the code folder, so its timestamp is ignored (ancient) and
# its content is checked against workflow/resources/MD5SUMS instead (E806). A user's own list keeps normal timestamps.
if ENTRY in ("raw", "h5mu_qc") and RIBO_FILE == "builtin":
    check_code_resource(RIBO_LIST)
RIBO_INPUT = ancient(RIBO_LIST) if RIBO_FILE == "builtin" else RIBO_LIST


rule prep_rna_qc2_genes:
    """RNA QC part 2 (genes): drop mito genes (part-1 flag, MT- prefix) and the ribosomal genes of an EXACT list (default
    KEGG_RIBOSOME (MSigDB) + RPS14, shipped in workflow/resources), THEN normalize_total(1e4)
    + log1p (T2D order, rows 6/9). Raw counts kept in layers['counts']; QC metrics recomputed on the kept genes,
    part-1 values kept as qc1_*. with metacells.rna_cells != all, only the cells in rna_metacell_barcodes.txt
    (prep_combine_doublet_calls) are kept, so every later RNA step uses only them; with 'all' no ATAC input is read."""
    input:
        h5ad=RES(RNA_DIR + "/{sample}.singlets.h5ad"),
        rna_cells=rna_metacell_barcodes,
        ribo_list=RIBO_INPUT,
    output:
        h5ad=RES(RNA_DIR + "/{sample}.qc_genes.h5ad"),
        metrics=RES(RNA_DIR + "/{sample}.qc_genes_metrics.tsv"),
    params:
        seed=config["seed"],
        rna_cells=RNA_CELLS,
    conda:
        "../envs/scanpy.yaml"
    log:
        LOG("01_preprocessing/sample/{sample}/prep_rna_qc2_genes.log"),
    benchmark:
        BENCH("01_preprocessing/sample/{sample}/prep_rna_qc2_genes.tsv")
    script:
        "../scripts/01_preprocessing/qc_rna_genes.py"


# Stage targets. TODO(later): one stage target per module / stage; only the RNA QC ones exist so far.
rule rna_qc1_all:
    """Stage target: conversion + RNA QC part 1 for every sample, NO SOLO (inspect the mito cuts and plots first).
    Run with:  snakemake rna_qc1_all ..."""
    input:
        expand(RES(RNA_DIR + "/{sample}.qc.h5ad"), sample=SAMPLES),
        expand(RES(RNA_DIR + "/{sample}.qc_metrics.tsv"), sample=SAMPLES),
        expand(RES(RNA_DIR + "/{sample}.valid_barcodes.txt"), sample=SAMPLES),
        expand(RES(RNA_DIR + "/qc_plots/{sample}.qc_violin_pre.png"), sample=SAMPLES),
        expand(RES(RNA_DIR + "/qc_plots/{sample}.qc_violin_post.png"), sample=SAMPLES),
        expand(RES(RNA_DIR + "/qc_plots/{sample}.qc_scatter_pre.png"), sample=SAMPLES),
    localrule: True


rule rna_qc_all:
    """Stage target: conversion + RNA QC part 1 + SOLO for every sample. Run with:  snakemake rna_qc_all ..."""
    input:
        expand(RES(RNA_DIR + "/{sample}.valid_barcodes.txt"), sample=SAMPLES),
        expand(RES(RNA_DIR + "/{sample}.doublet_calls.tsv"), sample=SAMPLES),
    localrule: True


# ── entry_point h5mu_qc: one sample's cells of the multi-sample .h5mu ─────────────────────────────────
# No CellBender / cell QC / SOLO / ArchR: the object's CELLS are used as they are (benchmark fairness: every method sees
# the same cells). GENE QC = the raw route's RNA QC part 2 (all three datasets consistent): mito genes
# (MT- prefix, qc_rna_cells.flag_genes) and the ribosomal list (preprocessing.rna_qc.ribosomal_genes_file; builtin =
# md5-checked KEGG_RIBOSOME + RPS14, E206 / E806 at start-up) are removed BEFORE CP10k with qc_rna_genes.py's own
# drop_genes_then_normalise. The RNA goes to prep_embed_rna (unchanged), the per-cell peak counts to mc_aggregate_atac.
rule prep_split_h5mu_qc:
    """One sample of the checked multi-sample .h5mu (input_check_h5mu_qc): RNA cells minus mito + ribosomal genes (the
    raw route's RNA QC part 2 code, removal BEFORE normalisation), X = log1p CP10k over the kept genes + layers['counts']
    (the layout prep_rna_qc2_genes writes), and the per-cell peak counts as Matrix Market (peaks x cells, rows in
    peaks.tsv order) + barcodes (the layout mc_count_peaks writes). Cells unchanged."""
    input:
        h5mu=h5mu_qc_file,
        check=RES(H5Q + "/h5mu_qc_check.tsv"),
        peaks_tsv=RES(H5Q + "/peaks.tsv"),
        ribo_list=RIBO_INPUT,
    output:
        rna=RES(RNA_DIR + "/{sample}.h5mu_qc_cells.h5ad"),
        mtx=RES("01_preprocessing/sample/{sample}/atac/{sample}.atac_cell_counts.mtx.gz"),
        barcodes=RES("01_preprocessing/sample/{sample}/atac/{sample}.atac_cell_barcodes.txt"),
    params:
        step="split",
        mito_prefix=MITO_PREFIX[config["organism"]],
        **H5MU_QC_PARAMS,
    resources:
        mem_mb=16000,  # reads the whole object (GRETA skin: 5,349 cells); UNVERIFIED on the real file
        runtime=60,
    conda:
        "../envs/scanpy_embed.yaml"  # scanpy 1.11.5 + mudata 0.3.10
    log:
        LOG("01_preprocessing/sample/{sample}/prep_split_h5mu_qc.log"),
    script:
        "../scripts/00_inputs/h5mu_qc_entry.py"


# ── Embedding ──────────────────────────────────────────────────────────────────
EMB = PP["rna_embedding"]


def _meta(col):
    return lambda w: META.loc[w.sample, col]


_EMBED_PARAMS = dict(
    seed=config["seed"],
    n_hvg=EMB["n_hvg"],
    hvg_flavor=EMB["hvg_flavor"],
    n_pcs_computed=EMB["n_pcs_computed"],
    n_pcs=EMB["n_pcs"],
    n_pcs_min=EMB["n_pcs_min"],
    n_pcs_max=EMB["n_pcs_max"],
    kneedle_sensitivity=EMB["kneedle_sensitivity"],
    n_neighbors=EMB["n_neighbors"],
    leiden_resolution=EMB["leiden_resolution"],
    condition=_meta("Condition"),
    donor=_meta("Donor"),
    timepoint=_meta("Timepoint"),
)


def rna_cells_for_embedding(w):
    """entry raw: RNA QC part 2 output (prep_rna_qc2_genes). entry h5mu_qc: the sample's cells of the user's
    object, same layout (X = log1p CP10k, layers['counts']), after the same gene QC (mito + ribosomal list), no cell QC
    (prep_split_h5mu_qc)."""
    if ENTRY == "h5mu_qc":
        return RES(f"01_preprocessing/sample/{w.sample}/rna/{w.sample}.h5mu_qc_cells.h5ad")
    return RES(f"01_preprocessing/sample/{w.sample}/rna/{w.sample}.qc_genes.h5ad")


rule prep_embed_rna:
    """All RNA cells of a sample: HVGs (2000, seurat) -> PCA (50) -> per-sample kneedle elbow clamped to 10-50 ->
    neighbours (10) -> UMAP -> Leiden (igraph, n_iterations 2). The elbow PCs are used for the neighbour graph
    AND kept as obsm['X_pca_elbow'] for the SEACells kernel (rows 11/12). Seed 42 (rows 7/26/31).
    Old: RNA_DimRed.py (all genes, 50 PCs kernel / 40 graph). Output name embedded.h5ad.
    entry_point h5mu_qc: the same rule and settings on the object's cells (rna_cells_for_embedding)."""
    input:
        h5ad=rna_cells_for_embedding,
    output:
        h5ad=RES(RNA_DIR + "/{sample}.embedded.h5ad"),
        clusters=RES(RNA_DIR + "/{sample}.leiden_clusters.tsv"),
        elbow_tsv=RES(RNA_DIR + "/{sample}.pca_elbow.tsv"),
        elbow_png=RES(RNA_DIR + "/plots/{sample}.pca_elbow.png"),
        embedding_png=RES(RNA_DIR + "/plots/{sample}.embedding.png"),
    params:
        stage="all",
        **_EMBED_PARAMS,
    conda:
        "../envs/scanpy_embed.yaml"  # = scanpy.yaml pins + python-igraph / leidenalg (Skin versions) + kneed (header)
    log:
        LOG("01_preprocessing/sample/{sample}/prep_embed_rna.log"),
    benchmark:
        BENCH("01_preprocessing/sample/{sample}/prep_embed_rna.tsv")
    script:
        "../scripts/01_preprocessing/embed_rna.py"


# ── Cell-type selection ──────────────────────────────────────────────────────────
# Off (monocytes): SEACells reads embedded.h5ad. On (T2D): the first run stops after the cluster PDF (the run
# ends normally, with a NOTE); the user fills the template, sets clusters_file and runs again with target metacells_all.
SEL_ON = bool(SEL["enabled"])
SEL_CSV = SEL["clusters_file"]
RNA_GLOBAL = "01_preprocessing/global/rna"
CLUSTER_PDF = RES(RNA_GLOBAL + "/rna_clusters_for_selection.pdf")
CLUSTER_TEMPLATE = RES(RNA_GLOBAL + "/rna_clusters_selection_template.csv")
SELECTION_PAUSED = SEL_ON and (not SEL_CSV or not os.path.isfile(SEL_CSV))

if SEL_ON and not SELECTION_PAUSED:
    # one error at start-up listing every metadata sample missing from the file (the script checks again)
    _sel = pd.read_csv(SEL_CSV, dtype=str, keep_default_na=False, encoding="utf-8-sig")
    _sel.columns = _sel.columns.str.strip()
    _need = ["Sample_ID", "Select_Clusters", "Clusters_Fingerprint"]
    if any(c not in _sel.columns for c in _need):
        cleo_fail("E207", f"{SEL_CSV}: columns must be {','.join(_need)}; found {list(_sel.columns)}")
    _ids = _sel["Sample_ID"].str.strip()
    if _ids.duplicated().any():
        cleo_fail("E207", f"{SEL_CSV}: samples listed more than once: {sorted(_ids[_ids.duplicated()].unique())}")
    _missing = [s_ for s_ in SAMPLES if s_ not in set(_ids)]
    if _missing:
        cleo_fail("E207", f"{SEL_CSV} has no row for: {_missing}")
if SELECTION_PAUSED and ENTRY == "raw":
    _why = "is not set yet (null)" if not SEL_CSV else f"{SEL_CSV!r} does not exist yet"
    print(f"[CLEO] NOTE: cell-type selection is ON (preprocessing.celltype_selection.enabled) but clusters_file {_why}.\n"
          f"[CLEO] NOTE: this run stops after clustering: it writes {CLUSTER_PDF} and the template {CLUSTER_TEMPLATE}.\n"
          f"[CLEO] NOTE: for this first run, use the target rna_embed_all (it stops at the PDF + template).\n"
          f"[CLEO] NOTE: then look at the PDF, fill Select_Clusters in a copy of the template (in a text editor, not Excel), "
          f"set preprocessing.celltype_selection.clusters_file to that copy, and run snakemake again with the target "
          f"metacells_all (same options otherwise).",
          file=sys.stderr)
if not SEL_ON and SEL_CSV:
    print(f"[CLEO] NOTE: celltype_selection.clusters_file is set ({SEL_CSV}) but enabled is false: it is not used.",
          file=sys.stderr)


rule prep_summarise_rna_clusters:
    """Selection ON only. ONE PDF: page 1 = what to do + per-sample table (cells, clusters, PCs, clusters
    fingerprint); then per sample the UMAP by Leiden cluster + one UMAP per config marker gene.
    Also a cluster x marker table and the selection template (Sample_ID, Select_Clusters, Clusters_Fingerprint)."""
    input:
        h5ads=expand(RES(RNA_DIR + "/{sample}.embedded.h5ad"), sample=SAMPLES),
    output:
        pdf=CLUSTER_PDF,
        table=RES(RNA_GLOBAL + "/rna_clusters_for_selection.tsv"),
        template=CLUSTER_TEMPLATE,
    params:
        seed=config["seed"],
        samples=SAMPLES,
        marker_genes=SEL["marker_genes"],
        clusters_file=SEL_CSV,
    conda:
        "../envs/scanpy.yaml"
    log:
        LOG("01_preprocessing/global/prep_summarise_rna_clusters.log"),
    script:
        "../scripts/01_preprocessing/summarise_rna_clusters.py"


def selection_csv(w):
    """Only reached when a selected-cell file is asked for. Paused (no clusters file yet): stop with what to do."""
    if SELECTION_PAUSED:
        _why = "is not set (null)" if not SEL_CSV else f"{SEL_CSV!r} does not exist"
        cleo_fail("E011", f"preprocessing.celltype_selection.enabled is true but clusters_file {_why}; look at "
                          f"{CLUSTER_PDF}, fill the template {CLUSTER_TEMPLATE}, and set clusters_file")
    return SEL_CSV


rule prep_select_celltypes:
    """Selection ON + clusters file present: keep the chosen Leiden clusters (old manually_select_celltypes.py);
    fails hard on a missing sample (E207), a missing cluster (E208) or changed clusters (fingerprint, E212).
    Saves the selected barcodes, a kept-per-cluster table and the old selection figure."""
    input:
        h5ad=RES(RNA_DIR + "/{sample}.embedded.h5ad"),
        clusters_file=selection_csv,
        pdf=CLUSTER_PDF,  # the clusters the user looked at
    output:
        h5ad=RES(RNA_DIR + "/{sample}.selected.h5ad"),
        barcodes=RES(RNA_DIR + "/{sample}.selected_barcodes.txt"),
        table=RES(RNA_DIR + "/{sample}.celltype_selection.tsv"),
        umap_png=RES(RNA_DIR + "/plots/{sample}.celltype_selection.png"),
    params:
        seed=config["seed"],
        marker_genes=SEL["marker_genes"],
    conda:
        "../envs/scanpy.yaml"
    log:
        LOG("01_preprocessing/sample/{sample}/prep_select_celltypes.log"),
    script:
        "../scripts/01_preprocessing/select_celltypes.py"


rule prep_embed_rna_selected:
    """HVGs / PCA / elbow / neighbours / UMAP / Leiden again on the SELECTED cells only, so the SEACells kernel
    describes variation within the chosen cell type. Same script and settings as prep_embed_rna. The clusters the
    selection was made on are kept as obs['leiden_preselection']."""
    input:
        h5ad=RES(RNA_DIR + "/{sample}.selected.h5ad"),
    output:
        h5ad=RES(RNA_DIR + "/{sample}.selected.embedded.h5ad"),
        clusters=RES(RNA_DIR + "/{sample}.selected.leiden_clusters.tsv"),
        elbow_tsv=RES(RNA_DIR + "/{sample}.selected.pca_elbow.tsv"),
        elbow_png=RES(RNA_DIR + "/plots/{sample}.selected.pca_elbow.png"),
        embedding_png=RES(RNA_DIR + "/plots/{sample}.selected.embedding.png"),
    params:
        stage="selected",
        **_EMBED_PARAMS,
    conda:
        "../envs/scanpy_embed.yaml"
    log:
        LOG("01_preprocessing/sample/{sample}/prep_embed_rna_selected.log"),
    benchmark:
        BENCH("01_preprocessing/sample/{sample}/prep_embed_rna_selected.tsv")
    script:
        "../scripts/01_preprocessing/embed_rna.py"


def rna_cells_for_metacells(w):
    """The cells SEACells runs on: all good RNA cells (selection off) or the selected, re-embedded cells.
    entry_point raw and h5mu_qc (h5mu_qc: the object's cells, embedded by prep_embed_rna; cell-type selection is
    refused at start-up for h5mu_qc, CLEO-E013)."""
    if ENTRY == "h5mu_qc":
        return RES(f"01_preprocessing/sample/{w.sample}/rna/{w.sample}.embedded.h5ad")
    if ENTRY != "raw":
        cleo_fail("E013", f"RNA metacells from entry_point {ENTRY!r} (Cleo's own PCA + elbow on the user's cells, Q4) "
                          f"are not ported yet")
    if SEL_ON:
        return RES(f"01_preprocessing/sample/{w.sample}/rna/{w.sample}.selected.embedded.h5ad")
    return RES(f"01_preprocessing/sample/{w.sample}/rna/{w.sample}.embedded.h5ad")


rule rna_embed_all:
    """Stage target: RNA QC part 2 + embedding for every sample; with selection ON, also the cluster PDF and
    template (and, once clusters_file exists, the selected + re-embedded cells). Run with:  snakemake rna_embed_all"""
    input:
        expand(RES(RNA_DIR + "/{sample}.embedded.h5ad"), sample=SAMPLES),
        [CLUSTER_PDF, CLUSTER_TEMPLATE] if SEL_ON else [],
        expand(RES(RNA_DIR + "/{sample}.selected.embedded.h5ad"), sample=SAMPLES) if SEL_ON and not SELECTION_PAUSED else [],
    localrule: True


ATAC_QC = PP["atac_qc"]           # rows 16/17 (+ max_fragments: ArchR default made explicit)
ATAC_DBL = PP["atac_doublets"]    # old GenerateArrows.R:71-76, :100 (ArchR defaults made explicit)
ARCHR = config["archr"]           # threads (old GenerateArrows.R:50: 4)
ATAC_DIR = "01_preprocessing/sample/{sample}/atac"


def atac_fragments_raw(w):
    """The ATAC arm needs the fragments files: entry_point raw only. entry_point h5mu_qc has no
    fragments: its per-cell peak counts go straight to mc_aggregate_atac (prep_split_h5mu_qc), so ArchR, peak calling and
    the metacell fragment files / bigWigs do not exist on that route."""
    if ENTRY == "h5mu_qc":
        cleo_fail("E013", "the ATAC rules that read fragments (ArchR, peak calling, metacell fragment files / bigWigs) with "
                          "entry_point h5mu_qc: the object holds per-cell peak counts, no fragments")
    if ENTRY != "raw":
        cleo_fail("E013", f"the ATAC rules (ArchR, peak calling, metacell ATAC) need entry_point raw; got {ENTRY!r}")
    return atac_fragments(w)


rule prep_build_atac_arrow:
    """ArchR Arrow file for one sample from the Cell Ranger ARC fragments (port of GenerateArrows.R; T2D reference, E1).
    Only the RNA QC part-1 cells (before SOLO) are read: validBarcodes. ATAC QC from the config
    (TSS >= 4, fragments >= 1000 and <= max_fragments; rows 16/17). Then ArchR doublet scores + ArchR's own
    filterDoublets calls (old :71-100). Writes one QC row per RNA valid barcode: fragments counted by Cleo (in the
    file? failed ArchR's fragment range?), chrM fragment fraction (report only), TSS, nucleosome /
    blacklist ratios (reported, not filtered), ArchR doublet call. Genome: config organism (hg38 only).
    E104 (RNA/ATAC barcodes do not match) is checked here, before ArchR runs (TODO(port): also check it in module 00)."""
    input:
        fragments=atac_fragments_raw,
        check=RES("00_inputs/sample/{sample}/{sample}.input_check.tsv"),
        valid_barcodes=RES(RNA_DIR + "/{sample}.valid_barcodes.txt"),  # prep_rna_qc1_cells
    output:
        arrow=RES(ATAC_DIR + "/{sample}.arrow"),
        qc_table=RES(ATAC_DIR + "/{sample}.atac_qc_cells.tsv"),
        qc_dir=directory(RES(ATAC_DIR + "/QualityControl")),  # ArchR's own QC PDFs (TSS x fragments, fragment sizes, doublets)
    params:
        seed=config["seed"],
        genome=config["organism"],
        threads=ARCHR["threads"],
        min_tss=ATAC_QC["min_tss_enrichment"],
        min_frags=ATAC_QC["min_fragments"],
        max_frags=ATAC_QC["max_fragments"],
        doublet_k=ATAC_DBL["k"],
        doublet_knn_method=ATAC_DBL["knn_method"],
        doublet_lsi_method=ATAC_DBL["lsi_method"],
        doublet_filter_ratio=ATAC_DBL["filter_ratio"],
        doublet_cut_enrich=ATAC_DBL["cut_enrich"],
    threads: ARCHR["threads"]
    resources:
        mem_mb=24000,  # Skin benchmark GenerateArrows: max_rss 13.1 GB, 42-46 min (benchmark/preprocessing/scATAC/Healthy/KerS*/GenerateArrows.txt)
        runtime=180,
    conda:
        "../envs/archr.yaml"
    log:
        LOG("01_preprocessing/sample/{sample}/prep_build_atac_arrow.log"),
    benchmark:
        BENCH("01_preprocessing/sample/{sample}/prep_build_atac_arrow.tsv")
    script:
        "../scripts/01_preprocessing/build_atac_arrow.R"


rule prep_combine_doublet_calls:
    """Design A: SOLO and ArchR flag doublets independently. One table per sample (barcode, both calls, keep_atac,
    keep_rna) + the SOLO x ArchR overlap in the log. keep_atac = ATAC QC passed and no doublet by EITHER
    caller. keep_rna follows metacells.rna_cells: all (default, = old: SOLO doublets only) | drop_atac_doublets |
    paired_only; the same cells are written to rna_metacell_barcodes.txt for the RNA side."""
    input:
        valid_barcodes=RES(RNA_DIR + "/{sample}.valid_barcodes.txt"),
        solo_calls=RES(RNA_DIR + "/{sample}.doublet_calls.tsv"),  # prep_remove_rna_doublets
        atac_qc=RES(ATAC_DIR + "/{sample}.atac_qc_cells.tsv"),
    output:
        cell_calls=RES("01_preprocessing/sample/{sample}/{sample}.cell_calls.tsv"),
        rna_barcodes=RES("01_preprocessing/sample/{sample}/{sample}.rna_metacell_barcodes.txt"),
    params:
        seed=config["seed"],
        rna_cells=RNA_CELLS,
    conda:
        "../envs/scanpy.yaml"
    log:
        LOG("01_preprocessing/sample/{sample}/prep_combine_doublet_calls.log"),
    script:
        "../scripts/01_preprocessing/combine_doublet_calls.py"


rule atac_qc_all:
    """Stage target: Arrow files, ATAC QC tables and combined doublet calls for every sample.
    Run with:  snakemake atac_qc_all ..."""
    input:
        expand(RES(ATAC_DIR + "/{sample}.atac_qc_cells.tsv"), sample=SAMPLES),
        expand(RES("01_preprocessing/sample/{sample}/{sample}.cell_calls.tsv"), sample=SAMPLES),
    localrule: True


# Peak calling, counting and metacell ATAC run AFTER the RNA metacells: module 02, 02_metacells.smk.
# Not ported, on purpose: motif search (dropped). Metacell fragment files are made in
# module 02, rules mc_make_metacell_fragments / mc_make_metacell_bigwigs, target metacell_fragments_all.


rule prep_build_qc_multiome:
    """Per-sample MuData (rna = processed cells, atac = peak counts for the same cells): the 'h5mu_qc' entry format.
    repointed to the ATAC port's per-cell peak counts (mc_count_peaks, module 02: peaks are called
    after metacelling), so this export is made after the metacells. Still a stub.
    RNA part-2 port: reads embedded.h5ad (was processed.h5ad)."""
    input:
        rna=RES("01_preprocessing/sample/{sample}/rna/{sample}.embedded.h5ad"),
        atac_counts=RES("02_metacells/sample/{sample}/atac/{sample}.atac_cell_counts.mtx.gz"),
        atac_barcodes=RES("02_metacells/sample/{sample}/atac/{sample}.atac_cell_barcodes.txt"),
        peaks=RES("02_metacells/global/atac/peaks.tsv"),
    output:
        RES("01_preprocessing/sample/{sample}/{sample}.qc.h5mu"),
    log:
        LOG("01_preprocessing/sample/{sample}/prep_build_qc_multiome.log"),
    shell:
        STUB
