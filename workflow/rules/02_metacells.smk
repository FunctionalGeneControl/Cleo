# ═══════════════════════════════════════════════════════════════════════════
#  02 METACELLS — QC'd cells → metacells (SEACells on RNA; ATAC aggregated per metacell)
#  results/02_metacells/sample/{sample}/
#  Skipped on the test-only metacell route (CLEO_TEST_METACELL_DIR). entry_point h5mu_qc: same rules, except that the object's
#  per-cell peak counts replace mc_call_peaks / mc_count_peaks (no fragments: no metacell fragment files / bigWigs).
#  Ported from: Skin metacelling/mcRNA.smk + mcATAC.smk.
#  Runtime installs (InstallMuDataSeurat) are DROPPED — packages are pinned in envs.
# ═══════════════════════════════════════════════════════════════════════════

MC = config["metacells"]


MCD = "02_metacells/sample/{sample}"


rule mc_assign_metacells:
    """SEACells per sample on the RNA cells (rows 25-29): kernel on the elbow PCs (obsm['X_pca_elbow'], rows 11/12);
    number of metacells from the config (150, tunable); seed 42; CPU only (no GPU request);
    fails if not converged (E302); 5 extra steps. Input = the RNA cells (embedded, or selected
    + re-embedded), never the QC'd h5mu (peaks are called after metacelling). Keeps the cell object with
    the SEACell labels. Old: GenerateRNAMetacells.py (summing moved to mc_aggregate_rna)."""
    input:
        h5ad=rna_cells_for_metacells,
    output:
        assignments=RES(MCD + "/{sample}.metacell_assignments.tsv"),  # barcode, Sample_ID, SEACell
        fit_tsv=RES(MCD + "/{sample}.seacells_fit.tsv"),
        cells_h5ad=RES(MCD + "/{sample}.cells_with_metacells.h5ad"),  # old _with_metacell_allocations.h5ad
        clustermap=RES(MCD + "/plots/{sample}.seacells_kernel_clustermap.png"),
        waypoints=RES(MCD + "/plots/{sample}.seacells_waypoints.png"),
        convergence=RES(MCD + "/plots/{sample}.seacells_convergence.png"),
        assignments_png=RES(MCD + "/plots/{sample}.seacells_assignments.png"),
        assignments_coloured_png=RES(MCD + "/plots/{sample}.seacells_assignments_coloured.png"),
        sizes_png=RES(MCD + "/plots/{sample}.seacells_sizes.png"),
    params:
        seed=config["seed"],
        requested_metacells=MC["requested_metacells"],
        n_waypoint_eigs=MC["n_waypoint_eigs"],
        kernel_n_neighbors=MC["kernel_n_neighbors"],
        convergence_epsilon=MC["convergence_epsilon"],
        min_iter=MC["min_iter"],
        max_iter=MC["max_iter"],
        extra_steps=MC["extra_steps"],
    threads: 8  # (SEACells builds the kernel on every core it can see); profiles/slurm asks for the same CPUs
    resources:
        mem_mb=64000,  # = old mcRNA.smk:55-59 (gpu=1 and partition="gpu" dropped)
        runtime=600,
    conda:
        "../envs/seacells.yaml"
    log:
        LOG("02_metacells/sample/{sample}/mc_assign_metacells.log"),
    benchmark:
        BENCH("02_metacells/sample/{sample}/mc_assign_metacells.tsv")
    script:
        "../scripts/02_metacells/assign_metacells.py"


rule mc_aggregate_rna:
    """Sum the raw RNA counts per metacell: same sums and order as SEACells.summarize_by_SEACell; integer
    counts in layers['counts']; hard checks (every cell in one metacell; total counts equal)."""
    input:
        h5ad=rna_cells_for_metacells,
        assignments=RES(MCD + "/{sample}.metacell_assignments.tsv"),
    output:
        h5ad=RES(MCD + "/{sample}.metacell_rna_counts.h5ad"),
    params:
        seed=config["seed"],
    conda:
        "../envs/scanpy.yaml"
    log:
        LOG("02_metacells/sample/{sample}/mc_aggregate_rna.log"),
    script:
        "../scripts/02_metacells/aggregate_rna.py"


rule mc_embed_metacells_rna:
    """Metacell RNA: log1p CP10k, PCA (fixed cap 40, all genes), neighbours 10, UMAP, Leiden
    igraph -> 'seacells_leiden' (old RNAMetacellsDimRed.py). Writes the cell -> metacell -> seacells_leiden
    table (old barcodemapping.R) that the ATAC arm reads (peak groups, ATAC coverage)."""
    input:
        h5ad=RES(MCD + "/{sample}.metacell_rna_counts.h5ad"),
        assignments=RES(MCD + "/{sample}.metacell_assignments.tsv"),
    output:
        h5ad=RES(MCD + "/{sample}.metacell_rna.h5ad"),
        cell_map=RES(MCD + "/{sample}.cell_to_metacell.tsv"),  # barcode, Sample_ID, SEACell, seacells_leiden
        embedding_png=RES(MCD + "/plots/{sample}.metacell_embedding.png"),
    params:
        seed=config["seed"],
        condition=lambda w: META.loc[w.sample, "Condition"],
        donor=lambda w: META.loc[w.sample, "Donor"],
        timepoint=lambda w: META.loc[w.sample, "Timepoint"],
        n_pcs=MC["embedding"]["n_pcs"],
        n_neighbors=MC["embedding"]["n_neighbors"],
        leiden_resolution=MC["embedding"]["leiden_resolution"],
    conda:
        "../envs/scanpy_embed.yaml"
    log:
        LOG("02_metacells/sample/{sample}/mc_embed_metacells_rna.log"),
    script:
        "../scripts/02_metacells/embed_metacells_rna.py"


rule metacells_rna_all:
    """Stage target: RNA metacells + seacells_leiden for every sample. Run with:  snakemake metacells_rna_all"""
    input:
        expand(RES(MCD + "/{sample}.metacell_rna.h5ad"), sample=SAMPLES),
        expand(RES(MCD + "/{sample}.cell_to_metacell.tsv"), sample=SAMPLES),
    localrule: True


# ── ATAC (module 02, after the RNA metacells). entry_point raw + h5mu_qc
#    (h5mu_qc: the object's per-cell peak counts replace mc_call_peaks + mc_count_peaks; summing and everything after
#    it are the same rules and code).
PEAKS = config["peaks"]
MC_ATAC = MC["atac"]
ATAC_GLOBAL = "02_metacells/global/atac"
# Cells whose RNA was selected (prep_select_celltypes) must be the metacell cells: with selection on,
# mc_call_peaks checks every sample's cell_to_metacell.tsv against its selected_barcodes.txt (same sample order).
# call_peaks.R also stops (E901) if selection is on and this list is not one file per sample.
ATAC_SELECTED = expand(RES(RNA_DIR + "/{sample}.selected_barcodes.txt"), sample=SAMPLES) if SEL_ON else []


def metacell_atac_h5ad(w):
    """mc_build_multiome's ATAC side. entry_point raw and h5mu_qc make it (mc_aggregate_atac)."""
    if ENTRY not in ("raw", "h5mu_qc"):
        cleo_fail("E013", f"metacell ATAC is only built for entry_point raw / h5mu_qc (got {ENTRY!r})")
    return RES(f"02_metacells/sample/{w.sample}/{w.sample}.metacell_atac.h5ad")


def atac_cell_input(key):
    """mc_aggregate_atac's per-cell peak counts. raw: ArchR PeakMatrix (mc_count_peaks) on the called / user peak set
    (mc_call_peaks peaks.tsv). h5mu_qc: the object's own per-cell counts (prep_split_h5mu_qc) on the object's
    peaks (input_check_h5mu_qc peaks.tsv). Same file formats, so the summing code is the same."""
    def f(w):
        s = w.sample
        if ENTRY == "h5mu_qc":
            return {"mtx": RES(f"01_preprocessing/sample/{s}/atac/{s}.atac_cell_counts.mtx.gz"),
                    "barcodes": RES(f"01_preprocessing/sample/{s}/atac/{s}.atac_cell_barcodes.txt"),
                    "peaks_tsv": RES(H5Q + "/peaks.tsv")}[key]
        return {"mtx": RES(f"02_metacells/sample/{s}/atac/{s}.atac_cell_counts.mtx.gz"),
                "barcodes": RES(f"02_metacells/sample/{s}/atac/{s}.atac_cell_barcodes.txt"),
                "peaks_tsv": RES(ATAC_GLOBAL + "/peaks.tsv")}[key]
    return f


rule mc_call_peaks:
    """ONE global ArchR project with the cells that are used: in a metacell (selected cells when selection
    is on), ATAC QC passed, no doublet by either caller (keep_atac). Groups = sample x seacells_leiden. MACS2 from
    this rule's env. addReproduciblePeakSet: 501 bp fixed width, iterative overlap merge, no reduce() (rows
    19/20); peaks touching the blacklist removed and counted (ArchR itself checks summits only). PeakMatrix
    ceiling 4. peaks.source = user: the user BED replaces calling (old Skin GRETA path), used as given with the
    blacklist overlap reported, or with those peaks removed (peaks.user_bed_remove_blacklisted: true).
    peaks.bed is THE peak set for every later module (peak_set())."""
    input:
        arrows=expand(RES(ATAC_DIR + "/{sample}.arrow"), sample=SAMPLES),
        cell_calls=expand(RES("01_preprocessing/sample/{sample}/{sample}.cell_calls.tsv"), sample=SAMPLES),
        cell_maps=expand(RES("02_metacells/sample/{sample}/{sample}.cell_to_metacell.tsv"), sample=SAMPLES),
        selected=ATAC_SELECTED,
        user_bed=PEAKS["user_bed"] if PEAKS["source"] == "user" else [],
    output:
        project=directory(RES(ATAC_GLOBAL + "/archr_project")),  # internal .rds (CONVENTIONS §4)
        peaks_bed=RES(ATAC_GLOBAL + "/peaks.bed"),  # 0-based
        peaks_tsv=RES(ATAC_GLOBAL + "/peaks.tsv"),  # name (chr_start_end, 1-based start = old format), chr, start0, end, ...
        groups_tsv=RES(ATAC_GLOBAL + "/peak_groups.tsv"),
        cells_tsv=RES(ATAC_GLOBAL + "/atac_cells_final_qc.tsv"),
    params:
        seed=config["seed"],
        genome=config["organism"],
        threads=ARCHR["threads"],
        samples=SAMPLES,
        selection_on=SEL_ON,
        peaks_source=PEAKS["source"],
        user_bed=PEAKS["user_bed"],
        user_bed_remove_blacklisted=PEAKS["user_bed_remove_blacklisted"],
        calling=PEAKS["calling"],
        count_ceiling=PEAKS["count_ceiling"],
    threads: ARCHR["threads"]
    resources:
        mem_mb=64000,  # UNVERIFIED: no benchmark of a global project; old per-sample callPeaks had none either
        runtime=720,
    conda:
        "../envs/archr.yaml"
    log:
        LOG("02_metacells/global/mc_call_peaks.log"),
    benchmark:
        BENCH("02_metacells/global/mc_call_peaks.tsv")
    script:
        "../scripts/02_metacells/call_peaks.R"


rule mc_count_peaks:
    """Per-cell peak counts (ArchR PeakMatrix, ceiling 4) for one sample, rows in peaks.tsv order, checked by NAME.
    Matrix Market hand-off to mc_aggregate_atac."""
    input:
        project=RES(ATAC_GLOBAL + "/archr_project"),
        peaks_tsv=RES(ATAC_GLOBAL + "/peaks.tsv"),
    output:
        mtx=RES("02_metacells/sample/{sample}/atac/{sample}.atac_cell_counts.mtx.gz"),
        barcodes=RES("02_metacells/sample/{sample}/atac/{sample}.atac_cell_barcodes.txt"),
    params:
        seed=config["seed"],
        threads=1,
        count_ceiling=PEAKS["count_ceiling"],
    conda:
        "../envs/archr.yaml"
    log:
        LOG("02_metacells/sample/{sample}/mc_count_peaks.log"),
    script:
        "../scripts/02_metacells/count_peaks.R"


rule mc_aggregate_atac:
    """Sum per-cell peak counts per metacell over the members WITH ATAC; coverage log per metacell; start at
    0 and drop metacells with 0 ATAC cells or 0 ATAC counts with W320 (= old code); minimum
    coverage report-only until set; X = log1p CP10k, layers['counts'] = summed counts.
    entry_point h5mu_qc: the same summing over the object's per-cell peak counts (every cell has ATAC, so
    n_atac_cells = n_rna_cells; the min_atac_cells check and its log are unchanged); inputs from atac_cell_input()."""
    input:
        mtx=atac_cell_input("mtx"),
        barcodes=atac_cell_input("barcodes"),
        peaks_tsv=atac_cell_input("peaks_tsv"),
        cell_map=RES("02_metacells/sample/{sample}/{sample}.cell_to_metacell.tsv"),
    output:
        h5ad=RES("02_metacells/sample/{sample}/{sample}.metacell_atac.h5ad"),
        coverage=RES("02_metacells/sample/{sample}/{sample}.metacell_atac_coverage.tsv"),
    params:
        seed=config["seed"],
        min_atac_cells=MC_ATAC["min_atac_cells"],
        min_atac_fraction=MC_ATAC["min_atac_fraction"],
        # h5mu_qc only (raw params unchanged): what the summed counts are, written to uns['cleo_atac'] (default = ArchR's)
        **({"count_unit": "per-cell peak counts of the input .h5mu (inputs.h5mu_qc.atac_layer), as given"}
           if ENTRY == "h5mu_qc" else {}),
    conda:
        "../envs/scanpy.yaml"
    log:
        LOG("02_metacells/sample/{sample}/mc_aggregate_atac.log"),
    script:
        "../scripts/02_metacells/aggregate_atac.py"


rule metacells_atac_all:
    """Stage target: global peak set + metacell ATAC for every sample. Run with:  snakemake metacells_atac_all ..."""
    input:
        peak_set() if ENTRY == "h5mu_qc" else RES(ATAC_GLOBAL + "/peaks.bed"),
        expand(RES("02_metacells/sample/{sample}/{sample}.metacell_atac.h5ad"), sample=SAMPLES),
    localrule: True


rule mc_build_multiome:
    """Metacell MuData (modalities rna + atac; X = log1p CP10k, layers['counts'] = summed counts in both): the
    metacell-object format that module 03 reads. Keeps the metacells present on both sides, in RNA order: the RNA metacells that
    mc_aggregate_atac dropped (0 ATAC cells / 0 ATAC counts / below the minimums, W320) are dropped here too and listed
    in the log with the reason (old multiome_metasobj.R:77-86, :103-125; hand-over item 5)."""
    input:
        rna=RES(MCD + "/{sample}.metacell_rna.h5ad"),
        atac=metacell_atac_h5ad,
        coverage=lambda w: RES(f"02_metacells/sample/{w.sample}/{w.sample}.metacell_atac_coverage.tsv"),
    output:
        h5mu=RES(MCD + "/{sample}.metacells.h5mu"),
    params:
        seed=config["seed"],
    conda:
        "../envs/scanpy_embed.yaml"  # mudata 0.3.10 (the Skin RNA env's version)
    log:
        LOG("02_metacells/sample/{sample}/mc_build_multiome.log"),
    script:
        "../scripts/02_metacells/build_multiome.py"


rule metacells_all:
    """Stage target: the metacell MuData (RNA + ATAC) for every sample. Run with:  snakemake metacells_all"""
    input:
        expand(RES(MCD + "/{sample}.metacells.h5mu"), sample=SAMPLES),
    localrule: True


# ── Metacell fragment files + bigWig tracks ─────────────────────────────────────────────────────────────
# Own stage target, NOT part of the default target: nothing upstream changes, and no existing output is remade.
# Old DEV plan: mc_aggregate_fragments (DEV 02_metacells.smk:42-53, a stub). entry_point raw only (needs the fragments).
MC_FRAG = config["metacell_fragments"]
MC_FRAG_DIR = MCD + "/fragments"
# hg38 chr1-22, X, Y lengths (BSgenome.Hsapiens.UCSC.hg38 1.4.5 = ArchR getChromSizes() for hg38). Shipped in the code
# folder, so as the ribosomal list: timestamp ignored (ancient), content checked (md5, E806), only
# when a bigWig job is built.
CHROM_SIZES = os.path.join(workflow.basedir, "resources", "hg38_primary.chrom.sizes")


def chrom_sizes_input(w):
    check_code_resource(CHROM_SIZES)
    return ancient(CHROM_SIZES)


rule mc_make_metacell_fragments:
    """Metacell fragments for one sample: the Cell Ranger ARC fragments of the cells mc_aggregate_atac summed (usable
    ATAC = atac_cell_barcodes.txt) in KEPT metacells (coverage table), barcode column -> "<sample>#<SEACell>" (ArchR
    style, = call_peaks.R metacell_id), other columns unchanged; one streaming pass (gzip | gawk | bgzip), input order
    kept (the input is tabix-indexed, so sorted; checked, E330), tabix index. Also the cell -> metacell table (every
    member: usable_atac, metacell_kept, in_fragments_file) and fragments per metacell. Chromosome names: as in the input
    (default) or renamed to UCSC (metacell_fragments.chrom_names)."""
    input:
        fragments=atac_fragments_raw,
        cell_map=RES(MCD + "/{sample}.cell_to_metacell.tsv"),
        atac_barcodes=RES("02_metacells/sample/{sample}/atac/{sample}.atac_cell_barcodes.txt"),  # = mc_aggregate_atac's cells
        coverage=RES(MCD + "/{sample}.metacell_atac_coverage.tsv"),  # kept metacells
    output:
        fragments=RES(MC_FRAG_DIR + "/{sample}.metacell_fragments.tsv.gz"),
        tbi=RES(MC_FRAG_DIR + "/{sample}.metacell_fragments.tsv.gz.tbi"),
        cells=RES(MC_FRAG_DIR + "/{sample}.metacell_fragments_cells.tsv"),
        metacells=RES(MC_FRAG_DIR + "/{sample}.metacell_fragments_metacells.tsv"),
    params:
        seed=config["seed"],
        chrom_names=MC_FRAG["chrom_names"],
    threads: 4  # bgzip -@ 4; the gzip -dc | gawk part is single-threaded
    resources:
        mem_mb=4000,  # only the barcode -> metacell map is in memory (UNVERIFIED on the real files)
        runtime=240,  # UNVERIFIED: no benchmark yet (one pass over a several-GB fragments file)
    conda:
        "../envs/fragments.yaml"
    log:
        LOG("02_metacells/sample/{sample}/mc_make_metacell_fragments.log"),
    benchmark:
        BENCH("02_metacells/sample/{sample}/mc_make_metacell_fragments.tsv")
    script:
        "../scripts/02_metacells/make_metacell_fragments.py"


rule mc_make_metacell_bigwigs:
    """One bigWig per kept metacell ({sample}.<SEACell>.bw): Tn5 insertions (default) or fragment coverage, CPM (default)
    or raw, per base (default) or per bin, chr1-22, X, Y spelled as in the metacell fragments file (hg38 lengths). Read one
    chromosome at a time with tabix. Table: file, cells, fragments, normaliser and scale factor per metacell."""
    input:
        fragments=RES(MC_FRAG_DIR + "/{sample}.metacell_fragments.tsv.gz"),
        tbi=RES(MC_FRAG_DIR + "/{sample}.metacell_fragments.tsv.gz.tbi"),
        metacells=RES(MC_FRAG_DIR + "/{sample}.metacell_fragments_metacells.tsv"),
        chrom_sizes=chrom_sizes_input,
    output:
        bigwig_dir=directory(RES(MC_FRAG_DIR + "/bigwig")),
        table=RES(MC_FRAG_DIR + "/{sample}.metacell_bigwigs.tsv"),
    params:
        seed=config["seed"],
        coverage=MC_FRAG["bigwig_coverage"],
        normalisation=MC_FRAG["bigwig_normalisation"],
        bin_bp=MC_FRAG["bigwig_bin_bp"],
    resources:
        mem_mb=16000,  # the largest chromosome of one sample (start, end, metacell as int64) + sort; UNVERIFIED on real files
        runtime=240,
    conda:
        "../envs/fragments.yaml"
    log:
        LOG("02_metacells/sample/{sample}/mc_make_metacell_bigwigs.log"),
    benchmark:
        BENCH("02_metacells/sample/{sample}/mc_make_metacell_bigwigs.tsv")
    script:
        "../scripts/02_metacells/make_metacell_bigwigs.py"


rule metacell_fragments_all:
    """Stage target: metacell fragments (+ .tbi), the cell -> metacell table and, with
    metacell_fragments.bigwig (default true), one bigWig per metacell, for every sample. NOT in the default target.
    Run with:  snakemake metacell_fragments_all ..."""
    input:
        expand(RES(MC_FRAG_DIR + "/{sample}.metacell_fragments.tsv.gz.tbi"), sample=SAMPLES),
        expand(RES(MC_FRAG_DIR + "/{sample}.metacell_fragments_cells.tsv"), sample=SAMPLES),
        expand(RES(MC_FRAG_DIR + "/{sample}.metacell_bigwigs.tsv"), sample=SAMPLES) if MC_FRAG["bigwig"] else [],
    localrule: True
