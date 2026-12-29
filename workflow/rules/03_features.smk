# ═══════════════════════════════════════════════════════════════════════════
#  03 FEATURES — highly variable genes / peaks, ranked within and across samples
#  results/03_features/sample/{sample}/ and results/03_features/global/
#  Ported from: Skin metacelling/Data_Filtering.smk (calcHVGs, calcHVPs, UnionHVGs, UnionHVPs, FilterMetaSobj) and
#  prior_construction/nested_dict.smk (cCRE_intersect + FilterPeakCatalogue: the ELS filter). Skin = the reference
#  (the Skin rewrite: >= 10 % detection, Seurat VST, min-rank across samples).
#  Order (Skin): rank ALL detected peaks -> top % across samples -> keep ENCODE ELS peaks. "Distal" (> 2 kb from
#  a TSS) is NOT done here; it is a module 05 step.
# ═══════════════════════════════════════════════════════════════════════════

FT = config["features"]
FEAT_SAMPLE = "03_features/sample/{sample}"
FEAT_GLOBAL = "03_features/global"
# Identity TFs: TFs in the top mean_expression_top_fraction of mean expression in EVERY sample, still
# variable in every sample, are added to the variable genes (flag identity_tf; not counted in n_hvg). The two extra
# rules below run only when it is on. OFF by default (the rule picks broad / long genes).
ID_TFS = FT["identity_tfs"]
ID_TFS_ON = bool(ID_TFS["enabled"])


def _identity_tfs_stale_note():
    """An EXISTING run whose variable genes were made without the identity-TF rule (code in older versions, or the rule
    off) is NOT redone by Snakemake on its own under rerun-triggers mtime (profiles/*; checked in a dry run on a
    finished T2D / monocyte run folder). Say so (W405), with the command, instead of silently keeping it."""
    vg = RES(FEAT_GLOBAL + "/variable_genes.tsv")
    if not (ID_TFS_ON and os.path.exists(vg)):
        return
    if "feat_combine_genes" in getattr(getattr(workflow, "dag_settings", None), "forcerun", ()):
        return                                       # this command already redoes it
    lg = LOG("03_features/global/feat_combine_genes.log")
    old_code = not os.path.exists(RES(FEAT_GLOBAL + "/identity_tfs.tsv"))
    was_off = os.path.exists(lg) and "features.identity_tfs.enabled is false" in open(lg).read()
    if old_code or was_off:
        e = CLEO_ERRORS["W405"]
        print(f"\n[CLEO-W405] {e['message']}\n  Detail : {vg} was made "
              f"{'by code without the identity-TF rule (no identity_tfs.tsv next to it)' if old_code else 'with features.identity_tfs.enabled false'}"
              f", but the rule is now on.\n  Note   : {e['fix']}\n", file=sys.stderr)


_identity_tfs_stale_note()


rule feat_rank_genes:
    """Per-sample gene statistics (Skin calcHVGs.R:43-75): genes detected (count > 0) in >= min_detected_fraction of
    the metacells (whole-number rule), then Seurat VST on their raw counts; percentile of the standardised
    variance within the sample. Every gene of the object is listed (not-kept ones with percentile 0). The per-sample
    top features.n_hvg list is a diagnostic only."""
    input:
        mc=lambda w: metacell_multiome(w.sample),
    output:
        RES(FEAT_SAMPLE + "/{sample}.gene_ranks.tsv"),
    params:
        modality="rna",
        n_hvg=FT["n_hvg"],
        min_detected_fraction=FT["min_detected_fraction"],
        seed=config["seed"],
    conda:
        "../envs/seurat.yaml"
    log:
        LOG("03_features/sample/{sample}/feat_rank_genes.log"),
    benchmark:
        BENCH("03_features/sample/{sample}/feat_rank_genes.tsv")
    script:
        "../scripts/03_features/rank_features.R"


rule feat_rank_peaks:
    """Per-sample peak statistics (Skin calcHVPs.R:45-84): as feat_rank_genes, on ALL peaks of the object (no ENCODE
    filter here). The per-sample top hvp_top_percent list is a diagnostic only."""
    input:
        mc=lambda w: metacell_multiome(w.sample),
    output:
        RES(FEAT_SAMPLE + "/{sample}.peak_ranks.tsv"),
    params:
        modality="atac",
        top_percent=FT["hvp_top_percent"],
        min_detected_fraction=FT["min_detected_fraction"],
        seed=config["seed"],
    conda:
        "../envs/seurat.yaml"
    log:
        LOG("03_features/sample/{sample}/feat_rank_peaks.log"),
    benchmark:
        BENCH("03_features/sample/{sample}/feat_rank_peaks.tsv")
    script:
        "../scripts/03_features/rank_features.R"


rule feat_gene_expression:
    """Identity TFs only (features.identity_tfs.enabled): per-sample mean (and variance) of log1p CP10k of every gene
    over the sample's metacells, recomputed in float64 from the metacell .h5mu raw RNA counts (= module 02's X; the
    largest difference to the stored float32 X is logged), + whether the gene is constant over the metacells."""
    input:
        mc=lambda w: metacell_multiome(w.sample),
    output:
        RES(FEAT_SAMPLE + "/{sample}.gene_expression.tsv"),
    params:
        seed=config["seed"],
    conda:
        "../envs/seurat.yaml"
    log:
        LOG("03_features/sample/{sample}/feat_gene_expression.log"),
    benchmark:
        BENCH("03_features/sample/{sample}/feat_gene_expression.tsv")
    script:
        "../scripts/03_features/gene_expression.R"


rule feat_tf_candidates:
    """Identity TFs only: every Lambert 2018 TF and whether it has >= 1 motif in the JASPAR CORE PWM file, with the
    files and functions of module 04's prior_identify_tfs (prior_lib.R), so "TF" means the same in modules 03 and 04."""
    input:
        lambert=resource("lambert2018_tfs"),
        core=resource("jaspar2024_core_pwm"),
    output:
        RES(FEAT_GLOBAL + "/tf_candidates.tsv"),
    params:
        lambert_md5=RESOURCE_MANIFEST["lambert2018_tfs"]["md5"],
        core_fingerprint=RESOURCE_MANIFEST["jaspar2024_core_pwm"].get("fingerprint", "TODO"),
        seed=config["seed"],
    conda:
        "../envs/prior.yaml"  # TFBSTools (reads the PWM file), as prior_identify_tfs
    log:
        LOG("03_features/global/feat_tf_candidates.log"),
    script:
        "../scripts/03_features/tf_candidates.R"


rule feat_combine_genes:
    """Variable genes of the run (Skin UnionHVGs.R): combined = min (rank_method) of the per-sample percentiles; the
    top features.n_hvg genes (the FINAL number), then features.force_include appended (stops with E403 if a
    forced gene is not detected in every sample), then the identity TFs (features.identity_tfs: Lambert TF
    with a JASPAR CORE motif, top mean_expression_top_fraction of mean expression in EVERY sample, detected with
    percentile > 0 and not constant in every sample; flag identity_tf; W404 for near misses). Outputs: the selected
    genes with scores, every gene ranked, every TF of the data with its identity-TF scores, one PNG."""
    input:
        ranks=expand(RES(FEAT_SAMPLE + "/{sample}.gene_ranks.tsv"), sample=SAMPLES),
        expr=expand(RES(FEAT_SAMPLE + "/{sample}.gene_expression.tsv"), sample=SAMPLES) if ID_TFS_ON else [],
        tf_candidates=RES(FEAT_GLOBAL + "/tf_candidates.tsv") if ID_TFS_ON else [],
    output:
        genes=RES(FEAT_GLOBAL + "/variable_genes.tsv"),
        ranking=RES(FEAT_GLOBAL + "/genes_ranking_all.tsv.gz"),
        identity=RES(FEAT_GLOBAL + "/identity_tfs.tsv"),
        plot=RES(FEAT_GLOBAL + "/plots/variable_genes_ranking.png"),
    params:
        samples=SAMPLES,
        n_hvg=FT["n_hvg"],
        rank_method=FT["rank_method"],
        force_include=FT["force_include"],
        identity_enabled=ID_TFS_ON,
        identity_fraction=ID_TFS["mean_expression_top_fraction"],
        seed=config["seed"],
    conda:
        "../envs/seurat.yaml"
    log:
        LOG("03_features/global/feat_combine_genes.log"),
    benchmark:
        BENCH("03_features/global/feat_combine_genes.tsv")
    script:
        "../scripts/03_features/combine_genes.R"


rule feat_combine_peaks:
    """Variable ENCODE enhancer-like peaks of the run (Skin UnionHVPs.R + FilterPeakCatalogue.R, Skin order):
    combined = min (rank_method) of the per-sample percentiles; the top ceiling(#peaks detected in every sample x
    hvp_top_percent / 100); then only peaks overlapping (>= 1 base) an ENCODE cCRE of class pELS or dELS.
    Coordinates from the peak-set BED, joined by name. Outputs: the selected peaks with scores + cCRE annotation,
    every peak ranked, one PNG."""
    input:
        ranks=expand(RES(FEAT_SAMPLE + "/{sample}.peak_ranks.tsv"), sample=SAMPLES),
        peaks=peak_set(),
        ccres=resource("encode_ccres_grch38"),
    output:
        peaks=RES(FEAT_GLOBAL + "/variable_peaks.tsv"),
        ranking=RES(FEAT_GLOBAL + "/peaks_ranking_all.tsv.gz"),
        plot=RES(FEAT_GLOBAL + "/plots/variable_peaks_ranking.png"),
    params:
        samples=SAMPLES,
        top_percent=FT["hvp_top_percent"],
        rank_method=FT["rank_method"],
        ccres_md5_unzipped=RESOURCE_MANIFEST["encode_ccres_grch38"]["md5_unzipped"],  # checked in the script (E405)
        seed=config["seed"],
    conda:
        "../envs/seurat.yaml"
    log:
        LOG("03_features/global/feat_combine_peaks.log"),
    benchmark:
        BENCH("03_features/global/feat_combine_peaks.tsv")
    script:
        "../scripts/03_features/combine_peaks.R"


rule feat_subset_metacells:
    """One sample's metacell MuData restricted to the variable genes and peaks, in the order of the two tables (Skin
    FilterMetaSobj.R:40-44). X (log1p CP10k over ALL features), counts, obs and the embedding are kept as they are;
    nothing is re-normalised. A listed feature missing from the sample stops the run (E404)."""
    input:
        mc=lambda w: metacell_multiome(w.sample),
        genes=RES(FEAT_GLOBAL + "/variable_genes.tsv"),
        peaks=RES(FEAT_GLOBAL + "/variable_peaks.tsv"),
    output:
        h5mu=RES(FEAT_SAMPLE + "/{sample}.variable.h5mu"),
    params:
        seed=config["seed"],
    conda:
        "../envs/scanpy_embed.yaml"  # mudata 0.3.10 = the version that wrote the metacell h5mu (mc_build_multiome)
    log:
        LOG("03_features/sample/{sample}/feat_subset_metacells.log"),
    script:
        "../scripts/03_features/subset_metacells.py"


rule features_all:
    """Stage target: variable genes + peaks of the run and the subset metacell MuData of every sample.
    Run with:  snakemake features_all"""
    input:
        RES(FEAT_GLOBAL + "/variable_genes.tsv"),
        RES(FEAT_GLOBAL + "/variable_peaks.tsv"),
        expand(RES(FEAT_SAMPLE + "/{sample}.variable.h5mu"), sample=SAMPLES),
    localrule: True
