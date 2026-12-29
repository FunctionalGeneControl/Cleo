# ═══════════════════════════════════════════════════════════════════════════
#  04 PRIOR — prior network (TF→enhancer binding + enhancer→gene links)
#  results/04_prior/global/
#  Ported from the Skin prior_construction workflow (nested_dict, prior_network, prune_prior_network).
#  Skin = the reference (the code behind the 245-feature analysis). Changes:
#  one cap_ties key, the TSS±25kb layer as an in-pipeline step.
#  General prior: a PREBUILT per-tissue parquet (resource general_prior_<tissue_preset>, Zenodo later; built
#  with workflow/scripts/04_prior/builders/build_general_prior.R) or prior.user_parquet. It is mapped onto ALL peaks
#  of the peak set, joined with the run's own motif scan and TSS±25kb layer, then restricted to the variable
#  genes and peaks. Method labels exactly as Skin's: JASPAR2024_CORE, JASPAR2024_UNVALIDATED,
#  ChIP-Atlas, Genehancer, PCHi-C_high_confidence, PCHi-C_intermediate_confidence, TSS±25kb.
# ═══════════════════════════════════════════════════════════════════════════

PR = config["prior"]
PRIOR_GLOBAL = "04_prior/global"
TSS_LAYER_ON = bool(PR["tss_layer"]["enabled"])


def need_preset():
    """prior.source zenodo needs prior.tissue_preset (no default: the prior must fit the tissue). Called by the input
    functions of the rules that read the general prior, so the stop comes when the DAG is built (also in a dry run)
    and only for runs that use module 04 (entry point matrices never does)."""
    if not PR.get("tissue_preset"):
        cleo_fail("E416", "prior.source is zenodo and prior.tissue_preset is not set")
    return PR["tissue_preset"]


def general_prior(wildcards=None):
    if PR["source"] == "user":
        return PR["user_parquet"]
    return resource(f"general_prior_{need_preset()}")


def general_prior_md5():
    """the manifest md5 build_network.R checks the general prior against (E415 mismatch; "TODO" -> W406);
    "user" for prior.source user (no manifest entry)."""
    if PR["source"] == "user":
        return "user"
    return str(RESOURCE_MANIFEST[f"general_prior_{need_preset()}"].get("md5", "TODO"))


rule prior_scan_motifs:
    """JASPAR 2024 CORE (+ UNVALIDATED) scan of the variable ENCODE enhancer-like peaks (Skin JASPARCOREPRED /
    JASPARUNVALPRED in one rule): p < p_cutoff, hit centre within +/- centre_window_bp, promiscuity cap at
    max_peak_fraction of the peaks with cap_ties (default summit_then_accessibility = ties broken
    by the hit's distance to the peak centre, then the peak's mean accessibility over all metacells, then random with
    the seed; W403 when a cut falls in a score tie); one row per (TF gene, peak, collection). Peaks read as BED
    (start0 + 1)."""
    input:
        peaks=RES("03_features/global/variable_peaks.tsv"),
        core=resource("jaspar2024_core_pwm"),
        unval=resource("jaspar2024_unvalidated_pwm") if PR["motifs"]["unvalidated"]["use"] else [],
        # cap_ties summit_then_accessibility: mean peak accessibility over ALL metacells of the run (2nd tie-break)
        mc=[metacell_multiome(s) for s in SAMPLES] if PR["motifs"]["cap_ties"] == "summit_then_accessibility" else [],
    output:
        RES(PRIOR_GLOBAL + "/motif_hits.parquet"),
    params:
        motifs=PR["motifs"],
        core_fingerprint=RESOURCE_MANIFEST["jaspar2024_core_pwm"].get("fingerprint", "TODO"),
        unval_fingerprint=RESOURCE_MANIFEST["jaspar2024_unvalidated_pwm"].get("fingerprint", "TODO"),
        organism=config["organism"],
        seed=config["seed"],
    conda:
        "../envs/prior.yaml"
    log:
        LOG(PRIOR_GLOBAL + "/prior_scan_motifs.log"),
    benchmark:
        BENCH(PRIOR_GLOBAL + "/prior_scan_motifs.tsv")
    script:
        "../scripts/04_prior/scan_motifs.R"


rule prior_tss_links:
    """TSS±25kb layer, built in the pipeline: strand-aware RefSeq transcript TSS +/- 25 kb (pinned
    annotation, release tag 2022-10-28; NOT gene-body overlap) linked to every peak of the peak set that shares
    >= 1 base with the window. Replaces the general prior's own TSS±25kb rows (prior_build_network)."""
    input:
        peaks=peak_set(),
        gtf=resource("refseq_gtf_hg38"),
    output:
        RES(PRIOR_GLOBAL + "/tss_links.tsv.gz"),
    params:
        gtf_md5=RESOURCE_MANIFEST["refseq_gtf_hg38"]["md5"],
        seed=config["seed"],
    conda:
        "../envs/prior.yaml"
    log:
        LOG(PRIOR_GLOBAL + "/prior_tss_links.log"),
    benchmark:
        BENCH(PRIOR_GLOBAL + "/prior_tss_links.tsv")
    script:
        "../scripts/04_prior/tss_links.R"


rule prior_build_network:
    """The run's prior over ALL peaks (Skin prepValr/valr_pn/cleanvalr + the union of CreatePriorNet): general-prior
    regions -> the names of the peaks they overlap (>= 1 base), + the motif edges, + the TSS±25kb layer
    (the general prior's own TSS rows are then dropped); prior.drop_methods layers of the general prior left out (e.g.
    Genehancer, licence); duplicates removed within each method. Prints rows per source."""
    input:
        peaks=peak_set(),
        motifs=RES(PRIOR_GLOBAL + "/motif_hits.parquet"),
        general=lambda w: general_prior(),
        tss=RES(PRIOR_GLOBAL + "/tss_links.tsv.gz") if TSS_LAYER_ON else [],
    output:
        RES(PRIOR_GLOBAL + "/prior_network.tsv.gz"),
    params:
        tss_layer=TSS_LAYER_ON,
        drop_methods=PR["drop_methods"],
        seed=config["seed"],
        general_md5=lambda w: general_prior_md5(),
    conda:
        "../envs/prior.yaml"
    log:
        LOG(PRIOR_GLOBAL + "/prior_build_network.log"),
    benchmark:
        BENCH(PRIOR_GLOBAL + "/prior_build_network.tsv")
    script:
        "../scripts/04_prior/build_network.R"


rule prior_identify_tfs:
    """TFs (Skin identifyTFs): variable gene AND Lambert 2018 TF AND >= 1 motif in the JASPAR CORE PWM file,
    + prior.extra_tfs (each must be a Lambert TF and a variable gene, else W402). Independent of the prior.
    tf_selection.tsv = every variable Lambert TF with selected + reason."""
    input:
        lambert=resource("lambert2018_tfs"),
        genes=RES("03_features/global/variable_genes.tsv"),
        core=resource("jaspar2024_core_pwm"),
    output:
        tfs=RES(PRIOR_GLOBAL + "/tfs.tsv"),
        selection=RES(PRIOR_GLOBAL + "/tf_selection.tsv"),
    params:
        extra_tfs=PR["extra_tfs"],
        lambert_md5=RESOURCE_MANIFEST["lambert2018_tfs"]["md5"],
        core_fingerprint=RESOURCE_MANIFEST["jaspar2024_core_pwm"].get("fingerprint", "TODO"),
        seed=config["seed"],
    conda:
        "../envs/prior.yaml"
    log:
        LOG(PRIOR_GLOBAL + "/prior_identify_tfs.log"),
    script:
        "../scripts/04_prior/identify_tfs.R"


rule prior_restrict_to_data:
    """Prior restricted to the data (= Skin CreatePriorNet only): keep a row if BOTH nodes are variable genes or
    variable peaks; duplicates removed within each method, cross-method duplicates kept. Skin's TF_n_E_PN pruning is
    NOT applied (legacy-optional). tfs.tsv is used for the log only."""
    input:
        network=RES(PRIOR_GLOBAL + "/prior_network.tsv.gz"),
        tfs=RES(PRIOR_GLOBAL + "/tfs.tsv"),
        genes=RES("03_features/global/variable_genes.tsv"),
        peaks=RES("03_features/global/variable_peaks.tsv"),
    output:
        RES(PRIOR_GLOBAL + "/prior_network.data.tsv.gz"),
    params:
        seed=config["seed"],
    conda:
        "../envs/prior.yaml"
    log:
        LOG(PRIOR_GLOBAL + "/prior_restrict_to_data.log"),
    script:
        "../scripts/04_prior/restrict_to_data.R"


rule prior_all:
    """Stage target: the run's prior network restricted to the data and its TF list.
    Run with:  snakemake prior_all"""
    input:
        RES(PRIOR_GLOBAL + "/prior_network.data.tsv.gz"),
        RES(PRIOR_GLOBAL + "/tfs.tsv"),
        RES(PRIOR_GLOBAL + "/tf_selection.tsv"),
    localrule: True
