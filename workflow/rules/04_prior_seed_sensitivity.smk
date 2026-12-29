# ═══════════════════════════════════════════════════════════════════════════
#  04 PRIOR — SEED SENSITIVITY of the motif cap's random tie step (opt-in SIDE target)
#  results/04_prior/seed_sensitivity/
#  Rule for the motif cap: "motif top-10% ties broken by distance to peak summit, then mean peak
#  accessibility across metacells, then seed 42 random only for remaining ties (default mode
#  summit_then_accessibility); Skin genomic order kept for reproduction; plus seed sensitivity check (2-3 seeds)
#  reported." This file is that check.
#
#  WHAT IS RANDOM: in the whole prior (module 04) the seed is used in ONE place: prior_lib.R cleo_cap_motifs()
#  pick_random(), the third tie-break of the 10 % promiscuity cap (scan_motifs.R, rule prior_scan_motifs). Every other
#  module 04 script calls set.seed() but draws no random number. So the side target re-runs ONLY prior_scan_motifs
#  per extra seed (prior.seed_sensitivity.seeds), then the deterministic steps after it that turn the motif hits into
#  the prior (build_network.R, restrict_to_data.R, module 05 prepare_real_prior.R; module 05 select_features.R to see
#  whether the feature set would change), all with the SCRIPTS UNCHANGED, into a separate folder:
#     results/04_prior/seed_sensitivity/seed_<n>/04_prior/...      the seed's motif hits and prior
#     results/04_prior/seed_sensitivity/seed_<n>/05_cleo/...       its prior among the MAIN selected features (+ refit)
#  It reads the MAIN run's outputs (module 02 metacells, module 03 variable genes / peaks, module 04 TF list and
#  TSS±25kb links, module 05 selected features, feature matrices, prior strengths and called networks) and never
#  writes them: every main file it reads must already exist (else CLEO-E583: it never plans a main job to make it).
#  STRUCTURAL ISOLATION (fix S1): no side rule declares a main file as an input; the main files are params
#  (main_input) that seed_side_inputs.R hands to the unchanged module scripts as snakemake@input. So the side DAG holds
#  no main file and no command line (with or without --allowed-rules, any --rerun-triggers) can plan a main job from
#  this target, even when a main file is out of date (tests/prior/test_seed_isolation.py). The other side of this: a
#  changed main file does not by itself re-trigger the side jobs; after any main rerun, rerun the side target with
#  --forcerun prior_seed_scan_motifs (the E582 guard also stops a side run whose main prior is not from the same inputs).
#
#  NETWORK CHECK (only if a seed changes the prior among the selected features; checkpoint prior_seed_compare_priors):
#  the real-arm SINGLE-SAMPLE networks are refitted with that seed's prior using module 05's scripts unchanged
#  (tune_ridge.R -> build_sample_network.R -> call_network.R), the MAIN feature matrices and the MAIN per-group prior
#  strength (prior_strength.yaml; not recalibrated), and their called edges compared with the main
#  run's (seed config["seed"]): fused groups -> single_<sample>, 1-sample groups -> ridge_<sample> (the same fit,
#  build_sample_network.R NOTE). A seed that leaves the prior unchanged gets a labelled row ("prior identical for seed
#  n, no refit needed").
#  cleo.calling.mode perm_noprior: the prior part (scan -> ... -> the prior_seed_compare_priors
#  checkpoint) and the labelled rows of unchanged seeds run as above; a seed that changes the prior stops the refit
#  with CLEO-E580 ("seed n changes the prior; the perm-mode network refit is not implemented yet": the side target has
#  no no-prior permutation null rule). No fallback to global_fdr.
#  Rules: prior_seed_scan_motifs, prior_seed_build_network, prior_seed_restrict_to_data, prior_seed_select_features,
#  prior_seed_prepare_real_prior, prior_seed_compare_priors (checkpoint), prior_seed_tune_ridge,
#  prior_seed_build_sample_network, prior_seed_call_network, prior_seed_compare_networks, prior_seed_sensitivity_all.
#  Not part of `all` / cleo_all: run  snakemake prior_seed_sensitivity_all.
# ═══════════════════════════════════════════════════════════════════════════

_SEED_CFG = PR.get("seed_sensitivity") or {}
SEED_SENS_ON = bool(_SEED_CFG.get("enabled", False))
SEED_SENS_SEEDS = [int(s) for s in (_SEED_CFG.get("seeds") or [])]
SEED_REF = int(config["seed"])
SEED_SS = "04_prior/seed_sensitivity"
SEED_RANDOM_MODES = ("summit_then_accessibility", "random")    # cap_ties modes that use the seed (prior_lib.R)


def ss_res(rel):
    return RES(f"{SEED_SS}/{rel}")


def ss_seed(rel):
    """A side file of one extra seed (wildcard {pseed})."""
    return RES(f"{SEED_SS}/seed_{{pseed}}/{rel}")


def ss_w(w, rel):
    """The side file of the job's seed (w.pseed), for input functions."""
    return RES(f"{SEED_SS}/seed_{w.pseed}/{rel}")


def ss_log(rel):
    return LOG(f"{SEED_SS}/seed_{{pseed}}/{rel}")


def seed_sens_check():
    """Stop clearly (E580 / E581) when the side target is requested but cannot run. Called from the side rules' input
    functions only, so the main pipeline never evaluates it."""
    if not SEED_SENS_ON:
        cleo_fail("E580", "prior.seed_sensitivity.enabled is false (set it to true to run prior_seed_sensitivity_all)")
    if not SEED_SENS_SEEDS:
        cleo_fail("E580", "prior.seed_sensitivity.seeds is empty")
    # duplicate seeds: refused by the config schema (uniqueItems) before this runs, so no E580 branch for them (S3)
    if "real" not in ARMS:
        cleo_fail("E580", f"the network check refits the real prior arm, but cleo.arms.priors = {ARMS}")
    # cleo.calling.mode perm_noprior: the prior part runs as in global_fdr; only the network refit of
    # a seed that changes the prior stops (seed_refit_perm_check, E580): it has no no-prior permutation null rule yet.
    mode = PR["motifs"]["cap_ties"]
    if mode not in SEED_RANDOM_MODES:
        cleo_fail("E581", f"prior.motifs.cap_ties = {mode}: the seed is not used by this tie mode (only by "
                          f"{' / '.join(SEED_RANDOM_MODES)}), so every seed gives the same prior")
    if float(PR["motifs"]["max_peak_fraction"]) <= 0:
        cleo_fail("E581", "prior.motifs.max_peak_fraction = 0: the promiscuity cap is off, so no tie is ever broken at random")
    return True


def seed_refit_perm_check(seeds):
    """E580 when a seed needs the network refit (its prior among the selected features differs) and the run calls with
    perm_noprior: the side target has no no-prior permutation null rule, so the refitted networks could not be called
    as the main run calls them. No fallback to global_fdr. A no-op in global_fdr / local_p."""
    if seeds and CALLING["mode"] == "perm_noprior":
        sl = ", ".join(str(n) for n in seeds)
        cleo_fail("E580", f"seed {seeds[0]} changes the prior; the perm-mode network refit is not implemented yet "
                          f"(cleo.calling.mode perm_noprior; seed(s) whose prior among the selected features differs: {sl}). "
                          f"The prior comparison is written ({ss_res('prior_comparison.tsv')}, {ss_res('refit_plan.tsv')}); "
                          f"the network check of these seeds needs cleo.calling.mode global_fdr in a separate run folder")


def seed_main(path):
    """A MAIN-run file read by the side target: it must exist already (E583). The side target never makes or rewrites a
    main file; with --allowed-rules no main rule can even be scheduled."""
    if not os.path.exists(path):
        cleo_fail("E583", f"{path} does not exist. The seed sensitivity check reads the finished main run (modules 02-05: "
                          "prior_all and cleo_all); run those first")
    return path


def seed_main_list(paths):
    return [seed_main(p) for p in paths]


# A side rule declares NO main-run file as a Snakemake input. An input would link
# the side DAG to the main rule that makes the file, so an out-of-date main file (by mtime) made prior_seed_sensitivity_all
# rebuild the MAIN prior / features unless --allowed-rules was typed. Now each side rule gets its main-run files as
# params.main_input and runs its module script through seed_side_inputs.R, which puts them back into snakemake@input
# under the same names and in the same order (the module scripts run UNCHANGED). The side DAG holds no main file, so no
# command-line flag can plan a main job from this target. seed_guard() is the rule's (unnamed, empty) input function: it
# checks at DAG time that every main file exists (CLEO-E583) and returns no file. Cost: a changed main file does not
# re-trigger the side jobs by itself; after a main rerun, rerun the side target with --forcerun prior_seed_scan_motifs.
SEED_WRAP = "../scripts/04_prior/seed_side_inputs.R"


def seed_guard(main_fn, check=False, refit=False):
    """Input function of a side rule: E580 / E581 (check=True), E580 for a network-refit rule under perm_noprior
    (refit=True), then E583 for every main file of main_fn(w); no file."""
    def guard(w):
        if check:
            seed_sens_check()
        if refit:
            seed_refit_perm_check([int(w.pseed)])
        for v in main_fn(w).values():
            seed_main_list(v if isinstance(v, list) else [v])
        return []
    return guard


def seed_samples_of(w):
    return SAMPLES_IN_GROUP[w.group]


wildcard_constraints:
    pseed=r"\d+",


def seed_scan_main():
    return dict(peaks=RES("03_features/global/variable_peaks.tsv"), core=resource("jaspar2024_core_pwm"),
                unval=resource("jaspar2024_unvalidated_pwm") if PR["motifs"]["unvalidated"]["use"] else [],
                mc=[metacell_multiome(s) for s in SAMPLES] if PR["motifs"]["cap_ties"] == "summit_then_accessibility" else [])


# ── 1. the step that uses the seed: the motif scan + cap (scan_motifs.R UNCHANGED, seed = the extra seed) ──────────
rule prior_seed_scan_motifs:
    """prior_scan_motifs with the seed set to {pseed} (the ONLY random step of the prior: the cap's last tie-break).
    Same inputs and settings as the main rule; output in the side folder."""
    input:
        seed_guard(lambda w: seed_scan_main(), check=True),
    output:
        ss_seed("04_prior/motif_hits.parquet"),
    params:
        motifs=PR["motifs"],
        core_fingerprint=RESOURCE_MANIFEST["jaspar2024_core_pwm"].get("fingerprint", "TODO"),
        unval_fingerprint=RESOURCE_MANIFEST["jaspar2024_unvalidated_pwm"].get("fingerprint", "TODO"),
        organism=config["organism"],
        seed=lambda w: int(w.pseed),
        main_input=lambda w: seed_scan_main(),
        input_order=["peaks", "core", "unval", "mc"],
        script="scan_motifs.R",
    conda:
        "../envs/prior.yaml"
    log:
        ss_log("prior_seed_scan_motifs.log"),
    benchmark:
        BENCH(f"{SEED_SS}/seed_{{pseed}}/prior_seed_scan_motifs.tsv")
    script:
        SEED_WRAP


# ── 2. the deterministic steps after it (scripts UNCHANGED) ─────────────────────────────────────────────────────────
def seed_build_main():
    return dict(peaks=peak_set(), general=general_prior(),
                tss=RES(PRIOR_GLOBAL + "/tss_links.tsv.gz") if TSS_LAYER_ON else [])


def seed_data_main():
    return dict(tfs=RES(PRIOR_GLOBAL + "/tfs.tsv"), genes=RES("03_features/global/variable_genes.tsv"),
                peaks=RES("03_features/global/variable_peaks.tsv"))


rule prior_seed_build_network:
    """prior_build_network on the seed's motif hits (general prior and TSS±25kb links = the main run's)."""
    input:
        seed_guard(lambda w: seed_build_main()),
        motifs=ss_seed("04_prior/motif_hits.parquet"),
    output:
        ss_seed("04_prior/prior_network.tsv.gz"),
    params:
        tss_layer=TSS_LAYER_ON,
        drop_methods=PR["drop_methods"],
        seed=lambda w: int(w.pseed),
        general_md5=lambda w: general_prior_md5(),
        main_input=lambda w: seed_build_main(),
        input_order=["peaks", "motifs", "general", "tss"],
        script="build_network.R",
    conda:
        "../envs/prior.yaml"
    log:
        ss_log("prior_seed_build_network.log"),
    script:
        SEED_WRAP


rule prior_seed_restrict_to_data:
    """prior_restrict_to_data on the seed's prior (main variable genes / peaks / TF list)."""
    input:
        seed_guard(lambda w: seed_data_main()),
        network=ss_seed("04_prior/prior_network.tsv.gz"),
    output:
        ss_seed("04_prior/prior_network.data.tsv.gz"),
    params:
        seed=lambda w: int(w.pseed),
        main_input=lambda w: seed_data_main(),
        input_order=["network", "tfs", "genes", "peaks"],
        script="restrict_to_data.R",
    conda:
        "../envs/prior.yaml"
    log:
        ss_log("prior_seed_restrict_to_data.log"),
    script:
        SEED_WRAP


def seed_select_main():
    return dict(genes=RES("03_features/global/variable_genes.tsv"), peaks=RES("03_features/global/variable_peaks.tsv"),
                tfs=RES("04_prior/global/tfs.tsv"), tss=resource("tss_annotation_hg38"))


def seed_features_main():
    return dict(features=RES("05_cleo/global/features/selected_features.tsv"))


rule prior_seed_select_features:
    """cleo_select_features with the seed's prior (everything else = the main run's): would the feature set change?
    Only compared; the network check keeps the MAIN feature set (and says so, CLEO-W580, if this one differs)."""
    input:
        seed_guard(lambda w: seed_select_main()),
        prior=ss_seed("04_prior/prior_network.data.tsv.gz"),
    output:
        features=ss_seed("05_cleo/global/features/selected_features.tsv"),
        pairs=ss_seed("05_cleo/global/features/enhancer_gene_pairs.tsv"),
        candidates=ss_seed("05_cleo/global/features/candidate_pairs.tsv.gz"),
    params:
        window_bp=FT["window_bp"],
        n_targets=FT["n_targets"],
        min_enhancer_score=FT["min_enhancer_score"],
        max_features=FT["max_features"],
        force_include=FT["force_include"],
        min_tss_dist_bp=FT["min_tss_dist_bp"],
        tf_target_mode=FT["tf_target_mode"],
        exclude_targets=FT["exclude_targets"],
        samples=SAMPLES,
        tss_md5_unzipped=RESOURCE_MANIFEST["tss_annotation_hg38"]["md5_unzipped"],
        seed=lambda w: int(w.pseed),
        main_input=lambda w: seed_select_main(),
        input_order=["genes", "peaks", "tfs", "prior", "tss"],
        script="../05_cleo/select_features.R",
    log:
        ss_log("prior_seed_select_features.log"),
    conda:
        "../envs/prior.yaml"
    script:
        SEED_WRAP


rule prior_seed_prepare_real_prior:
    """cleo_prepare_real_prior on the seed's prior, restricted to the MAIN selected features (= what the fit would use)."""
    input:
        seed_guard(lambda w: seed_features_main()),
        prior=ss_seed("04_prior/prior_network.data.tsv.gz"),
    output:
        ss_seed("05_cleo/global/prior/real/prior_edges.tsv"),
    params:
        main_input=lambda w: seed_features_main(),
        input_order=["prior", "features"],
        script="../05_cleo/prepare_real_prior.R",
    log:
        ss_log("prior_seed_prepare_real_prior.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        SEED_WRAP


# ── 3. prior comparison (checkpoint: decides which seeds need the network refit) ─────────────────────────────────
def seed_files(rel):
    return [RES(f"{SEED_SS}/seed_{s}/{rel}") for s in SEED_SENS_SEEDS]


def seed_compare_main():
    return dict(main_motifs=RES(PRIOR_GLOBAL + "/motif_hits.parquet"), main_prior=RES(PRIOR_GLOBAL + "/prior_network.tsv.gz"),
                main_data=RES(PRIOR_GLOBAL + "/prior_network.data.tsv.gz"),
                main_edges=RES("05_cleo/global/prior/real/prior_edges.tsv"),
                main_features=RES("05_cleo/global/features/selected_features.tsv"), tfs=RES(PRIOR_GLOBAL + "/tfs.tsv"))


checkpoint prior_seed_compare_priors:
    """Each extra seed vs the main prior (seed config['seed']) at four levels: motif hits, prior over all peaks, prior
    restricted to the data, prior among the selected features (+ the selected feature set): identical / added /
    dropped / Jaccard, by prior source and edge type, + the tie counts of each scan (how many tied peaks reached the
    random step). Fails hard (E582) if anything other than the random tie step differs. refit_plan.tsv: refit = yes for
    a seed whose prior among the selected features differs."""
    input:
        seed_guard(lambda w: seed_compare_main(), check=True),
        motifs=seed_files("04_prior/motif_hits.parquet"),
        prior=seed_files("04_prior/prior_network.tsv.gz"),
        data=seed_files("04_prior/prior_network.data.tsv.gz"),
        edges=seed_files("05_cleo/global/prior/real/prior_edges.tsv"),
        features=seed_files("05_cleo/global/features/selected_features.tsv"),
        scan_logs=[LOG(f"{SEED_SS}/seed_{s}/prior_seed_scan_motifs.log") for s in SEED_SENS_SEEDS],
    output:
        table=ss_res("prior_comparison.tsv"),
        ties=ss_res("tie_counts.tsv"),
        plan=ss_res("refit_plan.tsv"),
        summary=ss_res("prior_summary.txt"),
    params:
        seeds=SEED_SENS_SEEDS,
        ref_seed=SEED_REF,
        cap_ties=PR["motifs"]["cap_ties"],
        main_input=lambda w: seed_compare_main(),
        input_order=["main_motifs", "main_prior", "main_data", "main_edges", "main_features", "tfs", "motifs", "prior", "data",
                     "edges", "features", "scan_logs"],
        script="seed_compare_priors.R",
    log:
        LOG(f"{SEED_SS}/prior_seed_compare_priors.log"),
    conda:
        "../envs/prior.yaml"
    script:
        SEED_WRAP


# ── 4. network check: refit the real-arm single-sample networks with a changed prior (module 05 scripts UNCHANGED) ──
def seed_ref_network(group, sample):
    """The main run's called network of this sample's single-sample fit: single_<s> (fused group) or ridge_<s>
    (1-sample group: the group's ridge-only network = the same fit; 05_cleo.smk called_networks)."""
    return f"ridge_{sample}" if len(SAMPLES_IN_GROUP[group]) == 1 else f"single_{sample}"


SEED_NET_KEYS = [f"{g}|{s}|{seed_ref_network(g, s)}" for g in GROUPS for s in SAMPLES_IN_GROUP[g]]


def seed_fit_main(w, features=False):
    """Main files of a refit job: the sample's feature matrix, the group's prior strength (+ the selected features)."""
    d = dict(matrix=RES(f"05_cleo/sample/{w.sample}/{w.sample}.feature_matrix.parquet"),
             strength=RES(f"05_cleo/group/{w.group}/{w.prior}/calibration/prior_strength.yaml"))
    if features:
        d["features"] = RES("05_cleo/global/features/selected_features.tsv")
    return d


def seed_callnet_main(w):
    return dict(features=RES("05_cleo/global/features/selected_features.tsv"),
                strength=RES(f"05_cleo/group/{w.group}/{w.prior}/calibration/prior_strength.yaml"))


rule prior_seed_tune_ridge:
    """cleo_tune_ridge with the seed's prior (main feature matrix, MAIN prior strength of the group)."""
    input:
        seed_guard(seed_fit_main, refit=True),
        prior=ss_seed("05_cleo/global/prior/{prior}/prior_edges.tsv"),
    output:
        lam=ss_seed("05_cleo/group/{group}/{prior}/ridge/{sample}.ridge.tsv"),
        folds=ss_seed("05_cleo/group/{group}/{prior}/ridge/{sample}.folds.tsv"),
    params:
        k_fold=CL["k_fold"],
        lambda_grid=CL["ridge"]["lambda_grid"],
        main_input=seed_fit_main,
        input_order=["matrix", "prior", "strength"],
        script="../05_cleo/tune_ridge.R",
    wildcard_constraints:
        prior="real",
    log:
        ss_log("05_cleo/group/{group}/{prior}/ridge/{sample}.prior_seed_tune_ridge.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        SEED_WRAP


rule prior_seed_build_sample_network:
    """cleo_build_sample_network with the seed's prior and ridge lambda (main matrix, features and prior strength)."""
    input:
        seed_guard(lambda w: seed_fit_main(w, features=True), refit=True),
        ridge=ss_seed("05_cleo/group/{group}/{prior}/ridge/{sample}.ridge.tsv"),
        prior=ss_seed("05_cleo/global/prior/{prior}/prior_edges.tsv"),
    output:
        edges=ss_seed("05_cleo/group/{group}/{prior}/sample_network/{sample}/edges.tsv.gz"),
        summary=ss_seed("05_cleo/group/{group}/{prior}/sample_network/{sample}/network_summary.tsv"),
        graph=ss_seed("05_cleo/group/{group}/{prior}/sample_network/{sample}/network.graphml"),
    params:
        p_cuts=CL["network"]["p_cuts"],
        group_samples=seed_samples_of,
        main_input=lambda w: seed_fit_main(w, features=True),
        input_order=["matrix", "ridge", "prior", "strength", "features"],
        script="../05_cleo/build_sample_network.R",
    wildcard_constraints:
        prior="real",
    log:
        ss_log("05_cleo/group/{group}/{prior}/sample_network/{sample}/prior_seed_build_sample_network.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        SEED_WRAP


def seed_call_spec(w):
    """call_network.R's spec of a single-sample network single_<s> (= 05_cleo.smk call_spec for single_<s>)."""
    s = w.network[len("single_"):]
    if s not in SAMPLES_IN_GROUP[w.group]:
        cleo_fail("E901", f"seed sensitivity: {w.network} is not a sample of group {w.group}")
    return dict(source=s, kind="sample", pcor_col="pcor", p_col="p_nonnull", p_raw_col="p_nonnull", members=[],
                floor=False, summary_network=s)


rule prior_seed_call_network:
    """cleo_call_network on the seed's single-sample network (the run's call(s), strict call, PageRank)."""
    input:
        seed_guard(seed_callnet_main, refit=True),
        edges=lambda w: ss_w(w, f"05_cleo/group/{w.group}/{w.prior}/sample_network/{w.network[len('single_'):]}/edges.tsv.gz"),
        summary=lambda w: ss_w(w, f"05_cleo/group/{w.group}/{w.prior}/sample_network/{w.network[len('single_'):]}/network_summary.tsv"),
        prior=ss_seed("05_cleo/global/prior/{prior}/prior_edges.tsv"),
    output:
        edges=ss_seed("05_cleo/group/{group}/{prior}/called/{call}/{network}/called_edges.tsv.gz"),
        pagerank=ss_seed("05_cleo/group/{group}/{prior}/called/{call}/{network}/pagerank.tsv"),
        summary=ss_seed("05_cleo/group/{group}/{prior}/called/{call}/{network}/summary.tsv"),
    params:
        spec=seed_call_spec,
        mode=lambda w: CALLS[w.call][0],
        threshold=lambda w: CALLS[w.call][1],
        consensus_min_samples=CL["consensus_min_samples"],
        lfdr_cut=CL["calibration"]["lfdr_cut"],
        safety_margin=CL["calibration"]["safety_margin"],
        damping=CALLING["pagerank_damping"],
        main_input=seed_callnet_main,
        input_order=["edges", "summary", "features", "prior", "strength"],
        script="../05_cleo/call_network.R",
    wildcard_constraints:
        prior="real",
        network=r"single_[^/]+",
    log:
        ss_log("05_cleo/group/{group}/{prior}/called/{call}/{network}/prior_seed_call_network.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        SEED_WRAP


def seed_refit_seeds():
    """Seeds whose prior among the selected features differs from the main one (read after the checkpoint)."""
    plan = checkpoints.prior_seed_compare_priors.get().output.plan
    d = pd.read_csv(plan, sep="\t", dtype=str, comment="#")
    return [int(s) for s in d.loc[d.refit == "yes", "seed"]]


def seed_network_main(w):
    """Main files of the network comparison (S1: params, never inputs): the main run's called networks and their call
    summaries of every refitted sample (none when no seed changed the prior) + the selected features (E584)."""
    seeds = seed_refit_seeds()
    out = {"main_called": [], "main_summary": [], "features": RES("05_cleo/global/features/selected_features.tsv")}
    for key in (SEED_NET_KEYS if seeds else []):        # no seed changed the prior: no network file is read
        g, s, ref = key.split("|")
        for c in CALLS:
            out["main_called"].append(RES(f"05_cleo/group/{g}/real/called/{c}/{ref}/called_edges.tsv.gz"))
            out["main_summary"].append(RES(f"05_cleo/group/{g}/real/called/{c}/{ref}/summary.tsv"))
    return out


def seed_network_inputs(w):
    seed_sens_check()
    seed_refit_perm_check(seed_refit_seeds())          # perm_noprior + a seed that changes the prior: E580 (before E583)
    seed_guard(seed_network_main)(w)                    # E583 for every main file read (they are params, not inputs)
    seeds = seed_refit_seeds()
    out = {"plan": ss_res("refit_plan.tsv"), "prior_table": ss_res("prior_comparison.tsv"), "ties": ss_res("tie_counts.tsv"),
           "prior_summary": ss_res("prior_summary.txt"), "seed_called": [], "seed_summary": []}
    for key in (SEED_NET_KEYS if seeds else []):
        g, s, ref = key.split("|")
        for c in CALLS:
            for n in seeds:
                d = f"{SEED_SS}/seed_{n}/05_cleo/group/{g}/real/called/{c}/single_{s}"
                out["seed_called"].append(RES(f"{d}/called_edges.tsv.gz"))
                out["seed_summary"].append(RES(f"{d}/summary.tsv"))
    return out


rule prior_seed_compare_networks:
    """Called edges of every refitted single-sample network vs the main run's (per seed, group, sample, call; full and
    strict network = strict_called in global_fdr, by edge type): identical / added / dropped / sign flips / Jaccard.
    A W561 stub (network not built) is excluded and labelled. Seeds with an unchanged prior get one labelled row.
    Writes the plain-language summary of the whole check."""
    input:
        unpack(seed_network_inputs),
    output:
        table=ss_res("network_comparison.tsv"),
        summary=ss_res("seed_sensitivity_summary.txt"),
    params:
        seeds=SEED_SENS_SEEDS,
        ref_seed=SEED_REF,
        net_keys=SEED_NET_KEYS,
        calls=list(CALLS),
        ss_root=RES(SEED_SS),
        main_root=RES("05_cleo"),
        main_input=seed_network_main,
        input_order=["plan", "prior_table", "ties", "prior_summary", "seed_called", "seed_summary", "main_called",
                     "main_summary", "features"],
        script="seed_compare_networks.R",
    log:
        LOG(f"{SEED_SS}/prior_seed_compare_networks.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        SEED_WRAP


rule prior_seed_sensitivity_all:
    """SIDE target (opt-in, prior.seed_sensitivity): the seed sensitivity of the motif cap's random tie step. Reads the
    finished main run, writes only results/04_prior/seed_sensitivity/. Run with:
        snakemake prior_seed_sensitivity_all --rerun-triggers mtime
    (no main job can be planned from it: the main files are params, fix S1; --allowed-rules is no longer needed)."""
    input:
        lambda w: seed_sens_check() and [ss_res("prior_comparison.tsv"), ss_res("tie_counts.tsv"), ss_res("refit_plan.tsv"),
                                         ss_res("network_comparison.tsv"), ss_res("seed_sensitivity_summary.txt")],
    localrule: True
