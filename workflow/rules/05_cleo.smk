# ═══════════════════════════════════════════════════════════════════════════
#  05 CLEO — the method: feature selection → prior strength calibration →
#  per-sample ridge → fusion across the samples of a group → networks
#  results/05_cleo/global/      features + per-prior prior edges
#  results/05_cleo/sample/      feature matrices
#  results/05_cleo/group/{group}/{prior}/   calibration, ridge, fusion, network
#
#  GROUPS come from config cleo.group_by: one metadata column (old form) or named LEVELS of
#  columns (e.g. condition, replicate; rules/common/metadata.smk + scripts/common/grouping.py).
#  A sample can be in one group per level; groups are compared within a level. Any number of samples per group —
#  no sample names are hard-coded.
#  2 x 2 DESIGN per group, STANDARD outputs:
#    prior arm {prior} in cleo.arms.priors: real (your prior) | identity (data-only: target I, a = 0) | daie (optional)
#    fit arm: fused (group network, cleo_build_network) | single-sample ridge network of EVERY sample
#             (cleo_build_sample_network; cleo.arms.single_sample)
#  + per-donor fusion effect, the per-group 2 x 2 table and the run's comparisons summary.
#  CALLING: which pairs are "in" each network is a SEPARATE step (cleo_call_network) that reads the
#  saved all-pairs edge tables, never refits: cleo.calling.mode perm_noprior (default: permutation FDR against the
#  no-prior null, see below) | global_fdr (per network, among the
#  pairs with P(non-null) > lfdr_cut, the largest lfdr-ranked set whose mean local FDR (= estimated network FDR)
#  <= network_fdr; consensus = each member called so, then the same sign in >= k members) or local_p (the old
#  P(non-null) > p_cuts); strict eGRN (enhancer <-> TF / gene) + PageRank per network.
#  results/05_cleo/group/{group}/{prior}/called/{call}/
# ═══════════════════════════════════════════════════════════════════════════

CL = config["cleo"]
NOPRIOR_IDS = ["identity", "daie"]
ARMS = list(CL["arms"]["priors"])                 # prior arms run by default (real + identity)
SINGLE_ARM = bool(CL["arms"]["single_sample"])    # single-sample networks for every sample

# Network calling. {call} = one calling of every network: global_fdr -> "fdr<network_fdr>" (one call:
# estimated network FDR = mean local FDR <= network_fdr; "q..." before the mean-lfdr rule, renamed: it is not a q-value cut);
# local_p -> "p<cut>" for every cleo.network.p_cuts value (the old networks, e.g. p0.5 and p0.9).
# perm_noprior (default)
# -> "perm<network_fdr>": one FDR over all pairs of each network against its NO-PRIOR PERMUTATION NULL (rules
# cleo_perm_null_group / cleo_perm_null_sample, scripts/05_cleo/perm_null.R + perm_lib.R; the call: call_perm.R).
CALLING = CL["calling"]
PERM = CALLING["mode"] == "perm_noprior"
BLOCK = dict(CALLING["block_null"]) if PERM else dict(enabled=False, downstream=False, n_perm=1)
if PERM:
    CALLS = {f"perm{CALLING['network_fdr']}": ("perm_noprior", float(CALLING["network_fdr"]))}
    if BLOCK["downstream"]:
        # the block-null DIRECT call as its own call, with the full downstream (comparisons, module 12,
        # PageRank); read as a perm call everywhere (direct edges only); cleo_call_network runs it in mode perm_block
        if not BLOCK["enabled"]:
            cleo_fail("E516", "cleo.calling.block_null.downstream is true but cleo.calling.block_null.enabled is false")
        CALLS[f"block{CALLING['network_fdr']}"] = ("perm_noprior", float(CALLING["network_fdr"]))
elif CALLING["mode"] == "global_fdr":
    CALLS = {f"fdr{CALLING['network_fdr']}": ("global_fdr", float(CALLING["network_fdr"]))}
else:
    CALLS = {f"p{c}": ("local_p", float(c)) for c in CL["network"]["p_cuts"]}

# Calibration safety: cleo.calibration.safety_mode perm
# (default) = the calling rule (no-prior permutation null at each a's best lambda, FDR <= cleo.calling.network_fdr; null
# shuffles = cleo.calling.n_perm unless cleo.calibration.safety_n_perm, a test-only override) | lfdr = the old local-FDR
# edge cut (Skin reproductions). Used by cleo_calibrate_prior and cleo_choose_prior_strength.
# The perm-only params are passed ONLY in perm mode: in lfdr mode the calibration rules'
# params are exactly those in older versions (no safety_mode key = lfdr in calibrate_prior.R), so changing calling.*
# or seed cannot rerun an lfdr calibration through Snakemake's params trigger.
CALIB_PERM = CL["calibration"].get("safety_mode", "perm") == "perm"
# Root of every permutation-null seed key (seed = seed + hash("<root>|<group>|<prior>|<unit>|<null>"), perm_lib.R).
# Default "05_cleo"; another value only to reproduce networks made under an earlier folder layout with their seeds.
SEED_KEY_ROOT = str(CALLING.get("seed_key_root") or "05_cleo")
# Optional seed table (cleo.calling.seed_table): TSV key, seed_offset; listed keys take that offset instead of the hash
# (perm_lib.R perm_seed). Passed to the null and calibration rules only when set, so their params are unchanged otherwise.
SEED_TABLE = {}
if CALLING.get("seed_table"):
    _st = CALLING["seed_table"]
    if not os.path.isfile(_st):
        cleo_fail("E519", f"cleo.calling.seed_table {_st}: file not found")
    with open(_st) as _fh:
        _h = _fh.readline().rstrip("\n").split("\t")
        if _h[:2] != ["key", "seed_offset"]:
            cleo_fail("E519", f"cleo.calling.seed_table {_st}: the header must be key<TAB>seed_offset (got {_h[:2]})")
        for _n, _l in enumerate(_fh, 2):
            if not _l.strip():
                continue
            _f = _l.rstrip("\n").split("\t")
            if len(_f) < 2 or not _f[0] or not re.fullmatch(r"\d{1,6}", _f[1].strip()):
                cleo_fail("E519", f"cleo.calling.seed_table {_st} line {_n}: expected <key><TAB><offset 0-999999>, got {_l.strip()!r}")
            if _f[0] in SEED_TABLE:
                cleo_fail("E519", f"cleo.calling.seed_table {_st} line {_n}: key {_f[0]!r} is listed twice")
            SEED_TABLE[_f[0]] = int(_f[1])
    # every null key of the run: <root>|<group>|<arm>|<unit>|<null>, unit = group or sample_<sample> (perm_null.R;
    # the calibration uses the sample keys, perm_lib.R perm_calib_key); block keys only with the block null on.
    # CLEO-W519 lists every table key no null uses and every null without a key (that null uses the hash seed).
    _nulls = ("main", "block") if BLOCK["enabled"] else ("main",)
    _run_keys = {f"{SEED_KEY_ROOT}|{g}|{a}|{u}|{n}" for g in GROUPS for a in CL["arms"]["priors"]
                 for u in ["group"] + [f"sample_{s}" for s in SAMPLES_IN_GROUP[g]] for n in _nulls}
    _unused = sorted(set(SEED_TABLE) - _run_keys)
    _missing = sorted(_run_keys - set(SEED_TABLE))
    if _unused or _missing:
        print(f"[CLEO-W519] WARNING: cleo.calling.seed_table {_st} does not match this run exactly. "
              f"{len(_unused)} of its {len(SEED_TABLE)} keys match no null of this run: "
              f"{', '.join(_unused) if _unused else 'none'}. "
              f"{len(_missing)} nulls of this run have no key in the table: "
              f"{', '.join(_missing) if _missing else 'none'}. Every network whose null has no table entry uses the "
              f"normal (hash) seed and may not match the paper exactly.", file=sys.stderr)
    print(f"[CLEO] seed table {_st}: {len(SEED_TABLE) - len(_unused)} of {len(SEED_TABLE)} keys used by this run; "
          f"{len(_run_keys) - len(_missing)} of its {len(_run_keys)} nulls take their seed from the table", file=sys.stderr)
SEED_TABLE_PARAMS = dict(seed_table=SEED_TABLE) if SEED_TABLE else {}


def calib_safety_params(key_root):
    """params of the calibration rules for the safety rule (empty in lfdr mode). key_root = the root of the calling
    nulls' seed keys of this module; group_samples decides the key (1-sample group -> ridge_<s>'s group key)."""
    if not CALIB_PERM:
        return {}
    return dict(safety_mode="perm", safety_n_perm=CL["calibration"].get("safety_n_perm"), n_perm=CALLING.get("n_perm", 500),
                network_fdr=CALLING["network_fdr"], calling_mode=CALLING["mode"], seed=config["seed"], key_root=key_root,
                group_samples=samples_of, **SEED_TABLE_PARAMS)


def choose_safety_params():
    """params of the choose rules: safety_mode="perm" in perm mode ONLY, so the lfdr-mode params
    stay those of f1132de; choose_prior_strength.R stops (CLEO-E517) when the tables were made in the other mode."""
    return dict(safety_mode="perm") if CALIB_PERM else {}


wildcard_constraints:
    group="|".join(re.escape(g) for g in GROUPS),
    sample="|".join(re.escape(s) for s in SAMPLES),
    prior=r"real|identity|daie|(contshuf|permtype|permall)_p\d{3}",
    call="|".join(re.escape(c) for c in CALLS),


def samples_of(w):
    return SAMPLES_IN_GROUP[w.group]


if ENTRY != "matrices":

    rule cleo_select_features:
        """ONE feature set for the run (all samples, groups and arms): every TF + target genes + their distal enhancers
        within features.window_bp, budget features.max_features (Skin featureSelection.R:83-203): forced genes
        first, enhancer score >= features.min_enhancer_score, > min_tss_dist_bp from any knownGene TSS (frozen
        table), BED coordinates, detected in every sample (E411). Support flags of the prior ORDER a target's
        enhancers only. The h5mu files are not needed (the pct_<sample> columns carry detection)."""
        input:
            genes=RES("03_features/global/variable_genes.tsv"),
            peaks=RES("03_features/global/variable_peaks.tsv"),
            tfs=RES("04_prior/global/tfs.tsv"),
            prior=RES("04_prior/global/prior_network.data.tsv.gz"),
            tss=resource("tss_annotation_hg38"),
        output:
            features=RES("05_cleo/global/features/selected_features.tsv"),
            pairs=RES("05_cleo/global/features/enhancer_gene_pairs.tsv"),
            candidates=RES("05_cleo/global/features/candidate_pairs.tsv.gz"),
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
            tss_md5_unzipped=RESOURCE_MANIFEST["tss_annotation_hg38"]["md5_unzipped"],  # checked in the script (E413)
            seed=config["seed"],
        log:
            LOG("05_cleo/global/cleo_select_features.log"),
        conda:
            "../envs/prior.yaml"  # GenomicRanges + data.table (the module 04 env; envs/cleo.yaml has no Bioconductor)
        script:
            "../scripts/05_cleo/select_features.R"


if ENTRY != "matrices":

    rule cleo_build_feature_matrix:
        """Metacells x selected features from X (log1p CP10k) of the sample's variable h5mu, read as float64, matched by NAME,
        columns in selection order, centred + scaled within the sample (Skin featureMatrix.R:45-72). A missing, NA or
        constant feature is an ERROR, never a dummy column (E501)."""
        input:
            mc=RES("03_features/sample/{sample}/{sample}.variable.h5mu"),
            features=RES("05_cleo/global/features/selected_features.tsv"),
        output:
            RES("05_cleo/sample/{sample}/{sample}.feature_matrix.parquet"),
        params:
            seed=config["seed"],
        log:
            LOG("05_cleo/sample/{sample}/cleo_build_feature_matrix.log"),
        conda:
            "../envs/prior.yaml"  # rhdf5 + arrow (reads the h5mu with common/read_h5mu.R)
        script:
            "../scripts/05_cleo/build_feature_matrix.R"


# ── entry_point matrices: the user's feature table, prior edge list and feature matrices take the place of the three
# rules above (results/05_cleo/global/features/, global/prior/real/, sample/<s>/), after input_check_matrices (module
# 00) has checked them. Everything from cleo_calibrate_prior on is the same as for every other entry point.
if ENTRY == "matrices":

    rule cleo_import_features:
        """entry_point matrices: the user's feature table (inputs.matrices.features), copied unchanged."""
        input:
            check=MX_CHECK,
            features=MATRICES["features"],
        output:
            RES("05_cleo/global/features/selected_features.tsv"),
        params:
            step="features",
            features=MATRICES["features"],
        log:
            LOG("05_cleo/global/cleo_import_features.log"),
        conda:
            "../envs/cleo.yaml"
        script:
            "../scripts/00_inputs/import_matrices.R"

    rule cleo_import_real_prior:
        """entry_point matrices: the user's prior edge list (inputs.matrices.prior_edges), unchanged when it has the
        columns sources and n_sources (else they are added)."""
        input:
            check=MX_CHECK,
            features=MATRICES["features"],
            prior=MATRICES.get("prior_edges") or [],
        output:
            RES("05_cleo/global/prior/real/prior_edges.tsv"),
        params:
            step="prior",
            features=MATRICES["features"],
            prior_edges=MATRICES.get("prior_edges"),
        log:
            LOG("05_cleo/global/prior/real/cleo_import_real_prior.log"),
        conda:
            "../envs/cleo.yaml"
        script:
            "../scripts/00_inputs/import_matrices.R"

    rule cleo_import_feature_matrix:
        """entry_point matrices: one sample's matrix (inputs.matrices.dir), columns in feature table order; values
        zscored are used as given, log1p values are centred and scaled within the sample."""
        input:
            check=MX_CHECK,
            features=MATRICES["features"],
            matrix=lambda w: matrix_file(w.sample),
        output:
            RES("05_cleo/sample/{sample}/{sample}.feature_matrix.parquet"),
        params:
            step="matrix",
            features=MATRICES["features"],
            matrix=lambda w: matrix_file(w.sample),
            values=MATRICES["values"],
        log:
            LOG("05_cleo/sample/{sample}/cleo_import_feature_matrix.log"),
        conda:
            "../envs/cleo.yaml"
        script:
            "../scripts/00_inputs/import_matrices.R"


rule cleo_make_noprior_marker:
    """Empty prior edge list for the no-prior (data-only) arms: identity (target I, a = 0) and daie. same columns as cleo_prepare_real_prior."""
    output:
        RES("05_cleo/global/prior/{noprior}/prior_edges.tsv"),
    wildcard_constraints:
        noprior="identity|daie",
    log:
        LOG("05_cleo/global/prior/{noprior}/cleo_make_noprior_marker.log"),
    localrule: True
    run:
        with open(output[0], "w") as fh:
            fh.write("node_1\tnode_2\tsources\tn_sources\n")
        with open(log[0], "w") as fh:
            fh.write(f"no-prior arm '{wildcards.noprior}': empty prior edge list (header only) -> {output[0]}\n")


if ENTRY != "matrices":

    rule cleo_prepare_real_prior:
        """Real prior restricted to the selected features → edge list + graph (Skin prunePriorNetwork / pop_out realPrior)."""
        input:
            prior=RES("04_prior/global/prior_network.data.tsv.gz"),
            features=RES("05_cleo/global/features/selected_features.tsv"),
        output:
            RES("05_cleo/global/prior/real/prior_edges.tsv"),
        log:
            LOG("05_cleo/global/prior/real/cleo_prepare_real_prior.log"),
        conda:
            "../envs/cleo.yaml"
        script:
            "../scripts/05_cleo/prepare_real_prior.R"


rule cleo_calibrate_prior:
    """Per sample: CV held-out NLL over the a-grid + safety (built-in pcor < margin × edge cut). Edge cut (cleo.calibration.
    safety_mode): perm (default) = the CALLING rule: the sample's no-prior permutation null at that a's
    best lambda (one null per distinct lambda, cleo.calling.n_perm shuffles, the seed of cleo_perm_null_sample), cut at
    permutation FDR <= cleo.calling.network_fdr | lfdr = the old smallest |pcor| with P(non-null) > lfdr_cut. A failed
    fit is COUNTED and REPORTED, never silently scored 1e15."""
    input:
        matrix=RES("05_cleo/sample/{sample}/{sample}.feature_matrix.parquet"),
        prior=RES("05_cleo/global/prior/{prior}/prior_edges.tsv"),
    output:
        RES("05_cleo/group/{group}/{prior}/calibration/{sample}.calibration.tsv"),
    params:
        a_grid=CL["calibration"]["a_grid"],
        k_fold=CL["k_fold"],
        lfdr_cut=CL["calibration"]["lfdr_cut"],
        safety_margin=CL["calibration"]["safety_margin"],
        lambda_grid=CL["ridge"]["lambda_grid"],
        **calib_safety_params(SEED_KEY_ROOT),
    resources:
        runtime=480,   # minutes: perm mode measured on the laptop (monocytes) ~+3 min per sample vs lfdr
        mem_mb=16000,  # (~15 % of the calibration time); 2 x the profile default 240 min as headroom; T2D UNMEASURED
    log:
        LOG("05_cleo/group/{group}/{prior}/calibration/{sample}.cleo_calibrate_prior.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        "../scripts/05_cleo/calibrate_prior.R"


def calibration_inputs(w):
    if w.prior in NOPRIOR_IDS:
        return RES(f"05_cleo/global/prior/{w.prior}/prior_edges.tsv")
    return expand(RES("05_cleo/group/{group}/{prior}/calibration/{sample}.calibration.tsv"),
                  group=w.group, prior=w.prior, sample=samples_of(w))


rule cleo_choose_prior_strength:
    """One a per group and prior: the best-predicting SAFE value (safe in every sample), rule fixed in advance ('best'). No-prior runs → a = 0 (target I or DAIE)."""
    input:
        tables=calibration_inputs,
    output:
        strength=RES("05_cleo/group/{group}/{prior}/calibration/prior_strength.yaml"),
        summary=RES("05_cleo/group/{group}/{prior}/calibration/calibration_summary.tsv"),
    params:
        choice_rule=CL["calibration"]["choice_rule"],
        **choose_safety_params(),
    log:
        LOG("05_cleo/group/{group}/{prior}/calibration/cleo_choose_prior_strength.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        "../scripts/05_cleo/choose_prior_strength.R"


rule cleo_tune_ridge:
    """Per sample ridge penalty by k-fold CV (same fold ids reused by fusion — fixes the old fold-saving bug)."""
    input:
        matrix=RES("05_cleo/sample/{sample}/{sample}.feature_matrix.parquet"),
        prior=RES("05_cleo/global/prior/{prior}/prior_edges.tsv"),
        strength=RES("05_cleo/group/{group}/{prior}/calibration/prior_strength.yaml"),
    output:
        lam=RES("05_cleo/group/{group}/{prior}/ridge/{sample}.ridge.tsv"),
        folds=RES("05_cleo/group/{group}/{prior}/ridge/{sample}.folds.tsv"),
    params:
        k_fold=CL["k_fold"],
        lambda_grid=CL["ridge"]["lambda_grid"],
    log:
        LOG("05_cleo/group/{group}/{prior}/ridge/{sample}.cleo_tune_ridge.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        "../scripts/05_cleo/tune_ridge.R"


rule cleo_fit_fusion:
    """Fused ridge across ALL samples of the group (≥ 2), fusion penalty by CV (folds in parallel with cleo.fusion.threads). Internal result kept as .rds (rags2ridges object). Runs for every prior arm (data-only arms are fused too)."""
    input:
        matrices=lambda w: expand(RES("05_cleo/sample/{sample}/{sample}.feature_matrix.parquet"), sample=samples_of(w)),
        ridge=lambda w: expand(RES("05_cleo/group/{group}/{prior}/ridge/{sample}.ridge.tsv"), group=w.group, prior=w.prior, sample=samples_of(w)),
        folds=lambda w: expand(RES("05_cleo/group/{group}/{prior}/ridge/{sample}.folds.tsv"), group=w.group, prior=w.prior, sample=samples_of(w)),
        prior=RES("05_cleo/global/prior/{prior}/prior_edges.tsv"),
        strength=RES("05_cleo/group/{group}/{prior}/calibration/prior_strength.yaml"),
    output:
        fit=RES("05_cleo/group/{group}/{prior}/fusion/fusion_fit.rds"),
        cv=RES("05_cleo/group/{group}/{prior}/fusion/fusion_cv.tsv"),
        cv_per_sample=RES("05_cleo/group/{group}/{prior}/fusion/fusion_cv_per_sample.tsv"),  # per-donor held-out loss, fused vs lambda_fusion 0
    params:
        lambda_fusion_range=CL["fusion"]["lambda_range"],
        maxit=CL["fusion"]["maxit"],
        samples=samples_of,
    threads: CL["fusion"]["threads"]  # CV folds in parallel (identical results); capped by --cores / the profile
    resources:
        runtime=2880,  # minutes (48 h): ~25 optimize() steps x 10 folds; laptop estimate 18 h single-threaded for 8 samples
        mem_mb=8000,   # (not yet measured on a cluster)
    log:
        LOG("05_cleo/group/{group}/{prior}/fusion/cleo_fit_fusion.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        "../scripts/05_cleo/fit_fusion.R"


def network_inputs(w):
    """Fused groups: the fusion fit. Single-sample groups: no fit file (ridge-only network built in the script)."""
    if w.group in FUSED_GROUPS:
        return RES(f"05_cleo/group/{w.group}/{w.prior}/fusion/fusion_fit.rds")
    return []


rule cleo_build_network:
    """Partial correlations → empirical-null local FDR; every pair with pcor + P per sample and for the group average; safety
    re-checked at every cut. A per-sample network that fails it (the E510 condition) is NOT BUILT (CLEO-W561):
    a fused donor is EXCLUDED from the average and consensus (its columns NA, status in network_summary.tsv);
    no network built (1-sample group, or every donor) -> the three outputs are labelled stubs."""
    input:
        fit=network_inputs,
        matrices=lambda w: expand(RES("05_cleo/sample/{sample}/{sample}.feature_matrix.parquet"), sample=samples_of(w)),
        ridge=lambda w: expand(RES("05_cleo/group/{group}/{prior}/ridge/{sample}.ridge.tsv"), group=w.group, prior=w.prior, sample=samples_of(w)),
        prior=RES("05_cleo/global/prior/{prior}/prior_edges.tsv"),
        strength=RES("05_cleo/group/{group}/{prior}/calibration/prior_strength.yaml"),
        features=RES("05_cleo/global/features/selected_features.tsv"),
    output:
        edges=RES("05_cleo/group/{group}/{prior}/network/edges.tsv.gz"),
        summary=RES("05_cleo/group/{group}/{prior}/network/network_summary.tsv"),
        graph=RES("05_cleo/group/{group}/{prior}/network/network.graphml"),
    params:
        p_cuts=CL["network"]["p_cuts"],
        samples=samples_of,
        consensus_min_samples=CL["consensus_min_samples"],
        calling_mode=CALLING["mode"],   # perm_noprior: no fdrtool and no not-built gate in the build
    log:
        LOG("05_cleo/group/{group}/{prior}/network/cleo_build_network.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        "../scripts/05_cleo/build_network.R"


rule cleo_build_sample_network:
    """SINGLE-SAMPLE network (the 'single' fit arm): ridge only on all the sample's metacells at its CV lambda with
    the GROUP's target (its a), local FDR at the same cleo.network.p_cuts as the fused networks, safety re-checked (E510).
    For EVERY sample, also in 1-sample groups (then = the group's ridge-only network, NOTE). Read by replication,
    fusion effect and comparisons."""
    input:
        matrix=RES("05_cleo/sample/{sample}/{sample}.feature_matrix.parquet"),
        ridge=RES("05_cleo/group/{group}/{prior}/ridge/{sample}.ridge.tsv"),
        prior=RES("05_cleo/global/prior/{prior}/prior_edges.tsv"),
        strength=RES("05_cleo/group/{group}/{prior}/calibration/prior_strength.yaml"),
        features=RES("05_cleo/global/features/selected_features.tsv"),
    output:
        edges=RES("05_cleo/group/{group}/{prior}/sample_network/{sample}/edges.tsv.gz"),
        summary=RES("05_cleo/group/{group}/{prior}/sample_network/{sample}/network_summary.tsv"),
        graph=RES("05_cleo/group/{group}/{prior}/sample_network/{sample}/network.graphml"),
    params:
        p_cuts=CL["network"]["p_cuts"],
        group_samples=samples_of,
        calling_mode=CALLING["mode"],   # perm_noprior: no fdrtool and no not-built gate in the build
    log:
        LOG("05_cleo/group/{group}/{prior}/sample_network/{sample}/cleo_build_sample_network.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        "../scripts/05_cleo/build_sample_network.R"


def sample_network_files(group, prior, what="edges.tsv.gz"):
    return [RES(f"05_cleo/group/{group}/{prior}/sample_network/{s}/{what}") for s in SAMPLES_IN_GROUP[group]]


# DOWNSTREAM COMPARISONS READ THE CALLED NETWORKS (never the P cuts): replication, fusion effect,
# compare_arms and compare_groups get every called file they use as input `called`, and in the same
# order params `called_keys` ("<group>|<prior>|<network>|<call>|<file>", read by compare_lib.R called_path()), for
# every call of the run (CALLS: fdr<network_fdr>, or p<cut> per cleo.network.p_cuts in local_p).
def called_net(fit, s, group):
    """The called network of fit fused | single | average | consensus (sample s) in a group: a 1-sample group has one,
    ridge_<s> (called_networks); compare_lib.R net_of() is the same rule."""
    smps = SAMPLES_IN_GROUP[group]
    if len(smps) == 1:
        return f"ridge_{smps[0]}"
    return fit if fit in ("average", "consensus") else f"{fit}_{s}"


PERM_WHATS = ("called_edges.tsv.gz", "pairs_q.tsv.gz") if PERM else ("called_edges.tsv.gz",)   # perm: every pair's q_perm (9b)


def called_entries(root, group, priors, nets, whats=PERM_WHATS):
    """[(key, path)] of the called files of these networks of one group, every prior arm and call (root: "05_cleo")."""
    return [(f"{group}|{p}|{n}|{c}|{wh}", RES(f"{root}/group/{group}/{p}/called/{c}/{n}/{wh}"))
            for p in priors for n in dict.fromkeys(nets) for c in CALLS for wh in whats]


def replicate_called(group, prior, root="05_cleo"):
    return called_entries(root, group, [prior], [called_net("single", s, group) for s in SAMPLES_IN_GROUP[group]])


def fusion_called(group, prior, root="05_cleo"):
    smps = SAMPLES_IN_GROUP[group]
    return called_entries(root, group, [prior], [called_net(f, s, group) for s in smps for f in ("fused", "single")])


def arms_called(group, root="05_cleo"):
    smps = SAMPLES_IN_GROUP[group]
    nets = [called_net("fused", s, group) for s in smps] + [called_net(n, smps[0], group) for n in ("average", "consensus")]
    if SINGLE_ARM:
        nets += [called_net("single", s, group) for s in smps]
    sums = called_entries(root, group, ARMS, [called_net(n, smps[0], group) for n in ("average", "consensus")], ("summary.tsv",))
    return called_entries(root, group, ARMS, nets) + sums


def groups_called(groups, root="05_cleo"):
    """compare_groups: per group the called average, consensus, its members fused_<s> (consensus member counts
    2026) and single_<s> networks, + the average / consensus call summaries (built-in prior pcor, consensus k)."""
    out = []
    for g in groups:
        smps = SAMPLES_IN_GROUP[g]
        nets = [called_net(n, smps[0], g) for n in ("average", "consensus")] + [called_net("fused", s, g) for s in smps]
        if SINGLE_ARM:
            nets += [called_net("single", s, g) for s in smps]
        out += called_entries(root, g, ARMS, nets)
        out += called_entries(root, g, ARMS, [called_net(n, smps[0], g) for n in ("average", "consensus")], ("summary.tsv",))
    return out


rule cleo_replicate_edges:
    """Edges recovered in separately fitted samples (same sign) vs chance — the independent replication evidence (groups with ≥ 2 samples). Reads the single-sample networks (the same separate fits it used to make itself); the edges of each sample = its CALLED single-sample network (single_<sample>, every call; full + strict network)."""
    input:
        sample_edges=lambda w: sample_network_files(w.group, w.prior),
        called=lambda w: [f for _, f in replicate_called(w.group, w.prior)],
    output:
        table=RES("05_cleo/group/{group}/{prior}/network/replication.tsv"),
        ridge_edges=RES("05_cleo/group/{group}/{prior}/network/ridge_edges.tsv.gz"),
    params:
        calls=list(CALLS),
        called_keys=lambda w: [k for k, _ in replicate_called(w.group, w.prior)],
        samples=samples_of,
    log:
        LOG("05_cleo/group/{group}/{prior}/network/cleo_replicate_edges.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        "../scripts/05_cleo/replicate_edges.R"


rule cleo_fusion_effect:
    """Per donor: how much fusion changed its network — fused per-sample network vs its single-sample network (edges
    gained / lost per call and edge set, on the CALLED networks fused_<s> / single_<s>, Jaccard, distances
    between the partial-correlation matrices)."""
    input:
        group_edges=RES("05_cleo/group/{group}/{prior}/network/edges.tsv.gz"),
        group_summary=RES("05_cleo/group/{group}/{prior}/network/network_summary.tsv"),
        sample_edges=lambda w: sample_network_files(w.group, w.prior),
        real_prior=RES("05_cleo/global/prior/real/prior_edges.tsv"),     # gained / lost prior = REAL prior pairs
        called=lambda w: [f for _, f in fusion_called(w.group, w.prior)],
    output:
        RES("05_cleo/group/{group}/{prior}/comparison/fusion_effect.tsv"),
    params:
        calls=list(CALLS),
        called_keys=lambda w: [k for k, _ in fusion_called(w.group, w.prior)],
        samples=samples_of,
    log:
        LOG("05_cleo/group/{group}/{prior}/comparison/cleo_fusion_effect.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        "../scripts/05_cleo/fusion_effect.R"


def compare_arms_inputs(w):
    g = w.group
    ins = {
        "group_edges": [RES(f"05_cleo/group/{g}/{p}/network/edges.tsv.gz") for p in ARMS],
        "strengths": [RES(f"05_cleo/group/{g}/{p}/calibration/prior_strength.yaml") for p in ARMS],
        "real_prior": RES("05_cleo/global/prior/real/prior_edges.tsv"),
        "replication": [RES(f"05_cleo/group/{g}/{p}/network/replication.tsv") for p in ARMS] if g in FUSED_GROUPS else [],
        "fusion_effect": [RES(f"05_cleo/group/{g}/{p}/comparison/fusion_effect.tsv") for p in ARMS] if SINGLE_ARM else [],
        "sample_edges": [f for p in ARMS for f in sample_network_files(g, p)] if SINGLE_ARM else [],
    }
    if SINGLE_ARM:   # the sample summaries are read next to the edges
        ins["sample_summaries"] = [f for p in ARMS for f in sample_network_files(g, p, "network_summary.tsv")]
    ins["called"] = [f for _, f in arms_called(g)]
    return ins


rule cleo_compare_arms:
    """The 2 x 2 table of one group: prior arm x fit (single-sample / fused): edges per call and edge set (the
    CALLED networks), fusion gain / loss, per-donor fusion effect, real vs data-only overlap, enrichment
    for REAL prior pairs in every arm, replication."""
    input:
        unpack(compare_arms_inputs),
    output:
        RES("05_cleo/group/{group}/comparison/arms_summary.tsv"),
    params:
        priors=ARMS,
        samples=samples_of,
        single_sample=SINGLE_ARM,
        calls=list(CALLS),
        called_keys=lambda w: [k for k, _ in arms_called(w.group)],
    log:
        LOG("05_cleo/group/{group}/comparison/cleo_compare_arms.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        "../scripts/05_cleo/compare_arms.R"


def comparison_files(level=None, what="comparisons_summary.tsv"):
    """The comparisons of one grouping level. String cleo.group_by (one level): the old path
    05_cleo/global/comparison/<file>. Mapping: 05_cleo/global/comparison/<level>/<file>."""
    if GROUPING_IS_STRING:
        return RES(f"05_cleo/global/comparison/{what}")
    return RES(f"05_cleo/global/comparison/{level}/{what}")


def compare_level_of(w):
    return w.level if not GROUPING_IS_STRING else next(iter(COMPARE_LEVELS))


def compare_groups_inputs(w):
    gl = COMPARE_LEVELS[compare_level_of(w)]           # comparisons WITHIN one level only
    return {
        "group_edges": [RES(f"05_cleo/group/{g}/{p}/network/edges.tsv.gz") for g in gl for p in ARMS],
        "strengths": [RES(f"05_cleo/group/{g}/{p}/calibration/prior_strength.yaml") for g in gl for p in ARMS],
        "sample_edges": [f for g in gl for p in ARMS for f in sample_network_files(g, p)] if SINGLE_ARM else [],
        "arms": [RES(f"05_cleo/group/{g}/comparison/arms_summary.tsv") for g in gl],
        "real_prior": RES("05_cleo/global/prior/real/prior_edges.tsv"),
        "called": [f for _, f in groups_called(gl)],
    }


def compare_groups_params(w):
    gl = COMPARE_LEVELS[compare_level_of(w)]
    return gl, {g: SAMPLES_IN_GROUP[g] for g in gl}


# the files of one level's comparisons (compare_groups.R; README_comparisons.txt explains every column)
COMPARE_OUTPUTS = dict(summary="comparisons_summary.tsv", edges="between_group_edges.tsv.gz", groups="comparison_groups.tsv",
                       pairs="comparison_pairs.tsv", kvr_edges="k_vs_rest_edges.tsv.gz", kvr_summary="k_vs_rest_summary.tsv",
                       donor_matrix="donor_matrix.tsv", donor_recurrence="donor_recurrence.tsv.gz", readme="README_comparisons.txt")
_CMP_OUT = {k: comparison_files(None if GROUPING_IS_STRING else "{level}", f) for k, f in COMPARE_OUTPUTS.items()}
_CMP_LOG = (LOG("05_cleo/global/comparison/cleo_compare_groups.log") if GROUPING_IS_STRING
            else LOG("05_cleo/global/comparison/{level}/cleo_compare_groups.log"))
if not GROUPING_IS_STRING:
    wildcard_constraints:
        level="|".join(re.escape(l) for l in COMPARE_LEVELS),


rule cleo_compare_groups:
    """The comparisons of one grouping level (raw edge sets of the CALLED networks, never refits
    2026). DESIGN from the metadata (COMPARISON_DESIGN, grouping.py): groups ordered reference (Timepoint 0) first, then
    Timepoint, then Condition; pairs kept by cleo.comparisons.pairs (rule: the reference vs every group, one-column
    level every pair, multi-column level pairs sharing Condition OR Timepoint; all), listed with the reason. Per kept
    pair, arm, fit, call and edge set: shared same sign, sign flips, specific to A / B, Jaccard (HEADLINE: per-donor
    single-sample Jaccard, size-fair; single_k and fused average / consensus views on ALL donors, labelled
    size-dependent; no size-matched view), split into real-prior and other pairs. Long per-edge table with every
    group's views (call, strict A / B, pcor, lfdr, q, prior floor, member counts), k-vs-rest subsets
    (cleo.comparisons.k_vs_rest), donor x donor matrix + recurrence. Groups are compared WITHIN a level only."""
    input:
        unpack(compare_groups_inputs),
    output:
        **_CMP_OUT,
    params:
        groups=lambda w: compare_groups_params(w)[0],
        priors=ARMS,
        group_samples=lambda w: compare_groups_params(w)[1],
        single_sample=SINGLE_ARM,
        calls=list(CALLS),
        called_keys=lambda w: [k for k, _ in groups_called(compare_groups_params(w)[0])],
        design=lambda w: COMPARISON_DESIGN_R[compare_level_of(w)],
    log:
        _CMP_LOG,
    conda:
        "../envs/cleo.yaml"
    script:
        "../scripts/05_cleo/compare_groups.R"


def called_networks(group):
    """The networks of a group that are called: fused groups -> fused_<sample> per sample + average + consensus +
    single_<sample> (the single-sample network of every sample: replication reads them, so they are called also when
    cleo.arms.single_sample is false, they are built anyway); 1-sample groups -> ridge_<sample> ONLY: the
    group's ridge-only network (its average / consensus columns are copies) and the sample's single-sample network are
    the same fit (build_sample_network.R NOTE), so it is called once."""
    smps = SAMPLES_IN_GROUP[group]
    if len(smps) == 1:
        return [f"ridge_{smps[0]}"]
    return [f"fused_{s}" for s in smps] + ["average", "consensus"] + [f"single_{s}" for s in smps]


_ALL_NETWORKS = sorted({n for g in GROUPS for n in called_networks(g)}, key=len, reverse=True)

wildcard_constraints:
    network="|".join(re.escape(n) for n in _ALL_NETWORKS),


def call_spec(w):
    """Which table and columns make network {network} of {group}/{prior} (the generic interface of call_network.R:
    kind sample | average | consensus, pcor / saved P / saved unfloored P columns, consensus members, prior floor,
    network name in network_summary.tsv)."""
    if w.network not in called_networks(w.group):
        cleo_fail("E901", f"network {w.network!r} is not a network of group {w.group!r} ({called_networks(w.group)})")
    smps = SAMPLES_IN_GROUP[w.group]
    if w.network in ("average", "consensus"):
        tag = w.network
        return dict(source="group", kind=tag, pcor_col="pcor_average", p_col=f"p_nonnull_{tag}", p_raw_col=f"p_nonnull_{tag}_raw",
                    members=list(smps), floor=True, summary_network=tag)
    fam, s = w.network.split("_", 1)
    if fam in ("fused", "ridge"):
        return dict(source="group", kind="sample", pcor_col=f"pcor_{s}", p_col=f"p_nonnull_{s}", p_raw_col=f"p_nonnull_{s}",
                    members=[], floor=False, summary_network=s)
    return dict(source=s, kind="sample", pcor_col="pcor", p_col="p_nonnull", p_raw_col="p_nonnull", members=[], floor=False,
                summary_network=s)


def call_table(w, what):
    sp = call_spec(w)
    if sp["source"] == "group":
        return RES(f"05_cleo/group/{w.group}/{w.prior}/network/{what}")
    return RES(f"05_cleo/group/{w.group}/{w.prior}/sample_network/{sp['source']}/{what}")


def null_table(w, what, root="05_cleo"):
    """perm_noprior: the permutation null of the network's table (group: null/ next to network/; single-sample:
    sample_network/<s>/null/)."""
    sp = call_spec(w)
    if sp["source"] == "group":
        return RES(f"{root}/group/{w.group}/{w.prior}/null/{what}")
    return RES(f"{root}/group/{w.group}/{w.prior}/sample_network/{sp['source']}/null/{what}")


# the extra inputs / outputs / params of a perm_noprior call (empty in global_fdr / local_p: those calls are unchanged)
def perm_call_inputs(w, root="05_cleo"):
    return dict(null=null_table(w, "null.tsv.gz", root), null_summary=null_table(w, "null_summary.tsv", root)) if PERM else {}


PERM_CALL_PARAMS = dict(block_null=BLOCK["enabled"], max_paths=CALLING["max_paths"]) if PERM else {}
PERM_NULL_PARAMS = dict(n_perm=CALLING.get("n_perm", 500), block_null=BLOCK["enabled"], block_n_perm=BLOCK["n_perm"],
                        seed=config["seed"], maxit=CL["fusion"]["maxit"], **SEED_TABLE_PARAMS)


def call_mode_of(w):
    """The calling script's mode of call {call}: perm_block for the block-null call (block<fdr>), else CALLS'."""
    return "perm_block" if PERM and w.call.startswith("block") else CALLS[w.call][0]


rule cleo_perm_null_group:
    """perm_noprior: the NO-PRIOR PERMUTATION NULL of a group's networks (perm_null.R, unit group). Per
    shuffle (cleo.calling.n_perm, default 500): every feature column of every sample shuffled independently across its
    metacells, refitted with the IDENTITY target and the real fit's penalties (fused: fusion_fit.rds lambda matrix; a
    1-sample group: lambda_min), never re-tuned; one null fused fit gives every donor's null pcors and their mean over the
    built donors (the null average). Saves, per pair, the expected null count at or above its |pcor| for every network
    (null.tsv.gz) + seeds and penalties (null_summary.tsv; seed = cleo seed + a fixed per-network offset). Block null
    (cleo.calling.block_null; supplementary, internal): enhancer columns shuffled together, direct pairs only."""
    input:
        edges=RES("05_cleo/group/{group}/{prior}/network/edges.tsv.gz"),
        summary=RES("05_cleo/group/{group}/{prior}/network/network_summary.tsv"),
        fit=network_inputs,
        matrices=lambda w: expand(RES("05_cleo/sample/{sample}/{sample}.feature_matrix.parquet"), sample=samples_of(w)),
        ridge=lambda w: expand(RES("05_cleo/group/{group}/{prior}/ridge/{sample}.ridge.tsv"), group=w.group, prior=w.prior, sample=samples_of(w)),
        prior=RES("05_cleo/global/prior/{prior}/prior_edges.tsv"),
        strength=RES("05_cleo/group/{group}/{prior}/calibration/prior_strength.yaml"),
        features=RES("05_cleo/global/features/selected_features.tsv"),
    output:
        null=RES("05_cleo/group/{group}/{prior}/null/null.tsv.gz"),
        summary=RES("05_cleo/group/{group}/{prior}/null/null_summary.tsv"),
    params:
        unit="group",
        samples=samples_of,
        key_root=SEED_KEY_ROOT,
        **PERM_NULL_PARAMS,
    resources:
        runtime=720,   # minutes; laptop: one fused fit of a 3-donor monocyte group 0.8 s (x 2 x n_perm), UNVERIFIED on the cluster
        mem_mb=4000,
    log:
        LOG("05_cleo/group/{group}/{prior}/null/cleo_perm_null_group.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        "../scripts/05_cleo/perm_null.R"


rule cleo_perm_null_sample:
    """perm_noprior: the no-prior permutation null of ONE single-sample network (perm_null.R, unit sample; as
    cleo_perm_null_group with the sample's lambda_min)."""
    input:
        edges=RES("05_cleo/group/{group}/{prior}/sample_network/{sample}/edges.tsv.gz"),
        summary=RES("05_cleo/group/{group}/{prior}/sample_network/{sample}/network_summary.tsv"),
        matrices=RES("05_cleo/sample/{sample}/{sample}.feature_matrix.parquet"),
        ridge=RES("05_cleo/group/{group}/{prior}/ridge/{sample}.ridge.tsv"),
        prior=RES("05_cleo/global/prior/{prior}/prior_edges.tsv"),
        strength=RES("05_cleo/group/{group}/{prior}/calibration/prior_strength.yaml"),
        features=RES("05_cleo/global/features/selected_features.tsv"),
    output:
        null=RES("05_cleo/group/{group}/{prior}/sample_network/{sample}/null/null.tsv.gz"),
        summary=RES("05_cleo/group/{group}/{prior}/sample_network/{sample}/null/null_summary.tsv"),
    params:
        unit="sample",
        samples=lambda w: [w.sample],
        key_root=SEED_KEY_ROOT,
        **PERM_NULL_PARAMS,
    resources:
        runtime=240,
        mem_mb=4000,
    log:
        LOG("05_cleo/group/{group}/{prior}/sample_network/{sample}/null/cleo_perm_null_sample.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        "../scripts/05_cleo/perm_null.R"


# perm_noprior call outputs (paths, block null) next to the three standard ones
def PERM_CALL_OUT(root):
    if not PERM:
        return {}
    d = f"{root}/group/{{group}}/{{prior}}/called/{{call}}/{{network}}"
    return dict(paths=RES(f"{d}/paths.tsv.gz"), block=RES(f"{d}/block_null.tsv"), block_edges=RES(f"{d}/block_edges.tsv.gz"),
                pairs_q=RES(f"{d}/pairs_q.tsv.gz"))


rule cleo_call_network:
    """CALL one network from its SAVED all-pairs edge table (nothing refitted). cleo.calling.mode:
    perm_noprior (default) = permutation FDR against the no-prior null (call_perm.R, see cleo_perm_null_*) | global_fdr =
    fdrtool on ALL pairs of this network; called = the largest set of pairs with P(non-null) >
    calibration lfdr_cut, taken in order of local FDR, whose MEAN local FDR (= estimated network FDR; Efron 2007, Sun &
    Cai 2007) <= cleo.calling.network_fdr; fdrtool's q-value is reported only (average / consensus: prior floor after,
    W511; consensus = called in each sample's own fit with the same sign in >= k samples, cleo.consensus_min_samples
    all | majority | k, k logged; an empty network is written with W512) | local_p = the old saved P(non-null) >
    p_cuts (checked against network_summary.tsv, E514). E511 (invariants): no called edge with P(non-null) <=
    lfdr_cut or |pcor| <= the built-in prior pcor; the selection's mean local FDR <= network_fdr. Node types from selected_features.tsv (E512); strict eGRN flag
    (enhancer <-> TF / gene); the STRICT NETWORK gets its own call in global_fdr: among the
    strict edges of the called set, the same mean-lfdr rule (column strict_called; realised_fdr_strict <= network_fdr,
    E511; consensus: each member's strict call, same sign in >= k, inside the full consensus with its sign); local_p:
    the strict filter, unchanged. PageRank (undirected, |pcor|, cleo.calling.pagerank_damping) on the strict network, every
    node and type reported. Outputs under called/{call}/{network}/: called_edges.tsv.gz (called pairs: types, edge_type
    TF-enhancer | enhancer-gene | other, strict, prior, pcor, saved p_nonnull, lfdr, qval; consensus: consensus_sign,
    n_samples_called, n_samples_called_opposite, sign_conflict, k), pagerank.tsv (node, node_type, pagerank, degree,
    strength), summary.tsv (one row: n pairs, eta0, n called, n strict, lfdr_basis, realised_fdr = mean lfdr of the
    called edges, realised_fdr_strict = the same over the strict network (consensus: the HIGHEST member realised FDR /
    strict FDR, with every member's value in member_realised_fdr(_strict) and their mean; a member with 0 called edges
    is "<member>:0_edges_called_excluded", left out of the max / mean and logged MEMBER EXCLUDED; the k-th member lfdr
    mean only in consensus_kth_member_lfdr_mean(_strict); these consensus columns are NA for other networks),
    n_strict_candidates / strict_candidates_mean_lfdr (the strict edges of the called set before the strict call), max_qval
    (reference), weakest called |pcor|, n floored). An empty network's called_edges.tsv.gz starts with
    "# CLEO: this step ran; 0 rows passed (...)" before the header (W512; common/cleo_tables.R).
    GENERIC PATTERN: a rule with the same params (spec = kind, pcor_col, p_col, p_raw_col, members, floor,
    summary_network) and inputs (edges, summary, features, prior, strength) runs scripts/05_cleo/call_network.R
    unchanged. The downstream comparisons read these outputs."""
    input:
        unpack(perm_call_inputs),
        edges=lambda w: call_table(w, "edges.tsv.gz"),
        summary=lambda w: call_table(w, "network_summary.tsv"),
        features=RES("05_cleo/global/features/selected_features.tsv"),
        prior=RES("05_cleo/global/prior/{prior}/prior_edges.tsv"),
        strength=RES("05_cleo/group/{group}/{prior}/calibration/prior_strength.yaml"),
    output:
        edges=RES("05_cleo/group/{group}/{prior}/called/{call}/{network}/called_edges.tsv.gz"),
        pagerank=RES("05_cleo/group/{group}/{prior}/called/{call}/{network}/pagerank.tsv"),
        summary=RES("05_cleo/group/{group}/{prior}/called/{call}/{network}/summary.tsv"),
        **PERM_CALL_OUT("05_cleo"),
    params:
        **PERM_CALL_PARAMS,
        spec=call_spec,
        mode=call_mode_of,
        threshold=lambda w: CALLS[w.call][1],
        consensus_min_samples=CL["consensus_min_samples"],
        lfdr_cut=CL["calibration"]["lfdr_cut"],
        safety_margin=CL["calibration"]["safety_margin"],
        damping=CALLING["pagerank_damping"],
    log:
        LOG("05_cleo/group/{group}/{prior}/called/{call}/{network}/cleo_call_network.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        "../scripts/05_cleo/call_network.R"


def called_files(group, prior, call, what):
    return [RES(f"05_cleo/group/{group}/{prior}/called/{call}/{n}/{what}") for n in called_networks(group)]


rule cleo_collect_calls:
    """Per group, prior arm and call: every network's summary row -> calling_summary.tsv, every network's PageRank ->
    pagerank_all.tsv.gz (long: network, node, node_type, pagerank, degree, strength). The tables must have the same
    columns (else the run stops); the consensus k of the group is printed to the log."""
    input:
        summaries=lambda w: called_files(w.group, w.prior, w.call, "summary.tsv"),
        pageranks=lambda w: called_files(w.group, w.prior, w.call, "pagerank.tsv"),
        **(dict(blocks=lambda w: called_files(w.group, w.prior, w.call, "block_null.tsv")) if PERM else {}),
    output:
        summary=RES("05_cleo/group/{group}/{prior}/called/{call}/calling_summary.tsv"),
        pagerank=RES("05_cleo/group/{group}/{prior}/called/{call}/pagerank_all.tsv.gz"),
        **(dict(blocks=RES("05_cleo/group/{group}/{prior}/called/{call}/block_null_summary.tsv")) if PERM else {}),
    log:
        LOG("05_cleo/group/{group}/{prior}/called/{call}/cleo_collect_calls.log"),
    localrule: True
    run:
        _ct = CLEO_TABLES_PY        # W561 stubs: row kept with status not_built_prior_floor, no PageRank
        summ, prk, stubs, bad = _ct.collect_call_tables(list(input.summaries), list(input.pageranks))
        if bad:
            cleo_fail("E901", f"calling summaries / PageRank tables with different columns: {bad}")
        summ.to_csv(output.summary, sep="\t", index=False)
        prk.to_csv(output.pagerank, sep="\t", index=False, compression="gzip")
        if PERM:   # the block-null direct call of every network: one table per group / arm / call
            pd.concat([pd.read_csv(f, sep="\t") for f in input.blocks], ignore_index=True).to_csv(output.blocks, sep="\t", index=False)
        with open(log[0], "w") as fh:
            for f, line in stubs:
                fh.write(f"### CLEO WARNING W561: NETWORK NOT BUILT, listed with status {_ct.STUB_STATUS} in calling_summary.tsv, "
                         f"left out of pagerank_all.tsv.gz: {f}\n###   {line}\n")
            ks = summ.loc[summ.kind == "consensus", "k"].tolist()
            fh.write(f"group {wildcards.group}, prior {wildcards.prior}, call {wildcards.call}: {len(summ)} networks; "
                     f"consensus k = {ks if ks else 'none (1-sample group)'} of {len(SAMPLES_IN_GROUP[wildcards.group])} samples\n")
            fh.write(summ.to_csv(sep="\t", index=False))


rule cleo_grouping_table:
    """The grouping of this run: one row per grouping level and group: samples, n, fused or
    single_sample (ridge only), the level's columns and the group's shared labels, reused from an earlier level. Every
    group was checked at start-up to share its level's labels (metadata.smk, E007)."""
    output:
        RES("05_cleo/global/grouping/grouping_levels.tsv"),
    params:
        rows=GROUPING_TABLE,
    log:
        LOG("05_cleo/global/grouping/cleo_grouping_table.log"),
    localrule: True
    run:
        pd.DataFrame(params.rows).to_csv(output[0], sep="\t", index=False)
        with open(log[0], "w") as fh:
            fh.write(f"{len(params.rows)} level x group rows -> {output[0]}\n")


# workflow/scripts/common/cleo_tables.py, imported ONCE at parse time (scripts/common is on sys.path, metadata.smk): a
# run: block cannot import it itself (the job's namespace does not see the parse-time sys.path; e2e test)
sys.path.insert(0, os.path.dirname(workflow.source_path("../scripts/common/cleo_tables.py")))
import cleo_tables as CLEO_TABLES_PY


def prior_floor_warning_entries(root="05_cleo", all_groups=False):
    """[(key "<group>|<prior>|<sample>", network_summary.tsv, called network name)] of every single-sample network the run
    builds: every sample of a fused group (its single_<s> is called), and of a 1-sample group when cleo.arms.single_sample
    (all_groups=True: every group). No new upstream jobs."""
    out = []
    for g in GROUPS:
        if not (all_groups or g in FUSED_GROUPS or SINGLE_ARM):
            continue
        for p in ARMS:
            for s in SAMPLES_IN_GROUP[g]:
                out.append((f"{g}|{p}|{s}", RES(f"{root}/group/{g}/{p}/sample_network/{s}/network_summary.tsv"), called_net("single", s, g)))
    return out


def prior_floor_group_entries(root="05_cleo"):
    """[(key "<group>|<prior>", network_summary.tsv)] of every group network (cleo_build_network: fused donors, average,
    consensus; a 1-sample group's ridge-only network). The run builds them anyway."""
    return [(f"{g}|{p}", RES(f"{root}/group/{g}/{p}/network/network_summary.tsv")) for g in GROUPS for p in ARMS]


rule cleo_prior_floor_warnings:
    """RUN-LEVEL WARNINGS table: every network NOT BUILT because the prior floor
    failed (CLEO-W561 stub; was the hard stop CLEO-E510): single-sample networks, fused per-sample networks (fused_<s>),
    1-sample groups' ridge-only networks (ridge_<s>), and an average / consensus left without built members; one row per
    network x failing cut with the numbers, column network_type. ALWAYS written; nothing affected = '# CLEO: this step
    ran; 0 rows passed (...)' + the header."""
    input:
        summaries=[f for _, f, _ in prior_floor_warning_entries()],
        group_summaries=[f for _, f in prior_floor_group_entries()],
    output:
        RES("05_cleo/global/WARNINGS_prior_floor.tsv"),
    params:
        sample_keys=[k for k, _, _ in prior_floor_warning_entries()],
        networks=[n for _, _, n in prior_floor_warning_entries()],
        group_keys=[k for k, _ in prior_floor_group_entries()],
        network_set="cleo",
    log:
        LOG("05_cleo/global/cleo_prior_floor_warnings.log"),
    localrule: True
    conda:
        "../envs/cleo.yaml"
    script:
        "../scripts/05_cleo/prior_floor_warnings.R"


def cleo_targets(priors=None):
    """Module 05 outputs for the given prior arms (default: cleo.arms.priors)."""
    priors = ARMS if priors is None else ([priors] if isinstance(priors, str) else list(priors))
    out = expand(RES("05_cleo/group/{group}/{prior}/network/edges.tsv.gz"), group=GROUPS, prior=priors)
    out += expand(RES("05_cleo/group/{group}/{prior}/network/replication.tsv"), group=FUSED_GROUPS, prior=priors)
    if SINGLE_ARM:
        out += [f for g in GROUPS for p in priors for f in sample_network_files(g, p)]
        out += expand(RES("05_cleo/group/{group}/{prior}/comparison/fusion_effect.tsv"), group=GROUPS, prior=priors)
    out += expand(RES("05_cleo/group/{group}/comparison/arms_summary.tsv"), group=GROUPS)
    out += [comparison_files(l) for l in COMPARE_LEVELS]
    out += [f for g in GROUPS for p in priors for c in CALLS for f in
            [RES(f"05_cleo/group/{g}/{p}/called/{c}/calling_summary.tsv"), RES(f"05_cleo/group/{g}/{p}/called/{c}/pagerank_all.tsv.gz")]
            + called_files(g, p, c, "called_edges.tsv.gz")]
    out.append(RES("05_cleo/global/grouping/grouping_levels.tsv"))
    out.append(RES("05_cleo/global/WARNINGS_prior_floor.tsv"))      # always written (W561 list)
    return out


rule cleo_all:
    """Stage target: feature selection, matrices, every prior arm's networks (fused + single-sample),
    replication, fusion effect, the comparisons summary, and the called networks + PageRank of every network
    and the grouping table. Run with:  snakemake cleo_all ..."""
    input:
        RES("05_cleo/global/features/selected_features.tsv"),
        cleo_targets(),
    localrule: True
