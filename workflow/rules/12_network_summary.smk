# ═══════════════════════════════════════════════════════════════════════════
#  12 NETWORK SUMMARY — the lean comparison module (replaces the removed module 11).
#  TABLES ONLY (figures: a separate visualisation module, later). CPU only. Reads module 05's CALLED networks
#  and the module 02 metacells.
#  NOTHING IS REFITTED: every number comes from saved tables, EXCEPT the paired bootstrap "prior effect
#  per sample" (ported from 1c83012 prior_effect_sample.R; network_summary.prior_effect_sample):
#    ns_prior_effect_sample        group/{group}/prior_effect_sample/{sample}/  real vs identity single-sample fit on the
#                                                                  SAME metacell resamples: delta pcor + bootstrap CI per pair
#    ns_collect_prior_effect       global/prior_effect_sample_summary.tsv      every sample's summary in one table
#    ns_annotate_tfs               global/                         TF labels (Lambert 2018 + UniProt resource) of every TF
#                                                                  of module 05's features
#    ns_summarise_sample_features  sample/{sample}/                expression (rna X) / accessibility (atac X) per network
#                                                                  feature over the sample's metacells (dot plots)
#    ns_summarise_group_features   global/                         every sample's table in one + per (level, group): mean of
#                                                                  the sample means, spread, pooled values; Condition / Timepoint
#    ns_value_of_prior             group/{group}/value_of_prior/   real (prior-informed) vs identity (data-only), every called
#                                                                  network x call x edge set: gained / lost / shared, signs,
#                                                                  prior-pair enrichment (Fisher), by prior source / edge type,
#                                                                  realised FDRs side by side, held-out gain of the chosen a
#    ns_value_of_fusion            group/{group}/{prior}/value_of_fusion/  per donor: fused_<s> vs single_<s> (gained / lost /
#                                                                  shared, Jaccard, signs, borrowed from other donors),
#                                                                  recurrence over donors, fusion settings + CV loss
#    ns_collect_values             global/                         every group in one table per kind +
#                                                                  README_columns.tsv (every column of every table described)
#    ns_communities                group/{group}/{prior}/communities/   NETWORK MODULES of every called network
#                                                                  x call: Leiden modules (the netfig drawing's method,
#                                                                  exactly), names, sizes, edge classes, importance, stability
#                                                                  re-runs, per-module enhancers (nearest knownGene TSS)
#    ns_match_modules              global/communities_matching.tsv  module matching between the groups of every kept
#                                                                  comparison pair (node-set Jaccard; average + consensus)
#    ns_collect_communities        global/communities_*.tsv        every group's module / summary / stability tables
#  Stage target network_summary_all (part of the default target `all` when network_summary.enabled).
#  results/12_network_summary/...   Column descriptions: workflow/scripts/12_network_summary/columns.tsv (one source of
#  truth; every writer checks its columns against it, CLEO-E901). User guide: docs/OUTPUTS.md.
# ═══════════════════════════════════════════════════════════════════════════

NS = config["network_summary"]
NS_ON = bool(NS["enabled"])
NS_TF_ON = NS_ON and bool(NS["tf_annotation"])
# value of the prior = real (prior-informed) vs identity (data-only); needs both arms in cleo.arms.priors
NS_VOP_ON = NS_ON and "real" in ARMS and "identity" in ARMS
if NS_ON and not NS_VOP_ON:
    print(f"[CLEO] NOTE: network_summary: the value of the prior needs both prior arms real and identity in "
          f"cleo.arms.priors (got {ARMS}); it is not computed.", file=sys.stderr)
NS_SCRIPTS = "../scripts/12_network_summary"


def ns_root():
    """Root of the network set: module 05."""
    return "05_cleo"


def ns_set_name():
    """The `network_set` column of every module 12 table: cleo (module 05)."""
    return "cleo"


def ns_out(rel):
    return RES(f"12_network_summary/{rel}")


def ns_feature_sets():
    """[(network_set, selected_features.tsv)]: module 05's features."""
    return [(ns_set_name(), RES("05_cleo/global/features/selected_features.tsv"))]


def ns_meta(samples):
    """Sample -> its metadata labels (Condition, Timepoint, Donor, Batch) for the dot-plot tables."""
    return {s: {c: str(META.loc[s, c]) for c in ("Condition", "Timepoint", "Donor", "Batch")} for s in samples}


rule ns_annotate_tfs:
    """Join the versioned TF annotation table (resource tf_annotation: Lambert 2018 v1.01 DBD family + UniProt 2026_03;
    built once by build_tf_annotation.py) to every TF of the run's networks (module 05's features). Offline. A TF missing from the table is LISTED with empty fields and is_tf_lambert = not_in_table (W551),
    never dropped; a table without the expected columns stops the run (E553)."""
    input:
        features=[f for _, f in ns_feature_sets()],
        table=resource("tf_annotation"),
    output:
        ns_out("global/tf_annotation.tsv"),
    params:
        feature_sets=[n for n, _ in ns_feature_sets()],
    log:
        LOG("12_network_summary/global/ns_annotate_tfs.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        f"{NS_SCRIPTS}/annotate_tfs.R"


rule ns_summarise_sample_features:
    """Per sample: every network feature (module 05's) over the sample's metacells (module 02
    metacell MuData; X = log1p CP10k, the module 02 contract): genes / TFs from the rna modality (expression),
    enhancers from the atac modality (accessibility): mean, variance, SD, median of X, fraction of metacells with X > 0,
    mean raw count (layers['counts']). A feature missing from the object, or a negative X, stops the run (E551).
    Python + mudata: envs/scanpy_embed.yaml (envs/cleo.yaml has no Python)."""
    input:
        mc=lambda w: metacell_multiome(w.sample),
        features=[f for _, f in ns_feature_sets()],
    output:
        ns_out("sample/{sample}/feature_summary.tsv"),
    params:
        mode="sample",
        feature_sets=[n for n, _ in ns_feature_sets()],
        meta=lambda w: ns_meta([w.sample])[w.sample],
    log:
        LOG("12_network_summary/sample/{sample}/ns_summarise_sample_features.log"),
    conda:
        "../envs/scanpy_embed.yaml"
    script:
        f"{NS_SCRIPTS}/summarise_features.py"


rule ns_summarise_group_features:
    """Every sample's feature summary in one long table (with Condition / Timepoint / Donor / Batch), and per grouping
    level and group: the mean of the sample means (each donor weighs the same), their SD / min / max, the pooled
    (metacell-weighted) mean and detected fraction, and the group's shared Condition / Timepoint (or 'mixed: ...')."""
    input:
        samples=[ns_out(f"sample/{s}/feature_summary.tsv") for s in SAMPLES],
    output:
        by_sample=ns_out("global/feature_summary_by_sample.tsv.gz"),
        by_group=ns_out("global/feature_summary_by_group.tsv.gz"),
    params:
        mode="collect",
        samples=SAMPLES,
        level_groups=LEVEL_GROUPS,
        samples_in_group=SAMPLES_IN_GROUP,
        meta=ns_meta(SAMPLES),
    log:
        LOG("12_network_summary/global/ns_summarise_group_features.log"),
    conda:
        "../envs/scanpy_embed.yaml"
    script:
        f"{NS_SCRIPTS}/summarise_features.py"


# ── value of the prior / value of fusion on the CALLED networks (recomputed from the FDR-called networks) ──
def ns_all_pairs(root, group, prior, source):
    """The saved all-pairs edge table behind a called network: the group network (fused_<s>, average, consensus,
    ridge_<s>) or one sample's single-sample network (single_<s>)."""
    if source == "group":
        return RES(f"{root}/group/{group}/{prior}/network/edges.tsv.gz")
    return RES(f"{root}/group/{group}/{prior}/sample_network/{source}/edges.tsv.gz")


def ns_sources(group):
    """The all-pairs tables a group's called networks come from: 'group' + every sample with a single_<s> network."""
    return ["group"] + [n.split("_", 1)[1] for n in called_networks(group) if n.startswith("single_")]


def ns_called(root, group, priors, nets):
    """[(key, path)]: called_edges.tsv.gz and summary.tsv of these networks, every prior arm and call
    (key "<prior>|<network>|<call>|<file>")."""
    return [(f"{p}|{n}|{c}|{wh}", RES(f"{root}/group/{group}/{p}/called/{c}/{n}/{wh}"))
            for p in priors for n in nets for c in CALLS for wh in ("called_edges.tsv.gz", "summary.tsv") + (("pairs_q.tsv.gz",) if c.startswith(("perm", "block")) else ())]


def ns_pairs(root, group, priors):
    """[(key, path)]: the all-pairs tables (key "<prior>|<source>")."""
    return [(f"{p}|{src}", ns_all_pairs(root, group, p, src)) for p in priors for src in ns_sources(group)]


def ns_vop_inputs(w):
    r = ns_root()
    return dict(called=[f for _, f in ns_called(r, w.group, ["real", "identity"], called_networks(w.group))],
                pairs=[f for _, f in ns_pairs(r, w.group, ["real", "identity"])],
                features=RES(f"{r}/global/features/selected_features.tsv"),
                real_prior=RES(f"{r}/global/prior/real/prior_edges.tsv"),
                strength_real=RES(f"{r}/group/{w.group}/real/calibration/prior_strength.yaml"),
                strength_identity=RES(f"{r}/group/{w.group}/identity/calibration/prior_strength.yaml"))


def ns_keys(w, kind, priors):
    """params called_keys / pairs_keys (same order as inputs called / pairs) of one job."""
    r = ns_root()
    if kind == "called":
        return [k for k, _ in ns_called(r, w.group, priors, called_networks(w.group))]
    return [k for k, _ in ns_pairs(r, w.group, priors)]


rule ns_value_of_prior:
    """VALUE OF THE PRIOR of one group on module 05's CALLED networks: every network (fused_<s>, average, consensus,
    single_<s>; a 1-sample group: ridge_<s>) of the real (prior-informed) arm vs the SAME network of the identity
    (data-only) arm, per call and edge set (full | strict = the strict call): edges in each arm, shared (same sign /
    sign flip), real-only (gained with the prior) and identity-only (lost), Jaccard; real prior pairs among them, the
    share of called edges that are prior pairs; prior-pair enrichment in each arm (Fisher exact test on prior pair x
    called; the identity arm never saw the prior, so its row is the unbiased check) and of the gained / lost edges;
    per prior source and edge type (breakdown.tsv); the realised FDRs (estimated network FDR) of both arms side by side;
    the held-out gain of the chosen a (module 05 calibration, shown, not recomputed). Per edge (edges.tsv.gz): both
    arms' pcor / P(non-null) / lfdr from the saved tables. Nothing refitted."""
    input:
        unpack(lambda w: ns_vop_inputs(w)),
    output:
        summary=ns_out("group/{group}/value_of_prior/summary.tsv"),
        breakdown=ns_out("group/{group}/value_of_prior/breakdown.tsv"),
        edges=ns_out("group/{group}/value_of_prior/edges.tsv.gz"),
    params:
        network_set=lambda w: ns_set_name(),
        samples=lambda w: SAMPLES_IN_GROUP[w.group],
        networks=lambda w: called_networks(w.group),
        calls=list(CALLS),
        called_keys=lambda w: ns_keys(w, "called", ["real", "identity"]),
        pairs_keys=lambda w: ns_keys(w, "pairs", ["real", "identity"]),
    log:
        LOG("12_network_summary/group/{group}/value_of_prior/ns_value_of_prior.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        f"{NS_SCRIPTS}/value_of_prior.R"


def ns_vof_inputs(w):
    r = ns_root()
    smps = SAMPLES_IN_GROUP[w.group]
    ins = dict(called=[f for _, f in ns_called(r, w.group, [w.prior], called_networks(w.group))],
               pairs=[f for _, f in ns_pairs(r, w.group, [w.prior])],
               features=RES(f"{r}/global/features/selected_features.tsv"),
               real_prior=RES(f"{r}/global/prior/real/prior_edges.tsv"),
               ridge=[RES(f"{r}/group/{w.group}/{w.prior}/ridge/{s}.ridge.tsv") for s in smps])
    ins["fusion_cv"] = RES(f"{r}/group/{w.group}/{w.prior}/fusion/fusion_cv.tsv") if len(smps) >= 2 else []
    return ins


def ns_fusion_gain_file(w):
    """module 05's per-donor held-out losses (fit_fusion.R output cv_per_sample), passed as a PARAM, not an
    input: the same job writes fusion_cv.tsv (an input), so it exists when the fusion fit is from this version; a run made
    in older versions gets a labelled NA, never a fusion refit.
    "" for a 1-sample group (no fusion)."""
    if len(SAMPLES_IN_GROUP[w.group]) < 2:
        return ""
    return RES(f"{ns_root()}/group/{w.group}/{w.prior}/fusion/fusion_cv_per_sample.tsv")




rule ns_value_of_fusion:
    """VALUE OF FUSION of one group and prior arm on module 05's CALLED networks: per donor, its fused per-sample network
    (fused_<s>) vs its own single-sample network (single_<s>), per call and edge set: edges in each, shared (same sign /
    sign flip), gained / lost by fusion (prior / non-prior pairs), Jaccard; gained edges already called (same sign) in
    another donor's single-sample network ("borrowed") or in none; cut-free pcor distances; the fusion penalty and CV
    loss (fusion_cv.tsv) and the donor's ridge CV loss. recurrence.tsv: edges called with the same sign in >= k donors,
    single vs fused, k = 1..n. The per-donor HELD-OUT fusion gain (heldout_* columns) is read from
    module 05's fusion_cv_per_sample.tsv (labelled NA when absent: older runs). 1-sample group: not
    applicable (stated)."""
    input:
        unpack(lambda w: ns_vof_inputs(w)),
    output:
        summary=ns_out("group/{group}/{prior}/value_of_fusion/summary.tsv"),
        recurrence=ns_out("group/{group}/{prior}/value_of_fusion/recurrence.tsv"),
        edges=ns_out("group/{group}/{prior}/value_of_fusion/edges.tsv.gz"),
    params:
        network_set=lambda w: ns_set_name(),
        samples=lambda w: SAMPLES_IN_GROUP[w.group],
        networks=lambda w: called_networks(w.group),
        calls=list(CALLS),
        called_keys=lambda w: ns_keys(w, "called", [w.prior]),
        pairs_keys=lambda w: ns_keys(w, "pairs", [w.prior]),
        fusion_cv_per_sample=lambda w: ns_fusion_gain_file(w),
    log:
        LOG("12_network_summary/group/{group}/{prior}/value_of_fusion/ns_value_of_fusion.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        f"{NS_SCRIPTS}/value_of_fusion.R"


# ── PRIOR EFFECT PER SAMPLE: paired metacell bootstrap (ported from module 11 at 1c83012,
#    prior_effect_sample.R). THE ONE REFIT IN MODULE 12: module 05's single-sample fit of each arm is redone
#    (checked equal to module 05's saved pcor, E560) and refitted on n_boot metacell resamples, the SAME resamples in
#    both arms. Inputs are module 05 outputs only (nothing upstream is refitted or re-planned). A NOT-BUILT single-sample network
#    (CLEO-W561 stub) gives a labelled row (status not_built_prior_floor). ROUGH p_boot / q_boot per pair. ──────────
NS_PE = NS["prior_effect_sample"]
NS_PE_ON = NS_VOP_ON and bool(NS_PE["enabled"])
if NS_ON and bool(NS_PE["enabled"]) and not NS_VOP_ON:
    print("[CLEO] NOTE: network_summary.prior_effect_sample needs both prior arms real and identity in cleo.arms.priors; "
          "it is not computed.", file=sys.stderr)
NS_PE_PAIRS = [(g, s) for g in GROUPS for s in SAMPLES_IN_GROUP[g]] if NS_PE_ON else []


def ns_pe_seed(sample):
    """Bootstrap seed of a sample = the global seed (config seed, 42) + the sample's index in the SORTED sample list of the
    run: the same in both prior arms (paired resamples) and in every group the sample is in; stable under metadata order."""
    return int(config["seed"]) + sorted(SAMPLES).index(sample)


def ns_pe_m05(group, prior, sample):
    """The single-sample network of a sample and arm (module 05): (all-pairs table, its pcor column,
    the called network name, [called_edges.tsv.gz per call]). A 1-sample group's network is ridge_<s>, the group's
    ridge-only table (column pcor_<s>; module 05 call_spec) = the same fit as its single-sample network."""
    r = ns_root()
    net = called_net("single", sample, group)
    if net.startswith("ridge_"):
        tab, col = RES(f"{r}/group/{group}/{prior}/network/edges.tsv.gz"), f"pcor_{sample}"
    else:
        tab, col = RES(f"{r}/group/{group}/{prior}/sample_network/{sample}/edges.tsv.gz"), "pcor"
    called = [RES(f"{r}/group/{group}/{prior}/called/{c}/{net}/called_edges.tsv.gz") for c in CALLS]
    return tab, col, net, called


def ns_pe_inputs(w):
    """Every input of one sample's bootstrap. A NOT-BUILT single-sample network (CLEO-W561 stub) is an
    ordinary input: the script detects the stub and writes a labelled row (status not_built_prior_floor), so the job
    never needs the old log-based "module 05 stopped" check."""
    r = ns_root()
    mat = RES(f"05_cleo/sample/{w.sample}/{w.sample}.feature_matrix.parquet")
    ins = dict(matrix=mat,
               features=RES(f"{r}/global/features/selected_features.tsv"),
               prior_real=RES(f"{r}/global/prior/real/prior_edges.tsv"),
               prior_identity=RES(f"{r}/global/prior/identity/prior_edges.tsv"))
    for arm in ("real", "identity"):
        tab, _, _, called = ns_pe_m05(w.group, arm, w.sample)
        ins[f"ridge_{arm}"] = RES(f"{r}/group/{w.group}/{arm}/ridge/{w.sample}.ridge.tsv")
        ins[f"strength_{arm}"] = RES(f"{r}/group/{w.group}/{arm}/calibration/prior_strength.yaml")
        ins[f"m05_edges_{arm}"] = tab
        ins[f"called_{arm}"] = called
    return ins


rule ns_prior_effect_sample:
    """PRIOR EFFECT PER SAMPLE (paired bootstrap; C3 / ported from module 11 at 1c83012): one sample of one group.
    Its single-sample fit is redone in BOTH prior arms (each arm's own CV lambda_min from cleo_tune_ridge and the group's
    own prior strength / target; = module 05's single-sample networks, checked to 1e-8 on the Fisher-z scale, else E560),
    then both arms are refitted on the SAME n_boot metacell resamples (seed = global seed + the sample's sorted index).
    Per pair: pcor_real, pcor_identity, delta_pcor, se_delta_z, the 95 % percentile CI of the bootstrap delta pcor,
    ci_excludes_0, v_real / v_identity, prior pair, edge type, and each arm's called / strict_called status in module
    05's called single-sample network (every call). summary.tsv: pairs, CIs excluding 0 by prior pair and edge type (all
    pairs, and the pairs called in either arm per call), median |delta|, failed refits, n_boot, seed. More than 10 % of
    the refits failed: E559. Module 05's network of an arm stopped (e.g. E510): a labelled row (status), no crash."""
    input:
        unpack(ns_pe_inputs),
    output:
        edges=ns_out("group/{group}/prior_effect_sample/{sample}/edges.tsv.gz"),
        summary=ns_out("group/{group}/prior_effect_sample/{sample}/summary.tsv"),
    params:
        network_set=ns_set_name(),
        n_boot=NS_PE["n_boot"],
        seed=lambda w: ns_pe_seed(w.sample),
        group_samples=lambda w: SAMPLES_IN_GROUP[w.group],
        calls=list(CALLS),
        m05_network=lambda w: called_net("single", w.sample, w.group),
        m05_pcor_col=lambda w: ns_pe_m05(w.group, "real", w.sample)[1],
        consistency_tol=1e-8,
    resources:
        # n_boot 2000. Skin smoke, laptop, 245 features (29,890 pairs), 150 metacells: n_boot 200 = 0.7 min,
        # 0.9 GB peak RSS; n_boot 2000 = 4.5 min, 3.6 GB peak RSS (4.2 GB peak footprint: the 4 stored n_boot x pairs
        # matrices, ~1.9 GB at 2000 x 30k). The paper's 250 features give ~31k pairs (same scale). Margin: x25 runtime, ~x3 memory.
        runtime=120,   # minutes
        mem_mb=12000,
    log:
        LOG("12_network_summary/group/{group}/prior_effect_sample/{sample}/ns_prior_effect_sample.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        f"{NS_SCRIPTS}/prior_effect_sample.R"


rule ns_collect_prior_effect:
    """Every (group, sample) summary of ns_prior_effect_sample in one table (columns must be columns.tsv's, E901)."""
    input:
        [ns_out(f"group/{g}/prior_effect_sample/{s}/summary.tsv") for g, s in NS_PE_PAIRS],
    output:
        ns_out("global/prior_effect_sample_summary.tsv"),
    log:
        LOG("12_network_summary/global/ns_collect_prior_effect.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        f"{NS_SCRIPTS}/collect_prior_effect.R"


def ns_value_tables(kind, what):
    """Every per-group table of one kind (value_of_prior | value_of_fusion) and file."""
    if kind == "value_of_prior":
        return [ns_out(f"group/{g}/value_of_prior/{what}") for g in GROUPS] if NS_VOP_ON else []
    return [ns_out(f"group/{g}/{p}/value_of_fusion/{what}") for g in GROUPS for p in ARMS]


rule ns_collect_values:
    """Every group's value-of-prior / value-of-fusion tables in one table per kind (the
    columns must be the same, else E901), and README_columns.tsv: every column of every module 12 table, described."""
    input:
        vop_summary=ns_value_tables("value_of_prior", "summary.tsv"),
        vop_breakdown=ns_value_tables("value_of_prior", "breakdown.tsv"),
        vof_summary=ns_value_tables("value_of_fusion", "summary.tsv"),
        vof_recurrence=ns_value_tables("value_of_fusion", "recurrence.tsv"),
    output:
        vop_summary=ns_out("global/value_of_prior_summary.tsv"),
        vop_breakdown=ns_out("global/value_of_prior_breakdown.tsv"),
        vof_summary=ns_out("global/value_of_fusion_summary.tsv"),
        vof_recurrence=ns_out("global/value_of_fusion_recurrence.tsv"),
        readme=ns_out("README_columns.tsv"),
    params:
        vop_on=NS_VOP_ON,
        calls=list(CALLS),     # the calling mode: perm_noprior tables have q_perm_* instead of the fdrtool columns (9b)
    log:
        LOG("12_network_summary/global/ns_collect_values.log"),
    conda:
        "../envs/cleo.yaml"
    script:
        f"{NS_SCRIPTS}/collect_values.R"


# ── NETWORK MODULES (communities; the netfig drawing's Leiden modules as a pipeline analysis) ───────
#    Every called network of module 05 x every call
#    (perm0.15; + block0.15 when cleo.calling.block_null.downstream), both arms. Method, columns and how to read the
#    stability: docs/OUTPUTS.md and columns.tsv. Python (envs/scanpy_embed.yaml: leidenalg, igraph).
NS_COMM = NS["communities"]
NS_COMM_ON = NS_ON and bool(NS_COMM["enabled"])


def ns_comm_called(w):
    """[(key "<network>|<call>|<file>", path)]: called_edges.tsv.gz + pagerank.tsv of every called network x call."""
    r = ns_root()
    return [(f"{n}|{c}|{f}", RES(f"{r}/group/{w.group}/{w.prior}/called/{c}/{n}/{f}"))
            for c in CALLS for n in called_networks(w.group) for f in ("called_edges.tsv.gz", "pagerank.tsv")]


def ns_comm_inputs(w):
    return dict(called=[f for _, f in ns_comm_called(w)],
                real_prior=RES(f"{ns_root()}/global/prior/real/prior_edges.tsv"),
                tss=resource("tss_annotation_hg38"))


NS_COMM_FILES = dict(membership="communities_membership.tsv", modules="communities_modules.tsv",
                     enhancers="communities_module_enhancers.tsv", summary="communities_summary.tsv",
                     runs="communities_stability_runs.tsv")


def ns_comm_out(group="{group}", prior="{prior}"):
    return {k: ns_out(f"group/{group}/{prior}/communities/{f}") for k, f in NS_COMM_FILES.items()}


def ns_comm_params():
    return dict(mode="group", network_set=ns_set_name(), networks=lambda w: called_networks(w.group), calls=list(CALLS),
                called_keys=lambda w: [k for k, _ in ns_comm_called(w)], seed=int(config["seed"]),
                communities=dict(NS_COMM), damping=lambda w: float(config["cleo"]["calling"]["pagerank_damping"]),
                tss_md5_unzipped=lambda w: RESOURCE_MANIFEST["tss_annotation_hg38"]["md5_unzipped"])


rule ns_communities:
    """NETWORK MODULES of every called network of one group and prior arm (module 05), every call. Per network: Leiden
    modules (leidenalg RBConfiguration, weights |pcor|, resolution network_summary.communities.resolution, per connected
    piece; pieces < min_module_size nodes: no module; pieces < 2 x min_module_size: one module; smaller communities
    merged into the one they share most edges with; seed = config seed): = the netfig drawing prototype exactly. Module
    name = top-PageRank TF / gene (module 05 pagerank.tsv); importance = PageRank share + module-graph PageRank;
    stability = n_seeds x resolutions re-runs (node_stability, module_stability, ARI); per-module enhancers with the
    nearest knownGene TSS (resource tss_annotation_hg38). Empty / tiny / not-built networks: a labelled summary row."""
    input:
        unpack(lambda w: ns_comm_inputs(w)),
    output:
        **ns_comm_out(),
    params:
        **ns_comm_params(),
    log:
        LOG("12_network_summary/group/{group}/{prior}/communities/ns_communities.log"),
    conda:
        "../envs/scanpy_embed.yaml"
    script:
        f"{NS_SCRIPTS}/communities.py"


def ns_comm_pairs():
    """Every KEPT between-group pair of every comparison level (module 05 COMPARISON_DESIGN = cleo_compare_groups)."""
    return [dict(level=l, A=p["A"], B=p["B"]) for l, d in COMPARISON_DESIGN.items() for p in d["pairs"] if p["kept"]]


def ns_comm_match_groups():
    return sorted({g for p in ns_comm_pairs() for g in (p["A"], p["B"])})


def ns_comm_view_net(g):
    """The average / consensus network of a group (a 1-sample group: its ridge_<s> network; = called_net)."""
    smps = SAMPLES_IN_GROUP[g]
    return {v: (f"ridge_{smps[0]}" if len(smps) == 1 else v) for v in ("average", "consensus")}


def ns_comm_membership():
    return [(f"{ns_set_name()}|{g}|{p}", ns_comm_out(g, p)["membership"])
            for g in ns_comm_match_groups() for p in ARMS]


rule ns_match_modules:
    """MODULE MATCHING between groups: for every kept comparison pair of every level (module 05's design), both arms,
    every call and the views average / consensus (module 05): node-set Jaccard of every module
    pair that shares a node, the shared nodes, and best-match flags (best for A, best for B, mutual)."""
    input:
        membership=[f for _, f in ns_comm_membership()],
    output:
        matching=ns_out("global/communities_matching.tsv"),
    params:
        mode="match",
        membership_keys=[k for k, _ in ns_comm_membership()],
        network_sets=[ns_set_name()],
        pairs=ns_comm_pairs(),
        view_net={g: ns_comm_view_net(g) for g in ns_comm_match_groups()},
        priors=ARMS,
        calls=list(CALLS),
    log:
        LOG("12_network_summary/global/ns_match_modules.log"),
    conda:
        "../envs/scanpy_embed.yaml"
    script:
        f"{NS_SCRIPTS}/communities.py"


rule ns_collect_communities:
    """Every group's communities_modules / _summary / _stability_runs in one table each."""
    input:
        modules=[ns_comm_out(g, p)["modules"] for g in GROUPS for p in ARMS],
        summary=[ns_comm_out(g, p)["summary"] for g in GROUPS for p in ARMS],
        runs=[ns_comm_out(g, p)["runs"] for g in GROUPS for p in ARMS],
    output:
        modules=ns_out("global/communities_modules.tsv"),
        summary=ns_out("global/communities_summary.tsv"),
        runs=ns_out("global/communities_stability_runs.tsv"),
    params:
        mode="collect",
    log:
        LOG("12_network_summary/global/ns_collect_communities.log"),
    conda:
        "../envs/scanpy_embed.yaml"
    script:
        f"{NS_SCRIPTS}/communities.py"


def network_summary_targets():
    """Every module 12 output ([] when network_summary.enabled is false)."""
    if not NS_ON:
        return []
    t = [ns_out("global/value_of_prior_summary.tsv"), ns_out("global/value_of_fusion_summary.tsv"), ns_out("README_columns.tsv")]
    if globals().get("ENTRY") != "matrices":
        # expression / accessibility of the features over the metacell objects (none with entry_point matrices)
        t = [ns_out("global/feature_summary_by_sample.tsv.gz"), ns_out("global/feature_summary_by_group.tsv.gz")] + t
    if NS_TF_ON:
        t.append(ns_out("global/tf_annotation.tsv"))
    for what in ("edges.tsv.gz",):
        t += ns_value_tables("value_of_prior", what) + ns_value_tables("value_of_fusion", what)
    if NS_PE_ON:
        t.append(ns_out("global/prior_effect_sample_summary.tsv"))
        t += [ns_out(f"group/{g}/prior_effect_sample/{s}/edges.tsv.gz") for g, s in NS_PE_PAIRS]
    if NS_COMM_ON:
        t += [ns_out("global/communities_modules.tsv"), ns_out("global/communities_summary.tsv"),
              ns_out("global/communities_stability_runs.tsv"), ns_out("global/communities_matching.tsv")]
        t += [f for g in GROUPS for p in ARMS
              for k, f in ns_comm_out(g, p).items() if k in ("membership", "enhancers")]
    return t


rule network_summary_all:
    """Stage target: every module 12 table (TF labels, feature summaries, value of the prior, value of
    fusion, network modules; module 05's networks). Run with:
    snakemake network_summary_all ..."""
    input:
        network_summary_targets(),
    localrule: True
