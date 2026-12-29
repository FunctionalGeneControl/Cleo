# ═══════════════════════════════════════════════════════════════════════════
#  13 FIGURES — SUMMARY FIGURES (the generic summary figures of a finished run; Cleo v0.1.0)
#  results/13_figures/summary/<figure>/
#  FIGURES ONLY: every number comes from the saved outputs of a finished run under ONE network root
#  (figures.summary.network_root; default results/05_cleo = group/<group>/<arm>/... + global/...). Nothing is refitted.
#  Every dataset choice (group order, labels, colours, sample labels, module table, highlight lists, sizes, font) is a
#  config key of figures.summary (docs/FIGURES.md); no script hard-codes a dataset, a group, a sample or a gene.
#  Each figure writes <name>.{pdf,svg,png} + the plotted values (<name>_*.tsv) + a caption into
#  results/13_figures/summary/<figure>/. On unless figures.enabled is false (the one switch).
#  Stage target: summary_figures_all (part of `all` when on, through figures_targets() in 10_reports.smk).
#  Uses RES, LOG (common/paths.smk), GROUPS and SAMPLES_IN_GROUP (common/metadata.smk).
# ═══════════════════════════════════════════════════════════════════════════

FIG = dict(config.get("figures") or {})
FIG_ON = bool(FIG.get("enabled", True))

SF = dict(FIG.get("summary") or {})
SF_ON = FIG_ON
if "enabled" in SF:
    # deprecated second switch: figures.enabled is the one switch; an explicit false is still honoured
    if SF["enabled"] is False and FIG_ON:
        SF_ON = False
        print("[CLEO] NOTE: figures.summary.enabled: false turns the summary figures off; this key is deprecated, "
              "use figures.enabled: false.", file=sys.stderr)
    elif FIG_ON:
        print("[CLEO] NOTE: figures.summary.enabled is deprecated and not needed (figures.enabled is the one switch).",
              file=sys.stderr)
SF_ROOT = SF.get("network_root") or RES("05_cleo")
SF_DIR = "../scripts/13_figures/summary"
SF_ENV = "../envs/figures_summary.yaml"   # every sfig_* Python rule: scanpy_embed pins + pyarrow (feature matrices)
SF_CALL = SF.get("call") or (next(iter(CALLS)) if "CALLS" in globals() and CALLS else "perm0.15")   # null = this run's call
SF["call"] = SF_CALL
SF_ARMS = SF.get("arms") or {"with": "real", "without": "identity"}
_RUN_ARMS = list(globals().get("ARMS") or [])
if SF_ON and not SF.get("network_root") and _RUN_ARMS and SF_ARMS["with"] not in _RUN_ARMS:
    # the figures read this run's networks of the 'with prior' arm; a run without that arm has none to draw
    SF_ON = False
    print(f"[CLEO] NOTE: summary figures not planned: figures.summary.arms.with is {SF_ARMS['with']!r}, which is not in "
          f"cleo.arms.priors {_RUN_ARMS}.", file=sys.stderr)
SF_GROUPS = [g["id"] for g in (SF.get("groups") or [])] or list(GROUPS)
SF_TARGETS = []

if SF_ON and not SF.get("groups"):
    # the figures need the group order, labels and colours; default: every group in metadata order, label = id
    SF["groups"] = [{"id": g, "label": g} for g in SF_GROUPS]


def sf_out(name):
    return RES(f"13_figures/summary/{name}")


def sf_log(name):
    return LOG(f"13_figures/summary/{name}.log")


def sf_group(g, arm=None):
    d = f"{SF_ROOT}/group/{g}"
    return f"{d}/{arm}" if arm else d


def sf_samples(g):
    """Samples of a group: figures.summary.groups[].samples when given, else the run's metadata."""
    for x in SF.get("groups") or []:
        if x["id"] == g and x.get("samples"):
            return list(x["samples"])
    return list(SAMPLES_IN_GROUP.get(g, []))


def sf_sample_networks(g):
    s = sf_samples(g)
    return [f"ridge_{s[0]}"] if len(s) == 1 else [f"single_{x}" for x in s]


def sf_called(g, arm, network, what=("called_edges.tsv.gz", "summary.tsv")):
    return [f"{sf_group(g, arm)}/called/{SF_CALL}/{network}/{w}" for w in what]


def sf_multi_groups():
    return [g for g in SF_GROUPS if len(sf_samples(g)) > 1]
# ── summary figures: model tuning (alpha / lambda_R / lambda_F) and prior with vs without ────────────────────────────
SF_TUNE_ON = SF_ON and bool((SF.get("tuning") or {}).get("enabled", True))
SF_PWW_ON = SF_ON and bool((SF.get("prior_with_without") or {}).get("enabled", True)) and (
    bool(SF.get("network_root")) or not _RUN_ARMS or SF_ARMS["without"] in _RUN_ARMS)   # needs the data-only arm


def sf_calibration_inputs(w=None):
    a = SF_ARMS["with"]
    out = []
    for g in SF_GROUPS:
        d = sf_group(g, a)
        out += [f"{d}/calibration/calibration_summary.tsv", f"{d}/calibration/prior_strength.yaml"]
        out += [f"{d}/calibration/{s}.calibration.tsv" for s in sf_samples(g)]
        out += [f"{d}/ridge/{s}.ridge.tsv" for s in sf_samples(g)]
    return out


def sf_ridge_inputs(w=None):
    a = SF_ARMS["with"]
    out = []
    for g in SF_GROUPS:
        d = sf_group(g, a)
        out += [f"{d}/calibration/prior_strength.yaml"]
        out += [f"{d}/ridge/{s}.{k}.tsv" for s in sf_samples(g) for k in ("ridge", "folds")]
        out += [f"{d}/fusion/fusion_cv.tsv"] if len(sf_samples(g)) > 1 else [f"{d}/network/network_summary.tsv"]
    return out


rule sfig_tuning_alpha:
    """Prior strength (alpha) selection per group: objective over the grid, each sample's own best safe alpha, zoom, safety
    rule (module 05 calibration tables; nothing refitted)."""
    input:
        sf_calibration_inputs(),
    output:
        directory(sf_out("tuning_alpha")),
    params:
        cfg=SF,
        root=SF_ROOT,
    log:
        sf_log("tuning_alpha"),
    conda:
        SF_ENV
    script:
        f"{SF_DIR}/sf_tuning_alpha.py"


rule sfig_tuning_lambda_ridge:
    """Ridge penalty (lambda_R) CV curve per sample, lambda_min marked (no SE)."""
    input:
        sf_ridge_inputs(),
    output:
        directory(sf_out("tuning_lambda_ridge")),
    params:
        cfg=SF,
        root=SF_ROOT,
    log:
        sf_log("tuning_lambda_ridge"),
    conda:
        SF_ENV
    script:
        f"{SF_DIR}/sf_tuning_lambda_ridge.py"


rule sfig_fusion_cv_trace:
    """Dump the fusion optimiser's saved trace (fusion_fit.rds $cv_trace + the final fit's lambda matrix) of every fused
    group to one TSV (read-only)."""
    input:
        [f"{sf_group(g, SF_ARMS['with'])}/fusion/fusion_fit.rds" for g in sf_multi_groups()],
    output:
        sf_out("tuning_lambda_fusion_trace/fusion_cv_trace.tsv"),
    params:
        root=SF_ROOT,
        arm=SF_ARMS["with"],
        groups=sf_multi_groups(),
    log:
        sf_log("fusion_cv_trace"),
    conda:
        "../envs/cleo.yaml"
    script:
        f"{SF_DIR}/sf_extract_cv_trace.R"


rule sfig_tuning_lambda_fusion:
    """Fusion penalty (lambda_F) selection per fused group: every distinct value tried + zoom around the chosen one."""
    input:
        trace=sf_out("tuning_lambda_fusion_trace/fusion_cv_trace.tsv"),
        tables=[f"{sf_group(g, SF_ARMS['with'])}/fusion/fusion_cv.tsv" for g in sf_multi_groups()],
    output:
        directory(sf_out("tuning_lambda_fusion")),
    params:
        cfg=SF,
        root=SF_ROOT,
        trace=sf_out("tuning_lambda_fusion_trace/fusion_cv_trace.tsv"),
    log:
        sf_log("tuning_lambda_fusion"),
    conda:
        SF_ENV
    script:
        f"{SF_DIR}/sf_tuning_lambda_fusion.py"


def sf_pww_inputs(w=None):
    out = [f"{SF_ROOT}/global/features/selected_features.tsv", f"{SF_ROOT}/global/prior/{SF_ARMS['with']}/prior_edges.tsv"]
    for g in SF_GROUPS:
        nets = sf_sample_networks(g) + (["average"] if len(sf_samples(g)) > 1 else [])
        for a in (SF_ARMS["with"], SF_ARMS["without"]):
            for n in nets:
                out += sf_called(g, a, n)
    return out


rule sfig_prior_with_without:
    """Networks called with vs without the prior: prior pairs called (n + % of the prior) and non-prior edges, per
    per-sample network and fused average, both arms."""
    input:
        sf_pww_inputs(),
    output:
        directory(sf_out("prior_with_without")),
    params:
        cfg=SF,
        root=SF_ROOT,
    log:
        sf_log("prior_with_without"),
    conda:
        SF_ENV
    script:
        f"{SF_DIR}/sf_prior_with_without.py"


if SF_TUNE_ON:
    SF_TARGETS += [sf_out("tuning_alpha"), sf_out("tuning_lambda_ridge")]
    if sf_multi_groups():
        SF_TARGETS += [sf_out("tuning_lambda_fusion")]
if SF_PWW_ON:
    SF_TARGETS += [sf_out("prior_with_without")]
# ── summary figures: Venn of called networks, module edge bars (+ partially shared version), Table S1 ──────────────
#    (scripts sf_venn.py, sf_module_edges.py, sf_module_pair_edges.py, sf_table_s1.py; keys: docs/FIGURES.md)
#    Module figures only when figures.summary.modules.table is set (modules are user-supplied in Cleo v0.1.0).

# No user module table: the module figures use the pipeline's own network modules (module 12 communities) of one
# network, made into a table of the same format by sfig_module_table (figures.summary.modules.from_group / network).
SF_MOD_AUTO = SF_ON and not (SF.get("modules") or {}).get("table")
if SF_MOD_AUTO:
    _mods = dict(SF.get("modules") or {})
    _multi = [g for g in SF_GROUPS if len(sf_samples(g)) > 1]
    SF_MOD_GROUP = _mods.get("from_group") or (_multi or SF_GROUPS)[0]
    _s = sf_samples(SF_MOD_GROUP)
    SF_MOD_NET = _mods.get("network") or (f"ridge_{_s[0]}" if len(_s) == 1 else "average")
    _ns_root = (os.path.join(os.path.dirname(os.path.normpath(SF["network_root"])), "12_network_summary")
                if SF.get("network_root") else RES("12_network_summary"))
    SF_MOD_MEMBERSHIP = f"{_ns_root}/group/{SF_MOD_GROUP}/{SF_ARMS['with']}/communities/communities_membership.tsv"
    # this run's module 12 makes it (network_summary.communities on), or the finished run under network_root has it
    SF_MOD_AUTO = os.path.isfile(SF_MOD_MEMBERSHIP) if SF.get("network_root") else bool(globals().get("NS_COMM_ON"))
if SF_MOD_AUTO:
    _mods["table"] = sf_out("modules/module_table.tsv")
    SF["modules"] = _mods

    rule sfig_module_table:
        """No figures.summary.modules.table: the module table of the module figures from the pipeline's own module 12
        communities of one network (modules.from_group, modules.network; default the first multi-sample group's
        average network, 'with prior' arm, the figure call). Labels = the module ids (M1, M2, ...)."""
        input:
            membership=SF_MOD_MEMBERSHIP,
            features=f"{SF_ROOT}/global/features/selected_features.tsv",
        output:
            table=sf_out("modules/module_table.tsv"),
            caption=sf_out("modules/module_table_caption.txt"),
        params:
            group=SF_MOD_GROUP,
            network=SF_MOD_NET,
            arm=SF_ARMS["with"],
            call=SF_CALL,
        log:
            sf_log("module_table"),
        localrule: True
        conda:
            SF_ENV
        script:
            f"{SF_DIR}/sf_module_table.py"

SF_MOD_TABLE = os.path.expanduser((SF.get("modules") or {}).get("table") or "")
SF_MOD_NAMES = os.path.expanduser((SF.get("modules") or {}).get("names") or "")


def sf_part(key):
    return dict(SF.get(key) or {})


def sf_fig_groups(key, sub=None):
    """Groups of a figure: the key's groups list, else every multi-sample group."""
    d = sf_part(key)
    if sub:
        d = dict(d.get(sub) or {})
    return list(d.get("groups") or sf_multi_groups())


def sf_venn_inputs(w=None):
    v = sf_part("venn")
    out = []
    if (v.get("fused") or {}).get("enabled", True):
        out += [x for g in sf_fig_groups("venn", "fused") for x in sf_called(g, SF_ARMS["with"], "average")]
    for g in (v.get("singles_vs_fused") or {}).get("groups") or []:
        for n in sf_sample_networks(g) + ["average"]:
            out += sf_called(g, SF_ARMS["with"], n)
    return out


def sf_module_inputs(w=None):
    out = [x for g in sf_fig_groups("module_edges") for x in sf_called(g, SF_ARMS["with"], "average")]
    return out + [SF_MOD_TABLE] + ([SF_MOD_NAMES] if SF_MOD_NAMES else [])


def sf_table_s1_inputs(w=None):
    out = []
    for g in (sf_part("table_s1").get("group_order") or SF_GROUPS):
        nets = sf_sample_networks(g) + (["average"] if len(sf_samples(g)) > 1 else [])
        for n in nets:
            out += sf_called(g, SF_ARMS["with"], n)
    return out


rule sfig_venn:
    """Venn of the fused average networks of 2-3 groups, and (venn.singles_vs_fused.groups) per group its single-sample
    networks + fused average; region counts in venn_*_counts.tsv."""
    input:
        sf_venn_inputs(),
    output:
        directory(sf_out("venn")),
    params:
        cfg=SF,
        root=SF_ROOT,
    log:
        sf_log("venn"),
    conda:
        SF_ENV
    script:
        f"{SF_DIR}/sf_venn.py"


rule sfig_module_edges:
    """Shared / group-only edges touching each module's members (user-supplied module table), fused averages."""
    input:
        sf_module_inputs(),
    output:
        directory(sf_out("module_edges")),
    params:
        cfg=SF,
        root=SF_ROOT,
    log:
        sf_log("module_edges"),
    conda:
        SF_ENV
    script:
        f"{SF_DIR}/sf_module_edges.py"


rule sfig_module_pair_edges:
    """As sfig_module_edges with the partially shared edges drawn (any-k summed, and every pattern); 3+ groups."""
    input:
        sf_module_inputs(),
    output:
        directory(sf_out("module_pair_edges")),
    params:
        cfg=SF,
        root=SF_ROOT,
    log:
        sf_log("module_pair_edges"),
    conda:
        SF_ENV
    script:
        f"{SF_DIR}/sf_module_pair_edges.py"


rule sfig_table_s1:
    """Table S1: statistics of every single-sample and fused average network and their overlaps (TSV + rendered table)."""
    input:
        sf_table_s1_inputs(),
    output:
        directory(sf_out("table_s1")),
    params:
        cfg=SF,
        root=SF_ROOT,
    log:
        sf_log("table_s1"),
    conda:
        SF_ENV
    script:
        f"{SF_DIR}/sf_table_s1.py"


def sf_default_fits(key, sub=None, lo=2, hi=None):
    """A figure left at its default groups (every multi-sample group) is planned only when that number of groups fits
    the figure (e.g. a Venn of 2-3 groups); groups the user lists are always used (the script checks them)."""
    d = sf_part(key)
    d = dict(d.get(sub) or {}) if sub else d
    if d.get("groups"):
        return True
    n = len(sf_multi_groups())
    return n >= lo and (hi is None or n <= hi)


if SF_ON:
    _venn = sf_part("venn")
    _venn_fused = (_venn.get("fused") or {}).get("enabled", True) and sf_default_fits("venn", "fused", 2, 3)
    _venn_svf = bool((_venn.get("singles_vs_fused") or {}).get("groups"))
    if _venn.get("enabled", True) and (_venn_fused or _venn_svf):
        if not _venn_fused and (_venn.get("fused") or {}).get("enabled", True):
            SF["venn"] = {**_venn, "fused": {**(_venn.get("fused") or {}), "enabled": False}}
        SF_TARGETS += [sf_out("venn")]
    if SF_MOD_TABLE and sf_part("module_edges").get("enabled", True) and sf_default_fits("module_edges"):
        SF_TARGETS += [sf_out("module_edges")]
        if len(sf_fig_groups("module_edges")) >= 3 and sf_part("module_pair_edges").get("enabled", True):
            SF_TARGETS += [sf_out("module_pair_edges")]
    if sf_part("table_s1").get("enabled", True):
        SF_TARGETS += [sf_out("table_s1")]
# ── summary figure: link strength of user-listed node pairs, sample by sample (sf_link_strength.py; keys: docs/FIGURES.md) ──
#    Planned only when figures.summary.link_strength.pairs is non-empty.

SF_LS = dict(SF.get("link_strength") or {})
SF_LS_GROUPS = list(SF_LS.get("groups") or sf_multi_groups())


def sf_link_strength_inputs(w=None):
    arm = SF_ARMS["with"]
    out = [f"{SF_ROOT}/global/features/selected_features.tsv", f"{SF_ROOT}/global/prior/{arm}/prior_edges.tsv"]
    for g in SF_LS_GROUPS:
        c = f"{sf_group(g, arm)}/called/{SF_CALL}"
        out += [f"{c}/calling_summary.tsv", f"{c}/average/pairs_q.tsv.gz", f"{c}/average/summary.tsv"]
        for s in sf_samples(g):
            out += [f"{c}/fused_{s}/pairs_q.tsv.gz", f"{SF_ROOT}/sample/{s}/{s}.feature_matrix.parquet"]
    return out


rule sfig_link_strength:
    """Link strength of every pair in link_strength.pairs, sample by sample: each sample's fused-network pcor (filled =
    called in its own network, tick = its own cut-off), the group's fused average pcor and cut-off, k/n calling; plus the
    pair's marginal co-variation in the feature matrix (TSVs only)."""
    input:
        sf_link_strength_inputs(),
    output:
        directory(sf_out("link_strength")),
    params:
        cfg=SF,
        root=SF_ROOT,
    log:
        sf_log("link_strength"),
    conda:
        SF_ENV
    script:
        f"{SF_DIR}/sf_link_strength.py"


if SF_ON and SF_LS.get("pairs") and SF_LS.get("enabled", True):
    SF_TARGETS += [sf_out("link_strength")]
# ── summary figure: PageRank movers (figures.summary.pagerank_movers) ───────────────────────────────────────
SF_PM = dict(SF.get("pagerank_movers") or {})
SF_PM_ON = SF_ON and bool(SF_PM.get("enabled", True))
SF_PM_NAME = SF_PM.get("name") or "pagerank_movers"
SF_PM_NET = SF_PM.get("network") or "average"
SF_PM_GROUPS = list(SF_PM.get("groups") or sf_multi_groups())
if SF_PM_ON and len(SF_PM_GROUPS) < 2 and not SF_PM.get("groups"):
    SF_PM_ON = False      # the default (all multi-sample groups) has fewer than 2 groups: nothing to compare, not planned
SF_PM_NOISE = {"k": 41, "band": 2, "span": 0.5, "sd_eval": "at_nodes", "neighbour_order": "node", **(SF_PM.get("noise") or {})}


def sf_group_tag(g):
    """groups[].tag, else the label without non-alphanumerics (as sf_pagerank_lib.group_tag)."""
    for x in SF.get("groups") or []:
        if x["id"] == g:
            return x.get("tag") or re.sub(r"[^A-Za-z0-9]", "", str(x.get("label", g)))
    return re.sub(r"[^A-Za-z0-9]", "", g)


rule sfig_pagerank_noise:
    """Ranks of every node among ALL nodes of each group's called <network> + the local robust noise band per pair of
    groups (loess of 1.4826 x MAD over the k nearest-mean-rank nodes); mover = beyond band x SD in any pair."""
    input:
        pagerank=[f"{sf_group(g, SF_ARMS['with'])}/called/{SF_CALL}/{SF_PM_NET}/pagerank.tsv" for g in SF_PM_GROUPS],
        features=f"{SF_ROOT}/global/features/selected_features.tsv",
    output:
        noise=sf_out(f"pagerank_noise/{SF_PM_NAME}/pagerank_noise.tsv"),
    params:
        script=os.path.normpath(os.path.join(workflow.current_basedir, "..", "scripts", "13_figures", "summary", "sf_pagerank_noise.R")),
        root=SF_ROOT,
        out=lambda w, output: os.path.dirname(output.noise),
        groups=",".join(SF_PM_GROUPS),
        tags=",".join(sf_group_tag(g) for g in SF_PM_GROUPS),
        arm=SF_ARMS["with"],
        call=SF_CALL,
        network=SF_PM_NET,
        noise=SF_PM_NOISE,
    log:
        sf_log(f"pagerank_noise_{SF_PM_NAME}"),
    conda:
        "../envs/cleo.yaml"
    shell:
        "Rscript {params.script:q} --root {params.root:q} --out {params.out:q} --groups {params.groups:q} "
        "--tags {params.tags:q} --arm {params.arm} --call {params.call} --network {params.network} "
        "--k {params.noise[k]} --band {params.noise[band]} --span {params.noise[span]} "
        "--sd-eval {params.noise[sd_eval]} --order {params.noise[neighbour_order]} > {log:q} 2>&1"


rule sfig_pagerank_movers:
    """PageRank movers figure (slope chart of 2-3+ groups, or 2-group scatter with the noise band), optional highlight
    list and modules (user-supplied modules.table): pdf/svg/png + plotted values + all-node table + caption."""
    input:
        noise=rules.sfig_pagerank_noise.output.noise,
        pagerank=[f"{sf_group(g, SF_ARMS['with'])}/called/{SF_CALL}/{SF_PM_NET}/pagerank.tsv" for g in SF_PM_GROUPS],
        modules=[f for f in ((SF.get("modules") or {}).get("table"), (SF.get("modules") or {}).get("names")) if f],
    output:
        directory(sf_out(f"pagerank_movers/{SF_PM_NAME}")),
    params:
        cfg=SF,
        root=SF_ROOT,
        noise=lambda w, input: input.noise,
    log:
        sf_log(f"pagerank_movers_{SF_PM_NAME}"),
    conda:
        SF_ENV
    script:
        f"{SF_DIR}/sf_pagerank_movers.py"


if SF_PM_ON:
    SF_TARGETS += [sf_out(f"pagerank_movers/{SF_PM_NAME}")]


# ── summary figure: network wheels (figures.summary.network_wheels; needs modules.table) ─────────────────────
SF_NW = dict(SF.get("network_wheels") or {})
SF_NW_ON = SF_ON and bool(SF_NW.get("enabled", True)) and bool((SF.get("modules") or {}).get("table"))
SF_NW_NAME = SF_NW.get("name") or "network_wheels"
SF_NW_GROUPS = list(SF_NW.get("groups") or SF_GROUPS)


def sf_nw_network(g):
    s = sf_samples(g)
    return f"ridge_{s[0]}" if len(s) == 1 else (SF_NW.get("network") or "average")


rule sfig_network_wheels:
    """Module wheels (user-supplied modules.table) of each group's called network, all groups side by side and the shared
    network (pairs called in every drawn network, same sign) + module / shared counts + caption."""
    input:
        called=[f for g in SF_NW_GROUPS for f in sf_called(g, SF_ARMS["with"], sf_nw_network(g),
                                                             ("called_edges.tsv.gz", "summary.tsv", "pagerank.tsv"))],
        features=f"{SF_ROOT}/global/features/selected_features.tsv",
        modules=[f for f in ((SF.get("modules") or {}).get("table"), (SF.get("modules") or {}).get("names")) if f],
    output:
        directory(sf_out(f"network_wheels/{SF_NW_NAME}")),
    params:
        cfg=SF,
        root=SF_ROOT,
    log:
        sf_log(f"network_wheels_{SF_NW_NAME}"),
    conda:
        SF_ENV
    script:
        f"{SF_DIR}/sf_network_wheels.py"


if SF_NW_ON:
    SF_TARGETS += [sf_out(f"network_wheels/{SF_NW_NAME}")]


# ── summary figure: ego networks of chosen nodes (figures.summary.ego; planned only when ego.nodes is non-empty) ────
SF_EGO = dict(SF.get("ego") or {})
SF_EGO_NODES = list(SF_EGO.get("nodes") or [])
SF_EGO_ON = SF_ON and bool(SF_EGO.get("enabled", True)) and bool(SF_EGO_NODES)
SF_EGO_GROUPS = list(SF_EGO.get("groups") or SF_GROUPS)


def sf_ego_network(g):
    s = sf_samples(g)
    return f"ridge_{s[0]}" if len(s) == 1 else (SF_EGO.get("network") or "average")


if SF_EGO_NODES:
    rule sfig_ego_network:
        """Ego network of every node in ego.nodes: its links in each group's called network side by side (ring of all
        partners at fixed positions, faded when absent, light links among the ring nodes, prior outline, modules) +
        the drawn edges per group + caption (+ the optional partner-pair note from pairs_q)."""
        input:
            called=[f for g in SF_EGO_GROUPS for f in sf_called(g, SF_ARMS["with"], sf_ego_network(g), ("called_edges.tsv.gz",))],
            pairs_q=[f for g in SF_EGO_GROUPS for f in sf_called(g, SF_ARMS["with"], sf_ego_network(g), ("pairs_q.tsv.gz",))]
            if any(isinstance(x, dict) and x.get("note_partner") for x in SF_EGO_NODES) else [],
            features=f"{SF_ROOT}/global/features/selected_features.tsv",
            prior=f"{SF_ROOT}/global/prior/{SF_ARMS['with']}/prior_edges.tsv",
            extra=[f for f in ((SF.get("modules") or {}).get("table"), (SF.get("modules") or {}).get("names"),
                               SF_EGO.get("node_labels")) if f],
        output:
            directory(sf_out("ego_network")),
        params:
            cfg=SF,
            root=SF_ROOT,
        log:
            sf_log("ego_network"),
        conda:
            SF_ENV
        script:
            f"{SF_DIR}/sf_ego_network.py"

if SF_EGO_ON:
    SF_TARGETS += [sf_out("ego_network")]
# ── summary figures: feature panels (accessibility of listed peaks / expression of listed genes) ────────────────────
SF_FP = dict(SF.get("feature_panel") or {})
SF_FP_ON = SF_ON and bool(SF_FP.get("enabled", True)) and bool(SF_FP.get("features"))
if SF_FP_ON:
    # module 02's own metacell files (core layout), unless the config points elsewhere
    SF_FP.setdefault("atac_h5ad", None)
    SF_FP.setdefault("rna_h5ad", None)
    _fp_assays = {(f.get("assay") or ("atac" if re.match(r"^chr[0-9A-Za-z]+_[0-9]+_[0-9]+$", str(f["feature"])) else "rna"))
                  for f in SF_FP.get("features") or []}
    if globals().get("ENTRY") == "matrices" and not all(SF_FP[f"{a}_h5ad"] for a in _fp_assays):
        # entry_point matrices has no module 02 metacell objects: the panels need the user's own files
        cleo_fail("E592", "figures.summary.feature_panel with entry_point matrices: set feature_panel.atac_h5ad and "
                          "rna_h5ad (paths with {sample} to metacell .h5ad files), or remove feature_panel.features")
    SF_FP["atac_h5ad"] = SF_FP["atac_h5ad"] or RES("02_metacells/sample/{sample}/{sample}.metacell_atac.h5ad")
    SF_FP["rna_h5ad"] = SF_FP["rna_h5ad"] or RES("02_metacells/sample/{sample}/{sample}.metacell_rna.h5ad")
    SF["feature_panel"] = SF_FP


def sf_fp_inputs(w=None):
    groups = SF_FP.get("groups") or SF_GROUPS
    smp = [s for g in groups for s in sf_samples(g)]
    assays = {(f.get("assay") or ("atac" if re.match(r"^chr[0-9A-Za-z]+_[0-9]+_[0-9]+$", str(f["feature"])) else "rna"))
              for f in SF_FP.get("features") or []}
    out = [f"{SF_ROOT}/sample/{s}/{s}.feature_matrix.parquet" for s in smp]
    for a in sorted(assays):
        out += [SF_FP[f"{a}_h5ad"].replace("{sample}", s) for s in smp]
    return out


rule sfig_feature_panel:
    """Accessibility of user-listed peaks / expression of user-listed genes across groups (feature_panel.features):
    metacell dots, sample means, median of the sample means, % open / % expressing; depth per sample in the TSVs.
    Reads module 02's metacell h5ad files and module 05's feature matrices (the network's own metacells)."""
    input:
        sf_fp_inputs() if SF_FP_ON else [],
    output:
        directory(sf_out("feature_panel")),
    params:
        cfg=SF,
        root=SF_ROOT,
    log:
        sf_log("feature_panel"),
    conda:
        SF_ENV
    script:
        f"{SF_DIR}/sf_feature_panel.py"


if SF_FP_ON:
    SF_TARGETS += [sf_out("feature_panel")]


rule summary_figures_all:
    """Stage target: every summary figure (figures.enabled). Run: snakemake summary_figures_all"""
    input:
        SF_TARGETS,
    localrule: True


def figures_targets():
    """Module 13 outputs for the default target ([] when figures.enabled is false)."""
    return list(SF_TARGETS) if SF_ON else []
