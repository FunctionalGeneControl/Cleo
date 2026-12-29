# ═══════════════════════════════════════════════════════════════════════════
#  10 REPORTS — in the default target when reports.enabled is true (the default)
#  results/10_reports/sample/{sample}/{sample}_report.html   per-sample report (QC, metacells, features, its networks)
#  results/10_reports/group/{group}/{group}_report.html      per-group report (tuning, networks, fusion / prior effect)
#  results/10_reports/index.html                              run report (landing page; links to every other report)
#  Each page is ONE self-contained HTML file (inline CSS, embedded images; no JavaScript, no internet needed).
#  REPORTS ONLY: every number is read from tables the pipeline already wrote; nothing is refitted (docs/REPORTS.md).
#  Required inputs (module 05 networks) missing -> CLEO-E015; optional ones (modules 01-04 tables, module 12, module 13
#  figures, the logs) missing -> a "not produced in this run" note in the page.
#  reports.results_root: read a FINISHED run elsewhere (the folder holding 05_cleo/, 12_network_summary/, ...). Then the
#  report rules declare no upstream inputs (nothing upstream is planned) and the scripts check the files themselves.
#  The run summary (10_run_summary.smk, run_summary_all) stays its own target; the reports read the same logs with
#  the same code (run_summary.py collect), so no extra job is planned.
# ═══════════════════════════════════════════════════════════════════════════

from snakemake import __version__ as SNAKEMAKE_VERSION

REP = config["reports"]
REPORTS_ON = bool(REP["enabled"])
REP_ROOT = REP.get("results_root") or None          # None = this run's results/ (inputs declared, DAG-ordered)
REP_DIR = "../scripts/10_reports"
REP_CALLS = list(CALLS)


def rep_res(rel):
    """A file the reports READ: under reports.results_root when set, else this run's results/."""
    return os.path.join(REP_ROOT, rel) if REP_ROOT else RES(rel)


def rep_declared(files):
    """Declared inputs: the files themselves in the default mode; nothing with reports.results_root (the scripts check)."""
    return [] if REP_ROOT else list(files)


def rep_network_files(group, prior):
    """Required module 05 files of one group and prior arm, relative to the results root (CLEO-E015 when missing)."""
    d = f"05_cleo/group/{group}/{prior}"
    out = [f"{d}/calibration/prior_strength.yaml", f"{d}/network/network_summary.tsv"]
    out += [f"{d}/ridge/{s}.ridge.tsv" for s in SAMPLES_IN_GROUP[group]]
    if len(SAMPLES_IN_GROUP[group]) > 1:
        out.append(f"{d}/fusion/fusion_cv.tsv")
    for c in REP_CALLS:
        out += [f"{d}/called/{c}/calling_summary.tsv", f"{d}/called/{c}/pagerank_all.tsv.gz"]
    return out


def rep_optional_group_files(group):
    """Optional files of one group that the DEFAULT mode declares too (they are in the DAG anyway: ordering only)."""
    out = [RES(f"05_cleo/group/{group}/comparison/arms_summary.tsv")]
    out += [RES(f"05_cleo/group/{group}/{p}/network/replication.tsv") for p in ARMS if group in FUSED_GROUPS]
    if SINGLE_ARM:
        out += [RES(f"05_cleo/group/{group}/{p}/comparison/fusion_effect.tsv") for p in ARMS]
    out += [f for f in network_summary_targets() if f"/group/{group}/" in f]    # module 12 ([] when off)
    return out


def rep_sample_labels():
    """Sample -> display name for every page: figures.summary.sample_labels / sample_label_pattern (one capture group)
    when set, else reports.sample_labels; a sample without a label keeps its ID."""
    fs = (config.get("figures") or {}).get("summary") or {}
    labels, pat = dict(fs.get("sample_labels") or {}), fs.get("sample_label_pattern")
    if not labels and not pat:
        labels = dict(REP.get("sample_labels") or {})
    out = {}
    for s in SAMPLES:
        if s in labels:
            out[s] = str(labels[s])
        elif pat:
            m = re.search(pat, s)
            if m and m.groups():
                out[s] = m.group(1)
    return out


def _plain(v):
    if v is None or (not isinstance(v, str) and pd.isna(v)):
        return None
    return v.item() if hasattr(v, "item") else v


def rep_params():
    """Settings every report script gets (the same dict for the three rules)."""
    return dict(
        run_name=config["run_name"],
        root=REP_ROOT or RES(""),
        root_is_override=bool(REP_ROOT),
        res=RES(""),
        arms=ARMS,
        calls=REP_CALLS,
        calling_mode=CALLING["mode"],
        groups=list(GROUPS),
        samples=list(SAMPLES),
        samples_in_group={g: list(SAMPLES_IN_GROUP[g]) for g in GROUPS},
        groups_of_sample={s: groups_of(s) for s in SAMPLES},
        fused_groups=list(FUSED_GROUPS),
        levels={l: list(c) for l, c in GROUP_LEVELS.items()},
        entry=ENTRY,
        single_arm=SINGLE_ARM,
        top_n=int(REP["top_pagerank"]),
        ns_on=NS_ON,
        ns_parts=dict(value_of_prior=NS_VOP_ON, prior_effect_sample=NS_PE_ON, communities=NS_COMM_ON),
        fig_on=SF_ON,
        fig_max_bytes=int(REP["max_embed_mb"] * 1e6),
        code_dir=os.path.dirname(workflow.basedir),
        snakemake_version=SNAKEMAKE_VERSION,
        sample_labels=rep_sample_labels(),
    )


def rep_qc_params():
    """The run summary's settings (10_run_summary.smk): the reports read the logs with its collect()
    (scripts/10_reports/run_summary.py). output_dir = the folder holding logs/ (with reports.results_root: its parent)."""
    out_dir = os.path.dirname(os.path.normpath(REP_ROOT)) if REP_ROOT else OUTPUT_DIR
    return dict(run_name=config["run_name"], output_dir=out_dir, samples=list(SAMPLES),
                groups={s: " / ".join(groups_of(s)) for s in SAMPLES}, entry=ENTRY,
                ambient_on=bool(config["preprocessing"]["ambient_rna_removal"]), sel_on=SEL_ON,
                sel_paused=SELECTION_PAUSED,
                config={k: config[k] for k in ("seed", "entry_point", "preprocessing", "archr", "peaks", "metacells", "features")},
                flags=config["run_summary"]["flags"], code_dir=os.path.dirname(workflow.basedir))


def sample_report_inputs(w):
    ins = []
    if ENTRY == "raw":
        ins.append(RES(f"01_preprocessing/sample/{w.sample}/rna/{w.sample}.qc_metrics.tsv"))
    if ENTRY not in ("h5mu_metacell", "matrices"):
        ins.append(RES(f"02_metacells/sample/{w.sample}/{w.sample}.metacell_assignments.tsv"))
    if ENTRY != "matrices":                      # entry_point matrices starts at module 05: no module 01-03 tables
        ins += [RES(f"03_features/sample/{w.sample}/{w.sample}.gene_ranks.tsv"),
                RES(f"03_features/sample/{w.sample}/{w.sample}.peak_ranks.tsv")]
    ins += [RES(f"05_cleo/group/{g}/{p}/called/{c}/calling_summary.tsv")
            for g in groups_of(w.sample) for p in ARMS for c in REP_CALLS]
    return rep_declared(ins)


rule report_sample:
    """Per sample: QC (cells kept at each step: ambient removal, RNA QC, doublets, ATAC QC; from the logs), metacells
    (size distribution), HVG / HVP (module 03 rankings) and the sample's networks in every group and prior arm
    (module 05 calling summaries). Read-only; a missing optional table shows as a note."""
    input:
        sample_report_inputs,
    output:
        RES("10_reports/sample/{sample}/{sample}_report.html"),
    params:
        rep=rep_params(),
        qc=rep_qc_params(),
        meta=lambda w: {k: _plain(v) for k, v in META.loc[w.sample].to_dict().items()},
    conda:
        "../envs/scanpy.yaml"  # reused (pandas + pyyaml), like the run summary
    log:
        LOG("10_reports/sample/{sample}/report_sample.log"),
    localrule: True
    script:
        f"{REP_DIR}/report_sample.py"


def group_report_inputs(w):
    files = [rep_res(f) for p in ARMS for f in rep_network_files(w.group, p)]
    # this run's module 13 figures ([] unless figures + summary on): the group page shows the group's panels
    return rep_declared(files + rep_optional_group_files(w.group) + figures_targets())


rule report_group:
    """Per group: calibration (chosen a, safe values), ridge and fusion penalties, network size by edge class and type at
    the call's cut-off, prior-supported edges, edge overlap between samples, the 2 x 2 arms (prior x fit), the per-donor fusion effect,
    the prior effect (module 12 when on), PageRank top nodes and network modules of every network. Read-only."""
    input:
        group_report_inputs,
    output:
        RES("10_reports/group/{group}/{group}_report.html"),
    params:
        rep=rep_params(),
        required=lambda w: [f for p in ARMS for f in rep_network_files(w.group, p)],
    conda:
        "../envs/scanpy.yaml"
    log:
        LOG("10_reports/group/{group}/report_group.log"),
    localrule: True
    script:
        f"{REP_DIR}/report_group.py"


def run_report_inputs(w=None):
    ins = dict(samples=expand(RES("10_reports/sample/{sample}/{sample}_report.html"), sample=SAMPLES),
               groups=expand(RES("10_reports/group/{group}/{group}_report.html"), group=GROUPS))
    data = [RES("05_cleo/global/features/selected_features.tsv"), RES("05_cleo/global/grouping/grouping_levels.tsv"),
            RES("05_cleo/global/WARNINGS_prior_floor.tsv")]
    if ENTRY != "matrices":                      # no module 04 with entry_point matrices
        data.append(RES("04_prior/global/prior_network.data.tsv.gz"))
    if "real" in ARMS:
        data.append(RES("05_cleo/global/prior/real/prior_edges.tsv"))
    data += [f for f in network_summary_targets() if "/global/" in f]
    ins["data"] = rep_declared(data)
    # this run's module 13 figures ([] unless figures + summary on); with reports.results_root nothing is declared and
    # the figures are read from <results_root>/13_figures/summary/ when the finished run has them
    ins["figures"] = [] if REP_ROOT else figures_targets()
    return ins


rule report_run:
    """Landing page: links to every report; input and QC summary (from the logs), metacells per sample, selected
    features, the prior by source, hyperparameters (with the module 13 tuning figures when made), every network's size,
    PageRank top nodes, the module 13 summary figures, the coded warnings / errors of the logs, software versions and
    the key settings. Read-only."""
    input:
        unpack(run_report_inputs),
    output:
        RES("10_reports/index.html"),
    params:
        rep=rep_params(),
        qc=rep_qc_params(),
        config=dict(config),
    conda:
        "../envs/scanpy.yaml"
    log:
        LOG("10_reports/report_run.log"),
    localrule: True
    script:
        f"{REP_DIR}/report_run.py"


rule reports_all:
    """Target: the reports only (run report + every sample and group report). With reports.results_root set it plans
    only the report jobs (nothing upstream, no figure jobs):  snakemake reports_all ..."""
    input:
        RES("10_reports/index.html"),
    localrule: True


def final_targets():
    if SELECTION_PAUSED and ENTRY == "raw":
        # cell-type selection is on but there is no clusters file yet. Build only up to the cluster PDF
        # and the template (01_preprocessing.smk prints what to do next); the run ends normally. Same command again
        # once preprocessing.celltype_selection.clusters_file exists.
        return input_checks() + [CLUSTER_PDF, CLUSTER_TEMPLATE]
    targets = input_checks() + cleo_targets()      # every prior arm of cleo.arms
    targets += network_summary_targets()           # module 12 ([] when network_summary.enabled is false)
    targets += figures_targets()                   # module 13 summary figures ([] when figures.enabled is false)
    if REPORTS_ON:
        targets.append(RES("10_reports/index.html"))
    return targets
