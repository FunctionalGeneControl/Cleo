# ═══════════════════════════════════════════════════════════════════════════
#  10 RUN SUMMARY — one page that traces every sample through every stage run so far
#  results/10_reports/run_summary/run_summary.html   (self-contained: inline CSS + SVG, readable offline)
#  results/10_reports/run_summary/run_summary.tsv    one row per sample (the numbers in the page)
#  results/10_reports/run_summary/run_summary_stages.tsv   one row per sample x stage: status of its log
#  Names (CONVENTIONS §1 + §3): the job rule has the module-10 prefix (report_run_summary); the target
#  keeps the stage-target form <stage>_all used by every other target (features_all, prior_all, ...), which carry
#  no module prefix.
#  Built ONLY from the logs (and 3 small tables) the pipeline already writes.
#
#  Why the rule has NO input (design): the summary must run after ANY stage and must never make Snakemake
#  plan an upstream job. Declaring upstream logs/results as inputs would do exactly that (a missing file, or with
#  other rerun-triggers a changed param/code, makes the producing job part of the plan), and even existing-files-only
#  input functions keep their producers in the DAG. So the script scans the output tree itself (paths from the config
#  + metadata), and Snakemake sees a job with nothing upstream:
#      snakemake run_summary_all --forcerun report_run_summary   (plans report_run_summary + run_summary_all only)
#  --forcerun is needed to REFRESH it: with no input, an existing page is never out of date by itself (the profiles
#  use rerun-triggers mtime). Not part of the default target (rule all), so no existing job list changes.
# ═══════════════════════════════════════════════════════════════════════════

rule report_run_summary:
    """Run summary: per sample CellBender -> RNA QC -> SOLO -> selection; ATAC QC -> ArchR doublets (or ArchR's
    refusal); metacells (requested -> kept, SEACells iterations, cells per metacell, ATAC minimum drops, FRiP); module 03
    detection and own-top-list overlap; plain-language flags (thresholds: config run_summary.flags); dataset section
    (peaks, blacklist, widths, variable genes / peaks, ELS make-up, forced genes, Spearman); settings in the config vs
    the PARAM lines of the logs; the git commit of the code that made the summary. Missing stages show as 'not run yet'; an unreadable log as
    'not available' + a note. Never fails because of a log."""
    output:
        html=RES("10_reports/run_summary/run_summary.html"),
        tsv=RES("10_reports/run_summary/run_summary.tsv"),
        stages=RES("10_reports/run_summary/run_summary_stages.tsv"),
    params:
        run_name=config["run_name"],
        output_dir=OUTPUT_DIR,
        samples=SAMPLES,
        groups={s: " / ".join(groups_of(s)) for s in SAMPLES},   # every group of the sample (one per grouping level)
        entry=ENTRY,
        ambient_on=bool(config["preprocessing"]["ambient_rna_removal"]),
        sel_on=SEL_ON,
        sel_paused=SELECTION_PAUSED,
        config={k: config[k] for k in ("seed", "entry_point", "preprocessing", "archr", "peaks", "metacells", "features")},
        flags=config["run_summary"]["flags"],
        code_dir=os.path.dirname(workflow.basedir),
    conda:
        "../envs/scanpy.yaml"  # reused (already built for RNA QC); the script needs only the Python standard library
    log:
        LOG("10_reports/run_summary/report_run_summary.log"),   # the script skips this folder when it scans logs/
    localrule: True
    script:
        "../scripts/10_reports/run_summary.py"


rule run_summary_all:
    """Target: the run summary only. Refresh after any stage:  snakemake run_summary_all --forcerun report_run_summary"""
    input:
        rules.report_run_summary.output.html,
    localrule: True
