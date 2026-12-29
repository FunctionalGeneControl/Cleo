"""Rule report_sample: one self-contained HTML page per sample (results/10_reports/sample/<sample>/<sample>_report.html).

Sections: the sample (metadata, groups); QC, cells kept at each step (from the logs, with the run summary's parser);
RNA QC part 1 metrics (01 qc_metrics.tsv); metacells (02 metacell_assignments.tsv: cells per metacell); variable genes
and peaks (03 gene_ranks.tsv / peak_ranks.tsv); the sample's networks in every group, prior arm and call (05
calling_summary.tsv, required). Optional tables that are missing show as a note. Nothing is recomputed except counts and
quantiles of the saved tables (e.g. cells per metacell = rows per SEACell of metacell_assignments.tsv).
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import report_lib as R  # noqa: E402

E = R.E


def qc_section(sample, qc):
    import run_summary as RS
    import run_summary_html as H

    note = R.logs_note(qc)
    if note:
        return note, None
    data = RS.collect(qc)
    RS.make_flags(data, qc["flags"])
    if not R.stage_logs_found(data):
        return R.missing("the QC trace (module 01-03 logs)", R.NO_STAGE_LOGS), None
    row = next((r for r in data["rows"] if r["sample"] == sample), None)
    if row is None:
        return R.missing("this sample in the logs", "No log names this sample."), None
    gstate = {x["key"]: x["status"] for x in data["stages"] if x["sample"] == "(all samples)"}
    pairs = []
    for grp, head, key, need, f, tip in H.COLUMNS:
        state = row["_state"].get(key, gstate.get(key))
        label = f"{grp}: {head.replace('<br>', ' ').replace('&rarr;', '->')}"
        if all(row.get(x) is not None for x in need):
            try:
                val = f(row)
            except (TypeError, ValueError, KeyError):
                val = '<span class="na">not available</span>'
        else:
            short = "not run yet" if state in (None, "not run yet") else state
            val = f'<span class="off">{E(str(short))}</span>'
        pairs.append((label, val))
    body = ["<p>Cells kept at each step, read from the rule logs with the same parser as the run summary page "
            "(<code>results/10_reports/run_summary/</code>). <i>off</i> / <i>not used</i> = switched off or not part "
            "of this entry point.</p>", R.kv_table(pairs)]
    if row["flags"]:
        body.append("<p>Flags (thresholds <code>run_summary.flags</code>; a prompt to look, not a verdict):</p><ul class='flags'>"
                    + "".join(f"<li>{E(x)}</li>" for x in row["flags"]) + "</ul>")
    ws = [w for w in data["warnings"] if w["sample"] == sample]
    if ws:
        body.append("<h3>Coded warnings and errors in this sample's logs</h3><ul>" + "".join(
            f"<li><b>CLEO-{E(w['code'])}</b> <code>{E(w['rule'])}</code>: {E(w['message'])}</li>" for w in ws) + "</ul>")
    return "".join(body), row


def metacell_section(rd, sample, entry):
    rel = f"02_metacells/sample/{sample}/{sample}.metacell_assignments.tsv"
    if entry == "h5mu_metacell":
        return "<p>The metacells were given as input (no SEACells step).</p>"
    df = rd.table(rel, cols=("SEACell",))
    if df is None:
        return R.missing("the metacell assignments (module 02)", "Run module 02 (<code>metacells_all</code>) or point "
                         "<code>reports.results_root</code> at a run that has <code>02_metacells/</code>.")
    sizes = df.groupby("SEACell").size()
    q = sizes.quantile([0, 0.25, 0.5, 0.75, 1.0])
    out = R.tiles([(f"{len(sizes):,}", "metacells"), (f"{len(df):,}", "cells assigned"),
                   (R.fmt(q[0.5]), "median cells per metacell")])
    out += R.kv_table([("cells per metacell: min", R.fmt(q[0.0])), ("25th percentile", R.fmt(q[0.25])),
                       ("median", R.fmt(q[0.5])), ("75th percentile", R.fmt(q[0.75])), ("max", R.fmt(q[1.0]))])
    out += ("<p>Metacells kept for the networks may be fewer: metacells with too little ATAC are dropped in module 02 "
            "(see the QC table above and the sample's networks below, column metacells).</p>")
    return out + R.src(rel)


def ranks_section(rd, sample, what, label):
    rel = f"03_features/sample/{sample}/{sample}.{what}_ranks.tsv"
    df = rd.table(rel, cols=("feature", "passed_detection", "percentile", "selected_in_sample"))
    if df is None:
        return R.missing(f"the {label} ranking (module 03)", "Run module 03 (<code>features_all</code>).")
    det = df["passed_detection"].astype(str).str.upper().eq("TRUE")
    sel = df["selected_in_sample"].astype(str).str.upper().eq("TRUE")
    top = df[sel].sort_values("percentile", ascending=False, kind="mergesort")
    out = R.tiles([(f"{len(df):,}", f"{label}s ranked"), (f"{int(det.sum()):,}", "passed detection"),
                   (f"{int(sel.sum()):,}", f"in this sample's own top list")])
    cols = [c for c in ("feature", "pct_detected", "mean", "variance_standardized", "percentile") if c in df.columns]
    out += f"<details><summary>The sample's own top list ({int(sel.sum()):,} {label}s, by percentile)</summary>"
    out += R.table(top, cols, {"pct_detected": "fraction of metacells detected", "variance_standardized":
                               "standardised variance"}, left=("feature",), max_rows=200) + "</details>"
    return out + R.src(rel)


def networks_section(rd, sample, p):
    parts = []
    for g in p["groups_of_sample"][sample]:
        for arm in p["arms"]:
            for call in p["calls"]:
                rel = f"05_cleo/group/{g}/{arm}/called/{call}/calling_summary.tsv"
                cs = rd.table(rel, cols=("network", "n_called"), required=True)
                mine = cs[cs["network"].astype(str).isin([f"single_{sample}", f"fused_{sample}", f"ridge_{sample}"])]
                if not len(mine):
                    continue
                parts.append(f"<h3>Group {E(g)}, prior arm {E(arm)}, call {E(call)}</h3>"
                             + R.calls_table(mine, with_types=False, arm=arm) + R.src(rel))
                sn = f"05_cleo/group/{g}/{arm}/sample_network/{sample}/network_summary.tsv"
                d = rd.table(sn)
                if d is not None and len(d):
                    parts.append(R.table(d, [c for c in ("network", "mode", "n_metacells", "n_features", "n_pairs",
                                                         "n_prior_pairs", "lambda", "a") if c in d.columns],
                                         {"lambda": "lambda (ridge)", "a": "a (prior strength)"}, left=("network", "mode"))
                                 + R.src(sn))
    if not parts:
        return "<p>This sample is in no called network of the run.</p>"
    links = " ".join(R.link(["..", "..", "group", g, f"{g}_report.html"], g) for g in p["groups_of_sample"][sample])
    return (f"<p>Every network this sample is part of (group reports: {links}). Single-sample networks are fitted on this "
            "sample alone; fused networks share information with the other samples of the group.</p>" + "".join(parts))


def main(snakemake):
    log = R.start(snakemake)
    p = snakemake.params.rep
    R.set_sample_labels(p.get("sample_labels"))
    qc = snakemake.params.qc
    meta = snakemake.params.meta
    sample = snakemake.wildcards.sample
    rd = R.Reader(p["root"], log)

    groups = p["groups_of_sample"][sample]
    req = [f"05_cleo/group/{g}/{a}/called/{c}/calling_summary.tsv" for g in groups for a in p["arms"] for c in p["calls"]]
    rd.require(req, f"sample report {sample}")

    head = R.kv_table([(k, R.fmt(v)) for k, v in meta.items()]
                      + [("groups", ", ".join(R.link(["..", "..", "group", g, f"{g}_report.html"], g) for g in groups))])
    qc_html, _ = qc_section(sample, qc)
    if p["entry"] == "raw":
        rel = f"01_preprocessing/sample/{sample}/rna/{sample}.qc_metrics.tsv"
        m = rd.table(rel)
        qcm = (R.kv_table([(c, R.fmt(m.iloc[0][c])) for c in m.columns]) + R.src(rel)) if m is not None and len(m) else \
            R.missing("the RNA QC part 1 metrics (module 01)", "Run module 01 (<code>rna_qc1_all</code>).")
    else:
        qcm = f"<p>Entry point <code>{E(p['entry'])}</code>: Cleo's RNA QC was not run (the input was already QC'd).</p>"
    how = ("<p>This page describes one sample. <b>QC</b> follows its cells through each step; <b>Metacells</b> shows how "
           "many cells were pooled into each metacell (the unit the networks are fitted on); <b>Variable genes and "
           "peaks</b> shows module 03's ranking in this sample (the run's features are chosen across samples, see the run "
           "report); <b>Networks</b> lists every called network that includes this sample. Numbers are copied from the "
           "pipeline's tables; hover a column header for its meaning.</p>"
           f"<p>{R.link(['..', '..', 'index.html'], 'Back to the run report')}</p>")
    sections = [("how", "How to read this report", how), ("sample", "The sample", head), ("qc", "QC: cells kept at each step", qc_html),
                ("qc1", "RNA QC part 1 metrics", qcm), ("metacells", "Metacells", metacell_section(rd, sample, p["entry"])),
                ("features", "Variable genes and peaks (module 03)",
                 "<h3>Genes</h3>" + ranks_section(rd, sample, "gene", "gene") + "<h3>Peaks</h3>" + ranks_section(rd, sample, "peak", "peak")),
                ("networks", "Networks of this sample (module 05)", networks_section(rd, sample, p))]
    sub = (f"Run <code>{E(p['run_name'])}</code> &middot; sample <b>{E(R.sname(sample))}</b> &middot; results root "
           f"<code>{E(p['root'])}</code>")
    R.write(snakemake.output[0], R.page(f"Cleo sample report: {R.sname(sample)}", sub, sections, rd))
    log.counts("files read", n=len(set(rd.used)))
    log.counts("optional files not found (shown as notes)", n=len(set(rd.missing)))
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
