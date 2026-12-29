"""Rule report_run: the run report / landing page (results/10_reports/index.html), one self-contained HTML file.

Sections: how to read; the reports (links to every group and sample report); input and QC summary (the run summary's
log parser: every sample through every stage, flags); metacells per sample; selected features (05 selected_features.tsv);
the prior (05 prior/real/prior_edges.tsv by source; 04 prior_network.data.tsv.gz by method when present);
hyperparameters (chosen a per group and arm, lambda_F per group, lambda_R per sample; with the module 13 tuning figures
when made); networks (every group's calling_summary.tsv); PageRank top nodes of the group networks; module 13 summary
figures; warnings and errors of the logs (+ 05 WARNINGS_prior_floor.tsv); software versions; key settings and the
full config. Optional inputs that are missing show as a "not produced in this run" note.
"""
import os
import platform
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import report_lib as R  # noqa: E402

import pandas as pd  # noqa: E402
import yaml  # noqa: E402

E = R.E

TUNING = R.TUNING
FIG_ENABLE = R.FIG_ENABLE

KEY_SETTINGS = [
    ("run_name",), ("entry_point",), ("organism",), ("seed",), ("cleo", "group_by"), ("cleo", "arms", "priors"),
    ("cleo", "arms", "single_sample"), ("cleo", "calling", "mode"), ("cleo", "calling", "network_fdr"),
    ("cleo", "calling", "n_perm"), ("cleo", "calling", "pagerank_damping"), ("cleo", "calibration", "a_grid"),
    ("cleo", "calibration", "choice_rule"), ("cleo", "calibration", "safety_mode"), ("cleo", "calibration", "safety_margin"),
    ("cleo", "k_fold"), ("cleo", "consensus_min_samples"), ("features", "max_features"), ("features", "n_hvg"),
    ("features", "hvp_top_percent"), ("features", "n_targets"), ("features", "force_include"), ("prior", "source"),
    ("prior", "tissue_preset"), ("prior", "drop_methods"), ("metacells", "requested_metacells"), ("network_summary", "enabled"),
    ("figures", "enabled"), ("reports", "results_root"),
]


def get(d, keys):
    for k in keys:
        if not isinstance(d, dict) or k not in d:
            return "(not set)"
        d = d[k]
    return d


def cleo_version(code_dir):
    p = os.path.join(code_dir, "CITATION.cff")
    try:
        m = re.search(r'^version:\s*"?([^"\n]+)"?', open(p).read(), re.M)
        return m.group(1).strip() if m else "unknown"
    except OSError:
        return "unknown"


def env_pins(code_dir):
    """Pinned packages of every rule environment (workflow/envs/*.yaml), as written there."""
    rows = []
    d = os.path.join(code_dir, "workflow", "envs")
    for f in sorted(os.listdir(d)) if os.path.isdir(d) else []:
        if not f.endswith(".yaml"):
            continue
        try:
            y = yaml.safe_load(open(os.path.join(d, f))) or {}
        except yaml.YAMLError:
            continue
        deps = [x for x in (y.get("dependencies") or []) if isinstance(x, str)]
        key = [x for x in deps if re.match(r"^(python|r-base|snakemake|pandas|numpy|scanpy|anndata|mudata|seacells|"
                                           r"r-rags2ridges|bioconductor-archr|r-archr|macs2|cellbender|scvi-tools|"
                                           r"matplotlib|pyyaml|r-data.table|r-igraph|leidenalg|python-igraph)[=<>]", x)]
        rows.append(dict(environment=f, pins=", ".join(key) if key else "(see the file)", n=len(deps)))
    return pd.DataFrame(rows)


def reports_section(p):
    gl = []
    for g in p["groups"]:
        s = p["samples_in_group"][g]
        gl.append(dict(group=R.link(["group", g, f"{g}_report.html"], g), samples=", ".join(
            R.link(["sample", x, f"{x}_report.html"], x) for x in s), n=len(s), fit="fused" if len(s) > 1 else "single sample"))
    h = ['<div class="scroll"><table><thead><tr><th class="l">group report</th><th class="l">sample reports</th>'
         '<th>samples</th><th class="l">fit</th></tr></thead><tbody>']
    h += [f'<tr><td class="l">{r["group"]}</td><td class="l">{r["samples"]}</td><td>{r["n"]}</td><td class="l">{r["fit"]}</td></tr>'
          for r in gl]
    h.append("</tbody></table></div>")
    lv = "; ".join(f"{E(k)}: {E(', '.join(v))}" for k, v in p["levels"].items())
    return f"<p>Grouping levels (<code>cleo.group_by</code>): {lv}. A group that has the same samples as a group of an " \
           "earlier level is fitted once.</p>" + "".join(h)


def qc_section(qc):
    import run_summary as RS
    import run_summary_html as H

    note = R.logs_note(qc)
    if note:
        return note, None
    data = RS.collect(qc)
    RS.make_flags(data, qc["flags"])
    if not R.stage_logs_found(data):
        return R.missing("the QC trace (module 01-03 logs)", R.NO_STAGE_LOGS), data
    out = ["<p>Every sample through every stage, read from the rule logs with the same parser as the run summary page "
           "(<code>results/10_reports/run_summary/run_summary.html</code>, target <code>run_summary_all</code>, which "
           "also has charts and the dataset section). Hover a column header for its definition.</p>", H.trace_table(data)]
    flagged = [r for r in data["rows"] if r["flags"]]
    if flagged or data["dataset_flags"]:
        out.append("<h3>What to look at</h3><p>Flags from the thresholds in <code>run_summary.flags</code>; a flag is a "
                   "prompt to look, not a verdict.</p><ul class='flags'>")
        out += [f"<li><b>{E(r['sample'])}</b>: {E(', '.join(r['flags']))}</li>" for r in flagged]
        out += [f"<li><b>dataset</b>: {E(f)}</li>" for f in data["dataset_flags"]]
        out.append("</ul>")
    else:
        out.append("<p>Nothing flagged with the current thresholds (<code>run_summary.flags</code>).</p>")
    return "".join(out), data


def metacells_section(rd, p, data):
    rows = []
    for s in p["samples"]:
        mc, source = None, ""
        if data is not None:
            r = next((x for x in data["rows"] if x["sample"] == s), {})
            if r.get("mc_final") is not None:
                mc, source = r["mc_final"], "logs (mc_build_multiome)"
        if mc is None:
            for g in p["groups_of_sample"][s]:
                for arm in p["arms"]:
                    rel = f"05_cleo/group/{g}/{arm}/sample_network/{s}/network_summary.tsv"
                    d = rd.table(rel)
                    if d is not None and len(d) and "n_metacells" in d.columns:
                        mc, source = d["n_metacells"].iloc[0], f"05 {rel.split('/', 1)[1]}"
                        break
                if mc is not None:
                    break
        rows.append(dict(sample=R.link(["sample", s, f"{s}_report.html"], s),
                         groups=E(" / ".join(p["groups_of_sample"][s])), metacells=R.fmt(mc) if mc is not None else
                         '<span class="na">not available</span>', source=E(source)))
    h = ['<div class="scroll"><table><thead><tr><th class="l">sample</th><th class="l">groups</th><th>metacells</th>'
         '<th class="l">source</th></tr></thead><tbody>']
    h += [f'<tr><td class="l">{r["sample"]}</td><td class="l">{r["groups"]}</td><td>{r["metacells"]}</td>'
          f'<td class="l">{r["source"]}</td></tr>' for r in rows]
    h.append("</tbody></table></div>")
    return ("<p>Metacells per sample that the networks are fitted on (after the ATAC minimum of module 02). Cells per "
            "metacell are in each sample report.</p>" + "".join(h))


def features_section(rd):
    rel = "05_cleo/global/features/selected_features.tsv"
    f = rd.table(rel, cols=("feature", "type"), required=True)
    n = f["type"].value_counts()
    t = [(f"{len(f):,}", "network features")] + [(f"{int(n.get(k, 0)):,}", lab) for k, lab in
                                                 (("TF", "TFs"), ("HVG", "variable genes (HVG)"), ("Enhancer", "enhancers"))]
    out = R.tiles(t)
    if "forced" in f.columns:
        forced = f[f["forced"].astype(str).str.upper() == "TRUE"]["feature"].tolist()
        if forced:
            out += f"<p>Forced features (<code>features.force_include</code>): {E(', '.join(map(str, forced)))}.</p>"
    cols = [c for c in ("order", "feature", "type", "is_target", "forced", "combined", "n_enhancers", "n_targets", "chr",
                        "start0", "end") if c in f.columns]
    out += ("<p>The features of every network of the run, in matrix column order (module 05 selection: TFs, target "
            "genes and their candidate enhancers).</p>"
            f"<details><summary>All {len(f):,} features</summary>"
            + R.table(f, cols, {"combined": "module 03 score", "n_enhancers": "enhancers", "n_targets": "targets",
                                "start0": "start (0-based)"}, left=("feature", "type", "chr")) + "</details>")
    return out + R.src(rel), f


def prior_section(rd, p, feats):
    if "real" not in p["arms"]:
        return "<p>No real-prior arm in this run (<code>cleo.arms.priors</code>): every network is data-only.</p>"
    rel = "05_cleo/global/prior/real/prior_edges.tsv"
    d = rd.table(rel, cols=("node_1", "node_2", "sources"), required=True)
    src = d["sources"].fillna("").astype(str).str.split(",")
    each = src.explode().str.strip()
    each = each[each != ""].value_counts().rename_axis("source").reset_index(name="pairs")
    combo = d["sources"].fillna("").astype(str).value_counts().rename_axis("sources").reset_index(name="pairs")
    typ = dict(zip(feats["feature"], feats["type"]))
    kinds = pd.Series([" - ".join(sorted([str(typ.get(a, "?")), str(typ.get(b, "?"))])) for a, b in zip(d["node_1"], d["node_2"])])
    kinds = kinds.value_counts().rename_axis("node types").reset_index(name="pairs")
    out = R.tiles([(f"{len(d):,}", "prior pairs among the network features"),
                   (f"{int((src.str.len() > 1).sum()):,}", "pairs with more than one source")])
    out += ("<p>The prior among the selected features (the pairs the real-prior arm can favour). A pair can have several "
            "sources, so the per-source counts add up to more than the number of pairs.</p>"
            "<h3>Pairs by source</h3>" + R.table(each, left=("source",))
            + "<h3>Pairs by source combination</h3>" + R.table(combo, left=("sources",))
            + "<h3>Pairs by node types</h3>" + R.table(kinds, left=("node types",)) + R.src(rel))
    rel4 = "04_prior/global/prior_network.data.tsv.gz"
    d4 = rd.table(rel4)
    if d4 is not None and "method" in d4.columns:
        m = d4["method"].value_counts().rename_axis("method").reset_index(name="rows")
        out += ("<h3>Module 04 prior on the variable genes and peaks (before module 05's selection)</h3>"
                + R.table(m, left=("method",)) + R.src(rel4))
    elif d4 is None:
        out += R.missing("the module 04 prior table on the variable features", "Run module 04 (<code>prior_all</code>) or "
                         "point <code>reports.results_root</code> at a run that has <code>04_prior/</code>.")
    return out


fig_base = R.fig_base


def figs(p, folder, title, page_dir):
    return R.figs(p, folder, title, page_dir)


def hyper_section(rd, p, page_dir):
    rows, lam = [], []
    for g in p["groups"]:
        s = p["samples_in_group"][g]
        for arm in p["arms"]:
            d = f"05_cleo/group/{g}/{arm}"
            ps = rd.yaml(f"{d}/calibration/prior_strength.yaml", keys=("a",), required=True)
            lf = None
            if len(s) > 1:
                cv = rd.table(f"{d}/fusion/fusion_cv.tsv", cols=("lambda_fusion",), required=True)
                lf = cv["lambda_fusion"].iloc[0] if len(cv) else None
            rows.append(dict(group=g, arm=arm, n=len(s), a=ps.get("a"), lambda_fusion=lf))
            for x in s:
                rr = rd.table(f"{d}/ridge/{x}.ridge.tsv", cols=("lambda_min",), required=True)
                lam.append(dict(sample=x, group=g, arm=arm, lambda_min=rr["lambda_min"].iloc[0] if len(rr) else None))
    t1 = pd.DataFrame(rows)
    w1 = t1.pivot(index=["group", "n"], columns="arm", values=["a", "lambda_fusion"])
    w1 = w1[[(k, a) for k in ("a", "lambda_fusion") for a in p["arms"] if (k, a) in w1.columns]]
    w1.columns = [f"{'a' if k == 'a' else 'lambda_F'} ({arm})" for k, arm in w1.columns]
    w1 = w1.reset_index()
    w1["group"] = pd.Categorical(w1["group"], categories=p["groups"], ordered=True)
    w1 = w1.sort_values("group")
    w1["group"] = w1["group"].astype(str)
    lf_cols = [c for c in w1.columns if c.startswith("lambda_F")]
    if not len(p["fused_groups"]):
        w1 = w1.drop(columns=lf_cols)
    out = ("<p><b>a</b> = prior strength chosen per group (0 = data only); <b>lambda_F</b> = fusion penalty (fused "
           "groups; NA for one-sample groups); <b>lambda_R</b> = ridge penalty per sample (lambda_min). Details and the "
           "safe a values are in each group report.</p>"
           + R.table(w1, labels={"n": "samples"}, left=("group",))
           + R.src("05_cleo/group/<group>/<arm>/calibration/prior_strength.yaml", "05_cleo/group/<group>/<arm>/fusion/fusion_cv.tsv"))
    t2 = pd.DataFrame(lam).drop_duplicates(["sample", "group", "arm"])
    w2 = t2.pivot(index=["sample", "group"], columns="arm", values="lambda_min").reset_index()
    w2 = w2[["sample", "group"] + [a for a in p["arms"] if a in w2.columns]]
    out += ("<h3>lambda_R per sample</h3>" + R.table(w2, labels={a: f"lambda_R ({a})" for a in p["arms"]}, left=("sample", "group"))
            + R.src("05_cleo/group/<group>/<arm>/ridge/<sample>.ridge.tsv"))
    blocks = []
    for folder, title in TUNING:
        blocks += figs(p, folder, title, page_dir)
    out += "<h3>Tuning figures (module 13)</h3>"
    out += "".join(blocks) if blocks else R.missing("the tuning figures (module 13 summary figures)", FIG_ENABLE)
    return out


def networks_section(rd, p):
    parts, prs = [], []
    for arm in p["arms"]:
        for call in p["calls"]:
            frames = []
            for g in p["groups"]:
                rel = f"05_cleo/group/{g}/{arm}/called/{call}/calling_summary.tsv"
                cs = rd.table(rel, cols=("network", "n_called"), required=True)
                frames.append(cs.assign(group=g) if "group" not in cs.columns else cs)
                pr = rd.table(f"05_cleo/group/{g}/{arm}/called/{call}/pagerank_all.tsv.gz",
                              cols=("network", "node", "node_type", "pagerank"), required=True)
                prs.append((arm, call, g, pr))
            cs = pd.concat(frames, ignore_index=True)
            if "status" not in cs.columns:
                cs["status"] = "ok"
            cs["_k"] = [(p["groups"].index(g) if g in p["groups"] else len(p["groups"]), R.network_sort_key(n))
                        for g, n in zip(cs["group"], cs["network"])]
            cs = cs.sort_values("_k", kind="mergesort").drop(columns="_k")
            parts.append(f"<h3>Prior arm {E(arm)}, call {E(call)}</h3>"
                         + R.calls_table(cs, with_types=False, arm=arm, extra_left=("group",), sort=False)
                         + R.src(f"05_cleo/group/<group>/{arm}/called/{call}/calling_summary.tsv"))
    intro = ("<p>Every network of the run at the call's network FDR (<code>cleo.calling.network_fdr</code>). "
             "<b>edges</b> = called pairs; <b>cut-off |pcor|</b> = the weakest called partial correlation; "
             "<b>prior-supported</b> = called edges that are prior pairs of the arm. Edge types, the fusion and prior "
             "effects and the edge overlap between samples are in the group reports.</p>")
    return intro + "".join(parts), prs


def pagerank_section(p, prs):
    out = [f"<p>Top {p['top_n']} PageRank nodes of each group's group-level network (the fused average, or a one-sample "
           "group's ridge network), one column per group; every network is in the group reports. TFs bold blue, "
           "enhancers grey.</p>"]
    for arm in p["arms"]:
        for call in p["calls"]:
            cols, heads = [], []
            for a, c, g, pr in prs:
                if (a, c) != (arm, call):
                    continue
                nets = [n for n in pr["network"].unique() if n == "average" or str(n).startswith("ridge_")]
                if not nets:
                    continue
                d = pr[pr["network"] == nets[0]].sort_values("pagerank", ascending=False, kind="mergesort").head(p["top_n"])
                cols.append([R.node_html(x, t) for x, t in zip(d["node"], d["node_type"])])
                heads.append(f"{g} ({R.network_label(nets[0])})")
            if not cols:
                continue
            h = ['<div class="scroll"><table><thead><tr><th>rank</th>'] + [f'<th class="l">{E(x)}</th>' for x in heads]
            h.append("</tr></thead><tbody>")
            for i in range(p["top_n"]):
                h.append(f"<tr><td>{i + 1}</td>" + "".join(f'<td class="l">{c[i] if i < len(c) else ""}</td>' for c in cols) + "</tr>")
            h.append("</tbody></table></div>")
            out.append(f"<h3>Prior arm {E(arm)}, call {E(call)}</h3>" + "".join(h)
                       + R.src(f"05_cleo/group/<group>/{arm}/called/{call}/pagerank_all.tsv.gz"))
    return "".join(out)


def figures_section(p, page_dir):
    base = fig_base(p)
    if base is None:
        return R.missing("the module 13 summary figures", FIG_ENABLE)
    tuning = {f for f, _ in TUNING} | {"tuning_lambda_fusion_trace"}
    out = []
    for folder in sorted(os.listdir(base)) if os.path.isdir(base) else []:
        if folder in tuning or not os.path.isdir(os.path.join(base, folder)):
            continue
        blocks = figs(p, folder, folder, page_dir)
        if blocks:
            out.append(f"<h3>{E(folder)}</h3>" + "".join(blocks))
    if not out:
        return R.missing("module 13 figures other than the tuning plots", "The figure folders hold no PNG; see "
                         "<code>figures.summary</code> in docs/FIGURES.md.")
    return ("<p>The summary figures of module 13 (<code>results/13_figures/summary/</code>; each folder also has the "
            "figure as PDF / SVG and the plotted values as TSV). The tuning figures are under Hyperparameters.</p>" + "".join(out))


def warnings_section(rd, data):
    import run_summary_html as H
    out = []
    if data is None:
        out.append(R.missing("the run's logs", "The coded warnings and errors are read from the rule logs."))
    else:
        out.append(H.warnings_section(data))
    rel = "05_cleo/global/WARNINGS_prior_floor.tsv"
    w = rd.table(rel)
    if w is None:
        out.append(R.missing("the prior floor warning list (module 05)", "It is written by every module 05 run."))
    elif len(w):
        out.append(f"<h3>Networks not built (prior floor, CLEO-W561): {len(w)}</h3>"
                   + R.table(w, [c for c in ("network_type", "group", "prior_arm", "sample", "network", "status", "message")
                                 if c in w.columns], left=("network_type", "group", "prior_arm", "sample", "network", "status", "message"))
                   + R.src(rel))
    else:
        out.append("<p>Every network was built: no network hit the prior floor (CLEO-W561; "
                   f"<code>{E(rel)}</code> has no rows).</p>")
    return "".join(out)


def software_section(p):
    rs_version = "unknown"
    try:
        import run_summary as RS
        rs_version = RS.code_version(p["code_dir"])
    except Exception:  # noqa: BLE001  (git missing: shown as unknown)
        pass
    pairs = [("Cleo version", E(cleo_version(p["code_dir"]))), ("code commit (git, when available)", E(rs_version)),
             ("Snakemake", E(p["snakemake_version"])), ("Python of the report job", E(platform.python_version())),
             ("pandas of the report job", E(pd.__version__))]
    out = R.kv_table(pairs)
    pins = env_pins(p["code_dir"])
    if len(pins):
        out += ("<h3>Rule environments (pinned versions, <code>workflow/envs/</code>)</h3><p>The versions each rule "
                "environment pins (main packages; the full list is in the file). With <code>--use-conda</code> these are "
                "the versions that ran.</p>" + R.table(pins, ["environment", "pins", "n"], {"n": "packages"}, left=("environment", "pins")))
    return out


def settings_section(cfg):
    pairs = [(".".join(k), "<code>" + E(yaml.safe_dump(get(cfg, k), default_flow_style=True, width=200).strip()
                                        .removesuffix("...").strip()) + "</code>") for k in KEY_SETTINGS]
    full = yaml.safe_dump(cfg, sort_keys=False, width=110, allow_unicode=True)
    return (R.kv_table(pairs) + "<h3>Full config of this run</h3><details><summary>config (as Snakemake read it, with the "
            f"schema defaults)</summary><pre>{E(full)}</pre></details>")


HOW = """<p>This is the landing page of one Cleo run. Every number on it was copied from a table the pipeline wrote
(each section names its source file; nothing is refitted). Start with <b>Input and QC</b> (did every sample get through
every stage?), then <b>Selected features</b> and <b>The prior</b> (what the networks are built on), <b>Hyperparameters</b>
(the penalties chosen by cross-validation and the prior strength chosen by the calibration rule) and <b>Networks</b>
(how many edges each network has at the network FDR). Each group report goes deeper: edge types, the 2 x 2 arms, the
fusion effect per donor, the prior effect, the edge overlap between samples, PageRank and modules. Each sample report has that sample's QC,
metacells and variable features.</p>
<ul><li><b>Not produced in this run</b> boxes mark optional parts that were switched off or not run, with the setting
that turns them on.</li>
<li>Counts are descriptive. With few donors per group, read differences between groups through per-donor agreement
(fusion effect, edge overlap between samples, consensus) rather than as tests.</li>
<li>Network names: <code>single_&lt;sample&gt;</code> one sample alone; <code>fused_&lt;sample&gt;</code> that sample in
the fused group fit; <code>average</code> the mean of the fused partial correlations; <code>consensus</code> edges called
with the same sign in enough fused members; <code>ridge_&lt;sample&gt;</code> a one-sample group.</li>
<li>Prior arms: <code>real</code> = fitted with the prior; <code>identity</code> = data only (a = 0).</li>
<li>Coded warnings (CLEO-W...) and errors (CLEO-E...) are explained in <code>docs/ERRORS.md</code>; this page is
explained in <code>docs/REPORTS.md</code>.</li></ul>"""


def main(snakemake):
    log = R.start(snakemake)
    p = snakemake.params.rep
    R.set_sample_labels(p.get("sample_labels"))
    qc = snakemake.params.qc
    cfg = snakemake.params.config
    rd = R.Reader(p["root"], log)
    req = ["05_cleo/global/features/selected_features.tsv"] + (["05_cleo/global/prior/real/prior_edges.tsv"] if "real" in p["arms"] else [])
    rd.require(req, "run report")
    missing_reports = [f for f in list(snakemake.input.samples) + list(snakemake.input.groups) if not os.path.isfile(f)]
    if missing_reports:
        R.cleo_fail("E015", f"run report: sample / group reports missing: {missing_reports[:3]}")

    page_dir = os.path.dirname(os.path.abspath(snakemake.output[0]))
    qc_html, data = qc_section(qc)
    feat_html, feats = features_section(rd)
    net_html, prs = networks_section(rd, p)
    ns_note = "" if p["ns_on"] or p["root_is_override"] else R.missing(
        "module 12 (network summary: value of the prior and of fusion, modules, feature summaries)",
        "Set <code>network_summary.enabled: true</code>; the group reports then show its tables.")
    sections = [("how", "How to read this report", HOW), ("reports", "Group and sample reports", reports_section(p)),
                ("qc", "Input and QC summary", f"<p>Entry point <code>{E(p['entry'])}</code>.</p>" + qc_html),
                ("metacells", "Metacells per sample", metacells_section(rd, p, data)),
                ("features", "Selected features", feat_html), ("prior", "The prior", prior_section(rd, p, feats)),
                ("hyper", "Hyperparameters", hyper_section(rd, p, page_dir)), ("networks", "Networks", ns_note + net_html),
                ("pagerank", "PageRank top nodes", pagerank_section(p, prs)),
                ("figures", "Summary figures (module 13)", figures_section(p, page_dir)),
                ("warnings", "Warnings and errors in the logs", warnings_section(rd, data)),
                ("software", "Software versions", software_section(p)), ("settings", "Key settings", settings_section(cfg))]
    n_groups, n_samples = len(p["groups"]), len(p["samples"])
    sub = (f"{n_samples} samples, {n_groups} groups &middot; prior arms {E(', '.join(p['arms']))} &middot; call "
           f"{E(', '.join(p['calls']))} &middot; results root <code>{E(p['root'])}</code>")
    R.write(snakemake.output[0], R.page(f"Cleo run report: {p['run_name']}", sub, sections, rd))
    log.counts("files read", n=len(set(rd.used)))
    log.counts("optional files not found (shown as notes)", n=len(set(rd.missing)))
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
