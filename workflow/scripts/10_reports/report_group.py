"""Rule report_group: one self-contained HTML page per group (results/10_reports/group/<group>/<group>_report.html).

Sections (every number read from module 05 / 12 tables; nothing refitted):
  the group (samples, fit, levels); hyperparameters (chosen a per prior arm from prior_strength.yaml, lambda_R per
  sample from ridge/<sample>.ridge.tsv, lambda_F from fusion/fusion_cv.tsv); networks per arm and call (calling_summary.tsv:
  edges, cut-off, prior-supported edges, edge classes and types); the 2 x 2 arms (comparison/arms_summary.tsv); fusion
  effect per donor (module 12 value_of_fusion/summary.tsv, else module 05 comparison/fusion_effect.tsv); prior effect
  (module 12 value_of_prior/summary.tsv and prior_effect_sample/<sample>/summary.tsv); edge overlap
  between samples (network/replication.tsv); PageRank top nodes (called/<call>/pagerank_all.tsv.gz); network modules (module 12
  communities). Required: the files of rep_network_files() in 10_reports.smk (CLEO-E015).
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import report_lib as R  # noqa: E402

E = R.E


def hyper_section(rd, g, p, samples):
    rows, lam = [], []
    for arm in p["arms"]:
        d = f"05_cleo/group/{g}/{arm}"
        ps = rd.yaml(f"{d}/calibration/prior_strength.yaml", keys=("a",), required=True)
        lf = None
        if len(samples) > 1:
            cv = rd.table(f"{d}/fusion/fusion_cv.tsv", cols=("lambda_fusion",), required=True)
            lf = cv["lambda_fusion"].iloc[0] if len(cv) else None
        rows.append(dict(arm=arm, a=ps.get("a"), target_type=ps.get("target_type"), choice_rule=ps.get("choice_rule"),
                         safe_a=R.clean_number_list(ps.get("safe_a")) if ps.get("safe_a") is not None else None,
                         safety_mode=ps.get("safety_mode"), builtin=ps.get("builtin_prior_pcor_max"),
                         edge_cut=ps.get("edge_cut_min"), lambda_fusion=lf))
        for s in samples:
            rr = rd.table(f"{d}/ridge/{s}.ridge.tsv", cols=("lambda_min",), required=True)
            lam.append(dict(arm=arm, sample=s, lambda_min=rr["lambda_min"].iloc[0] if len(rr) else None,
                            a=rr["a"].iloc[0] if "a" in rr.columns and len(rr) else None))
    import pandas as pd
    t1 = pd.DataFrame(rows)
    t1["safe_a"] = t1["safe_a"].fillna("")
    out = ("<p><b>a</b> = prior strength (0 = data only), chosen per group by the calibration rule "
           "(<code>choice_rule</code>) among the values that are safe in every sample; <b>lambda_F</b> = fusion penalty "
           "chosen by cross-validation (fused groups only); <b>lambda_R</b> = ridge penalty of each sample "
           "(lambda_min of its cross-validation curve). The tuning plots are in the run report when module 13 made them.</p>")
    out += R.table(t1, ["arm", "a", "target_type", "choice_rule", "safety_mode", "safe_a", "edge_cut", "builtin",
                        "lambda_fusion"],
                   {"arm": "prior arm", "a": "chosen a", "target_type": "target", "choice_rule": "choice rule",
                    "safety_mode": "safety mode", "safe_a": "safe a values", "edge_cut": "smallest edge cut",
                    "builtin": "built-in prior |pcor| at chosen a", "lambda_fusion": "lambda_F"},
                   left=("arm", "target_type", "choice_rule", "safety_mode", "safe_a"),
                   tips={"edge_cut": "edge_cut_min of prior_strength.yaml: the weakest called |pcor| over the samples",
                         "builtin": "builtin_prior_pcor_max of prior_strength.yaml"})
    out += R.src(*[f"05_cleo/group/{g}/{a}/calibration/prior_strength.yaml" for a in p["arms"]])
    t2 = pd.DataFrame(lam).pivot(index="sample", columns="arm", values="lambda_min").reset_index()
    t2 = t2[["sample"] + [a for a in p["arms"] if a in t2.columns]]
    out += "<h3>lambda_R per sample</h3>" + R.table(t2, labels={a: f"lambda_R ({a})" for a in p["arms"]}, left=("sample",))
    out += R.src(f"05_cleo/group/{g}/<arm>/ridge/<sample>.ridge.tsv")
    return out


def networks_section(rd, g, p):
    out = ["<p>One row per network of the group. <b>edges</b> = pairs called at the network FDR of the call; "
           "<b>cut-off |pcor|</b> = the weakest called partial correlation; <b>prior-supported</b> = called edges that are "
           "pairs of the arm's prior; <b>direct regulatory</b> = enhancer-gene and enhancer-TF edges, <b>indirect</b> = "
           "TF / gene pairs, <b>co-accessibility</b> = enhancer-enhancer.</p>"]
    calls = {}
    for arm in p["arms"]:
        for call in p["calls"]:
            rel = f"05_cleo/group/{g}/{arm}/called/{call}/calling_summary.tsv"
            cs = rd.table(rel, cols=("network", "n_called"), required=True)
            calls[(arm, call)] = cs
            out.append(f"<h3>Prior arm {E(arm)}, call {E(call)}</h3>" + R.calls_table(cs, arm=arm) + R.src(rel))
            if "status" in cs.columns and (cs["status"].astype(str) != "ok").any():
                out.append('<p class="warn">Some networks were not built (status other than ok, e.g. '
                           "<code>not_built_prior_floor</code>, CLEO-W561): see the warning section of the run report.</p>")
    return "".join(out), calls


def arms_section(rd, g, samples):
    rel = f"05_cleo/group/{g}/comparison/arms_summary.tsv"
    df = rd.table(rel, cols=("section", "prior", "fit", "network", "metric", "value"))
    if df is None:
        return R.missing("the 2 x 2 table of the group (module 05 cleo_compare_arms)", "It is part of <code>cleo_all</code>.")
    e = df[(df["section"] == "edges_2x2") & (df["metric"] == "edges")].copy()
    if "edge_set" in e.columns:
        e = e[e["edge_set"].astype(str) == "full"]
    if not len(e):
        return "<p>No edges_2x2 rows.</p>" + R.src(rel)
    one = len(samples) < 2
    if one:   # a one-sample group has no fusion: keep only its single-sample rows and columns
        e = e[(e["fit"].astype(str) != "fused") & (~e["network"].astype(str).isin(["average", "consensus"]))]
    e["arm x fit"] = e["prior"].astype(str) + " / " + e["fit"].astype(str)
    keys = ["network"] + (["call"] if "call" in e.columns else [])
    w = e.pivot_table(index=keys, columns="arm x fit", values="value", aggfunc="first").reset_index()
    w = R.sort_networks(w)
    w["network"] = [f"single-sample networks: {x}" if x in ("min", "median", "max") else
                    R.network_label(x) if x in ("average", "consensus") or str(x).startswith(("fused_", "single_", "ridge_"))
                    else f"sample: {x}" for x in w["network"]]
    intro = ("<p>One-sample group: no fusion, so only the single-sample fit of each prior arm is shown; all called edges "
             "(edge set <code>full</code>).</p>" if one else
             "<p>Edges of every network in the four arms: prior arm (real prior / data-only) x fit (fused / "
             "single-sample); all called edges (edge set <code>full</code>).</p>")
    return (intro
            + R.table(w, left=("network", "call")) + R.src(rel))


def fusion_section(rd, g, p, samples):
    if len(samples) < 2:
        return "<p>One-sample group: no fusion (its network is the sample's own ridge network).</p>"
    out = []
    for arm in p["arms"]:
        r12 = f"12_network_summary/group/{g}/{arm}/value_of_fusion/summary.tsv"
        r05 = f"05_cleo/group/{g}/{arm}/comparison/fusion_effect.tsv"
        d = rd.table(r12, cols=("sample", "edge_set", "edges_single", "edges_fused"))
        if d is not None:
            cols = ["sample", "call", "edge_set", "edges_single", "edges_fused", "shared", "gained_by_fusion",
                    "lost_by_fusion", "jaccard_any_sign", "gained_prior", "lost_prior", "heldout_fusion_gain"]
            lab = {"edges_single": "edges single-sample", "edges_fused": "edges fused", "gained_by_fusion": "gained",
                   "lost_by_fusion": "lost", "jaccard_any_sign": "Jaccard", "gained_prior": "gained prior pairs",
                   "lost_prior": "lost prior pairs", "heldout_fusion_gain": "held-out loss gain"}
            out.append(f"<h3>Prior arm {E(arm)}</h3>" + R.table(d, cols, lab, left=("sample", "call", "edge_set"),
                       tips={"heldout_fusion_gain": "held-out CV loss without fusion minus with fusion (module 12)"}) + R.src(r12))
            continue
        d = rd.table(r05, cols=("sample", "edge_set", "edges_single", "edges_fused"))
        if d is not None:
            cols = ["sample", "call", "edge_set", "edges_single", "edges_fused", "kept", "gained_by_fusion",
                    "lost_by_fusion", "jaccard", "gained_prior", "lost_prior"]
            lab = {"edges_single": "edges single-sample", "edges_fused": "edges fused", "gained_by_fusion": "gained",
                   "lost_by_fusion": "lost", "jaccard": "Jaccard", "gained_prior": "gained prior pairs", "lost_prior": "lost prior pairs"}
            out.append(f"<h3>Prior arm {E(arm)}</h3>" + R.table(d, cols, lab, left=("sample", "call", "edge_set")) + R.src(r05))
        else:
            out.append(f"<h3>Prior arm {E(arm)}</h3>" + R.missing(
                "the fusion effect tables", "Set <code>cleo.arms.single_sample: true</code> (module 05) and/or "
                "<code>network_summary.enabled: true</code> (module 12)."))
    return ("<p>Per donor: its fused network against its own single-sample network. <b>gained</b> / <b>lost</b> = edges "
            "called only in the fused / only in the single-sample network; edge set <code>strict</code> = enhancer-gene "
            "and enhancer-TF edges only.</p>" + "".join(out))


def prior_section(rd, g, p):
    if not ("real" in p["arms"] and "identity" in p["arms"]):
        return R.missing("the prior effect", "It compares the real-prior arm with the data-only arm: set "
                         "<code>cleo.arms.priors: [real, identity]</code>.")
    out = []
    rel = f"12_network_summary/group/{g}/value_of_prior/summary.tsv"
    d = rd.table(rel, cols=("network", "edge_set", "edges_real", "edges_identity"))
    if d is not None:
        d = R.sort_networks(d)
        d = d.assign(network=[R.network_label(n) for n in d["network"]])
        cols = ["network", "call", "edge_set", "edges_real", "edges_identity", "shared", "real_only", "identity_only",
                "jaccard_any_sign", "real_prior_edges", "identity_prior_edges", "enrichment_real"]
        lab = {"edges_real": "edges real prior", "edges_identity": "edges data-only", "real_only": "only real prior",
               "identity_only": "only data-only", "jaccard_any_sign": "Jaccard", "real_prior_edges": "prior pairs called (real)",
               "identity_prior_edges": "prior pairs called (data-only)", "enrichment_real": "prior enrichment (real)"}
        out.append("<p>Every network fitted with the real prior against the same network fitted on the data only "
                   "(module 12 value of the prior). <b>prior enrichment</b> = rate of called pairs among prior pairs / "
                   "rate among the other pairs.</p>"
                   + R.table(d, cols, lab, left=("network", "call", "edge_set"),
                             tips={"enrichment_real": "called_rate_prior_real / called_rate_nonprior_real"}) + R.src(rel))
    else:
        rel5 = f"05_cleo/group/{g}/comparison/arms_summary.tsv"
        a = rd.table(rel5, cols=("section", "metric", "value"))
        if a is not None and (a["section"] == "prior_enrichment").any():
            e = a[a["section"] == "prior_enrichment"]
            out.append("<p>Prior enrichment of the real-prior arm (module 05; module 12 is off or not run, so the full "
                       "real vs data-only comparison is not shown).</p>"
                       + R.table(e, ["prior", "fit", "network", "call", "metric", "value", "detail"],
                                 left=("prior", "fit", "network", "call", "metric", "detail")) + R.src(rel5))
        else:
            out.append(R.missing("the value of the prior (module 12)", "Set <code>network_summary.enabled: true</code>."))
    pes = []
    for s in p["samples_in_group"][g]:
        r = f"12_network_summary/group/{g}/prior_effect_sample/{s}/summary.tsv"
        x = rd.table(r)
        if x is not None and len(x):
            pes.append((r, x))
    if pes:
        import pandas as pd
        x = pd.concat([t for _, t in pes], ignore_index=True)
        if "pair_set" in x.columns:
            x = x[x["pair_set"].astype(str) == "all_pairs"]
        if "prior_pair" in x.columns:
            x = x[x["prior_pair"].astype(str) == "all"]
        if "edge_type" in x.columns:
            x = x[x["edge_type"].astype(str).isin(["all", "strict"])]
        cols = ["sample", "edge_type", "pairs", "share_ci_excludes_0", "ci_excludes_0_up", "ci_excludes_0_down",
                "median_abs_delta", "max_abs_delta", "n_boot"]
        lab = {"share_ci_excludes_0": "share of pairs whose 95 % interval excludes 0", "ci_excludes_0_up": "of them up",
               "ci_excludes_0_down": "of them down", "median_abs_delta": "median |delta pcor|",
               "max_abs_delta": "max |delta pcor|", "n_boot": "resamples"}
        out.append("<h3>Prior effect per sample (paired bootstrap, module 12)</h3><p>Real-prior vs data-only "
                   "single-sample fit on the same metacell resamples; delta pcor = real minus data-only.</p>"
                   + R.table(x, cols, lab, left=("sample", "edge_type"))
                   + R.src(f"12_network_summary/group/{g}/prior_effect_sample/<sample>/summary.tsv"))
    elif p["ns_on"] and p["ns_parts"]["prior_effect_sample"]:
        out.append(R.missing("the per-sample prior effect (module 12)", "Its tables were not found."))
    return "".join(out)


def replication_section(rd, g, p, samples):
    if len(samples) < 2:
        return "<p>One-sample group: no other sample to compare with.</p>"
    out = []
    for arm in p["arms"]:
        rel = f"05_cleo/group/{g}/{arm}/network/replication.tsv"
        d = rd.table(rel)
        if d is None:
            out.append(f"<h3>Prior arm {E(arm)}</h3>" + R.missing("the edge overlap table (module 05 replication.tsv)", "It is part of <code>cleo_all</code>."))
            continue
        cols = ["comparison", "call", "edge_set", "edges", "overlap", "same_sign", "same_sign_pct", "expected_by_chance",
                "fold_over_chance"]
        out.append(f"<h3>Prior arm {E(arm)}</h3>" + R.table(d, cols, {"same_sign_pct": "same sign %",
                   "expected_by_chance": "overlap expected by chance", "fold_over_chance": "overlap / expected"},
                   left=("comparison", "call", "edge_set", "edges")) + R.src(rel))
    return ("<p>Edges shared between the separately fitted (ridge) networks of every pair of samples (and of all "
            "samples), with the overlap expected by chance for networks of these sizes.</p>" + "".join(out))


def pagerank_section(rd, g, p):
    out = [f"<p>The {p['top_n']} nodes with the highest PageRank in every network (TFs in bold blue, enhancers grey; "
           "<code>reports.top_pagerank</code> sets the number). The full tables are "
           "<code>called/&lt;call&gt;/pagerank_all.tsv.gz</code>.</p>"]
    for arm in p["arms"]:
        for call in p["calls"]:
            rel = f"05_cleo/group/{g}/{arm}/called/{call}/pagerank_all.tsv.gz"
            pr = rd.table(rel, cols=("network", "node", "node_type", "pagerank"), required=True)
            out.append(f"<h3>Prior arm {E(arm)}, call {E(call)}</h3>" + R.pagerank_top(pr, p["top_n"]) + R.src(rel))
    return "".join(out)


def modules_section(rd, g, p):
    if not (p["ns_on"] and p["ns_parts"]["communities"]) and not p["root_is_override"]:
        return R.missing("network modules (module 12 communities)", "Set <code>network_summary.enabled: true</code> and "
                         "<code>network_summary.communities.enabled: true</code>.")
    out = []
    for arm in p["arms"]:
        d = f"12_network_summary/group/{g}/{arm}/communities"
        s = rd.table(f"{d}/communities_summary.tsv", cols=("network", "n_modules"))
        m = rd.table(f"{d}/communities_modules.tsv", cols=("network", "module", "size"))
        if s is None or m is None:
            out.append(f"<h3>Prior arm {E(arm)}</h3>" + R.missing("network modules (module 12 communities)",
                       "Set <code>network_summary.enabled: true</code> and <code>network_summary.communities.enabled: true</code>."))
            continue
        if "call" in s.columns:
            s = s[s["call"].astype(str).isin(p["calls"])]
            m = m[m["call"].astype(str).isin(p["calls"])]
        rows = []
        for _, r in R.sort_networks(s).iterrows():
            mm = m[m["network"] == r["network"]]
            labs = [f"{R.module_label(a, b)} ({int(c)})" for a, b, c in
                    zip(mm["module"], mm["module_name"] if "module_name" in mm.columns else [None] * len(mm), mm["size"])]
            rows.append(dict(network=R.network_label(r["network"]), n_modules=r["n_modules"],
                             n_assigned=r.get("n_assigned_nodes"), modules=", ".join(labs)))
        import pandas as pd
        out.append(f"<h3>Prior arm {E(arm)}</h3>" + R.table(pd.DataFrame(rows), ["network", "n_modules", "n_assigned", "modules"],
                   {"n_modules": "modules", "n_assigned": "nodes in a module", "modules": "module: name (nodes)"},
                   left=("network", "modules")) + R.src(f"{d}/communities_summary.tsv", f"{d}/communities_modules.tsv"))
    return ("<p>Modules (Leiden communities) of every called network, named after their top-PageRank TF or gene "
            "(module 12; settings <code>network_summary.communities</code>).</p>" + "".join(out))


def figures_section(p, g, page_dir):
    """This group's module 13 figures: the tuning figures (one panel per group; this group's panel is the one named
    after it), its network wheel, and the ego network, link strength and feature panels (every plotted group)."""
    if R.fig_base(p) is None:
        return R.missing("the module 13 summary figures", R.FIG_ENABLE)
    out = []
    for folder, title in R.TUNING:
        b = R.figs(p, folder, title, page_dir)
        if b:
            out.append(f"<h3>{E(title)}</h3><p>One panel per group; this group's panel is labelled {E(g)}.</p>" + "".join(b))
    wheels = os.path.join(R.fig_base(p), "network_wheels")
    if os.path.isdir(wheels):
        for sub in sorted(os.listdir(wheels)):
            b = R.figs(p, os.path.join("network_wheels", sub), f"Network wheel: {g}", page_dir,
                       only=lambda st: st == f"wheel_{g}")
            if b:
                out.append("<h3>Network wheel</h3>" + "".join(b))
    for folder, title in (("ego_network", "Ego networks"), ("link_strength", "Link strength"), ("feature_panel", "Feature panels")):
        b = R.figs(p, folder, title, page_dir)
        if b:
            out.append(f"<h3>{E(title)}</h3><p>Every plotted group is shown; read the {E(g)} column / panel.</p>" + "".join(b))
    if not out:
        return R.missing("module 13 figures for this group", "The tuning, wheel, ego, link strength and feature panel "
                         "folders hold no PNG; see <code>figures.summary</code> in docs/FIGURES.md.")
    return "".join(out)


def main(snakemake):
    log = R.start(snakemake)
    p = snakemake.params.rep
    R.set_sample_labels(p.get("sample_labels"))
    g = snakemake.wildcards.group
    rd = R.Reader(p["root"], log)
    rd.require(snakemake.params.required, f"group report {g}")
    samples = p["samples_in_group"][g]

    gl = rd.table("05_cleo/global/grouping/grouping_levels.tsv", cols=("level", "group"))
    levels = ", ".join(gl[gl["group"] == g]["level"].astype(str)) if gl is not None else ""
    head = R.kv_table([("group", E(g)), ("grouping level(s)", E(levels) or '<span class="na">see cleo.group_by</span>'),
                       ("samples", ", ".join(R.link(["..", "..", "sample", s, f"{s}_report.html"], s) for s in samples)),
                       ("fit", "fused (" + str(len(samples)) + " samples)" if len(samples) > 1 else "single sample (ridge only)"),
                       ("prior arms", E(", ".join(p["arms"]))), ("calls", E(", ".join(p["calls"]))),
                       ("calling mode", E(p["calling_mode"]))])
    how = ("<p>This page describes the networks of one group. Read it top to bottom: the <b>hyperparameters</b> chosen "
           "for the group; the <b>networks</b> (how many edges each network has at the call's cut-off, and of which kind); "
           "how <b>fusion</b> changed each donor's network; what the <b>prior</b> changed; how many edges separately fitted "
           "samples share (<b>edge overlap</b>); the most central nodes (<b>PageRank</b>) and the <b>modules</b>. Network names: "
           "<code>single_&lt;sample&gt;</code> = that sample alone, <code>fused_&lt;sample&gt;</code> = that sample "
           "within the fused group fit, <code>average</code> = mean of the fused partial correlations, "
           "<code>consensus</code> = edges called with the same sign in enough fused members, "
           "<code>ridge_&lt;sample&gt;</code> = a one-sample group. The tables are descriptive counts copied from the "
           "pipeline's outputs.</p>"
           f"<p>{R.link(['..', '..', 'index.html'], 'Back to the run report')}</p>")
    net_html, _ = networks_section(rd, g, p)
    sections = [("how", "How to read this report", how), ("group", "The group", head),
                ("hyper", "Hyperparameters", hyper_section(rd, g, p, samples)),
                ("networks", "Networks", net_html), ("arms", "The 2 x 2 arms (prior x fit)", arms_section(rd, g, samples)),
                ("fusion", "Fusion effect per donor", fusion_section(rd, g, p, samples)),
                ("prior", "Prior effect", prior_section(rd, g, p)),
                ("overlap", "Edge overlap between samples", replication_section(rd, g, p, samples)),
                ("pagerank", "PageRank top nodes", pagerank_section(rd, g, p)),
                ("modules", "Network modules", modules_section(rd, g, p)),
                ("figures", "Figures (module 13)", figures_section(p, g, os.path.dirname(os.path.abspath(snakemake.output[0]))))]
    sub = f"Run <code>{E(p['run_name'])}</code> &middot; group <b>{E(g)}</b> &middot; results root <code>{E(p['root'])}</code>"
    R.write(snakemake.output[0], R.page(f"Cleo group report: {g}", sub, sections, rd))
    log.counts("files read", n=len(set(rd.used)))
    log.counts("optional files not found (shown as notes)", n=len(set(rd.missing)))
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
