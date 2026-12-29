"""PageRank movers: which nodes change importance between groups (module 13 summary figure).

Ported from the approved preprint figures (the slope charts of three conditions and their two-column, selected-node
and quarter-A4 versions; the two-condition scatter). Reads the noise table of sf_pagerank_noise.R (ranks of every node among ALL nodes of each
group's called <network> (pagerank.tsv), local robust noise band per pair of groups, mover = beyond the band in ANY pair)
and draws:
  style slope   : x = the shown groups (2 or 3+; figures.summary.pagerank_movers.show_groups), y = rank (log, 1 at top);
                  every node a faint grey line; movers (or the highlight list) coloured by module (modules.table), TF =
                  diamond, gene = circle, labelled at both ends;
  style scatter : exactly 2 groups; x / y = rank in each (square-root scale, 1 at top-right), grey noise band around the
                  diagonal, labels = movers + hubs inside the band (top-N in either group) + enhancers in the top-M of both.
Size presets: full (11 x 13.5 in, 16-22 pt) | quarter_a4 (105 x 148 mm page, 7-8.5 pt; slope only).
Writes <name>.{pdf,svg,png}, <name>_plotted.tsv (the coloured nodes; slope) or <name>_scatter_values.tsv (every node;
scatter), <name>_all_nodes.tsv (every node: ranks, band, mover flags) and <name>_caption.txt.
Descriptive only: a mover is a node whose rank change is large relative to nodes of similar rank, not a test.
CLI: python sf_pagerank_movers.py --config c.yaml --root <network root> --out <dir> --noise <pagerank_noise.tsv>
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sf_common import (np, pd, fail, check, agree, get_ctx, read_tsv, apply_style, save_fig, write_tsv,  # noqa: E402
                       write_caption, done)
from sf_pagerank_lib import group_tag, load_modules, module_label, node_labels, default_node_label, darker  # noqa: E402

PM_DEFAULTS = {"name": "pagerank_movers", "network": "average", "groups": [], "show_groups": [], "style": "slope",
               "highlight": [], "middle_labels": [], "size": "full", "node_labels": "", "title": None, "note": "",
               "noise": {"k": 41, "band": 2, "span": 0.5, "sd_eval": "at_nodes", "neighbour_order": "node"},
               "scatter": {"label_hubs_top": 5, "label_enhancers_top": 100}}
GREY = "#8C8C8C"
QA4_FONTS = dict(title=8.5, col=8, lab=7.5, tick=7, axis=7, leg=7)   # pt at the 105 x 148 mm print size (approved)


def log_ticks(n):
    """1, 3, 10, 30, ... up to the node count (log rank axis of the slope chart)."""
    out, k = [], 0
    while True:
        for m in (1, 3):
            v = m * 10 ** k
            if v > n:
                return out
            out.append(v)
        k += 1


def slope_ymax(n):
    """Lower end of the log rank axis: 1.19 x the node count, rounded up to a multiple of 10 (352 nodes -> 420)."""
    return float(np.ceil(n * 1.19 / 10.0) * 10)


def sqrt_ticks(n):
    """Rank ticks of the square-root scatter: 1, 10, 25 (when they leave room) + a round step up to the node count
    (250 nodes -> 1, 10, 25, 50, 100, ..., 250, as the approved figure)."""
    raw = n / 5.0
    mag = 10 ** np.floor(np.log10(raw))
    step = int(min((m * mag for m in (1, 2, 2.5, 5, 10) if m * mag >= raw), default=10 * mag))
    steps = list(range(step, int(n) + 1, step))
    small = [x for x in (1, 10, 25) if x < step]
    return sorted(set(small + steps))


def settings(ctx):
    from sf_common import deep_merge
    pm = deep_merge(PM_DEFAULTS, ctx.cfg.get("pagerank_movers") or {})
    groups = list(pm["groups"]) or [g for g in ctx.group_ids if not ctx.is_one_sample_group(g)]
    if len(groups) < 2:
        fail("E592", f"pagerank_movers.groups needs 2 or more groups, got {groups}")
    for g in groups:
        ctx.group(g)
    show = list(pm["show_groups"]) or groups
    if not set(show) <= set(groups) or len(show) < 2:
        fail("E592", f"pagerank_movers.show_groups {show} must be 2+ of pagerank_movers.groups {groups}")
    if pm["style"] not in ("slope", "scatter"):
        fail("E592", f"pagerank_movers.style {pm['style']!r}: slope | scatter")
    if pm["style"] == "scatter" and len(show) != 2:
        fail("E592", "pagerank_movers.style scatter draws exactly 2 groups (show_groups)")
    if pm["size"] not in ("full", "quarter_a4"):
        fail("E592", f"pagerank_movers.size {pm['size']!r}: full | quarter_a4")
    if pm["size"] == "quarter_a4" and pm["style"] != "slope":
        fail("E592", "pagerank_movers.size quarter_a4 is for style slope")
    return pm, groups, show


def pair_order(tags):
    """Pairs in the preprint order: neighbours first (1-2, 2-3, ...), then wider gaps (1-3, ...)."""
    n = len(tags)
    return [(tags[i], tags[i + d]) for d in range(1, n) for i in range(n - d)]


def main():
    ctx, extra = get_ctx({"--noise": dict(required=True, help="pagerank_noise.tsv of sf_pagerank_noise.R")})
    pm, groups, show = settings(ctx)
    noise_path = getattr(extra, "noise", None)
    tags = [group_tag(ctx, g) for g in groups]
    TAG = dict(zip(groups, tags))
    pairs = pair_order(tags)
    w = read_tsv(noise_path, ["node", "node_type", "mover"] + [f"rank_{t}" for t in tags] + [f"pagerank_{t}" for t in tags],
                 "PageRank noise table")
    # pair columns: the R script writes pairs in combination order (a before b in group order)
    gi = {t: i for i, t in enumerate(tags)}
    pairs = [(a, b) if gi[a] < gi[b] else (b, a) for a, b in pairs]
    miss = [f"move_{a}_{b}" for a, b in pairs if f"move_{a}_{b}" not in w.columns]
    if miss:
        fail("E591", f"{noise_path}: missing {miss}: was the noise table made with the same groups / tags?")

    # checks: ranks = min-ties ranks of the run's pagerank.tsv; mover = OR of the pairs; node set = selected features
    feat = read_tsv(os.path.join(ctx.root, "global", "features", "selected_features.tsv"), ("feature",), "selected features")
    agree(set(w.node) == set(feat.feature) and w.node.is_unique, "noise table nodes != selected features")
    for g in groups:
        p = read_tsv(os.path.join(ctx.called_dir(g, ctx.arm_with, pm["network"]), "pagerank.tsv"),
                     ("network", "node", "node_type", "pagerank"), "PageRank")
        p["rank"] = (-p.pagerank).rank(method="min").astype(int)
        m = w.merge(p[["node", "rank", "pagerank", "node_type"]], on="node", suffixes=("", "_pr"))
        agree(len(m) == len(w) and (m["rank"] == m[f"rank_{TAG[g]}"]).all(), f"{g}: ranks differ from pagerank.tsv")
        agree(np.allclose(m.pagerank, m[f"pagerank_{TAG[g]}"], rtol=1e-9, atol=0), f"{g}: PageRank differs from pagerank.tsv")
        agree((m.node_type == m.node_type_pr).all(), f"{g}: node types differ")
    anym = np.zeros(len(w), bool)
    for a, b in pairs:
        anym |= w[f"move_{a}_{b}"].astype(bool).to_numpy()
    agree((w.mover.astype(bool).to_numpy() == anym).all(), "mover != OR of the pair flags")

    MOD, MNAME, MCOL = load_modules(ctx, nodes=list(w.node))
    custom = node_labels(ctx, pm["node_labels"])
    w["module"] = w.node.map(MOD) if MOD else ""
    w["label"] = [default_node_label(n, t, custom) for n, t in zip(w.node, w.node_type)]
    w["type"] = w.node_type
    pair_name = {(a, b): f"{a}-{b}" for a, b in pairs}
    w["comparisons"] = [";".join(pair_name[p] for p in pairs if r[f"move_{p[0]}_{p[1]}"]) for _, r in w.iterrows()]
    first, last = groups[0], groups[-1]
    rf, rl = w[f"rank_{TAG[first]}"], w[f"rank_{TAG[last]}"]
    dcol = f"direction_{TAG[first]}_to_{TAG[last]}"
    w[dcol] = np.where(rl < rf, f"more central in {ctx.label(last)}", np.where(rl > rf, f"less central in {ctx.label(last)}", "same"))
    w["module_name"] = w.module.map(MNAME) if MOD else ""
    write_tsv(ctx, w, f"{pm['name']}_all_nodes.tsv")

    nnode = len(w)
    if pm["style"] == "slope":
        hl = list(pm["highlight"])
        if hl:
            bad = sorted(set(hl) - set(w.node))
            if bad:
                fail("E592", f"pagerank_movers.highlight: not network nodes: {bad}")
            sel = w.set_index("node").loc[hl].reset_index()
        else:
            sel = w[w.mover.astype(bool)].copy()
        cols = (["node", "label", "type", "module"] + [f"rank_{t}" for t in tags] + [f"pagerank_{t}" for t in tags]
                + [f"move_{a}_{b}" for a, b in pairs] + ["comparisons", dcol, "module_name"])
        write_tsv(ctx, sel.sort_values(f"rank_{TAG[first]}", kind="mergesort")[cols], f"{pm['name']}_plotted.tsv")
        draw_slope(ctx, pm, w, sel, groups, show, TAG, MCOL, MNAME, nnode, bool(hl))
    else:
        draw_scatter(ctx, pm, w, groups, show, TAG, pairs, MCOL, MNAME, nnode)
    done()


# ── slope chart (approved preprint slope charts) ────────────────────────────────────────────────────────────────────
def draw_slope(ctx, pm, w, sel, groups, show, TAG, MCOL, MNAME, nnode, highlighted):
    import matplotlib
    import matplotlib.patheffects as pe
    from matplotlib.lines import Line2D
    plt = apply_style(ctx, {"axes.spines.top": False, "axes.spines.right": False})
    q = pm["size"] == "quarter_a4"
    R = [f"rank_{TAG[g]}" for g in show]
    X = list(range(len(show)))
    xe = len(show) - 1
    YMAX, YMIN = slope_ymax(nnode), 0.82            # = 420 -> 0.82 for the approved 352-node figure
    YT = log_ticks(nnode)
    TXT = {m: darker(c, 0.22) for m, c in MCOL.items()}
    col_of = lambda m: MCOL.get(m, "#555555")  # noqa: E731
    txt_of = lambda m: TXT.get(m, "#333333")  # noqa: E731
    if q:
        FS = {**QA4_FONTS, **(pm.get("quarter_a4_fonts") or {})}
        plt.rcParams.update({"font.size": 7, "axes.linewidth": 0.6})
        fig = plt.figure(figsize=(105 / 25.4, 148 / 25.4))
        ax = fig.add_axes([0.235, 0.235, 0.53, 0.705])
        ax.set_xlim(-0.12, xe + 0.12)
        LW = dict(grid=0.5, col=0.6, grey=0.35, halo=2.6, line=1.4, ms_tf=3.6, ms_g=4.2, mew=0.6)
    else:
        FS = dict(title=22, col=20, lab=17, tick=16, axis=17, leg=16, sub=17)
        fig, ax = plt.subplots(figsize=(11, 13.5))
        pad = 0.95 if len(show) >= 3 else 0.75
        ax.set_xlim(-pad, xe + pad)
        LW = dict(grid=1.0, col=1.2, grey=0.9, halo=6.0, line=3.2, ms_tf=10, ms_g=11, mew=1.6)
    ax.set_yscale("log")
    ax.set_ylim(YMAX, YMIN)
    for yt in YT:
        ax.axhline(yt, color="#EDEDED", lw=LW["grid"], zorder=0)
    for x in X:
        ax.axvline(x, color="#E2E2E2", lw=LW["col"], zorder=0)
    grey = w[~w.node.isin(sel.node)]
    for _, r in grey.iterrows():
        ax.plot(X, [r[c] for c in R], color=GREY, alpha=0.16, lw=LW["grey"], zorder=1, solid_capstyle="round")
    sel = sel.copy()
    sel["best"] = sel[R].min(axis=1)
    labs = {0: [], xe: []}
    for _, r in sel.sort_values("best", ascending=False, kind="mergesort").iterrows():
        y = [r[c] for c in R]
        col = col_of(r.module)
        ax.plot(X, y, color="white", lw=LW["halo"], zorder=3, solid_capstyle="round")
        ax.plot(X, y, color=col, lw=LW["line"], zorder=4, solid_capstyle="round", solid_joinstyle="round")
        ax.plot(X, y, ls="none", marker="D" if r.type == "TF" else "o", ms=LW["ms_tf"] if r.type == "TF" else LW["ms_g"],
                color=col, mec="white", mew=LW["mew"], zorder=5)
        for side in (0, xe):
            labs[side].append([np.log10(y[side]), r.label if not q else r.node, r.module, y[side]])
    fig.canvas.draw()
    p0 = ax.transData.transform((0, 1))
    p1 = ax.transData.transform((0, 10))
    px_per_dec = abs(p1[1] - p0[1])
    gap = (FS["lab"] * (1.25 if q else 1.30) / 72 * fig.dpi) / px_per_dec
    lo, hi = np.log10(YMIN) + gap * 0.5, np.log10(YMAX) - gap * 0.5
    dx0 = 0.30 if len(show) >= 3 else 0.20
    for side, L in labs.items():
        L.sort(key=lambda t: t[0])
        pos = np.array([t[0] for t in L], float)
        tgt = pos.copy()
        for _ in range(500):
            moved = False
            for i in range(1, len(pos)):
                d = pos[i] - pos[i - 1]
                if d < gap - 1e-9:
                    s = (gap - d) / 2
                    pos[i - 1] -= s
                    pos[i] += s
                    moved = True
            pos = np.clip(pos, lo, hi)
            pos += 0.05 * (tgt - pos) * (~np.r_[np.diff(pos) < gap, False])
            if not moved:
                break
        for (ly, txt, m, yv), yy in zip(L, pos):
            right = side == xe
            if q:
                dy_pt = -(yy - ly) * px_per_dec * 72 / fig.dpi
                ax.annotate(txt, (side, yv), xytext=(12 if right else -12, dy_pt), textcoords="offset points",
                            ha="left" if right else "right", va="center", fontsize=FS["lab"], fontweight="bold",
                            color=txt_of(m), zorder=6, annotation_clip=False,
                            arrowprops=dict(arrowstyle="-", lw=0.5, color=col_of(m), alpha=0.85, shrinkA=1, shrinkB=2.5))
            else:
                ax.annotate(txt, (side, yv), xytext=(side + (dx0 if right else -dx0), 10 ** yy),
                            ha="left" if right else "right", va="center", fontsize=FS["lab"], fontweight="bold",
                            color=txt_of(m), zorder=6,
                            arrowprops=dict(arrowstyle="-", lw=1.0, color=col_of(m), alpha=0.8, shrinkA=3, shrinkB=7,
                                            connectionstyle="arc3,rad=0"),
                            path_effects=[pe.withStroke(linewidth=4, foreground="white")])
    # optional labels next to a middle column (nodes whose lines meet there), on the incoming and outgoing segment
    if len(show) >= 3 and pm["middle_labels"] and not q:
        si = sel.set_index("node")
        for j, n in enumerate(pm["middle_labels"]):
            if n not in si.index:
                fail("E592", f"pagerank_movers.middle_labels: {n!r} is not a coloured node")
            r = si.loc[n]
            for xa, s0, off in ((0.82, 0, (-44, -8 + 20 * j)), (1.30, 1, (30, 30 - 66 * j))):
                a, b = r[R[s0]], r[R[s0 + 1]]
                t = xa - s0
                ya = 10 ** (np.log10(a) + t * (np.log10(b) - np.log10(a)))
                ax.annotate(n, (xa, ya), xytext=off, textcoords="offset points", ha="right" if off[0] < 0 else "left",
                            va="center", fontsize=16, fontweight="bold", color=txt_of(r.module), zorder=7,
                            arrowprops=dict(arrowstyle="-", lw=1.0, color=col_of(r.module), shrinkA=2, shrinkB=2),
                            path_effects=[pe.withStroke(linewidth=4, foreground="white")])
    ax.set_yticks(YT)
    ax.set_yticklabels([str(v) for v in YT], fontsize=FS["tick"])
    ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_xticks(X)
    ax.set_xticklabels([ctx.label(g) for g in show], fontsize=FS["col"], fontweight="bold")
    for lab, g in zip(ax.get_xticklabels(), show):
        lab.set_color(ctx.text_colour(g))
    ax.spines["bottom"].set_visible(False)
    ax.spines["left"].set_color("#9A9A9A")
    ylab = f"PageRank rank among all {nnode} nodes" + (" (1 = most central)" if q else "  (1 = most central)")
    present = [m for m in sorted(MCOL) if m in set(sel.module)] if MCOL else []
    nm = len(sel)
    grey_lab = ("all other nodes" if highlighted else
                ("all other nodes (within the noise band)" if show != groups else "within the noise band (all other nodes)"))
    if q:
        ax.tick_params(axis="x", length=0, pad=4)
        ax.tick_params(axis="y", length=2.5, width=0.6, color="#9A9A9A", pad=2)
        ax.spines["left"].set_position(("outward", 34))
        ax.set_ylabel(ylab, fontsize=FS["axis"], labelpad=2, color="#333333")
        h = [Line2D([0], [0], color=MCOL[m], lw=1.6, label=module_label(m, MNAME)) for m in present]
        h += [Line2D([0], [0], ls="none", marker="o", ms=4.2, color="#555555", mec="white", mew=0.6, label="gene"),
              Line2D([0], [0], ls="none", marker="D", ms=3.6, color="#555555", mec="white", mew=0.6, label="TF"),
              Line2D([0], [0], color=GREY, alpha=0.45, lw=0.6, label="all other nodes")]
        fig.legend(handles=h, frameon=False, fontsize=FS["leg"], loc="lower center", bbox_to_anchor=(0.5, 0.008), ncol=1,
                   handlelength=1.6, handletextpad=0.5, labelspacing=0.25, borderaxespad=0)
        fig.suptitle(pm["title"] or "PageRank rank of selected nodes", fontsize=FS["title"], fontweight="bold", x=0.5,
                     y=0.975, color="#1A1A1A")
        sizes = sorted({round(t.get_fontsize(), 2) for t in fig.findobj(matplotlib.text.Text) if t.get_text().strip()})
        mn = float(pm.get("quarter_a4_min_font", 7))
        check(min(sizes) >= mn, f"quarter_a4: a text is below {mn} pt ({sizes})")
        save_fig(ctx, fig, pm["name"], dpi=600, bbox_inches=None)
    else:
        ax.tick_params(axis="x", length=0, pad=12)
        ax.tick_params(axis="y", length=5, color="#9A9A9A")
        ax.set_ylabel(ylab, fontsize=FS["axis"], labelpad=10, color="#333333")
        h = [Line2D([0], [0], color=MCOL[m], lw=4, label=module_label(m, MNAME)) for m in present]
        if not MCOL:
            h = [Line2D([0], [0], color="#555555", lw=4, label="mover" if not highlighted else "selected node")]
        h += [Line2D([0], [0], color=GREY, alpha=0.45, lw=1.5, label=grey_lab),
              Line2D([0], [0], ls="none", marker="o", ms=11, color="#555555", mec="white", label="gene"),
              Line2D([0], [0], ls="none", marker="D", ms=10, color="#555555", mec="white", label="TF")]
        what = "Selected nodes" if highlighted else "Movers"
        leg = ax.legend(handles=h, frameon=False, fontsize=FS["leg"], loc="upper center", bbox_to_anchor=(0.5, -0.05),
                        ncol=2, title=f"{what} coloured by module" if MCOL else None, title_fontsize=16, handlelength=2.2,
                        columnspacing=2.0, labelspacing=0.55)
        if MCOL:
            leg.get_title().set_fontweight("bold")
        leg._legend_box.align = "left"
        labels = [ctx.label(g) for g in show]
        joined = labels[0] if len(labels) == 1 else ", ".join(labels[:-1]) + " and " + labels[-1]
        fig.suptitle(pm["title"] or f"Which nodes change importance? PageRank rank in {joined}", fontsize=FS["title"],
                     fontweight="bold", x=0.5, y=0.985 if show == groups else 0.99, color="#1A1A1A")
        note = f" ({pm['note']})" if pm["note"] else ""
        hidden = [ctx.label(g) for g in groups if g not in show]
        alllab = [ctx.label(g) for g in groups]
        allj = ", ".join(alllab[:-1]) + " and " + alllab[-1]
        nmov = int(w.mover.astype(bool).sum())
        if highlighted:
            sub = (f"{nm} selected nodes, chosen from the {nmov} movers beyond the noise band in any pairwise\n"
                   f"comparison of {allj}" + (f" ({', '.join(hidden)} not shown{'; ' + pm['note'] if pm['note'] else ''})"
                                              if hidden else note))
        elif hidden:
            sub = (f"{nm} movers beyond the noise band in any pairwise comparison of {allj}\n(selected on all "
                   f"{len(groups)} conditions; {', '.join(hidden)} not shown{'; ' + pm['note'] if pm['note'] else ''})")
        else:
            sub = f"{nm} movers beyond the noise band{note}"
        ax.set_title(sub, fontsize=FS["sub"], color="#444444", pad=22 if "\n" in sub else 18, linespacing=1.35)
        fig.subplots_adjust(top=0.895 if "\n" in sub else 0.92, bottom=0.25, left=0.12, right=0.97)
        save_fig(ctx, fig, pm["name"], dpi=220)
    nmov = int(w.mover.astype(bool).sum())
    labs_ = [ctx.label(g) for g in groups]
    cap = (f"PageRank rank of every node among all {nnode} nodes of each {pm['network']} called network "
           f"({ctx.call}, {ctx.arm_with} prior arm; ties share the best rank; 1 = most central), shown for "
           f"{', '.join(ctx.label(g) for g in show)}. Mover = rank difference beyond {pm['noise']['band']} local robust SD "
           f"(1.4826 x MAD of the rank difference among the {pm['noise']['k']} nodes of most similar mean rank, loess-"
           f"smoothed) in any pairwise comparison of {', '.join(labs_)} ({nmov} movers). "
           + (f"Coloured: {len(sel)} selected nodes ({', '.join(sel.node)}); all other nodes grey. " if highlighted else
              "Coloured: movers, by module; grey: all other nodes. ")
           + "TF = diamond, gene = circle. Descriptive; not a statistical test.")
    write_caption(ctx, f"{pm['name']}_caption.txt", cap)


# ── scatter (approved two-condition preprint scatter) ─────────────────────────────────────────────────────────────
def draw_scatter(ctx, pm, w, groups, show, TAG, pairs, MCOL, MNAME, nnode):
    from matplotlib.lines import Line2D
    plt = apply_style(ctx, {"axes.spines.top": False, "axes.spines.right": False})
    ga, gb = show
    a, b = TAG[ga], TAG[gb]
    key = f"{a}_{b}" if (a, b) in pairs else f"{b}_{a}"
    sc = pm["scatter"]
    d = w.copy()
    d["best_rank"] = d[[f"rank_{a}", f"rank_{b}"]].min(axis=1)
    out = d[f"move_{key}"].astype(bool)
    d["hub"] = (d.best_rank <= sc["label_hubs_top"]) & ~out
    d["top_enhancer"] = (d.node_type == "Enhancer") & (d[f"rank_{a}"] <= sc["label_enhancers_top"]) & \
        (d[f"rank_{b}"] <= sc["label_enhancers_top"])
    d["labelled"] = out | d.hub | d.top_enhancer
    cols = ["node", "node_type", f"rank_{a}", f"rank_{b}", f"delta_{key}", f"m_{key}", f"sd_raw_{key}", f"sd_{key}",
            f"move_{key}", "hub", "top_enhancer", "labelled", "module", "module_name"]
    tab = d[cols].sort_values([f"m_{key}", "node"], kind="mergesort")
    write_tsv(ctx, tab, f"{pm['name']}_scatter_values.tsv")

    fig, ax = plt.subplots(figsize=(10, 11))
    t = lambda r: np.sqrt(r)  # noqa: E731  (square-root rank scale; axes reversed: rank 1 top-right)
    lim = (t(nnode + 5), t(0.8))
    # noise band: |y - x| <= band x sd((x + y) / 2), sd interpolated over the nodes' mean ranks
    ms = d[[f"m_{key}", f"sd_{key}"]].drop_duplicates().sort_values(f"m_{key}")
    gx = np.linspace(t(0.6), t(nnode + 2), 500) ** 2
    X, Y = np.meshgrid(gx, gx)
    sdg = np.interp((X + Y) / 2, ms[f"m_{key}"], ms[f"sd_{key}"])
    F = np.abs(Y - X) - pm["noise"]["band"] * sdg
    ax.contourf(t(X), t(Y), F, levels=[-np.inf, 0], colors=["#BDBDBD"], alpha=0.40)
    ax.plot([t(0.8), t(nnode + 5)], [t(0.8), t(nnode + 5)], color="#BDBDBD", lw=0.8)
    shape = {"TF": "D", "HVG": "o", "Enhancer": "^"}
    size = {"TF": 60, "HVG": 45, "Enhancer": 18}
    fill = {"TF": "#D4A017", "HVG": "#CC5500", "Enhancer": "#7B52AB"}
    for k in ("Enhancer", "HVG", "TF"):
        s = d[d.node_type == k]
        ax.scatter(t(s[f"rank_{a}"]), t(s[f"rank_{b}"]), marker=shape[k], s=size[k], c=fill[k], edgecolors="#2B2B2B",
                   linewidths=0.4, alpha=0.85, zorder=3)
    # labels: simple ring search around the point, nearest first, clear of earlier labels
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    placed = []
    axbb = ax.get_window_extent(ren)
    P = ax.transData.transform(np.c_[t(d[f"rank_{a}"]), t(d[f"rank_{b}"])])   # every point = an obstacle
    L = d[d.labelled].sort_values("best_rank")
    for _, r in L.iterrows():
        px, py = t(r[f"rank_{a}"]), t(r[f"rank_{b}"])
        col = darker(MCOL[r.module], 0.25) if MCOL and r.module in MCOL else "#2B2B2B"
        bold = bool(r[f"move_{key}"])
        best = None
        for dist in np.arange(0.35, 4.0, 0.1):
            for ang in range(0, 360, 15):
                cx, cy = px + dist * np.cos(np.radians(ang)), py + dist * np.sin(np.radians(ang))
                tx = ax.text(cx, cy, r.node, fontsize=11, fontweight="bold" if bold else "normal", color=col,
                             ha="center", va="center", zorder=6)
                bb = tx.get_window_extent(ren)
                tx.remove()
                e = bb.expanded(1.04, 1.3)
                inside = axbb.contains(e.x0, e.y0) and axbb.contains(e.x1, e.y1)
                hit = ((P[:, 0] > e.x0) & (P[:, 0] < e.x1) & (P[:, 1] > e.y0) & (P[:, 1] < e.y1)).any()
                if inside and not hit and not any(e.overlaps(o) for o in placed):
                    best = (cx, cy, e)
                    break
            if best:
                break
        if best is None:      # no free spot: label next to the point
            best = (px - 0.3, py, None)
        cx, cy, e = best
        if e is not None:
            placed.append(e)
        ax.plot([px, cx], [py, cy], color="#6F6A66", lw=0.5, zorder=5)
        ax.text(cx, cy, r.node, fontsize=11, fontweight="bold" if bold else "normal", color=col, ha="center",
                va="center", zorder=6, bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none", alpha=0.8))
    ticks = sqrt_ticks(nnode)
    ax.set_xticks([t(x) for x in ticks])
    ax.set_xticklabels([str(x) for x in ticks])
    ax.set_yticks([t(x) for x in ticks])
    ax.set_yticklabels([str(x) for x in ticks])
    ax.set_xlim(*lim)
    ax.set_ylim(*lim)
    ax.set_aspect("equal")
    ax.set_xlabel(f"PageRank rank, {ctx.label(ga)} fused {pm['network']}")
    ax.set_ylabel(f"PageRank rank, {ctx.label(gb)} fused {pm['network']}")
    ax.text(t(nnode), t(1.2), f"more central\nin {ctx.label(gb)}", ha="left", va="top", color=ctx.text_colour(gb), fontsize=14)
    ax.text(t(1.2), t(nnode * 0.95), f"more central\nin {ctx.label(ga)}", ha="right", va="bottom", color=ctx.text_colour(ga),
            fontsize=14)
    ax.set_title(pm["title"] or f"Node importance in {ctx.label(ga)} vs {ctx.label(gb)}", loc="left", fontweight="bold")
    h = [Line2D([], [], ls="none", marker=shape[k], ms=8, mfc=fill[k], mec="#2B2B2B", label=lab)
         for k, lab in (("TF", "TF"), ("HVG", "gene"), ("Enhancer", "enhancer"))]
    h += [Line2D([], [], color="#BDBDBD", lw=8, alpha=0.4, label="noise band")]
    if MCOL:
        present = [m for m in sorted(MCOL) if m in set(L.module)]
        h += [Line2D([], [], ls="none", marker="s", ms=8, color=MCOL[m], label=module_label(m, MNAME)) for m in present]
    ax.legend(handles=h, frameon=False, fontsize=12, loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=3)
    save_fig(ctx, fig, pm["name"])
    n_out = int(out.sum())
    cap = (f"PageRank rank of every node among all {nnode} nodes of the {pm['network']} called networks of "
           f"{ctx.label(ga)} (x) and {ctx.label(gb)} (y) ({ctx.call}, {ctx.arm_with} prior arm; 1 = most central; square-root "
           f"scale). Grey band = diagonal +- {pm['noise']['band']} local robust SD of the rank difference among the "
           f"{pm['noise']['k']} nodes of most similar mean rank (loess-smoothed). Bold labels = the {n_out} nodes outside the "
           f"band; plain labels = hubs inside the band (top {sc['label_hubs_top']} in either network) and enhancers in the top "
           f"{sc['label_enhancers_top']} of both" + ("; label colour = module" if MCOL else "") + ". Descriptive only.")
    write_caption(ctx, f"{pm['name']}_caption.txt", cap)


if __name__ == "__main__":
    main()
