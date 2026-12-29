"""Summary figure: link strength of user-listed node pairs, sample by sample (approved preprint T2D Supp Fig 2f and the
V16-NFATC2 panel, generalised).

For every pair of figures.summary.link_strength.pairs ({node_1, node_2, label_1?, label_2?, name?}) and every group of
link_strength.groups (default: every group with > 1 sample), reads only core network outputs under the network root
(arm figures.summary.arms.with, call figures.summary.call):
  group/<g>/<arm>/called/<call>/average/pairs_q.tsv.gz     the pair's pcor / q / called / prior / edge_type in the group's
                                                             fused (average) network
  group/<g>/<arm>/called/<call>/fused_<s>/pairs_q.tsv.gz   the pair in every sample's fused network
  group/<g>/<arm>/called/<call>/calling_summary.tsv         every network's own cut-off (cutoff_abs_pcor)
  group/<g>/<arm>/called/<call>/average/summary.tsv         (cross-check of the average cut-off)
  global/prior/<arm>/prior_edges.tsv                         (cross-check of the prior flag)
  sample/<s>/<s>.feature_matrix.parquet                      the z-scored metacell x feature matrix the networks were
                                                             fitted on (metacell counts, raw co-variation)
Panel: x = groups; one dot per sample = its fused-network pcor (side by side, sample-label order); filled = called in that
sample's own network, open = not; dark tick joined by a dotted line = that network's own cut-off on the dot's sign side;
translucent bar + line = the group's fused average pcor; dashed red = the fused average network's cut-off (+/-);
"k/n" = sample networks calling the pair. Descriptive: no test, no SE.
Checks (stop with CLEO-E591 when the run's files disagree): called == |pcor| > cut-off in every network; the average
cut-off in calling_summary.tsv == average/summary.tsv; the pairs_q prior flag == the pair's presence in prior_edges.tsv;
the average pcor == the mean of the samples' fused pcor (< 1e-12); every fused network present.
Outputs per pair <name> (default <label_1>_<label_2>): <name>_link_strength.{pdf,svg,png}, <name>_link_strength.tsv
(per group), <name>_per_sample.tsv (per sample: fused pcor, own cut-off, called, metacells, within-sample Pearson r),
<name>_raw_correlation_per_sample.tsv / _per_group.tsv (marginal co-variation of the two features in the feature
matrix: Pearson, Spearman, least-squares slope / intercept, x range; node_1 = x), <name>_per_metacell_z.tsv; plus
link_strength_caption.txt.
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sf_common import (np, pd, agree, check, fail, setting, get_ctx, read_tsv, read_parquet, apply_style, save_fig, write_tsv,  # noqa: E402
                       write_caption, done, INK, INK2)

ctx, _ = get_ctx()
CFG = ctx.cfg.get("link_strength") or {}
PAIRS = CFG.get("pairs") or []
if not PAIRS:
    fail("E592", "figures.summary.link_strength.pairs is empty (list of {node_1, node_2, label_1?, label_2?})")
G = list(CFG.get("groups") or [g for g in ctx.group_ids if not ctx.is_one_sample_group(g)])
for g in G:
    if g not in ctx.group_ids:
        fail("E592", f"figures.summary.link_strength.groups: {g!r} is not in figures.summary.groups")
    if ctx.is_one_sample_group(g):
        fail("E592", f"figures.summary.link_strength.groups: {g!r} has one sample (no fused sample networks)")
if not G:
    fail("E592", "figures.summary.link_strength: no group with more than one sample")
ARM = ctx.arm_with
THR = "#B2182B"
PQ_COLS = ("node_1", "node_2", "pcor", "q_perm", "called", "prior", "edge_type")


def tf(v):
    return str(v).strip().upper() == "TRUE" if not isinstance(v, (bool, np.bool_)) else bool(v)


feat = read_tsv(os.path.join(ctx.root, "global", "features", "selected_features.tsv"), ("feature",), "selected features")
FEAT = set(feat.feature.astype(str))
prior_tab = read_tsv(os.path.join(ctx.root, "global", "prior", ARM, "prior_edges.tsv"), ("node_1", "node_2"), "prior edges")
PRIOR = set(frozenset(p) for p in zip(prior_tab.node_1.astype(str), prior_tab.node_2.astype(str)))

pairs = []
names = set()
for i, p in enumerate(PAIRS):
    if not isinstance(p, dict) or not p.get("node_1") or not p.get("node_2"):
        fail("E592", f"figures.summary.link_strength.pairs[{i}] needs node_1 and node_2 ({p!r})")
    n1, n2 = str(p["node_1"]), str(p["node_2"])
    if n1 == n2:
        fail("E592", f"figures.summary.link_strength.pairs[{i}]: node_1 == node_2 ({n1})")
    miss = [n for n in (n1, n2) if n not in FEAT]
    if miss:
        fail("E592", f"figures.summary.link_strength.pairs[{i}]: {miss} not among the run's features "
                     "(global/features/selected_features.tsv; use the feature names exactly)")
    l1, l2 = str(p.get("label_1") or n1), str(p.get("label_2") or n2)
    nm = str(p.get("name") or re.sub(r"[^A-Za-z0-9._-]+", "_", f"{l1}_{l2}"))
    if nm in names:
        fail("E592", f"figures.summary.link_strength.pairs: two pairs have the output name {nm!r} (set name)")
    names.add(nm)
    pairs.append(dict(n1=n1, n2=n2, l1=l1, l2=l2, name=nm, key=frozenset((n1, n2))))

# ── read every pairs_q once (all pairs at a time) ──────────────────────────────────────────────────────────────────
KEYS = {p["key"] for p in pairs}


def pq_rows(path):
    d = read_tsv(path, PQ_COLS, "pair table")
    k = [frozenset(x) for x in zip(d.node_1.astype(str), d.node_2.astype(str))]
    d = d.assign(key=k)
    d = d[d.key.isin(KEYS)]
    out = {}
    for _, r in d.iterrows():
        agree(r.key not in out, f"{path}: pair {sorted(r.key)} listed twice")
        out[r.key] = r
    for kk in KEYS:
        agree(kk in out, f"{path}: pair {sorted(kk)} missing (pairs_q lists every pair of features)")
    return out


AVG, FUS, CUT = {}, {}, {}
for g in G:
    cdir = ctx.called_dir(g, ARM)
    cs = read_tsv(os.path.join(cdir, "calling_summary.tsv"), ("network", "cutoff_abs_pcor"), "calling summary")
    cs = dict(zip(cs.network.astype(str), cs.cutoff_abs_pcor.astype(float)))
    s2 = read_tsv(os.path.join(cdir, "average", "summary.tsv"), ("cutoff_abs_pcor",), "call summary")
    agree("average" in cs, f"{cdir}/calling_summary.tsv: no row for network average")
    agree(abs(cs["average"] - float(s2.cutoff_abs_pcor.iloc[0])) < 1e-15,
          f"{g}: average cut-off differs between calling_summary.tsv and average/summary.tsv")
    AVG[g] = (pq_rows(os.path.join(cdir, "average", "pairs_q.tsv.gz")), cs["average"])
    FUS[g] = {}
    for s in ctx.samples(g):
        net = f"fused_{s}"
        agree(net in cs, f"{cdir}/calling_summary.tsv: no row for {net}")
        FUS[g][s] = (pq_rows(os.path.join(cdir, net, "pairs_q.tsv.gz")), cs[net])

# feature matrices (only the listed features); reading parquet needs pyarrow in the figure environment
FM = {}
cols = sorted({n for p in pairs for n in (p["n1"], p["n2"])})
for g in G:
    for s in ctx.samples(g):
        f = os.path.join(ctx.root, "sample", s, f"{s}.feature_matrix.parquet")
        try:
            m = read_parquet(f, columns=["metacell"] + cols)
        except (KeyError, ValueError) as e:
            fail("E591", f"feature matrix {f}: cannot read metacell + {cols} ({e})")
        FM[s] = m

plt = apply_style(ctx)
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402

PT = CFG.get("font_pt") or {}
FS_TICK, FS_GROUP, FS_YT, FS_TITLE, FS_K, FS_LEG = (PT.get(k, d) for k, d in
                                                    (("tick", 9), ("group", 10), ("ytitle", 10), ("title", 11), ("k", 9),
                                                     ("legend", 8)))
W_MM, H_MM = CFG.get("width_mm", 110), CFG.get("height_mm", 90)
caps = []

for p in pairs:
    k = p["key"]
    rows_l, rows_s, rows_rc, rows_z = [], [], [], []
    for g in G:
        lab = ctx.label(g)
        a, cut = AVG[g]
        ra = a[k]
        pa = float(ra.pcor)
        agree(tf(ra.called) == (abs(pa) > cut), f"{g}/average: called != |pcor| > cut-off for {p['name']}")
        agree(tf(ra.prior) == (k in PRIOR), f"{g}/average: pairs_q prior flag != prior_edges.tsv for {p['name']}")
        fp = []
        for s in ctx.samples(g):
            d, c = FUS[g][s]
            r = d[k]
            v = float(r.pcor)
            called = tf(r.called)
            agree(called == (abs(v) > c), f"{g}/fused_{s}: called != |pcor| > cut-off for {p['name']}")
            m = FM[s]
            x, y = m[p["n1"]].astype(float).to_numpy(), m[p["n2"]].astype(float).to_numpy()
            rr = float(np.corrcoef(x, y)[0, 1])
            fp.append(v)
            rows_s.append(dict(condition=lab, sample_label=ctx.sample_label(s), sample=s, n_metacells=len(m), pcor_fused=v,
                               cut_sample_network=c, called_in_sample_network=called, r_within_sample=rr))
            sl = float(np.cov(x, y, ddof=1)[0, 1] / np.var(x, ddof=1))
            rows_rc.append(dict(sample=s, condition=lab, sample_label=ctx.sample_label(s), n_metacells=len(m), pearson_r=rr,
                                spearman_rho=float(pd.Series(x).corr(pd.Series(y), method="spearman")),
                                slope=sl, intercept=float(y.mean() - sl * x.mean()), x_min=float(x.min()),
                                x_max=float(x.max()), pcor_fused=v, called_in_sample_network=called))
            rows_z += [dict(condition=lab, sample_label=ctx.sample_label(s), sample=s, metacell=mc, x_z=xi, y_z=yi)
                       for mc, xi, yi in zip(m.metacell.astype(str), x, y)]
        agree(abs(np.mean(fp) - pa) < 1e-12, f"{g}: average pcor != mean of the fused sample pcor for {p['name']}")
        ss = [r for r in rows_s if r["condition"] == lab]
        rows_l.append(dict(condition=lab, pcor_average=pa, q_perm=float(ra.q_perm), called_average=tf(ra.called),
                           cutoff_average=cut, prior=k in PRIOR, edge_type=str(ra.edge_type),
                           k_sample_networks_calling=sum(r["called_in_sample_network"] for r in ss),
                           k_pos=sum(r["called_in_sample_network"] and r["pcor_fused"] > 0 for r in ss),
                           k_neg=sum(r["called_in_sample_network"] and r["pcor_fused"] < 0 for r in ss)))
    L = pd.DataFrame(rows_l)
    S = pd.DataFrame(rows_s)
    RC = pd.DataFrame(rows_rc)
    RCg = (RC.groupby("condition", sort=False).agg(median_pearson_r=("pearson_r", "median"),
                                             median_spearman_rho=("spearman_rho", "median"),
                                             min_pearson_r=("pearson_r", "min"), max_pearson_r=("pearson_r", "max"),
                                             median_pcor_fused=("pcor_fused", "median")).reset_index()
           .merge(L[["condition", "pcor_average", "q_perm", "called_average"]].rename(columns={"pcor_average": "pcor_fused_average"}),
                  on="condition"))
    nm = p["name"]
    write_tsv(ctx, L, f"{nm}_link_strength.tsv")
    write_tsv(ctx, S, f"{nm}_per_sample.tsv")
    write_tsv(ctx, RC, f"{nm}_raw_correlation_per_sample.tsv")
    write_tsv(ctx, RCg, f"{nm}_raw_correlation_per_group.tsv")
    write_tsv(ctx, pd.DataFrame(rows_z), f"{nm}_per_metacell_z.tsv")

    # ── panel ──────────────────────────────────────────────────────────────────────────────────────────────────────
    S["ytick"] = S.cut_sample_network * np.where(S.pcor_fused >= 0, 1, -1)
    xpos = {}
    for gi, g in enumerate(G, start=1):
        lab = ctx.label(g)
        sub = S[S.condition == lab].sort_values("sample_label")
        n = len(sub)
        for j, i in enumerate(sub.index):
            xpos[i] = gi + (j - (n - 1) / 2) * 0.13
    S["x"] = pd.Series(xpos)
    vals = np.r_[S.pcor_fused, S.ytick, L.pcor_average, L.cutoff_average, -L.cutoff_average, 0.0]
    if CFG.get("ylim"):
        ylo, yhi = (float(v) for v in CFG["ylim"])
        setting(ylo < vals.min() and vals.max() < yhi,
              f"{nm}: a value lies outside link_strength.ylim {CFG['ylim']} (range {vals.min():.4g}..{vals.max():.4g})")
    else:
        span = vals.max() - vals.min()
        ylo, yhi = vals.min() - 0.30 * span, vals.max() + 0.18 * span
    ky = yhi - 0.05 * (yhi - ylo)
    setting(ky > vals.max(), f"{nm}: the k/n labels would overlap the data (raise the upper end of link_strength.ylim)")
    fig, ax = plt.subplots(figsize=(W_MM / 25.4, H_MM / 25.4))
    ax.axhline(0, color="#9A9A9A", lw=0.6, zorder=1)
    for gi, g in enumerate(G, start=1):
        lab = ctx.label(g)
        r = L[L.condition == lab].iloc[0]
        col, tcol = ctx.colour(g), ctx.text_colour(g)
        ax.add_patch(Rectangle((gi - 0.39, min(0, r.pcor_average)), 0.78, abs(r.pcor_average), facecolor=col,
                               alpha=0.28, lw=0, zorder=1))
        ax.plot([gi - 0.39, gi + 0.39], [r.pcor_average] * 2, color=tcol, lw=2.0, zorder=2)
        for sgn in (1, -1):
            ax.plot([gi - 0.42, gi + 0.42], [sgn * r.cutoff_average] * 2, color=THR, lw=1.3, ls=(0, (2, 2)), zorder=2)
        sub = S[S.condition == lab]
        for _, d in sub.iterrows():
            ax.plot([d.x, d.x], [d.pcor_fused, d.ytick], color="#A8A8A8", lw=0.7, ls=(0, (1, 1)), zorder=3)
            ax.plot([d.x - 0.05, d.x + 0.05], [d.ytick] * 2, color=INK, lw=2.0, zorder=3)
            if d.called_in_sample_network:
                ax.scatter([d.x], [d.pcor_fused], s=34, facecolor=col, edgecolor=INK, lw=0.9, zorder=4)
            else:
                ax.scatter([d.x], [d.pcor_fused], s=34, facecolor="white", edgecolor=tcol, lw=1.3, zorder=4)
        ax.text(gi, ky, f"{int(r.k_sample_networks_calling)}/{len(sub)}", ha="center", va="center", fontsize=FS_K,
                fontweight="bold", color=tcol)
    ax.set_xlim(0.52, len(G) + 0.55)
    ax.set_ylim(ylo, yhi)
    if CFG.get("ytick_step"):
        st = float(CFG["ytick_step"])
        ax.set_yticks(np.arange(np.ceil(ylo / st) * st, yhi + 1e-12, st))
    dig = 2 if (yhi - ylo) >= 0.02 else 3
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.{dig}f}".replace("-", "\u2212")))
    ax.set_xticks(range(1, len(G) + 1))
    ax.set_xticklabels([ctx.label(g) for g in G], fontsize=FS_GROUP, fontweight="bold")
    for t, g in zip(ax.get_xticklabels(), G):
        t.set_color(ctx.text_colour(g))
    ax.tick_params(axis="y", labelsize=FS_TICK, colors=INK)
    ax.spines[["top", "right"]].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(INK2)
        ax.spines[sp].set_linewidth(0.6)
    ax.grid(axis="y", color="#EDEDED", lw=0.5)
    ax.set_axisbelow(True)
    ax.set_ylabel(f"Partial correlation ({p['l1']}\u2013{p['l2']})", fontsize=FS_YT, color=INK)
    ax.set_title(f"{p['l1']}\u2013{p['l2']} link strength, {CFG.get('unit_word', 'sample')} by "
                 f"{CFG.get('unit_word', 'sample')}", fontsize=FS_TITLE, fontweight="bold", loc="left", color=INK)
    hl = [Line2D([], [], ls="", marker="o", ms=5.5, mfc=ctx.colour(G[-1]), mec=INK, mew=0.9,
                 label=f"called in the {CFG.get('unit_word', 'sample')} network"),
          Line2D([], [], ls="", marker="o", ms=5.5, mfc="white", mec=INK2, mew=1.3, label="not called"),
          Line2D([], [], color=INK, lw=2.0, label=f"{CFG.get('unit_word', 'sample')} network cut-off"),
          Line2D([], [], color=THR, lw=1.3, ls=(0, (2, 2)), label="fused eGRN cut-off (\u00b1)"),
          Patch(facecolor="#BDBDBD", alpha=0.7, edgecolor="#6E6E6E", label="fused eGRN pcor")]
    fig.canvas.draw()
    pts = ax.transData.transform(np.c_[np.r_[S.x, S.x], np.r_[S.pcor_fused, S.ytick]])
    placed = None
    for loc in [CFG.get("legend_loc", "lower right"), "lower right", "lower left", "upper right", "upper left"]:
        leg = ax.legend(handles=hl, loc=loc, fontsize=FS_LEG, frameon=False, handlelength=1.6, borderaxespad=0.3)
        fig.canvas.draw()
        bb = leg.get_window_extent(fig.canvas.get_renderer())
        if not any(bb.x0 <= px <= bb.x1 and bb.y0 <= py <= bb.y1 for px, py in pts):
            placed = loc
            break
    if placed is None:
        leg.remove()
        ax.legend(handles=hl, loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=FS_LEG, frameon=False)
        placed = "outside"
    save_fig(ctx, fig, f"{nm}_link_strength")
    plt.close(fig)

    # ── caption (from the data) ────────────────────────────────────────────────────────────────────────────────────
    n_by = {ctx.label(g): len(ctx.samples(g)) for g in G}
    ca = [r.condition for r in L.itertuples() if r.called_average]
    kk = ", ".join(f"{r.k_sample_networks_calling}/{n_by[r.condition]} {r.condition}" for r in L.itertuples())
    vv = "; ".join(f"{r.condition} {r.pcor_average:+.4f} (q = {r.q_perm:.2g})" for r in L.itertuples())
    caps.append(
        f"{nm}: the {p['l1']}\u2013{p['l2']} link ({p['n1']} \u2013 {p['n2']}), {CFG.get('unit_word', 'sample')} by "
        f"{CFG.get('unit_word', 'sample')} ({ctx.call}, arm {ARM}). Each dot is one {CFG.get('unit_word', 'sample')}'s "
        "fused network (its own partial-correlation network, estimated jointly with the other samples of its group). "
        "Filled = called in that network; open = not called. The short black tick joined to each dot is that network's "
        "own calling cut-off, on the side of the dot's sign. The shaded bar and its line = the partial correlation in the "
        "group's fused eGRN (the average of its sample networks); dashed red = the fused eGRN's cut-off (\u00b1). "
        f"k/n = sample networks calling the link. Fused eGRN: {vv}; called in "
        f"{', '.join(ca) if ca else 'no'} fused eGRN{'s' if len(ca) != 1 else ''}; sample networks calling it: {kk}. "
        f"{'Supported by the prior.' if bool(L.prior.iloc[0]) else 'Not a prior pair (found from the data).'} "
        "Descriptive; no statistical test across groups.")
    print(L.to_string(index=False), flush=True)

write_caption(ctx, "link_strength_caption.txt", "\n\n".join(caps))
done()
