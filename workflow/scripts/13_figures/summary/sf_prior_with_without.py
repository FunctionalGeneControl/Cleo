"""Summary figure: networks called with vs without the prior (preprint Fig 1d, percent version).

x = every per-sample network (single_<s>; a 1-sample group's ridge_<s>) in group order, then each multi-sample group's
fused AVERAGE network; arms = figures.summary.arms.with ('with prior', dark) vs .without ('without prior', light).
Prior pair = unordered node pair of global/prior/<with arm>/prior_edges.tsv with both nodes among the run's features
(global/features/selected_features.tsv). The without-prior arm is scored against the SAME prior pairs.
  Top:    prior pairs called. prior_with_without.top_axis: count (default; raw n, exact right axis n / N_prior x 100,
          upright bar labels) or pct (% of N_prior, rotated bar labels = n). No label = 0.
  Bottom: RAW non-prior edge counts, axis from 0.
Checks (fail hard): summary n_called = edge rows; no duplicate pairs; every node a feature; with-prior arm: the edge
file's prior flag and the summary's n_prior_called = the recount; prior + non-prior = total; bar labels do not overlap.
Outputs: prior_with_without.{pdf,svg,png}, prior_with_without_table.tsv (rounded to 3 decimals), caption.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sf_common import (np, pd, check, agree, setting, fail, get_ctx, read_tsv, read_called, pair_set, apply_style, save_fig,  # noqa: E402
                       write_tsv, write_caption, done)


def main():
    ctx, _ = get_ctx()
    pc = {"top_axis": "count", "group_order": None, "width_mm": None, "pct_tick_step": 5, "bar_label_size": 12,
          **(ctx.cfg.get("prior_with_without") or {})}
    if pc["top_axis"] not in ("count", "pct"):
        fail("E592", f"prior_with_without.top_axis {pc['top_axis']!r} (count | pct)")
    st = ctx.cfg["style"]
    fs = st["font_size"]
    order = pc["group_order"] or ctx.group_ids
    setting(set(order) <= set(ctx.group_ids), f"prior_with_without.group_order {order} names groups not in figures.summary.groups")
    aw, an = ctx.arm_with, ctx.arm_without

    feat = set(read_tsv(os.path.join(ctx.root, "global", "features", "selected_features.tsv"), ("feature",), "features").feature)
    pr = read_tsv(os.path.join(ctx.root, "global", "prior", aw, "prior_edges.tsv"), ("node_1", "node_2"), "prior edges")
    agree((pr.node_1 != pr.node_2).all(), "prior_edges.tsv has self pairs")
    P = set(p for p in pair_set(pr.node_1, pr.node_2) if p <= feat)
    NP = len(P)
    agree(NP > 0, "no prior pair among the run's features")

    NETS = []   # (group, network, display, kind, sample-or-None)
    for g in order:
        smp = ctx.samples(g)
        nets = ctx.sample_networks(g, aw)
        want = [f"ridge_{smp[0]}"] if len(smp) == 1 else [f"single_{s}" for s in smp]
        for arm in (aw, an):
            agree(sorted(ctx.sample_networks(g, arm)) == sorted(want), f"{g}/{arm}: per-sample networks {ctx.sample_networks(g, arm)} != {want}")
        for s, n in zip(smp, want):
            NETS.append((g, n, ctx.sample_label(s), "single", s))
        del nets
    for g in order:
        if len(ctx.samples(g)) > 1:
            NETS.append((g, "average", ctx.label(g), "fused_average", None))

    rows = []
    for g, net, disp, kind, s in NETS:
        r = dict(kind=kind, group=g, network=net, display=disp, n_prior_pairs=NP)
        for arm, tag in ((aw, "with"), (an, "without")):
            df, sm = read_called(ctx, g, arm, net, ("network", "node_1", "node_2", "prior"))
            d = ctx.called_dir(g, arm, net)
            agree((df.network == net).all(), f"{d}: network column != {net}")
            e = pair_set(df.node_1, df.node_2)
            agree(len(e) == len(df), f"{d}: duplicate pairs")
            agree(all(p <= feat for p in e), f"{d}: an edge node is not a run feature")
            agree(sm.network == net and int(sm.n_called) == len(e), f"{d}: summary n_called {sm.n_called} != {len(e)}")
            n_pr = len(e & P)
            if arm == aw:
                flag = set(frozenset(p) for p, f in zip(zip(df.node_1, df.node_2), df.prior.astype(str).str.upper() == "TRUE") if f)
                agree(flag == (e & P), f"{d}: the edge file's prior flag != the recount")
                if "n_prior_called" in sm.index:
                    agree(int(sm.n_prior_called) == n_pr, f"{d}: summary n_prior_called {sm.n_prior_called} != {n_pr}")
            r[f"total_{tag}"] = len(e); r[f"prior_called_{tag}"] = n_pr; r[f"nonprior_{tag}"] = len(e - P)
        rows.append(r)
    t = pd.DataFrame(rows)
    for tag in ("with", "without"):
        check((t[f"prior_called_{tag}"] <= NP).all(), "prior n > N_prior")
        check((t[f"prior_called_{tag}"] + t[f"nonprior_{tag}"] == t[f"total_{tag}"]).all(), "prior + non-prior != total")
        t[f"prior_pct_of_Nprior_{tag}"] = 100 * t[f"prior_called_{tag}"] / NP
        t[f"nonprior_pct_of_total_{tag}"] = 100 * t[f"nonprior_{tag}"] / t[f"total_{tag}"]
    tab_cols = ["kind", "group", "network", "display", "n_prior_pairs"] + [
        f"{c}_{tag}" for tag in ("with", "without") for c in
        ("total", "prior_called", "nonprior", "prior_pct_of_Nprior", "nonprior_pct_of_total")]
    write_tsv(ctx, t[tab_cols].round(3), "prior_with_without_table.tsv")

    # ── plot ──
    import matplotlib.ticker as mt
    plt = apply_style(ctx)
    # x: per-sample networks in group blocks (gap 0.3 between blocks), then the fused averages spaced 1.2
    xs, seps, blocks, pos = [], [], [], 0.0
    single = t[t.kind == "single"]
    for i, g in enumerate(order):
        n = int((single.group == g).sum())
        if i > 0:
            seps.append(pos - 0.35); pos += 0.3
        blocks.append((g, pos + (n - 1) / 2))
        xs += list(pos + np.arange(n)); pos += n
    nf = int((t.kind == "fused_average").sum())
    fx = [pos + 1.0 + 1.2 * j for j in range(nf)]
    if nf:
        seps.append((xs[-1] + fx[0]) / 2)
        seps += [(fx[j] + fx[j + 1]) / 2 for j in range(nf - 1)]
    x = np.array(xs + fx)
    w, gp = 0.42, 0.04
    xw, xn = x - (w + gp) / 2, x + (w + gp) / 2
    pct = pc["top_axis"] == "pct"
    pw = t.prior_pct_of_Nprior_with if pct else t.prior_called_with
    pn = t.prior_pct_of_Nprior_without if pct else t.prior_called_without
    width = pc["width_mm"] or max(234, 340 * len(x) / 18)
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(width / 25.4, 8.6), sharex=True,
                                 gridspec_kw={"height_ratios": [1.15, 1], "hspace": 0.10})
    BW = a1.bar(xw, pw, w, color="#3A3A3A", label="with prior")
    BN = a1.bar(xn, pn, w, color="#B0B0B0", label="without prior")
    LAB = pc["bar_label_size"]; off = max(pw) * 0.02; LABELS = []
    rot = 90 if pct else 0
    for xi, v, n in zip(xw, pw, t.prior_called_with):
        if n > 0:
            LABELS.append((a1.text(xi, v + off, str(n), ha="center", va="bottom", fontsize=LAB, color="#333333", rotation=rot), "with"))
    for xi, v, n in zip(xn, pn, t.prior_called_without):
        if n > 0:
            LABELS.append((a1.text(xi, v + off, str(n), ha="center", va="bottom", fontsize=LAB, color="#777777", rotation=rot), "without"))
    a1.set_ylim(0, max(pw) * 1.30)
    a1r = None
    if pct:
        a1.set_ylabel(f"Prior pairs called\n(% of {NP}; labels: n)", fontsize=fs)
    else:
        a1.set_ylabel("Prior pairs called (n)", fontsize=fs)
        to_pct, to_n = (lambda n: n / NP * 100), (lambda p: p * NP / 100)
        a1r = a1.secondary_yaxis("right", functions=(to_pct, to_n))
        a1r.set_ylabel(f"% of prior network ({NP} pairs)", fontsize=fs)
        a1r.yaxis.set_major_locator(mt.MultipleLocator(pc["pct_tick_step"])); a1r.tick_params(labelsize=fs)
    LEG1 = a1.legend(frameon=False, fontsize=fs, loc="upper left", ncol=1, handlelength=1.2)
    a2.scatter(x, t.nonprior_with, s=80, color="#3A3A3A", label="with prior", zorder=3, clip_on=False)
    a2.scatter(x, t.nonprior_without, s=100, marker="D", facecolor="none", edgecolor="#A0A0A0", lw=2, clip_on=False,
               label="without prior", zorder=4)
    a2.set_ylim(0, max(t.nonprior_with.max(), t.nonprior_without.max()) * 1.10)
    a2.yaxis.set_major_formatter(mt.StrMethodFormatter("{x:,.0f}"))
    a2.set_ylabel("Non-prior edges called\n(n)", fontsize=fs)
    a2.legend(frameon=False, fontsize=fs, loc="upper left", ncol=1, handlelength=1.2)
    for a in (a1, a2):
        a.grid(axis="y", color="#E5E5E5", lw=0.8); a.set_axisbelow(True); a.spines[["top", "right"]].set_visible(False)
        a.tick_params(labelsize=fs)
        for v in seps:
            a.axvline(v, color="#999999", ls=":", lw=1)
    a2.set_xticks(x); a2.set_xticklabels(t.display, rotation=90, fontsize=fs, fontweight="bold")
    for lab, (_, r) in zip(a2.get_xticklabels(), t.iterrows()):
        lab.set_color(ctx.sample_colour(next(n[4] for n in NETS if n[1] == r.network and n[0] == r.group), r.group)
                      if r.kind == "single" and ctx.cfg.get("sample_colours") else ctx.text_colour(r.group))
    tr = a1.get_xaxis_transform()
    a1.text(np.mean(xs), 1.10, "Single-sample", ha="center", va="bottom", fontsize=fs, fontweight="bold", transform=tr)
    if nf:
        a1.text(np.mean(fx), 1.10, "Fused", ha="center", va="bottom", fontsize=fs, fontweight="bold", transform=tr)
    for g, xc in blocks:
        a1.text(xc, 1.02, ctx.label(g), ha="center", va="bottom", fontsize=fs, fontweight="bold",
                color=ctx.text_colour(g), transform=tr)
    fig.canvas.draw()
    if a1r is not None:   # the right axis is an exact rescale of the left one
        yl, yr = a1.get_ylim(), a1r.get_ylim()
        check(all(abs(l / NP * 100 - r) < 1e-9 for l, r in zip(yl, yr)), f"right axis {yr} != left {yl} x 100/{NP}")
        for v in [v for v in a1r.get_yticks() if yr[0] - 1e-9 <= v <= yr[1] + 1e-9]:
            yd_r = a1r.transData.transform((0, v))[1]; yd_l = a1.transData.transform((0, v * NP / 100))[1]
            check(abs(yd_r - yd_l) < 1e-6, f"right-axis tick {v}% misplaced")
    # bar labels must not overlap each other, any bar, the legend, a separator or the axes edge
    ren = fig.canvas.get_renderer()
    BB = [(tx.get_window_extent(ren), arm, tx.get_text()) for tx, arm in LABELS]
    ax_bb = a1.get_window_extent(ren); leg_bb = LEG1.get_window_extent(ren)
    bars = [b.get_window_extent(ren) for b in list(BW) + list(BN)]
    sep_px = [a1.transData.transform((v, 0))[0] for v in seps]
    for i, (bi, ai, ti) in enumerate(BB):
        for bj, aj, tj in BB[i + 1:]:
            check(not bi.overlaps(bj), f"bar labels overlap: {ti} ({ai}) and {tj} ({aj}); widen prior_with_without.width_mm")
        for bb in bars:
            if bb.height > 0:
                check(not bi.overlaps(bb), f"bar label {ti} ({ai}) overlaps a bar")
        check(not bi.overlaps(leg_bb), f"bar label {ti} overlaps the legend")
        check(all(not (bi.x0 <= px <= bi.x1) for px in sep_px), f"bar label {ti} touches a separator")
        check(ax_bb.x0 < bi.x0 and bi.x1 < ax_bb.x1 and bi.y1 < ax_bb.y1, f"bar label {ti} outside the axes")
    save_fig(ctx, fig, "prior_with_without")
    s = t[t.kind == "single"].prior_called_without; f = t[t.kind == "fused_average"].prior_called_without
    rng = lambda v: f"{v.min()}-{v.max()}" if len(v) and v.min() != v.max() else (f"{v.min()}" if len(v) else "none")  # noqa: E731
    top = (f"prior pairs called (% of the {NP} prior pairs among the run's features); numbers on bars = n called"
           if pct else f"prior pairs called (n, left axis; right axis = % of the {NP} prior pairs among the run's "
                       f"features); numbers on bars = n called")
    cap = (f"Top: {top}; no label = 0. Bottom: non-prior edges called (raw counts). With prior = {aw} prior arm (dark); "
           f"without prior = {an} arm (light); call {ctx.call}. Without the prior, prior pairs still called by chance: "
           f"{rng(s)} (single-sample), {rng(f)} (fused). Single-sample = the per-sample networks; Fused = fused group "
           f"averages.")
    write_caption(ctx, "prior_with_without_caption.txt", cap)
    done()


if __name__ == "__main__":
    main()
