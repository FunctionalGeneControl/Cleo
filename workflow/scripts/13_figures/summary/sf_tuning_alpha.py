"""Summary figure: prior-strength (alpha) selection, per group (preprint supplementary F7).

Reads, per group of figures.summary.groups (arm figures.summary.arms.with), the calibration step's own tables:
  group/<g>/<arm>/calibration/{<sample>.calibration.tsv, calibration_summary.tsv, prior_strength.yaml}
  group/<g>/<arm>/ridge/<sample>.ridge.tsv                (cross-check: the alpha the fits used)
What is plotted (definitions from module 05):
  * per sample and alpha: held-out NLL (mean over the CV folds) at that alpha's best ridge lambda; delta = that minus the
    same sample's value at alpha = 0 (delta_nll_vs_noprior);
  * group objective = mean of the samples' deltas (no SE: approved style);
  * safety (safety_mode perm): alpha is safe for a sample if the built-in prior pcor < safety_margin x the edge cut
    (smallest |pcor| called at the permutation FDR at that alpha); safe for the group if safe in ALL samples;
  * chosen alpha (choice_rule best) = the group-safe alpha with the lowest group objective (= prior_strength.yaml a);
  * each sample's own best safe alpha = lowest delta among the alpha values safe for THAT sample.
Panels: (a) objective over the full grid, (b) each sample's own best safe alpha, (c) zoom alpha <= tuning.alpha_zoom_max
with sample lines + group mean, (d) the safety rule. 1-sample groups (no fusion; the objective is that one sample) are
checked the same way and written to alpha_selection_one_sample_groups.tsv, not plotted (tuning.plot_one_sample_groups).
Outputs: alpha_selection.{pdf,svg,png}, alpha_selection_{per_sample,per_group,own_best_per_sample}.tsv,
alpha_selection_one_sample_groups.tsv (when there is one), alpha_selection_caption.txt.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sf_common import (np, pd, check, agree, setting, fail, get_ctx, read_tsv, read_yaml, apply_style, save_fig, write_tsv,  # noqa: E402
                       write_caption, done, INK, INK2, GRID)

UNSAFE = "#D9D9D9"
CAL_COLS = ("sample", "a", "best_lambda", "min_mean_nll", "builtin_prior_pcor_max", "edge_cut", "safety_margin", "safe",
            "n_failed_fits", "per_fold_nll", "delta_nll_vs_noprior", "safety_mode")


def load_group(ctx, g):
    arm = ctx.arm_with
    cdir = os.path.join(ctx.group_dir(g, arm), "calibration")
    samples = ctx.samples(g, arm)
    tabs = []
    grid = None
    for s in samples:
        p = os.path.join(cdir, f"{s}.calibration.tsv")
        t = read_tsv(p, CAL_COLS, "calibration table")
        agree((t["sample"] == s).all(), f"{p}: sample column != {s}")
        if grid is None:
            grid = list(t.a)
        agree(list(t.a) == grid, f"{p}: alpha grid differs from the other samples of {g}")
        agree((t.n_failed_fits == 0).all(), f"{p}: failed fits")
        mode = t.safety_mode.iloc[0]
        agree((t.safety_mode == mode).all(), f"{p}: mixed safety modes")
        if mode == "perm":
            for c in ("edge_cut_perm", "safe_perm"):
                if c not in t.columns:
                    fail("E591", f"{p}: safety_mode perm but no column {c}")
            agree(np.allclose(t.edge_cut, t.edge_cut_perm) and (t.safe == t.safe_perm).all(), f"{p}: perm edge cut / safe")
        agree(((t.builtin_prior_pcor_max < t.safety_margin * t.edge_cut) == t.safe).all(), f"{p}: safety rule recompute differs")
        agree(np.allclose(t.delta_nll_vs_noprior, t.min_mean_nll - t.min_mean_nll[t.a == 0].iloc[0]), f"{p}: delta vs alpha 0")
        nll_folds = t.per_fold_nll.astype(str).str.split(",").apply(lambda v: np.mean([float(x) for x in v]))
        agree(np.allclose(nll_folds, t.min_mean_nll, rtol=1e-9), f"{p}: per-fold mean != min_mean_nll")
        tabs.append(t)
    tab = pd.concat(tabs)
    summ = read_tsv(os.path.join(cdir, "calibration_summary.tsv"),
                    ("a", "mean_delta_nll_vs_noprior", "safe_all_samples", "recommended"), "calibration summary")
    st = read_yaml(os.path.join(cdir, "prior_strength.yaml"))
    agree(sorted(st["samples"]) == sorted(samples), f"{g}: prior_strength.yaml samples {st['samples']} != {samples}")
    setting(st.get("choice_rule") == "best", f"{g}: choice_rule {st.get('choice_rule')} (this figure shows choice_rule best)")
    agg = tab.groupby("a").agg(mean_delta=("delta_nll_vs_noprior", "mean"), safe_all=("safe", "all")).reset_index()
    m = agg.merge(summ, on="a")
    agree(len(m) == len(agg) == len(summ), f"{g}: calibration summary grid != sample grid")
    agree(np.allclose(m.mean_delta, m.mean_delta_nll_vs_noprior) and (m.safe_all == m.safe_all_samples).all(),
          f"{g}: group objective / safety recompute != calibration_summary.tsv")
    safe_a = list(agg.a[agg.safe_all])
    agree(safe_a == [float(x) for x in st["safe_a"]], f"{g}: safe a {safe_a} != yaml {st['safe_a']}")
    a_best = float(agg[agg.safe_all].sort_values("mean_delta").a.iloc[0])
    agree(a_best == float(st["a"]), f"{g}: chosen a recomputed {a_best} != prior_strength.yaml {st['a']}")
    agree(float(summ.a[summ.recommended].iloc[0]) == a_best and summ.recommended.sum() == 1, f"{g}: recommended a")
    for s in samples:
        r = read_tsv(os.path.join(ctx.group_dir(g, arm), "ridge", f"{s}.ridge.tsv"), ("a", "lambda_min"), "ridge table")
        agree(float(r.a.iloc[0]) == a_best, f"{g}/{s}: ridge table a {r.a.iloc[0]} != chosen {a_best}")
        bl = float(tab[(tab["sample"] == s) & (tab.a == a_best)].best_lambda.iloc[0])
        agree(abs(float(r.lambda_min.iloc[0]) / bl - 1) < 1e-9, f"{g}/{s}: ridge lambda_min != calibration best lambda")
    lab = ctx.label(g)
    rows = [dict(condition=lab, group=g, sample=r["sample"], sample_label=ctx.sample_label(r["sample"]), alpha=r.a,
                 heldout_nll=r.min_mean_nll, delta_nll_vs_alpha0=r.delta_nll_vs_noprior, best_lambda=r.best_lambda,
                 builtin_prior_pcor=r.builtin_prior_pcor_max, edge_cut=r.edge_cut, safety_margin=r.safety_margin,
                 safety_threshold=r.safety_margin * r.edge_cut, safe_for_sample=bool(r.safe))
            for _, r in tab.iterrows()]
    grows = [dict(condition=lab, group=g, alpha=r.a, mean_delta_nll_vs_alpha0=r.mean_delta_nll_vs_noprior,
                  safe_all_samples=bool(r.safe_all_samples), chosen=r.a == a_best) for _, r in summ.iterrows()]
    return pd.DataFrame(rows), pd.DataFrame(grows), a_best, grid, samples


def main():
    ctx, _ = get_ctx()
    tc = {"alpha_zoom_max": 0.03, "plot_one_sample_groups": False, "sample_word": "sample", **(ctx.cfg.get("tuning") or {})}
    zmax = float(tc["alpha_zoom_max"])
    word = tc["sample_word"]
    groups = [g for g in ctx.group_ids if tc["plot_one_sample_groups"] or not ctx.is_one_sample_group(g)]
    one = [g for g in ctx.group_ids if g not in groups]
    setting(groups, "no group with more than one sample to plot")
    Ds, Gs, chosen, grids, SAMP = [], [], {}, [], {}
    for g in groups:
        d, gg, a, grid, smp = load_group(ctx, g)
        Ds.append(d); Gs.append(gg); chosen[g] = a; grids.append(grid); SAMP[g] = smp
    agree(all(x == grids[0] for x in grids), "groups were calibrated on different alpha grids")
    A_GRID = grids[0]
    D = pd.concat(Ds, ignore_index=True); G = pd.concat(Gs, ignore_index=True)
    own = (D[D.safe_for_sample].sort_values("delta_nll_vs_alpha0", kind="mergesort").groupby("sample").head(1)
           [["condition", "sample", "sample_label", "alpha", "delta_nll_vs_alpha0"]]
           .rename(columns={"alpha": "own_best_safe_alpha"}))
    agree(len(own) == D["sample"].nunique(), "a sample has no safe alpha (alpha = 0 is always safe)")
    write_tsv(ctx, D, "alpha_selection_per_sample.tsv")
    write_tsv(ctx, G, "alpha_selection_per_group.tsv")
    write_tsv(ctx, own, "alpha_selection_own_best_per_sample.tsv")
    one_rows = []
    for g in one:
        d, _, a, grid, _ = load_group(ctx, g)
        agree(grid == A_GRID, f"{g}: alpha grid differs from the plotted groups")
        one_rows.append(d); chosen[g] = a
    if one_rows:
        write_tsv(ctx, pd.concat(one_rows, ignore_index=True), "alpha_selection_one_sample_groups.tsv")
    print("chosen alpha:", chosen, flush=True)

    # ── plot ──
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    st = ctx.cfg["style"]
    fs, ts = st["font_size"], st["tick_size"]
    plt = apply_style(ctx, {"xtick.labelsize": ts, "ytick.labelsize": ts, "axes.spines.top": False,
                            "axes.spines.right": False, "axes.edgecolor": INK2, "xtick.color": INK2,
                            "ytick.color": INK2, "axes.labelcolor": INK, "text.color": INK})
    K = len(groups)
    per_sample_col = bool(ctx.cfg.get("sample_colours"))
    nmax = max(len(SAMP[g]) for g in groups)
    nsamp = {len(SAMP[g]) for g in groups}
    n_txt = f"{nsamp.pop()} {word}s" if len(nsamp) == 1 else f"{word}s"
    fig = plt.figure(figsize=((300 if K >= 3 else 270) / 25.4, 310 / 25.4))
    gs = fig.add_gridspec(3, K + 1, height_ratios=[1.1, 1, 1], width_ratios=[1] * K + [0.82 if K >= 3 else 0.9],
                          hspace=0.62, wspace=0.42)
    top = gs[0, :].subgridspec(1, 2, width_ratios=[2.05, 1.6 if K >= 3 else 1.25], wspace=0.32 if K >= 3 else 0.34)
    LAB = {g: ctx.label(g) for g in groups}
    COL = {g: ctx.colour(g) for g in groups}
    TXT = {g: ctx.text_colour(g) for g in groups}

    # (a) full grid
    ax = fig.add_subplot(top[0, 0]); xi = {a: i for i, a in enumerate(A_GRID)}
    step = 0.12 if K >= 3 else 0.14
    for k, g in enumerate(groups):
        d = G[G.group == g].sort_values("alpha"); x = d.alpha.map(xi) + (k - (K - 1) / 2) * step
        ax.plot(x, d.mean_delta_nll_vs_alpha0, color=COL[g], lw=2, zorder=2)
        ax.scatter(x[d.safe_all_samples], d.mean_delta_nll_vs_alpha0[d.safe_all_samples], s=46, color=COL[g],
                   edgecolor=INK, lw=0.6, zorder=3)
        ax.scatter(x[~d.safe_all_samples], d.mean_delta_nll_vs_alpha0[~d.safe_all_samples], s=46, facecolor="white",
                   edgecolor=COL[g], lw=1.6, zorder=3)
    ax.axhline(0, color=INK2, lw=0.8, ls=":")
    ax.set_xticks(range(len(A_GRID))); ax.set_xticklabels([f"{a:g}" for a in A_GRID], rotation=55, ha="right")
    ax.set_xlabel("Prior strength α (grid points, evenly spaced)")
    ax.set_ylabel(f"Δ held-out NLL vs α = 0\n(mean of {n_txt})")
    ax.set_title("a  Calibration objective over the full grid", loc="left", fontweight="bold", fontsize=fs)
    ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
    h = [Line2D([], [], color=COL[g], lw=2, marker="o", mec=INK, mew=0.6, ms=7, label=LAB[g]) for g in groups]
    h += [Line2D([], [], ls="", marker="o", mfc="white", mec=INK2, mew=1.6, ms=7, label=f"unsafe in ≥ 1 {word}")]
    ax.legend(handles=h, frameon=False, fontsize=fs, loc="upper left", handlelength=1.6)

    # (b) each sample's own best safe alpha
    ax = fig.add_subplot(top[0, 1])
    for k, g in enumerate(groups):
        d = own[own["sample"].isin(SAMP[g])].set_index("sample").loc[SAMP[g]].reset_index()
        xs = np.zeros(len(d))
        for _, idx in d.groupby("own_best_safe_alpha").groups.items():
            n = len(idx); xs[list(idx)] = (np.arange(n) - (n - 1) / 2) * (0.16 if nmax > 3 else 0.2)
        cols = [ctx.sample_colour(s, g) for s in d["sample"]]
        ax.scatter(k + xs, d.own_best_safe_alpha, s=80 if nmax > 3 else 110, color=cols, edgecolor=INK, lw=0.6, zorder=3)
        ax.plot([k - 0.45, k + 0.45], [chosen[g]] * 2, color=INK, lw=1.6, ls=(0, (4, 2)), zorder=4)
    ax.set_xticks(range(K)); ax.set_xticklabels([LAB[g] for g in groups], fontsize=fs)
    for t, g in zip(ax.get_xticklabels(), groups):
        t.set_color(TXT[g])
    ax.set_xlim(-0.6, K - 0.4)
    ytop = max(own.own_best_safe_alpha.max(), max(chosen[g] for g in groups))
    yt = [a for a in A_GRID if a <= ytop + 1e-12]
    ax.set_yticks(yt); ax.set_yticklabels([f"{a:g}" for a in yt])
    ax.set_ylim(-0.001, ytop * 1.3 + 0.0001)
    ax.set_ylabel(f"{word.capitalize()}'s best safe α")
    ax.set_title(f"b  Per {word}", loc="left", fontweight="bold", fontsize=fs)
    ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.legend(handles=[Line2D([], [], color=INK, lw=1.6, ls=(0, (4, 2)), label="group's chosen α")], frameon=False,
              fontsize=fs, loc="upper left")

    xr = zmax * 1.05

    def unsafe_band(ax, gz):
        unsafe = gz.alpha[~gz.safe_all_samples]
        if len(unsafe):
            last_safe = gz.alpha[gz.safe_all_samples & (gz.alpha < unsafe.min())].max()
            agree(not gz.safe_all_samples[gz.alpha > unsafe.min()].any(), "unsafe alphas not contiguous")
            ax.axvspan((last_safe + unsafe.min()) / 2, xr, color=UNSAFE, alpha=0.6, lw=0, zorder=0)

    def zoom_axes(ax):
        ax.set_xlim(-zmax * 0.05, xr)
        tk = [v for v in np.linspace(0, zmax, 4)]
        ax.set_xticks(tk); ax.set_xticklabels([f"{v:g}" for v in np.round(tk, 6)])
        ax.set_xlabel("Prior strength α")

    # (c) zoom
    dz = D[D.alpha <= zmax]
    yl = (dz.delta_nll_vs_alpha0.min() - 0.15, dz.delta_nll_vs_alpha0.max() + 0.15)
    for k, g in enumerate(groups):
        ax = fig.add_subplot(gs[1, k]); d = dz[dz.group == g]
        gz = G[(G.group == g) & (G.alpha <= zmax)].sort_values("alpha")
        unsafe_band(ax, gz)
        for s in SAMP[g]:
            ds = d[d["sample"] == s].sort_values("alpha")
            ax.plot(ds.alpha, ds.delta_nll_vs_alpha0, color=ctx.sample_colour(s, g) if per_sample_col else TXT[g],
                    lw=1.6 if per_sample_col else 1.1, alpha=0.9 if per_sample_col else 0.75, zorder=1)
        ax.plot(gz.alpha, gz.mean_delta_nll_vs_alpha0, color=INK, lw=2.4, marker="o", ms=6, mfc=COL[g], mec=INK, zorder=3)
        c = gz[gz.chosen].iloc[0]
        ax.scatter([c.alpha], [c.mean_delta_nll_vs_alpha0], s=260, facecolor="none", edgecolor=INK, lw=2, zorder=4)
        ax.annotate(f"chosen\nα = {c.alpha:g}", (c.alpha, c.mean_delta_nll_vs_alpha0), xytext=(zmax * 0.15, yl[1] - 0.05),
                    fontsize=fs, ha="left", va="top", arrowprops=dict(arrowstyle="-", color=INK, lw=0.8))
        ax.axhline(0, color=INK2, lw=0.8, ls=":"); ax.set_ylim(*yl); zoom_axes(ax)
        ax.set_title(("c  " if k == 0 else "") + LAB[g], loc="left", fontweight="bold", fontsize=fs, color=TXT[g])
        if k == 0:
            ax.set_ylabel("Δ held-out NLL vs α = 0")
    lax = fig.add_subplot(gs[1, K]); lax.axis("off")
    if per_sample_col:
        hs = [Line2D([], [], color=ctx.sample_colour(s, g), lw=1.6, label=ctx.sample_label(s)) for g in groups for s in SAMP[g]]
    else:
        hs = [Line2D([], [], color=INK2, lw=1.1, label=word)]
    lax.legend(handles=hs + [Line2D([], [], color=INK, lw=2.4, marker="o", ms=6, mfc="white", mec=INK, label=f"mean of\n{n_txt}"),
                             Line2D([], [], ls="", marker="o", ms=15, mfc="none", mec=INK, mew=2, label="chosen α"),
                             Patch(color=UNSAFE, alpha=0.6, label=f"unsafe α (fails\nin ≥ 1 {word})")],
               loc="center left", frameon=False, fontsize=fs, handlelength=1.6, labelspacing=0.45 if per_sample_col else 0.9)

    # (d) safety rule
    ymax = dz.safety_threshold.max() * 1.12
    margins = sorted(D.safety_margin.unique())
    mtxt = f"{margins[0]:g}" if len(margins) == 1 else "margin"
    for k, g in enumerate(groups):
        ax = fig.add_subplot(gs[2, k]); d = dz[dz.group == g]
        gz = G[(G.group == g) & (G.alpha <= zmax)].sort_values("alpha")
        unsafe_band(ax, gz)
        for j, s in enumerate(SAMP[g]):
            ds = d[d["sample"] == s]
            off = (j - (len(SAMP[g]) - 1) / 2) * zmax * 0.02 if per_sample_col else 0
            ax.scatter(ds.alpha + off, ds.safety_threshold, s=38 if per_sample_col else 30,
                       color=ctx.sample_colour(s, g) if per_sample_col else COL[g], edgecolor=INK, lw=0.5, zorder=2)
        bi = d.groupby("alpha").builtin_prior_pcor.max().reset_index()
        ax.plot(bi.alpha, bi.builtin_prior_pcor, color=INK, lw=2, zorder=3)
        ax.set_ylim(0, ymax); zoom_axes(ax)
        ax.set_title(("d  " if k == 0 else "") + LAB[g], loc="left", fontweight="bold", fontsize=fs, color=TXT[g])
        if k == 0:
            ax.set_ylabel("Partial correlation")
    lax = fig.add_subplot(gs[2, K]); lax.axis("off")
    lax.legend(handles=[Line2D([], [], ls="", marker="o", ms=7, mfc=INK2, mec=INK,
                               label=f"{mtxt} × weakest\ncalled |pcor|\n(at the edge cut),\none per {word}"
                                     + ("\n(colours as in c)" if per_sample_col else "")),
                        Line2D([], [], color=INK, lw=2, label="built-in prior\npcor (= α)")],
               loc="center left", frameon=False, fontsize=fs, handlelength=1.6, labelspacing=1.0)
    save_fig(ctx, fig, "alpha_selection")
    check("paired_se" not in open(ctx.path("alpha_selection_per_group.tsv")).read(), "SE must not be reported")
    cap = (f"Prior strength (α) selection. (a) Calibration objective: mean over the {word}s of a group of the held-out "
           f"NLL change vs α = 0 at each α's best ridge penalty; open points = unsafe in ≥ 1 {word}. (b) Each {word}'s own "
           f"best safe α; dashed = the group's chosen α. (c) Zoom α ≤ {zmax:g}: {word} lines and the group mean; circled = "
           f"chosen α; grey = unsafe α. (d) Safety rule: built-in prior pcor (= α) vs {mtxt} × the weakest called |pcor| of "
           f"each {word}. Chosen α: " + ", ".join(f"{ctx.label(g)} {chosen[g]:g}" for g in chosen) + ".")
    if one:
        cap += " 1-sample groups (" + ", ".join(ctx.label(g) for g in one) + ") are not plotted (values in the TSV)."
    write_caption(ctx, "alpha_selection_caption.txt", cap)
    done()


if __name__ == "__main__":
    main()
