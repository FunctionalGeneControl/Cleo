"""Summary figure: ridge penalty (lambda_R) selection per sample (preprint supplementary F8).

Reads group/<g>/<arm>/ridge/<sample>.{ridge,folds}.tsv (curve_lambda / curve_mean_nll = the CV curve, mean over folds of
the held-out NLL at the group's chosen alpha), calibration/prior_strength.yaml (alpha) and fusion/fusion_cv.tsv
(lambda the fusion fit used; a 1-sample group has no fusion: its network is ridge-only).
lambda_min = the curve minimum = the value used downstream (fusion diagonal = lambda_min x n metacells). lambda_1se and
the SE are checked but NOT shown or written (approved style: no SE).
One panel per multi-sample group, samples overlaid, y = held-out NLL minus the sample's own minimum. 1-sample groups are
checked and written to lambda_ridge_one_sample_groups{,_curves}.tsv, not plotted.
Outputs: lambda_ridge_selection.{pdf,svg,png}, lambda_ridge_selection_{per_sample,curves}.tsv, caption.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sf_common import (np, pd, check, agree, setting, get_ctx, read_tsv, read_yaml, apply_style, save_fig, write_tsv,  # noqa: E402
                       write_caption, done, INK, INK2, GRID)


def shades(base, n, lo, hi):
    """n shades of one colour (lo < 0: mixed with white; > 0: with black); only tells samples apart."""
    from matplotlib.colors import to_rgb
    out = []
    for t in np.linspace(lo, hi, n):
        c = np.array(to_rgb(base))
        out.append(tuple(c + (1 - c) * (-t)) if t < 0 else tuple(c * (1 - t)))
    return out


def load_group(ctx, g):
    arm = ctx.arm_with
    gd = ctx.group_dir(g, arm)
    samples = ctx.samples(g, arm)
    rdir = os.path.join(gd, "ridge")
    a_group = float(read_yaml(os.path.join(gd, "calibration", "prior_strength.yaml"))["a"])
    fused = len(samples) > 1
    fdir = os.path.join(gd, "fusion")
    if fused:
        fcv = read_tsv(os.path.join(fdir, "fusion_cv.tsv"), ("sample", "lambda_ridge_raw", "lambda_ridge_scaled"),
                       "fusion CV table").set_index("sample")
        agree(sorted(fcv.index) == sorted(samples), f"{g}: fusion_cv.tsv samples {sorted(fcv.index)} != {samples}")
    else:
        ns = read_tsv(os.path.join(gd, "network", "network_summary.tsv"), ("mode",), "network summary")
        agree((ns["mode"] == "ridge_only").all(), f"{g}: 1-sample group but its network is not ridge_only")
    summ, curves = [], []
    lab = ctx.label(g)
    grid0 = None
    for s in samples:
        p = os.path.join(rdir, f"{s}.ridge.tsv")
        r = read_tsv(p, ("lambda_min", "lambda_1se", "pinned_1se", "min_mean_nll", "se_nll", "target_type", "a",
                         "n_failed_fits", "n_lambda_excluded", "curve_lambda", "curve_mean_nll"), "ridge table")
        agree(len(r) == 1, f"{p}: {len(r)} rows")
        r = r.iloc[0]
        L = np.array([float(x) for x in str(r.curve_lambda).split(",")])
        N = np.array([float(x) for x in str(r.curve_mean_nll).split(",")])
        agree(len(L) == len(N) and len(L) > 2, f"{p}: curve lengths")
        if grid0 is None:
            grid0 = L
        agree(len(L) == len(grid0) and np.allclose(L, grid0, rtol=1e-7), f"{p}: lambda grid differs between samples")
        agree(np.isfinite(N).all() and int(r.n_failed_fits) == 0 and int(r.n_lambda_excluded) == 0, f"{p}: failed fits")
        agree(float(r.a) == a_group, f"{p}: ridge a {r.a} != group a {a_group}")
        i = int(np.argmin(N))
        agree(abs(L[i] / r.lambda_min - 1) < 1e-7, f"{p}: lambda_min is not the curve minimum")
        agree(abs(N[i] / r.min_mean_nll - 1) < 1e-8, f"{p}: min_mean_nll")
        thr = r.min_mean_nll + r.se_nll
        i1 = int(np.max(np.where(N <= thr * (1 + 1e-10))[0]))
        agree(abs(L[i1] / r.lambda_1se - 1) < 1e-7, f"{p}: lambda_1se recompute")
        agree(bool(r.pinned_1se) == (i1 == len(L) - 1), f"{p}: pinned_1se")
        n_mc = len(read_tsv(os.path.join(rdir, f"{s}.folds.tsv"), ("metacell",), "CV folds"))
        row = dict(condition=lab, group=g, sample=s, sample_label=ctx.sample_label(s), alpha=a_group,
                   lambda_min=r.lambda_min, min_mean_nll=r.min_mean_nll, n_metacells=n_mc)
        if fused:
            agree(abs(fcv.loc[s, "lambda_ridge_raw"] / r.lambda_min - 1) < 1e-9, f"{s}: fusion used another lambda")
            agree(abs(fcv.loc[s, "lambda_ridge_scaled"] / (r.lambda_min * n_mc) - 1) < 1e-9, f"{s}: scaled != lambda_min x n")
            row["lambda_scaled_used_in_fusion"] = fcv.loc[s, "lambda_ridge_scaled"]
        summ.append(row)
        for lv, nv in zip(L, N):
            curves.append(dict(condition=lab, sample=s, sample_label=ctx.sample_label(s), lambda_ridge=lv, mean_heldout_nll=nv))
    C = pd.DataFrame(curves)
    C["nll_minus_sample_min"] = C.mean_heldout_nll - C.groupby("sample").mean_heldout_nll.transform("min")
    return pd.DataFrame(summ), C, samples


def main():
    ctx, _ = get_ctx()
    tc = {"lambda_ridge_xlim": [1, 1000], "plot_one_sample_groups": False, "sample_word": "sample", **(ctx.cfg.get("tuning") or {})}
    word = tc["sample_word"]
    groups = [g for g in ctx.group_ids if tc["plot_one_sample_groups"] or not ctx.is_one_sample_group(g)]
    one = [g for g in ctx.group_ids if g not in groups]
    setting(groups, "no group with more than one sample to plot")
    Ss, Cs, SAMP = [], [], {}
    for g in groups:
        s, c, smp = load_group(ctx, g); Ss.append(s); Cs.append(c); SAMP[g] = smp
    S = pd.concat(Ss, ignore_index=True); C = pd.concat(Cs, ignore_index=True)
    write_tsv(ctx, S, "lambda_ridge_selection_per_sample.tsv")
    write_tsv(ctx, C, "lambda_ridge_selection_curves.tsv")
    if one:
        o = [load_group(ctx, g) for g in one]
        write_tsv(ctx, pd.concat([x[0] for x in o], ignore_index=True), "lambda_ridge_one_sample_groups.tsv")
        write_tsv(ctx, pd.concat([x[1] for x in o], ignore_index=True), "lambda_ridge_one_sample_groups_curves.tsv")
    for f in ("lambda_ridge_selection_per_sample.tsv", "lambda_ridge_selection_curves.tsv"):
        hdr = open(ctx.path(f)).readline().strip().split("\t")
        check(not any(h in ("se", "se_nll", "lambda_1se") for h in hdr), f"SE written in {f}")

    # ── plot ──
    from matplotlib.lines import Line2D
    st = ctx.cfg["style"]
    fs, ts = st["font_size"], st["tick_size"]
    plt = apply_style(ctx, {"xtick.labelsize": ts, "ytick.labelsize": ts, "axes.spines.top": False,
                            "axes.spines.right": False, "axes.edgecolor": INK2, "xtick.color": INK2,
                            "ytick.color": INK2, "axes.labelcolor": INK, "text.color": INK})
    LMIN = r"λ$_{\mathrm{min}}$"; LR = r"λ$_{\mathrm{R}}$"
    XW = tuple(float(x) for x in tc["lambda_ridge_xlim"])
    CW = C[(C.lambda_ridge >= XW[0] / 1.05) & (C.lambda_ridge <= XW[1] * 1.05)]
    setting(((S.lambda_min > XW[0]) & (S.lambda_min < XW[1])).all(),
          f"a lambda_min is outside tuning.lambda_ridge_xlim {XW}: widen it")
    ymax = CW.nll_minus_sample_min.max() * 1.05
    K = len(groups)
    nmax = max(len(SAMP[g]) for g in groups)
    fig, axes = plt.subplots(K, 1, figsize=(250 / 25.4, (100 * K) / 25.4 if K >= 3 else 215 / 25.4 * K / 2),
                             sharex=True, sharey=True, gridspec_kw=dict(hspace=0.28), squeeze=False)
    axes = axes[:, 0]
    kfold = None
    for k, (ax, g) in enumerate(zip(axes, groups)):
        h = []
        if ctx.cfg.get("sample_colours"):
            cols = [ctx.sample_colour(s, g) for s in SAMP[g]]
        else:
            lo, hi = ctx.group(g).get("shade_range", [-0.4, 0.5])
            cols = shades(ctx.colour(g), len(SAMP[g]), lo, hi)
        for j, (s, col) in enumerate(zip(SAMP[g], cols)):
            r = S[S["sample"] == s].iloc[0]; c = CW[CW["sample"] == s]
            ax.plot(c.lambda_ridge, c.nll_minus_sample_min, color=col, lw=2.4, zorder=2)
            ax.scatter([r.lambda_min], [0], s=110, color=col, edgecolor=INK, lw=1.1, zorder=3 + j)
            h.append(Line2D([], [], color=col, lw=2.4, marker="o", ms=9, mec=INK, mew=1.1,
                            label=f"{ctx.sample_label(s)}   {LMIN} = {r.lambda_min:.{1 if nmax > 3 else 2}f}"))
        ax.axhline(0, color=INK2, lw=0.8, ls=":", zorder=1)
        ax.set_xscale("log"); ax.set_xlim(*XW)
        tk = [10 ** e for e in range(int(np.ceil(np.log10(XW[0]))), int(np.floor(np.log10(XW[1]))) + 1)]
        ax.set_xticks(tk)
        ax.set_xticklabels([{0: "1", 1: "10"}.get(int(round(np.log10(t))), f"10$^{{{int(round(np.log10(t)))}}}$") for t in tk])
        ax.minorticks_off(); ax.set_ylim(-ymax * 0.04, ymax)
        ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
        ax.set_title(f"{chr(97 + k)}  {ctx.label(g)} (α = {S[S.group == g].alpha.iloc[0]:g})", loc="left",
                     fontweight="bold", fontsize=fs, color=ctx.text_colour(g))
        ax.legend(handles=h, loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False, fontsize=fs, handlelength=1.8,
                  title=word.capitalize(), title_fontsize=fs, alignment="left")
    fo = read_tsv(os.path.join(ctx.group_dir(groups[0], ctx.arm_with), "ridge", f"{SAMP[groups[0]][0]}.folds.tsv"),
                  ("fold_id",), "CV folds")
    kfold = fo.fold_id.nunique()
    fig.supylabel(f"Held-out NLL minus the {word}'s own minimum\n(mean over {kfold} CV folds)", fontsize=fs, x=0.02)
    axes[-1].set_xlabel(f"Ridge penalty {LR} (log scale; filled circle = {LMIN}, used)")
    save_fig(ctx, fig, "lambda_ridge_selection")
    cap = (f"Ridge penalty (λR) selection per {word}: {kfold}-fold CV curve of the held-out NLL at the group's chosen α, "
           f"minus the {word}'s own minimum; filled circle = λmin (the value used; the fused fit uses λmin × the number of "
           f"metacells). No SE shown.")
    if one:
        cap += " 1-sample groups (" + ", ".join(ctx.label(g) for g in one) + ") are not plotted (values in the TSVs)."
    write_caption(ctx, "lambda_ridge_selection_caption.txt", cap)
    done()


if __name__ == "__main__":
    main()
