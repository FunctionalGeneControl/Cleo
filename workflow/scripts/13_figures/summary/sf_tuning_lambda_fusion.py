"""Summary figure: fusion penalty (lambda_F) selection per fused group (preprint supplementary F9).

Reads the optimiser trace dumped from group/<g>/<arm>/fusion/fusion_fit.rds by sf_extract_cv_trace.R
(fusion_cv_trace.tsv: every evaluation of the 1-D CV search, plus what the final fit used) and checks it against
fusion/fusion_cv.tsv, ridge/<s>.{ridge,folds}.tsv and calibration/prior_strength.yaml.
Top row: every DISTINCT lambda_F value tried (the search can evaluate a value twice: plotted once), log x
(tuning.lambda_fusion_xlim); bottom row: zoom +- tuning.lambda_fusion_zoom around the chosen value (linear x).
y = CV loss minus the loss at the chosen lambda_F; chosen value circled. 1-sample groups have no fusion: not shown.
Outputs: lambda_fusion_selection.{pdf,svg,png}, lambda_fusion_selection_{evaluated_points,distinct_points}.tsv, caption.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sf_common import (np, pd, check, agree, setting, fail, get_ctx, read_tsv, read_yaml, apply_style, save_fig, write_tsv,  # noqa: E402
                       write_caption, done, INK, INK2, GRID)


def main():
    ctx, extra = get_ctx({"--trace": dict(default=None, help="fusion_cv_trace.tsv (default <out>/fusion_cv_trace.tsv)")})
    tc = {"lambda_fusion_xlim": [1, 2000], "lambda_fusion_zoom": 0.2, **(ctx.cfg.get("tuning") or {})}
    trace = getattr(extra, "trace", None) or (extra.get("trace") if hasattr(extra, "get") else None) \
        or ctx.path("fusion_cv_trace.tsv")
    TR = read_tsv(trace, ("group", "iter", "lambda_fusion", "cv_loss", "failed", "chosen_lambda_fusion", "chosen_cv_loss",
                          "offdiag_lambda_in_final_fit", "diag_lambda_in_final_fit", "a_in_final_fit",
                          "prior_in_final_fit", "samples"), "fusion CV trace")
    groups = [g for g in ctx.group_ids if not ctx.is_one_sample_group(g)]
    setting(groups, "no fused (multi-sample) group")
    XL = tuple(float(x) for x in tc["lambda_fusion_xlim"])
    ZW = float(tc["lambda_fusion_zoom"])
    rows, chosen = [], {}
    for g in groups:
        gd = ctx.group_dir(g, ctx.arm_with)
        samples = ctx.samples(g)
        t = TR[TR.group == g].sort_values("iter").reset_index(drop=True)
        agree(len(t) > 0, f"{g}: not in the fusion CV trace {trace}")
        order = t.samples.iloc[0].split(",")
        agree(sorted(order) == sorted(samples), f"{g}: trace samples {order} != {samples}")
        agree((~t.failed.astype(str).str.upper().eq("TRUE")).all() and list(t.iter) == list(range(1, len(t) + 1)),
              f"{g}: failed or missing evaluations in the trace")
        cv = read_tsv(os.path.join(gd, "fusion", "fusion_cv.tsv"),
                      ("sample", "lambda_fusion", "cv_loss", "n_evaluations", "n_failed_evaluations", "lambda_ridge_scaled"),
                      "fusion CV table")
        agree(sorted(cv["sample"]) == sorted(samples) and cv.lambda_fusion.nunique() == 1, f"{g}: fusion_cv.tsv samples")
        lf = float(cv.lambda_fusion.iloc[0])
        agree(len(t) == int(cv.n_evaluations.iloc[0]) and int(cv.n_failed_evaluations.iloc[0]) == 0,
              f"{g}: trace length {len(t)} != fusion_cv.tsv n_evaluations {cv.n_evaluations.iloc[0]}")
        agree(abs(t.chosen_lambda_fusion.iloc[0] / lf - 1) < 1e-12 and abs(t.offdiag_lambda_in_final_fit.iloc[0] / lf - 1) < 1e-12,
              f"{g}: chosen lambda_F (rds) != fusion_cv.tsv")
        agree(abs(t.chosen_cv_loss.iloc[0] / float(cv.cv_loss.iloc[0]) - 1) < 1e-12, f"{g}: chosen CV loss")
        diag = dict(zip(order, [float(x) for x in str(t.diag_lambda_in_final_fit.iloc[0]).split(",")]))
        for s in samples:
            r = read_tsv(os.path.join(gd, "ridge", f"{s}.ridge.tsv"), ("lambda_min",), "ridge table").iloc[0]
            n_mc = len(read_tsv(os.path.join(gd, "ridge", f"{s}.folds.tsv"), ("metacell",), "CV folds"))
            agree(abs(diag[s] / (r.lambda_min * n_mc) - 1) < 1e-9, f"{s}: final-fit diagonal != lambda_min x n metacells")
            agree(abs(diag[s] / float(cv.set_index("sample").loc[s, "lambda_ridge_scaled"]) - 1) < 1e-9, f"{s}: scaled lambda")
        a_yaml = float(read_yaml(os.path.join(gd, "calibration", "prior_strength.yaml"))["a"])
        agree(float(t.a_in_final_fit.iloc[0]) == a_yaml, f"{g}: final-fit a != prior_strength.yaml a")
        agree(np.isclose(t.lambda_fusion, lf, rtol=1e-12).any(), f"{g}: chosen lambda_F was not an evaluated point")
        agree(t.cv_loss.min() >= t.chosen_cv_loss.iloc[0] - 1e-6, f"{g}: chosen lambda_F is not the minimum CV loss")
        chosen[g] = lf
        for _, r in t.iterrows():
            rows.append(dict(condition=ctx.label(g), group=g, evaluation=int(r.iter), lambda_fusion=r.lambda_fusion,
                             cv_loss=r.cv_loss, chosen_lambda_fusion=lf,
                             is_chosen_value=bool(np.isclose(r.lambda_fusion, lf, rtol=1e-12))))
    P = pd.DataFrame(rows)
    setting(((P.lambda_fusion >= XL[0]) & (P.lambda_fusion <= XL[1])).all(),
          f"an evaluated lambda_F is outside tuning.lambda_fusion_xlim {XL} (it would be hidden): widen it")
    ref = P[P.is_chosen_value].groupby("group").cv_loss.first()
    P["delta_loss_vs_chosen"] = P.cv_loss - ref.reindex(P.group).values
    rep = P.groupby(["group", "lambda_fusion"]).cv_loss.agg(["min", "max"])
    agree(((rep["max"] - rep["min"]).abs() < 1e-6).all(), "a repeated lambda_F value has different CV losses")
    M = (P.sort_values(["group", "evaluation"]).drop_duplicates(["group", "lambda_fusion"])
         .rename(columns={"evaluation": "first_evaluation", "is_chosen_value": "contains_chosen"}))
    M["n_evaluations_of_value"] = M.apply(
        lambda r: int(((P.group == r.group) & (P.lambda_fusion == r.lambda_fusion)).sum()), axis=1)
    M = M[["condition", "group", "lambda_fusion", "cv_loss", "delta_loss_vs_chosen", "contains_chosen", "first_evaluation",
           "n_evaluations_of_value"]].sort_values(["group", "lambda_fusion"])
    agree((M.groupby("group").contains_chosen.sum() == 1).all(), "not exactly one chosen point per group")
    for g, m in M.groupby("group"):
        agree(bool(m.loc[m.delta_loss_vs_chosen.idxmin()].contains_chosen) and (m.delta_loss_vs_chosen >= 0).all(),
              f"{g}: the chosen value does not have the lowest CV loss of the values tried")
    write_tsv(ctx, P, "lambda_fusion_selection_evaluated_points.tsv")
    write_tsv(ctx, M, "lambda_fusion_selection_distinct_points.tsv")

    # ── plot ──
    import matplotlib.ticker as mt
    from matplotlib.lines import Line2D
    st = ctx.cfg["style"]
    fs, ts = st["font_size"], st["tick_size"]
    plt = apply_style(ctx, {"xtick.labelsize": ts, "ytick.labelsize": ts, "axes.spines.top": False,
                            "axes.spines.right": False, "axes.edgecolor": INK2, "xtick.color": INK2,
                            "ytick.color": INK2, "axes.labelcolor": INK, "text.color": INK})
    LF = r"λ$_{\mathrm{F}}$"; LFb = r"λ$_{\mathbf{F}}$"
    K = len(groups)
    fig, AX = plt.subplots(2, K, figsize=((300 if K >= 3 else 230 if K == 2 else 130) / 25.4, 215 / 25.4), squeeze=False,
                           gridspec_kw=dict(wspace=0.38, hspace=0.55, height_ratios=[1.25, 1]))

    def draw(ax, m, col):
        ax.plot(m.lambda_fusion, m.delta_loss_vs_chosen, color=INK2, lw=0.9, zorder=1)
        ax.scatter(m.lambda_fusion, m.delta_loss_vs_chosen, s=70, color=col, edgecolor=INK, lw=0.8, zorder=3)
        c = m[m.contains_chosen].iloc[0]
        ax.scatter([c.lambda_fusion], [c.delta_loss_vs_chosen], s=230, facecolor="none", edgecolor=INK, lw=2, zorder=4)
        return c

    tk = [10 ** e for e in range(int(np.ceil(np.log10(XL[0]))), int(np.floor(np.log10(XL[1]))) + 1)]
    tkl = [{0: "1", 1: "10"}.get(int(round(np.log10(v))), f"10$^{{{int(round(np.log10(v)))}}}$") for v in tk]
    pct = f"{ZW * 100:g}%"
    for k, g in enumerate(groups):
        lab, col, txt = ctx.label(g), ctx.colour(g), ctx.text_colour(g)
        m = M[M.group == g].sort_values("lambda_fusion"); top = m.delta_loss_vs_chosen.max()
        ax = AX[0, k]; c = draw(ax, m, col)
        ax.set_xscale("log"); ax.set_xlim(*XL); ax.set_xticks(tk); ax.set_xticklabels(tkl)
        ax.minorticks_off(); ax.set_ylim(-0.06 * top, top * 1.15)
        ax.yaxis.set_major_locator(mt.MaxNLocator(4)); ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
        ax.axvspan(c.lambda_fusion * (1 - ZW), c.lambda_fusion * (1 + ZW), color="#EFEFEF", lw=0, zorder=0)
        ax.set_title(f"{chr(97 + k)}  {lab}   {LFb} = {c.lambda_fusion:.1f}", loc="left", fontweight="bold", fontsize=fs,
                     color=txt)
        ax.text(0.04, 0.97, f"{len(m)} {LF} values tried", transform=ax.transAxes, ha="left", va="top", fontsize=ts,
                color=INK2)
        if k == 0:
            ax.set_ylabel(f"CV loss minus the loss\nat the chosen {LF}")
        ax.set_xlabel(f"Fusion penalty {LF} (log scale)")
        z = m[(m.lambda_fusion >= c.lambda_fusion * (1 - ZW)) & (m.lambda_fusion <= c.lambda_fusion * (1 + ZW))]
        ax = AX[1, k]; ztop = max(z.delta_loss_vs_chosen.max(), 1e-3); draw(ax, z, col)
        ax.set_xlim(c.lambda_fusion * (1 - ZW), c.lambda_fusion * (1 + ZW)); ax.set_ylim(-0.08 * ztop, ztop * 1.3)
        ax.xaxis.set_major_locator(mt.MaxNLocator(4)); ax.yaxis.set_major_locator(mt.MaxNLocator(4))
        ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
        ax.set_title(f"{chr(97 + K + k)}  {lab}: within ±{pct} of {LFb}", loc="left", fontweight="bold", fontsize=fs,
                     color=txt)
        if k == 0:
            ax.set_ylabel(f"CV loss minus the loss\nat the chosen {LF}")
        ax.set_xlabel(f"Fusion penalty {LF} (linear scale)")
    h = [Line2D([], [], ls="", marker="o", ms=9, mfc=INK2, mec=INK, label=f"{LF} value tried"),
         Line2D([], [], ls="", marker="o", ms=16, mfc="none", mec=INK, mew=2, label=f"chosen {LF}"),
         Line2D([], [], color=INK2, lw=0.9, label="joins the values tried\n(not a fitted curve)")]
    fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, -0.11), ncol=3, frameon=False, fontsize=fs,
               handletextpad=0.4, columnspacing=1.4)
    save_fig(ctx, fig, "lambda_fusion_selection")
    cap = (f"Fusion penalty (λF) selection per fused group. Top: every distinct λF value the CV search tried (log scale); "
           f"bottom: within ±{pct} of the chosen value (linear). y = CV loss minus the loss at the chosen λF; circled = "
           f"chosen. Lines only join the values tried. Chosen λF: "
           + ", ".join(f"{ctx.label(g)} {chosen[g]:.1f}" for g in groups) + ".")
    write_caption(ctx, "lambda_fusion_selection_caption.txt", cap)
    done()


if __name__ == "__main__":
    main()
