"""Summary figure: accessibility of a user-listed peak, or expression of a user-listed gene, across groups (feature panel).

For every entry of figures.summary.feature_panel.features ({feature, assay atac|rna (default: atac for a peak name
chr_start_end, else rna), name (file stem), title}), over the samples of the plotted groups:
  * metacells kept = the network's own metacells (<network root>/sample/<s>/<s>.feature_matrix.parquet, column metacell);
  * ATAC (module 02 <s>.metacell_atac.h5ad, layers['counts']): per metacell log1p(CPM over all peaks of that metacell);
    % open = pooled share of the group's metacells with count > 0; depth: per-sample median library size, share of
    non-zero entries of the whole matrix, the peak's percentile among all peaks (and among Distal peaks, var peakType)
    by mean raw count;
  * RNA (module 02 <s>.metacell_rna.h5ad): X = log1p(CP10k) of layers['counts'] (checked); % expressing = raw count > 0;
    depth = UMIs per metacell; if the gene is a network feature, z-scoring X per sample must reproduce the feature
    matrix column (checked, max |diff| written);
  * sample dot = mean over the sample's metacells; bar = median of the sample means (per group); no test, descriptive.
Panel: small publication size (feature_panel.size_mm, default 110 x 90 mm; 9 / 10 / 11 pt), metacell dots, outlined sample
means, black median bar, "% open" / "% expressing" per group. Paths of the module 02 files: feature_panel.atac_h5ad /
rna_h5ad, patterns with {sample} (the rule sets the core layout results/02_metacells/sample/{sample}/...).
Outputs per feature: <name>.{pdf,svg,png}, <name>_per_metacell.tsv, <name>_per_sample_depth.tsv,
<name>_per_condition_summary.tsv, <name>_depth_check_numbers.txt, <name>_caption.txt.
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sf_common import (np, pd, check, agree, setting, require, read_parquet, fail, get_ctx, need, apply_style, save_fig, write_tsv,  # noqa: E402
                       write_caption, done, INK, INK2)

PEAK_RE = re.compile(r"^chr[0-9A-Za-z]+_[0-9]+_[0-9]+$")
GRIDC = "#EDEDED"


def kept_metacells(ctx, s):
    p = os.path.join(ctx.root, "sample", s, f"{s}.feature_matrix.parquet")
    fm = read_parquet(p)
    if "metacell" not in fm.columns:
        fail("E591", f"feature matrix {p}: missing column metacell")
    agree(fm.metacell.is_unique, f"{p}: duplicated metacells")
    return fm


def read_h5ad(pattern, s):
    ad = require("anndata", "reading module 02 metacell h5ad files")
    p = pattern.replace("{sample}", s)
    need(p)
    a = ad.read_h5ad(p)
    if "counts" not in a.layers:
        fail("E591", f"{p}: no layers['counts'] (raw summed counts; module 02 writes them)")
    return a, p


def _col(M, j):
    return np.asarray(M[:, j].todense()).ravel() if hasattr(M, "todense") else np.asarray(M[:, j]).ravel()


def same_run(a, fm, s, p, assay, feat, n_check=3):
    """The h5ad must be the one behind the networks: for the listed feature if it is a network feature, else for up to
    n_check other network features of the same assay, z-scoring X over the network's metacells (in the feature-matrix
    order, ddof 1) must reproduce the feature-matrix column (|diff| <= 1e-5; ATAC X is float32). Returns the max |diff|
    of the listed feature (NaN if it is not a network feature)."""
    agree(set(fm.metacell) <= set(a.obs_names), f"{p}: metacells of the feature matrix are missing from the h5ad "
                                                f"(the h5ad is not from the networks' run?)")
    sub = a[fm.metacell.values]
    agree(list(sub.obs_names) == list(fm.metacell), f"{p}: metacell order differs from the feature matrix")
    is_peak = lambda c: bool(PEAK_RE.match(str(c)))  # noqa: E731
    cols = [c for c in fm.columns if c != "metacell" and is_peak(c) == (assay == "atac") and c in sub.var_names]
    check_cols = [feat] if feat in cols else cols[:n_check]
    agree(check_cols, f"{s}: no {assay} network feature of the feature matrix is in {p}: cannot check that the h5ad "
                      f"belongs to the networks' run")
    vn = list(sub.var_names)
    worst, own = 0.0, np.nan
    for c in check_cols:
        x = _col(sub.X, vn.index(c)).astype(float)
        z = (x - x.mean()) / x.std(ddof=1)
        d = float(np.abs(z - fm[c].values).max())
        agree(d <= 1e-5, f"{s}: z-scored {c} of {p} differs from the feature matrix column by {d:.2e} (the h5ad is not "
                         f"from the networks' run, or another normalisation)")
        worst = max(worst, d)
        if c == feat:
            own = d
    return own


def atac_rows(ctx, s, g, peak, a, p, fm):
    setting(peak in a.var_names, f"feature_panel: peak {peak} is not in the metacell peak matrix {p}")
    if "peakType" not in a.var.columns:
        fail("E591", f"{p}: var has no peakType column (module 02 peak annotation)")
    same_run(a, fm, s, p, "atac", peak)
    a = a[a.obs_names.isin(fm.metacell)]
    X = a.layers["counts"]
    X = X.tocsr() if hasattr(X, "tocsr") else X
    j = list(a.var_names).index(peak)
    lib = np.asarray(X.sum(1)).ravel()
    v = _col(X, j)
    cpm = np.log1p(1e6 * v / lib)
    mean_all = np.asarray(X.mean(0)).ravel()
    pct_rank = 100 * (mean_all < mean_all[j]).mean()
    distal = (a.var["peakType"].astype(str) == "Distal").values
    pct_rank_distal = 100 * (mean_all[distal] < mean_all[j]).mean()
    nnz_frac = (X.getnnz() if hasattr(X, "getnnz") else np.count_nonzero(X)) / (X.shape[0] * X.shape[1])
    lab, sl = ctx.label(g), ctx.sample_label(s)
    rows = [dict(sample=s, sample_label=sl, condition=lab, metacell=m, counts=float(c), lib_peak_counts=float(li),
                 log_cpm1=x, open=bool(c > 0)) for m, x, c, li in zip(a.obs_names, cpm, v, lib)]
    d = dict(sample=s, sample_label=sl, condition=lab, n_metacells=a.n_obs, sample_mean_log_cpm1=cpm.mean(),
             sample_median_log_cpm1=np.median(cpm), peak_open=(v > 0).mean(), lib_median=np.median(lib),
             all_peaks_open=nnz_frac, ratio=(v > 0).mean() / nnz_frac, peak_mean_counts=mean_all[j],
             pct_rank_all_peaks=pct_rank, top_pct_all_peaks=100 - pct_rank, pct_rank_distal_peaks=pct_rank_distal,
             n_peaks=a.n_vars)
    return rows, d


def rna_rows(ctx, s, g, gene, a, p, fm):
    setting(gene in a.var_names, f"feature_panel: gene {gene} is not in the metacell RNA matrix {p}")
    own = same_run(a, fm, s, p, "rna", gene)
    a = a[fm.metacell.values]
    C = a.layers["counts"]
    C = C.tocsr() if hasattr(C, "tocsr") else C
    agree(np.allclose(C.data, np.round(C.data)), f"{p}: layers['counts'] are not whole numbers")
    j = list(a.var_names).index(gene)
    lib = np.asarray(C.sum(1)).ravel()
    c = _col(C, j)
    x = _col(a.X, j)
    agree(np.abs(x - np.log1p(1e4 * c / lib)).max() < 1e-9, f"{p}: X is not log1p(CP10k) of layers['counts']")
    zdiff = np.nan
    if gene in fm.columns:
        z = (x - x.mean()) / x.std(ddof=1)
        zdiff = np.abs(z - fm[gene].values).max()
        agree(zdiff < 1e-9 and abs(zdiff - own) < 1e-12 if not np.isnan(own) else zdiff < 1e-9,
              f"{s}: z-scored expression does not reproduce the feature matrix column {gene} ({zdiff:.2e})")
    lab, sl = ctx.label(g), ctx.sample_label(s)
    rows = [dict(sample=s, sample_label=sl, condition=lab, metacell=m, counts=float(cv), umis_per_metacell=float(li),
                 log1p_cp10k=xv, expressing=bool(cv > 0)) for m, xv, cv, li in zip(a.obs_names, x, c, lib)]
    d = dict(sample=s, sample_label=sl, condition=lab, n_metacells=len(fm), sample_mean_log1p_cp10k=x.mean(),
             sample_median_log1p_cp10k=np.median(x), pct_expressing=100 * (c > 0).mean(), umis_median=np.median(lib),
             counts_sum=c.sum(), max_abs_z_diff=zdiff)
    return rows, d


def panel(ctx, t, val, flag, word, ylabel, title, name, groups, step=1):
    """Metacell dots, outlined sample means, black median-of-sample-means bar, '% <word>' row; fixed small size."""
    fp = ctx.cfg["feature_panel"]
    W, H = (float(x) for x in fp["size_mm"])
    fs = fp["font_sizes"]
    MM = 1 / 25.4
    plt = apply_style(ctx, {"font.size": fs["tick"], "axes.spines.top": False, "axes.spines.right": False,
                            "svg.hashsalt": "cleo-feature-panel", "axes.edgecolor": INK2, "axes.linewidth": 0.85,
                            "xtick.color": INK2, "ytick.color": INK2, "xtick.major.width": 0.85,
                            "ytick.major.width": 0.85, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                            "xtick.labelcolor": INK, "ytick.labelcolor": INK})
    fig = plt.figure(figsize=(W * MM, H * MM))
    ax = fig.add_axes([0.115, 0.085, 0.865, 0.83])
    rng = np.random.default_rng(int(fp["seed"]))
    ax.set_axisbelow(True); ax.yaxis.grid(True, color=GRIDC, lw=0.7); ax.xaxis.grid(False)
    labs = [ctx.label(g) for g in groups]
    alpha = fp.get("dot_alpha") or {}
    for i, g in enumerate(groups):
        v = t[t.condition == ctx.label(g)]
        ax.scatter(i + rng.uniform(-0.28, 0.28, len(v)), v[val], s=2.2, color=ctx.colour(g),
                   alpha=float(alpha.get(g, 0.35)), lw=0, zorder=2)
        dm = v.groupby("sample")[val].mean()
        ax.scatter(i + np.linspace(-0.18, 0.18, len(dm)), dm, s=24, color=ctx.colour(g), edgecolor=INK, lw=0.6, zorder=3)
        ax.plot([i - 0.32, i + 0.32], [dm.median()] * 2, color="black", lw=1.6, zorder=4, solid_capstyle="butt")
    mx = t[val].max()
    YT = int(np.floor(mx / step))
    if mx >= (YT + 0.8) * step:
        YT += 1
    YMAX = (YT + 1.25) * step
    for i, g in enumerate(groups):
        ax.text(i, YMAX - 0.08 * step, f"{100 * t[t.condition == ctx.label(g)][flag].mean():.0f}% {word}", ha="center",
                va="top", fontsize=fs["tick"], color=INK)
    check(mx < YMAX - 0.45 * step, f"'% {word}' label would touch the highest metacell")
    ax.set_ylim(-0.25 * step, YMAX)
    ax.set_yticks(range(0, YT + 1) if step == 1 else [k * step for k in range(YT + 1)])
    ax.set_xlim(-0.55, len(groups) - 0.45)
    ax.tick_params(axis="y", labelsize=fs["tick"]); ax.tick_params(axis="x", labelsize=fs["label"], length=0, pad=4)
    ax.set_xticks(range(len(groups))); ax.set_xticklabels(labs, fontweight="bold")
    for lt, g in zip(ax.get_xticklabels(), groups):
        lt.set_color(ctx.text_colour(g))
    ax.set_ylabel(ylabel, fontsize=fs["label"], color=INK, labelpad=4)
    ab = ax.get_position()
    ttl = fig.text(0.012, ab.y1 + 4 / (H * 72 / 25.4), title, ha="left", va="bottom", fontsize=fs["title"],
                   fontweight="bold", color=INK)
    fig.canvas.draw()
    tb = ttl.get_window_extent().transformed(fig.transFigure.inverted())
    setting(tb.x0 >= 0 and tb.x1 <= 0.995 and tb.y1 <= 0.995,
            f"feature_panel title {title!r} does not fit the {W:g} mm panel: shorten it or widen feature_panel.size_mm")
    save_fig(ctx, fig, name, bbox_inches=None, facecolor="white")
    plt.close(fig)
    return YMAX


def main():
    ctx, _ = get_ctx()
    fp = {"atac_h5ad": None, "rna_h5ad": None, "groups": [], "features": [], "size_mm": [110, 90], "seed": 42,
          "font_sizes": {"tick": 9, "label": 10, "title": 11}, "dot_alpha": {}, **(ctx.cfg.get("feature_panel") or {})}
    ctx.cfg["feature_panel"] = fp
    setting(fp["features"], "feature_panel.features is empty")
    groups = fp["groups"] or ctx.group_ids
    setting(set(groups) <= set(ctx.group_ids), f"feature_panel.groups {groups} names groups not in figures.summary.groups")
    names, FEATS = set(), []
    for f in fp["features"]:
        setting(isinstance(f, dict) and f.get("feature"), f"feature_panel.features entry {f!r} needs a feature")
        feat = str(f["feature"])
        assay = f.get("assay") or ("atac" if PEAK_RE.match(feat) else "rna")
        setting(assay in ("atac", "rna"), f"feature_panel: assay {assay!r} (atac | rna)")
        pattern = fp[f"{assay}_h5ad"]
        setting(pattern and "{sample}" in pattern, f"feature_panel.{assay}_h5ad must be a path pattern with {{sample}}")
        name = f.get("name") or re.sub(r"[^A-Za-z0-9_.-]", "_", feat)
        setting(name not in names, f"feature_panel: two features write the same name {name!r}")
        names.add(name)
        FEATS.append((f, feat, assay, name, [], []))
    for g in groups:                               # each sample's files are read ONCE for all listed features
        for s in ctx.samples(g):
            fm = kept_metacells(ctx, s)
            cache = {}
            for f, feat, assay, name, rows, drows in FEATS:
                if assay not in cache:
                    cache[assay] = read_h5ad(fp[f"{assay}_h5ad"], s)
                a, p = cache[assay]
                r, d = (atac_rows if assay == "atac" else rna_rows)(ctx, s, g, feat, a, p, fm)
                rows += r; drows.append(d)
            del cache
    for f, feat, assay, name, rows, drows in FEATS:
        t = pd.DataFrame(rows); D = pd.DataFrame(drows)
        labs = [ctx.label(g) for g in groups]
        flag = "open" if assay == "atac" else "expressing"
        mean_col = "sample_mean_log_cpm1" if assay == "atac" else "sample_mean_log1p_cp10k"
        cs = t.groupby("condition").agg(n_metacells=(flag, "size"), **{f"n_{flag}": (flag, "sum")},
                                        **{f"pct_{flag}": (flag, lambda x: 100 * x.mean())}).reindex(labs)
        cs["median_of_sample_means"] = D.groupby("condition")[mean_col].median().reindex(labs)
        if assay == "atac":
            for k, c in (("median_lib", "lib_median"), ("median_all_peaks_open", "all_peaks_open"),
                         ("median_ratio", "ratio"), ("median_pct_rank_all_peaks", "pct_rank_all_peaks")):
                cs[k] = D.groupby("condition")[c].median().reindex(labs)
        else:
            cs["median_umis"] = D.groupby("condition").umis_median.median().reindex(labs)
        cs = cs.reset_index()
        write_tsv(ctx, t, f"{name}_per_metacell.tsv")
        write_tsv(ctx, D, f"{name}_per_sample_depth.tsv")
        write_tsv(ctx, cs, f"{name}_per_condition_summary.tsv")
        spearmanr = require("scipy.stats", "Spearman of the depth check").spearmanr
        with open(ctx.path(f"{name}_depth_check_numbers.txt"), "w") as fh:
            if assay == "atac":
                top = 100 - D.pct_rank_all_peaks.median()
                fh.write(f"top X% = {top:.2f} (100 - median per-sample pct_rank among {int(D.n_peaks.iloc[0])} peaks)\n")
                for k in ("peak_open", "sample_mean_log_cpm1", "pct_rank_all_peaks"):
                    fh.write(f"Spearman across {len(D)} samples, descriptive: lib_median vs {k} rho="
                             f"{spearmanr(D.lib_median, D[k])[0]:.3f}\n")
            else:
                for k in ("pct_expressing", "sample_mean_log1p_cp10k"):
                    fh.write(f"Spearman across {len(D)} samples, descriptive: median UMIs per metacell vs {k} rho="
                             f"{spearmanr(D.umis_median, D[k])[0]:.3f}\n")
            fh.write(cs.round(4).to_string(index=False) + "\n")
        if assay == "atac":
            val, ylabel, word, step = "log_cpm1", "Accessibility, log(CPM + 1)", "open", 1
            title = f.get("title") or f"{feat} accessibility"
        else:
            val, ylabel, word = "log1p_cp10k", "Expression, log1p(CP10k)", "expressing"
            mx = t[val].max(); step = 1 if mx >= 4 else (0.5 if mx >= 2 else 0.25)
            title = f.get("title") or f"{feat} expression"
        panel(ctx, t, val, flag, word, ylabel, title, name, groups, step=step)
        what = (f"accessibility of peak {feat}, log(CPM + 1) over all peaks of each metacell; % open = share of the "
                f"group's metacells with a count > 0") if assay == "atac" else \
               (f"expression of {feat}, log1p(CP10k); % expressing = share of the group's metacells with a raw count > 0")
        write_caption(ctx, f"{name}_caption.txt",
                      f"{title}. Small dots = metacells of the networks ({len(t)} in {len(D)} samples); outlined dots = "
                      f"sample means; black bar = median of the sample means per group. Values: {what}. Depth per "
                      f"sample in {name}_per_sample_depth.tsv. Descriptive, no test.")
    done()


if __name__ == "__main__":
    main()
