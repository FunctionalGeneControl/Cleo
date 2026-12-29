"""Rule prep_rna_qc1_cells: RNA QC part 1 = CELL filtering (and a rare-gene filter). Nothing is normalised here.

Ported from RNA_QC_part1.py (byte-identical in the Skin, T2D and monocyte V2 pipelines). Same steps, same order,
same operators (old line numbers in brackets):
  1. flag genes: mito = name starts with the mito prefix ("MT-" for hg38)            [:53]
                 ribo = name starts with "RPS" or "RPL"                               [:54]
  2. sc.pp.calculate_qc_metrics(qc_vars=["mt", "ribo"], log1p=True) on ALL genes      [:55]
     (the per-cell metrics are NOT recomputed after the gene filter, exactly as before)
  3. keep cells with n_genes >= min_genes        sc.pp.filter_cells(min_genes=...)    [:88]
  4. keep genes seen in >= min_cells cells       sc.pp.filter_genes(min_cells=...)    [:89]
  5. keep cells with n_genes_by_counts <  max_genes                                   [:96]
  6. mito % filter                                                                    [:97]
Changes: max_genes comes from the config (the old script hard-coded 4000 and
only used the config for the plot lines); the plot lines use the cut actually applied.
Mito filter (step 6; rna_qc.mito in the config):
  * auto (default) = data-driven, per sample: cut = median + n_mads x MAD of pct_counts_mt, upper side only, computed
    on the cells ENTERING the mito filter (after steps 3-5). MAD is scaled by 1.4826 (R mad() default), exactly as
    scater isOutlier(type = "higher"). Keep cells with pct_counts_mt <= cut (scater keeps cells that are not > cut).
    The comparison is done in float64 (scanpy stores pct_counts_mt as float32). MAD = 0 or a cut that is not a
    number stops the run with CLEO-E211 (no silent fallback).
  * manual = keep cells with pct_counts_mt < manual_max_percent: the old operator (old: < 30, hard-coded).
  NOTE the operators differ on purpose: auto keeps a cell exactly AT the cut (<=, scater); manual removes it (<, old).
New, report-only (nothing extra is filtered): pct_counts_ribo summary, and the mito distribution for TWO populations
(all input cells, and the cells entering the mito filter): % of cells above 5 / 10 / 20 % mito, % of cells in the
5-30 % band (5 < pct <= 30), median, scaled MAD, median + 3 x MAD.
What the AUTO rule gives is reported in BOTH modes: mito_auto_cut = median + n_mads x MAD
on the cells entering the mito filter, and mito_auto_cells_removed = how many of them auto would remove. In manual mode
this is report-only: MAD = 0 does NOT stop the run there (mito_auto_cut = NaN, mito_auto_valid = False); only auto
mode stops with E211. In manual mode the plots also draw the would-be auto cut (blue dotted line) next to the cut used.
Ribosomal prefix caveat: "RPS"/"RPL" also matches RPS6KA*, RPS6KB*, RPL22L1 etc.; it is only a reported metric here.
Gene removal (mito/ribo) and normalisation are QC part 2 (rule prep_rna_qc2_genes), as in the old pipelines.
Seed (C-i rows 26/31): python random + numpy are seeded from the config `seed`, so the violin jitter repeats.
Figures: old style restored (sc.set_figure_params(dpi=200, frameon=False), saved at dpi=100).

Outputs: the filtered object (.X = raw counts, unchanged), a one-row metrics table, QC plots, and the
valid-barcodes file for ArchR (cells passing this step, BEFORE doublet removal; barcodes exactly as in the .h5).
"""
import os
import random
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from cleo_errors import cleo_fail, cleo_warn  # noqa: E402
from cleo_log import CleoLog  # noqa: E402

RIBO_PREFIXES = ("RPS", "RPL")  # as RNA_QC_part1.py:54; TODO(port): exact ribosomal gene list for part 2
REQUIRED_OBS = ["n_genes_by_counts", "total_counts", "pct_counts_mt"]
MITO_REPORT_CUTS = (5, 10, 20)  # report: % of cells above these mito %
MITO_REPORT_BAND = (5, 30)  # report: % of cells with 5 < mito % <= 30
MAD_SCALE = 1.4826  # R mad() default constant, as used by scater isOutlier


def set_seeds(seed):
    """One seed from the config for every random step in this script; makes the violin jitter repeatable."""
    random.seed(seed)
    np.random.seed(seed)


def flag_genes(adata, mito_prefix):
    adata.var["mt"] = adata.var_names.str.startswith(mito_prefix)
    adata.var["ribo"] = adata.var_names.str.startswith(RIBO_PREFIXES)


def median_mad(pct_mt):
    """Median and SCALED median absolute deviation (x 1.4826, as R mad()), in float64."""
    x = np.asarray(pct_mt, dtype=np.float64)
    med = float(np.median(x))
    return med, MAD_SCALE * float(np.median(np.abs(x - med)))


def mito_distribution(pct_mt, population):
    """Report-only numbers for one population of cells ('input' or 'entering' the mito filter)."""
    x = np.asarray(pct_mt, dtype=np.float64)
    med, mad = median_mad(x)
    lo, hi = MITO_REPORT_BAND
    out = {f"mito_{population}_pct_cells_gt{c}": round(100 * float((x > c).mean()), 3) for c in MITO_REPORT_CUTS}
    out[f"mito_{population}_pct_cells_{lo}to{hi}"] = round(100 * float(((x > lo) & (x <= hi)).mean()), 3)
    out.update({f"mito_{population}_median": med, f"mito_{population}_mad_scaled": mad,
                f"mito_{population}_median_plus_3mad": med + 3 * mad})
    return out


def mito_cut_auto(pct_mt, n_mads, sample=""):
    """Data-driven cut (auto mode): median + n_mads x scaled MAD (scater isOutlier type='higher'). Fails with E211 if
    the MAD is 0 or the cut is not a finite number. Returns (median, scaled MAD, cut), all float64."""
    med, mad = median_mad(pct_mt)
    cut = med + n_mads * mad
    if not mad > 0 or not np.isfinite(cut):
        cleo_fail("E211", f"{sample}: {len(pct_mt)} cells entering the mito filter; median mito % = {med}, "
                          f"scaled MAD = {mad}, n_mads = {n_mads}, cut = {cut}")
    return med, mad, cut


def mito_auto_would_be(pct_mt, n_mads):
    """Report only: what the auto rule would give, in either mode. Never fails. Returns (median, scaled MAD,
    cut, valid, cells it would remove); cut and cells removed are NaN when auto would stop with E211 (MAD = 0 or the
    cut not a finite number)."""
    x = np.asarray(pct_mt, dtype=np.float64)
    med, mad = median_mad(x)
    cut = med + n_mads * mad
    if mad > 0 and np.isfinite(cut):
        return med, mad, cut, True, int((~mito_keep_auto(x, cut)).sum())
    return med, mad, float("nan"), False, float("nan")


def mito_keep_auto(pct_mt, cut):
    """Auto mode: keep cells with mito % <= cut, compared in float64 (scater isOutlier: outlier = pct > cut)."""
    return np.asarray(pct_mt, dtype=np.float64) <= cut


def filter_cells_and_genes(adata, min_genes, min_cells, max_genes, mito_mode, mito_n_mads, mito_manual_max_percent,
                           mito_prefix, sample="", log=None):
    """Steps 1-6 above, in the old order. Returns (filtered AnnData copy, metrics dict). Fails hard if nothing is left."""
    import scanpy as sc

    def count(what, before, after):
        if log is not None:
            log.counts(what, before=before, after=after)

    if mito_mode not in ("auto", "manual"):  # the config schema already allows only these two
        raise ValueError(f"rna_qc.mito.mode must be 'auto' or 'manual', got {mito_mode!r}")
    m = {"sample": sample, "cells_input": adata.n_obs, "genes_input": adata.n_vars}
    flag_genes(adata, mito_prefix)
    m["n_mito_genes"] = int(adata.var["mt"].sum())
    m["n_ribo_prefix_genes"] = int(adata.var["ribo"].sum())
    if m["n_mito_genes"] == 0:
        cleo_warn("W201", f"{sample}: no gene name starts with {mito_prefix!r}; pct_counts_mt is 0 for every cell")

    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo"], inplace=True, log1p=True)
    missing = [c for c in REQUIRED_OBS if c not in adata.obs.columns]
    if missing:
        cleo_fail("E205", f"{sample}: QC columns missing after calculate_qc_metrics: {missing}")
    m.update(mito_distribution(adata.obs["pct_counts_mt"], "input"))  # all input cells

    def stop_if_empty(step):
        if adata.n_obs == 0:
            cleo_fail("E201", f"{sample}: 0 cells left after the {step} filter")
        if adata.n_vars == 0:
            cleo_fail("E204", f"{sample}: 0 genes left after the {step} filter")

    n0 = adata.n_obs
    sc.pp.filter_cells(adata, min_genes=min_genes)  # keeps n_genes >= min_genes
    m["cells_after_min_genes"] = adata.n_obs
    count(f"cells, n_genes >= {min_genes}", n0, adata.n_obs)
    stop_if_empty("min_genes")

    g0 = adata.n_vars
    sc.pp.filter_genes(adata, min_cells=min_cells)  # keeps genes detected in >= min_cells cells
    m["genes_after_min_cells"] = adata.n_vars
    count(f"genes, detected in >= {min_cells} cells", g0, adata.n_vars)
    stop_if_empty("min_cells")

    n0 = adata.n_obs
    adata = adata[adata.obs.n_genes_by_counts < max_genes, :]
    m["cells_after_max_genes"] = adata.n_obs
    count(f"cells, n_genes_by_counts < {max_genes}", n0, adata.n_obs)
    stop_if_empty("max_genes")

    m.update(mito_distribution(adata.obs["pct_counts_mt"], "entering"))  # cells the mito filter acts on
    med, mad, auto_cut, auto_ok, auto_removed = mito_auto_would_be(adata.obs["pct_counts_mt"], mito_n_mads)
    n0 = adata.n_obs
    if mito_mode == "auto":
        med, mad, cut = mito_cut_auto(adata.obs["pct_counts_mt"], mito_n_mads, sample)
        op = "<="
        adata = adata[mito_keep_auto(adata.obs["pct_counts_mt"], cut), :]
    else:
        cut, op = mito_manual_max_percent, "<"
        adata = adata[adata.obs.pct_counts_mt < mito_manual_max_percent, :]  # the old line, operator unchanged
    m.update({"mito_mode": mito_mode, "mito_n_mads": mito_n_mads, "mito_manual_max_percent": mito_manual_max_percent,
              "mito_median": med, "mito_mad_scaled": mad, "mito_cut": cut, "mito_operator": op,
              "cells_removed_mito": n0 - adata.n_obs,
              "mito_auto_cut": auto_cut, "mito_auto_valid": auto_ok, "mito_auto_cells_removed": auto_removed})
    m["cells_after_max_mito"] = adata.n_obs
    count(f"cells, pct_counts_mt {op} {cut:.4f} (mito mode {mito_mode})", n0, adata.n_obs)
    stop_if_empty("mito")

    adata = adata.copy()
    m.update({
        "cells_final": adata.n_obs, "genes_final": adata.n_vars,
        "pct_cells_kept": round(100 * adata.n_obs / m["cells_input"], 2),
        "median_pct_counts_ribo_final": float(adata.obs["pct_counts_ribo"].median()),
        "min_genes": min_genes, "min_cells": min_cells, "max_genes": max_genes, "mito_prefix": mito_prefix,
        "ribo_prefixes": ",".join(RIBO_PREFIXES),
    })
    return adata, m


def violin(adata, path, title, lines, auto_lines=None):
    """One panel per metric (scanpy violins, as the old plots); dashed red line at each threshold used; blue dotted line
    at the would-be auto mito cut (auto_lines; manual mode only)."""
    import matplotlib.pyplot as plt
    import scanpy as sc

    keys = ["n_genes_by_counts", "total_counts", "pct_counts_mt", "pct_counts_ribo"]
    fig, axs = plt.subplots(ncols=len(keys), figsize=(4 * len(keys), 4))
    for ax, key in zip(axs, keys):
        sc.pl.violin(adata, key, jitter=0.4, ax=ax, show=False)
        for y in lines.get(key, []):
            ax.axhline(y, color="red", ls="dashed")
        for y in (auto_lines or {}).get(key, []):
            ax.axhline(y, color="tab:blue", ls="dotted")
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path, dpi=100, bbox_inches="tight")
    plt.close(fig)


def scatter(adata, path, title, max_genes, min_genes, mito_cut, auto_mito_cut=None):
    """As the old 'qc_pct_genes_mito' plot (RNA_QC_part1.py:66-73); lines at the config values and the mito cut used
    (red dashed); in manual mode also the would-be auto mito cut (blue dotted)."""
    import matplotlib.pyplot as plt
    import scanpy as sc

    fig, axs = plt.subplots(ncols=2, figsize=(8, 4))
    sc.pl.scatter(adata, x="total_counts", y="pct_counts_mt", ax=axs[0], show=False)
    sc.pl.scatter(adata, x="total_counts", y="n_genes_by_counts", ax=axs[1], show=False)
    axs[0].axhline(mito_cut, color="red", ls="dashed")
    if auto_mito_cut is not None:
        axs[0].axhline(auto_mito_cut, color="tab:blue", ls="dotted")
    axs[1].axhline(max_genes, color="red", ls="dashed")
    axs[1].axhline(min_genes, color="red", ls="dotted")
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path, dpi=100, bbox_inches="tight")
    plt.close(fig)


def main(snakemake):
    import matplotlib

    matplotlib.use("Agg")
    import pandas as pd
    import scanpy as sc

    sys.stdout = sys.stderr = open(snakemake.log[0], "w")
    log = CleoLog(snakemake)
    sample = snakemake.wildcards.sample
    p = snakemake.params
    out = snakemake.output
    set_seeds(int(p.seed))
    sc.set_figure_params(dpi=200, frameon=False)  # old figure style (RNA_QC_part1.py:34)

    adata = sc.read_h5ad(snakemake.input.h5ad)
    log.counts("cells x genes in", n=f"{adata.n_obs} x {adata.n_vars}")
    thr = dict(min_genes=p.min_genes, min_cells=p.min_cells, max_genes=p.max_genes, mito_mode=p.mito_mode,
               mito_n_mads=p.mito_n_mads, mito_manual_max_percent=p.mito_manual_max_percent)

    # flag + metrics happen inside filter_cells_and_genes, so the PRE plots need their own pass on a copy. They are
    # drawn after filtering, because in auto mode the mito cut is only known then.
    pre = adata.copy()
    adata, metrics = filter_cells_and_genes(adata, mito_prefix=p.mito_prefix, sample=sample, log=log, **thr)
    cut = metrics["mito_cut"]
    log.info(f"mitochondrial genes ({p.mito_prefix}*): {metrics['n_mito_genes']}; "
             f"genes starting RPS/RPL (report only): {metrics['n_ribo_prefix_genes']}")
    log.info(f"MITO FILTER: mode = {p.mito_mode} | on the {metrics['cells_after_max_genes']} cells entering it: "
             f"median = {metrics['mito_median']:.4f} %, MAD (scaled x{MAD_SCALE}) = {metrics['mito_mad_scaled']:.4f} | "
             + (f"cut = median + {p.mito_n_mads} x MAD = {cut:.4f} %, keep pct <= cut"
                if p.mito_mode == "auto" else f"cut = manual_max_percent = {cut} %, keep pct < cut")
             + f" | cells removed: {metrics['cells_removed_mito']}")
    if p.mito_mode == "manual":  # what auto would give, to choose the final cut
        log.info("MITO AUTO (report only, not applied): " + (
            f"median + {p.mito_n_mads} x MAD = {metrics['mito_auto_cut']:.4f} %; auto would remove "
            f"{metrics['mito_auto_cells_removed']} of the {metrics['cells_after_max_genes']} cells (keep pct <= cut)"
            if metrics["mito_auto_valid"] else
            f"not defined here: scaled MAD = {metrics['mito_mad_scaled']}, so auto mode would stop this sample with "
            f"CLEO-E211 (no stop in manual mode)"))
    for pop in ("input", "entering"):
        log.info(f"mito report (no filtering), {pop} cells: "
                 + ", ".join(f"{k[len('mito_' + pop) + 1:]}={v:.3f}" for k, v in metrics.items()
                             if k.startswith(f"mito_{pop}_")))
    log.counts("cells x genes out", n=f"{adata.n_obs} x {adata.n_vars}")

    flag_genes(pre, p.mito_prefix)
    sc.pp.calculate_qc_metrics(pre, qc_vars=["mt", "ribo"], inplace=True, log1p=True)
    lines = {"n_genes_by_counts": [p.min_genes, p.max_genes], "pct_counts_mt": [cut]}
    # in manual mode, also draw the would-be auto cut (blue dotted) so the two can be compared
    show_auto = p.mito_mode == "manual" and metrics["mito_auto_valid"]
    auto_lines = {"pct_counts_mt": [metrics["mito_auto_cut"]]} if show_auto else None
    note = f"; blue dotted = auto cut {metrics['mito_auto_cut']:.2f} % (not applied)" if show_auto else ""
    violin(pre, out.violin_pre, f"{sample}: before RNA QC ({pre.n_obs} cells; mito cut {cut:.2f} %, {p.mito_mode}{note})",
           lines, auto_lines)
    scatter(pre, out.scatter_pre, f"{sample}: before RNA QC" + (f" (red = mito cut used{note})" if show_auto else ""),
            p.max_genes, p.min_genes, cut, metrics["mito_auto_cut"] if show_auto else None)
    del pre
    violin(adata, out.violin_post, f"{sample}: after RNA QC part 1 ({adata.n_obs} cells{note})", lines, auto_lines)

    adata.uns["cleo_rna_qc_cells"] = {
        "X": "raw counts (unchanged)", "min_genes": p.min_genes, "min_cells": p.min_cells, "max_genes": p.max_genes,
        "mito_prefix": p.mito_prefix, "mito_mode": p.mito_mode, "mito_n_mads": p.mito_n_mads,
        "mito_manual_max_percent": p.mito_manual_max_percent, "mito_median": metrics["mito_median"],
        "mito_mad_scaled": metrics["mito_mad_scaled"], "mito_cut": float(cut), "mito_operator": metrics["mito_operator"],
        "mito_auto_cut": float(metrics["mito_auto_cut"]),
        "seed": int(p.seed),
    }
    adata.write(out.h5ad)
    pd.DataFrame([metrics]).to_csv(out.metrics, sep="\t", index=False, na_rep="NaN")
    with open(out.valid_barcodes, "w") as fh:
        fh.write("\n".join(adata.obs_names) + "\n")
    log.counts("valid barcodes written for ArchR", n=adata.n_obs)
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
