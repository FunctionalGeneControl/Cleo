"""Rule prep_summarise_rna_clusters (global; only when cell-type selection is ON).

ONE combined PDF with, per sample, the UMAP coloured by Leiden cluster (numbers on the clusters) and one UMAP per
marker gene from the config (one PDF for all samples; the marker genes are set in the config). Plus a table (cells and mean marker expression per
sample x cluster) and a ready-to-fill selection file (template).

Panel style copied from manually_select_celltypes.py:98-131 (T2D): leiden with legend_loc='on data', frameon=False,
one panel per marker. The old script drew these AFTER selection (one PNG per sample); here they come BEFORE the
user writes the selection file.
Layout: page 1 = what to do + per-sample summary table; then one page per sample, 4 panels per row.
A marker gene that is not in a sample is skipped for that sample with warning CLEO-W209 ("warn and skip ...
with error code").
Fingerprint: each sample's "which cell is in which cluster" checksum is printed on page 1 and
written into the template, column Clusters_Fingerprint. prep_select_celltypes stops (CLEO-E212) if the clusters it
sees no longer match the fingerprint in the user's file, so a re-run embedding can never silently select other cells.
Page 1 also says to set preprocessing.celltype_selection.clusters_file.
No random step; the seed is set anyway.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from cleo_errors import cleo_warn  # noqa: E402
from cleo_log import CleoLog  # noqa: E402
from cleo_rna import clusters_fingerprint, set_seeds  # noqa: E402

PANELS_PER_ROW = 4
SELECTION_COLUMNS = ["Sample_ID", "Select_Clusters", "Clusters_Fingerprint"]  # (old two) + fingerprint


def present_markers(adata, markers, sample):
    """markers missing from this sample are skipped with W209. Returns the markers to draw."""
    missing = [g for g in markers if g not in adata.var_names]
    if missing:
        cleo_warn("W209", f"{sample}: not in the data, skipped: {', '.join(missing)}")
    return [g for g in markers if g in adata.var_names]


def cluster_table(adata, markers, sample):
    """One row per cluster: n cells and mean log1p-CP10k of each marker (from .X)."""
    import numpy as np
    import pandas as pd

    rows = []
    cl = adata.obs["leiden"].astype(str)
    for c in sorted(cl.unique(), key=int):
        mask = (cl == c).to_numpy()
        row = {"Sample_ID": sample, "leiden": c, "n_cells": int(mask.sum())}
        for g in markers:
            row[f"mean_{g}"] = float(np.asarray(adata[mask, g].X.mean()))
        rows.append(row)
    return pd.DataFrame(rows)


def sample_page(pdf, adata, markers, sample, condition, fingerprint):
    import math

    import matplotlib.pyplot as plt
    import scanpy as sc

    n = 1 + len(markers)
    nrow = math.ceil(n / PANELS_PER_ROW)
    ncol = min(n, PANELS_PER_ROW)
    fig, axs = plt.subplots(nrow, ncol, figsize=(5 * ncol, 4.6 * nrow), squeeze=False)
    axs = axs.ravel()
    sc.pl.umap(adata, color="leiden", legend_loc="on data", frameon=False, ax=axs[0], show=False,
               title=f"{sample} - leiden clusters ({adata.n_obs} cells)")
    for i, g in enumerate(markers, start=1):
        sc.pl.umap(adata, color=g, frameon=False, ax=axs[i], show=False, title=f"{sample} - {g}")
    for ax in axs[n:]:
        ax.axis("off")
    fig.suptitle(f"{condition} - {sample}   (clusters fingerprint {fingerprint})", fontsize=14)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def front_page(pdf, summary, clusters_file, template_path):
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=(11, 8.5))
    target = clusters_file if clusters_file else "e.g. config/selected_clusters.csv"
    txt = ("Cleo - cell-type selection: cluster overview\n\n"
           "1. Look at each sample's page: clusters (numbers on the UMAP) and marker genes.\n"
           f"2. Copy the template\n     {template_path}\n   to {target}\n"
           "   and fill Select_Clusters for EVERY sample (clusters to keep, comma-separated, e.g. \"2,5\").\n"
           "   Keep the Clusters_Fingerprint column as it is. Edit the CSV in a text editor, not Excel\n"
           "   (Excel can turn a fingerprint such as 123e45678901 into a number).\n"
           "3. In your config set  preprocessing.celltype_selection.clusters_file: <that file>\n"
           "4. Run snakemake again with the target metacells_all (same options otherwise). It continues from here.\n\n"
           "The fingerprint belongs to THIS embedding. If the embedding is ever re-run (new software or settings),\n"
           "cluster numbers can change: Cleo then stops (CLEO-E212) and you check the new PDF.")
    fig.text(0.05, 0.95, txt, va="top", family="monospace", fontsize=9.5)
    tbl = summary[["Sample_ID", "cells", "n_clusters", "n_pcs_used", "Clusters_Fingerprint"]].astype(str).values.tolist()
    ax = fig.add_axes([0.05, 0.05, 0.9, 0.45])
    ax.axis("off")
    ax.table(cellText=tbl, colLabels=["Sample_ID", "cells", "clusters", "PCs used", "fingerprint"], loc="upper left")
    pdf.savefig(fig)
    plt.close(fig)


def main(snakemake):
    import matplotlib

    matplotlib.use("Agg")
    import pandas as pd
    import scanpy as sc
    from matplotlib.backends.backend_pdf import PdfPages

    sys.stdout = sys.stderr = open(snakemake.log[0], "w")
    log = CleoLog(snakemake)
    p = snakemake.params
    set_seeds(p.seed)
    markers = list(p.marker_genes)
    objs, summ, tables = [], [], []
    for path, sample in zip(snakemake.input.h5ads, p.samples):
        ad = sc.read_h5ad(path)
        shown = present_markers(ad, markers, sample)
        e = ad.uns["cleo_embedding"]
        fp = clusters_fingerprint(ad.obs_names, ad.obs["leiden"].astype(str))
        summ.append({"Sample_ID": sample, "cells": ad.n_obs, "n_clusters": int(e["n_clusters"]),
                     "n_pcs_used": int(e["n_pcs_used"]), "Clusters_Fingerprint": fp})
        tables.append(cluster_table(ad, shown, sample))
        objs.append((ad, sample, str(ad.obs["Condition"].iloc[0]), shown, fp))
        log.counts(f"{sample}: cells / clusters / markers shown", n=f"{ad.n_obs} / {e['n_clusters']} / {len(shown)}")
        log.info(f"{sample}: clusters fingerprint {fp}")
    summary = pd.DataFrame(summ)
    with PdfPages(snakemake.output.pdf) as pdf:
        front_page(pdf, summary, p.clusters_file, snakemake.output.template)
        for ad, sample, cond, shown, fp in objs:
            sample_page(pdf, ad, shown, sample, cond, fp)
    pd.concat(tables, ignore_index=True).to_csv(snakemake.output.table, sep="\t", index=False)
    tmpl = summary[["Sample_ID", "Clusters_Fingerprint"]].copy()
    tmpl.insert(1, "Select_Clusters", "")
    tmpl[SELECTION_COLUMNS].to_csv(snakemake.output.template, index=False)
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
