"""Rules prep_embed_rna (all cells) and prep_embed_rna_selected (selected cells; only when cell-type selection is on).
HVGs -> PCA -> automatic elbow (kneedle) -> neighbours -> UMAP -> Leiden (igraph).

Ported from RNA_DimRed.py (T2D <T2D pipeline>/scripts/preprocessing/scRNA/RNA_DimRed.py):
    adata.obs['Sample_id'|'Condition'|'Donor'|'Timepoint'] = params                          [:39-42]
    sc.tl.pca(adata, svd_solver='arpack')        all genes, 50 PCs (scanpy default)          [:70]   <- CHANGED (HVGs)
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=40)                                         [:73]   <- CHANGED (elbow)
    sc.tl.umap(adata)                                                                        [:76]
    sc.tl.leiden(adata, resolution=<config 1>, flavor="igraph", n_iterations=2, directed=False)  [:80]
Skin used the same Leiden call without a resolution (Skin RNA_DimRed.py:80, i.e. 1); MONO used sc.tl.leiden(adata)
defaults (MONO RNA_DimRed.py:79). The igraph settings for every dataset.

Changes (each traced to a decision):
  * PCA on highly variable genes: n_top_genes = rna_embedding.n_hvg (2000), flavour 'seurat' on the
    log1p data (seurat only); no scaling before the PCA; 50 PCs computed.
  * number of PCs = per-sample automatic elbow (rows 11/12): kneed.KneeLocator on the PCA variance RATIO of PCs 1..50
    (curve convex, direction decreasing, S = kneedle_sensitivity (1), interp1d, online False), clamped
    to [n_pcs_min, n_pcs_max] = [10, 50]. Used for BOTH the neighbour graph and the SEACells kernel
    (obsm['X_pca_elbow'] = the first k PCs). No elbow found -> CLEO-E210, never a silent fallback.
    rna_embedding.n_pcs = a whole number skips the elbow (manual override for default auto).
  * neighbours n_neighbors = 10 (old :73); Leiden resolution from the config.
  * seed 42 for PCA / neighbours / UMAP / Leiden (rows 7/26/31). scanpy's own default random_state is 0, so
    the old runs were already fixed at seed 0; 42 changes the numbers a little (expected).
  * the always-true metadata "checks" (RNA_DimRed.py:46-64 compare a value with itself) are dropped;
    the column is called Sample_ID (Cleo metadata spelling) instead of Sample_id.
  * one 4-panel PNG instead of 4 PNGs, plus an elbow PNG + TSV per sample.
  * stage 'selected' ("a new PCA should be made on whatever cells the user decides to select"): the same
    steps on the selected cells only. The clusters the user selected on are kept in obs['leiden_preselection'] and
    the first embedding's record in uns['cleo_embedding_preselection'].
The embedded object holds: X = log1p CP10k, layers['counts'], var['highly_variable'], obsm['X_pca'] (all
computed PCs), obsm['X_pca_elbow'] (first k), obsm['X_umap'], obs['leiden'], uns['cleo_embedding'].
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from cleo_errors import cleo_fail  # noqa: E402
from cleo_log import CleoLog  # noqa: E402
from cleo_rna import set_seeds  # noqa: E402

KERNEL_KEY = "X_pca_elbow"  # read by mc_assign_metacells
COUNTS_LAYER = "counts"


def choose_n_pcs(variance_ratio, n_min=10, n_max=50, sensitivity=1.0, fixed=None):
    """Kneedle elbow on the PCA variance-ratio curve (PC 1..n), then clamp to [n_min, n_max].
    Returns (chosen k, raw knee or None). fixed (int) skips the elbow.
    kneed.KneeLocator(x, y, S, curve='convex', direction='decreasing'): Satopaa et al. 2011.
    No elbow found -> CLEO-E210 (no silent fallback)."""
    n_avail = len(variance_ratio)
    if fixed is not None:
        k = int(fixed)
        if k > n_avail:
            cleo_fail("E210", f"n_pcs = {k} but only {n_avail} PCs could be computed")
        return k, None
    from kneed import KneeLocator

    x = list(range(1, n_avail + 1))
    kl = KneeLocator(x, list(variance_ratio), S=sensitivity, curve="convex", direction="decreasing",
                     interp_method="interp1d", online=False)
    if kl.knee is None:
        cleo_fail("E210", "kneedle found no elbow in the PCA variance-ratio curve")
    raw = int(kl.knee)
    k = min(max(raw, n_min), n_max, n_avail)
    return k, raw


def embed(adata, n_hvg, hvg_flavor, n_pcs_computed, n_pcs_min, n_pcs_max, kneedle_s, n_pcs_fixed,
          n_neighbors, leiden_resolution, seed, sample="", log=None):
    """In place. Expects .X = log1p(CP10k) (prep_rna_qc2_genes). Returns dict of embedding facts."""
    import numpy as np
    import scanpy as sc

    sc.pp.highly_variable_genes(adata, n_top_genes=n_hvg, flavor=hvg_flavor)
    n_hv = int(adata.var["highly_variable"].sum())
    n_comps = min(n_pcs_computed, adata.n_obs - 1, n_hv - 1)
    need = 2 if n_pcs_fixed is not None else max(2, n_pcs_min)
    if n_comps < need:
        cleo_fail("E210", f"{sample}: only {n_comps} PCs possible ({adata.n_obs} cells, {n_hv} HVGs)")
    # no scaling before PCA (as RNA_DimRed.py:70 and the SEACells tutorial)
    sc.tl.pca(adata, n_comps=n_comps, svd_solver="arpack", mask_var="highly_variable", random_state=seed)
    vr = adata.uns["pca"]["variance_ratio"]
    k, raw = choose_n_pcs(vr, n_pcs_min, n_pcs_max, kneedle_s, n_pcs_fixed)
    adata.obsm[KERNEL_KEY] = np.ascontiguousarray(adata.obsm["X_pca"][:, :k])
    if log is not None:
        log.counts("highly variable genes", n=n_hv)
        log.counts("PCs: computed -> elbow (raw) -> used (clamped)", n=f"{n_comps} -> {raw} -> {k}")
    sc.pp.neighbors(adata, n_neighbors=n_neighbors, n_pcs=k, random_state=seed)
    sc.tl.umap(adata, random_state=seed)
    sc.tl.leiden(adata, resolution=leiden_resolution, flavor="igraph", n_iterations=2, directed=False,
                 random_state=seed)
    facts = {"sample": sample, "cells": adata.n_obs, "n_hvg": n_hv, "hvg_flavor": hvg_flavor,
             "n_pcs_computed": n_comps, "elbow_raw": raw if raw is not None else "",
             "n_pcs_used": k, "n_pcs_min": n_pcs_min, "n_pcs_max": n_pcs_max,
             "n_pcs_fixed": n_pcs_fixed if n_pcs_fixed is not None else "", "kneedle_sensitivity": kneedle_s,
             "n_neighbors": n_neighbors, "leiden_resolution": leiden_resolution,
             "n_clusters": int(adata.obs["leiden"].nunique()), "seed": seed}
    adata.uns["cleo_embedding"] = {k_: (v if v != "" else "none") for k_, v in facts.items()}
    return facts


def plot_elbow(vr, k, raw, n_min, n_max, path, title):
    import matplotlib.pyplot as plt

    x = range(1, len(vr) + 1)
    fig, ax = plt.subplots(figsize=(5, 3.5))
    ax.plot(x, vr, "o-", ms=3, color="#444444")
    ax.axvspan(n_min, n_max, color="#dddddd", alpha=0.4, label=f"allowed {n_min}-{n_max}")
    if raw is not None and raw != k:
        ax.axvline(raw, color="#999999", ls=":", label=f"kneedle elbow = {raw}")
    ax.axvline(k, color="red", ls="--", label=f"PCs used = {k}")
    ax.set_xlabel("PC")
    ax.set_ylabel("variance ratio")
    ax.set_title(title)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_embedding(adata, path, title):
    """Same 4 views as the old plots (RNA_DimRed.py:85-111), in one figure."""
    import matplotlib.pyplot as plt
    import scanpy as sc

    fig, axs = plt.subplots(1, 4, figsize=(22, 5))
    sc.pl.pca(adata, ax=axs[0], show=False, title="PCA")
    sc.pl.pca(adata, color="leiden", ax=axs[1], show=False, title="PCA, leiden")
    sc.pl.umap(adata, ax=axs[2], show=False, title="UMAP")
    sc.pl.umap(adata, color="leiden", legend_loc="on data", ax=axs[3], show=False, title="UMAP, leiden")
    fig.suptitle(title)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main(snakemake):
    import matplotlib

    matplotlib.use("Agg")
    import pandas as pd
    import scanpy as sc

    sys.stdout = sys.stderr = open(snakemake.log[0], "w")
    log = CleoLog(snakemake)
    p = snakemake.params
    sample = snakemake.wildcards.sample
    seed = int(p.seed)
    set_seeds(seed)
    fixed = None if str(p.n_pcs) == "auto" else int(p.n_pcs)

    adata = sc.read_h5ad(snakemake.input.h5ad)
    log.counts(f"cells x genes in ({p.stage} cells)", n=f"{adata.n_obs} x {adata.n_vars}")
    if COUNTS_LAYER not in adata.layers:
        cleo_fail("E205", f"{sample}: layers['{COUNTS_LAYER}'] missing (is the input the prep_rna_qc2_genes output?)")
    if p.stage == "selected":  # keep the clusters the selection was made on
        if "leiden" not in adata.obs:
            cleo_fail("E205", f"{sample}: obs['leiden'] missing in the selected cells")
        adata.obs["leiden_preselection"] = adata.obs["leiden"].astype(str).values
        adata.uns["cleo_embedding_preselection"] = dict(adata.uns.get("cleo_embedding", {}))
        del adata.obs["leiden"]  # recomputed below on the selected cells only
        adata.uns.pop("leiden_colors", None)
    for col, val in (("Sample_ID", sample), ("Condition", p.condition), ("Donor", p.donor), ("Timepoint", p.timepoint)):
        adata.obs[col] = str(val)  # [:39-42]
    facts = embed(adata, p.n_hvg, p.hvg_flavor, p.n_pcs_computed, p.n_pcs_min, p.n_pcs_max, p.kneedle_sensitivity,
                  fixed, p.n_neighbors, p.leiden_resolution, seed, sample=sample, log=log)
    sizes = adata.obs["leiden"].value_counts().sort_index(key=lambda s: s.astype(int))
    log.info("cells per leiden cluster: " + ", ".join(f"{c}:{n}" for c, n in sizes.items()))

    vr = adata.uns["pca"]["variance_ratio"]
    pd.DataFrame({"Sample_ID": sample, "stage": p.stage, "pc": range(1, len(vr) + 1), "variance_ratio": vr,
                  "elbow_raw": facts["elbow_raw"], "n_pcs_used": facts["n_pcs_used"],
                  "used": [i < facts["n_pcs_used"] for i in range(len(vr))]}).to_csv(
        snakemake.output.elbow_tsv, sep="\t", index=False)
    plot_elbow(vr, facts["n_pcs_used"], facts["elbow_raw"] if facts["elbow_raw"] != "" else None, p.n_pcs_min,
               p.n_pcs_max, snakemake.output.elbow_png, f"{sample}: PCA elbow ({p.stage} cells)")
    plot_embedding(adata, snakemake.output.embedding_png, f"{p.condition} - {sample} ({p.stage} cells)")
    tab = pd.DataFrame({"barcode": adata.obs_names, "leiden": adata.obs["leiden"].astype(str).values})
    if p.stage == "selected":
        tab["leiden_preselection"] = adata.obs["leiden_preselection"].values
    tab.to_csv(snakemake.output.clusters, sep="\t", index=False)
    adata.write(snakemake.output.h5ad)
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
