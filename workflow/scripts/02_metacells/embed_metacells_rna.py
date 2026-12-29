"""Rule mc_embed_metacells_rna: normalise the metacell RNA, PCA/UMAP/Leiden on METACELLS ("seacells_leiden"),
and write the cell -> metacell -> seacells_leiden table for the ATAC arm.

Ported from RNAMetacellsDimRed.py and barcodemapping.R (both byte-identical in Skin, T2D and MONO V2; Skin = the
reference from metacelling on). RNAMetacellsDimRed.py (Skin .../scripts/metacelling/mcRNA/):
    n_RNA_barcodes per metacell from the single-cell SEACell labels                     [:48-52]  (now obs n_cells,
                                                                                                  from mc_aggregate_rna)
    obs Sample_id / Condition / Donor / Timepoint = params                              [:57-60]
    sc.pp.normalize_total(adata, target_sum=1e4); sc.pp.log1p(adata)                    [:91-92]  (log1p CP10k)
    adata.write(<metacells_normal.h5ad>)  -> no reader found                            [:96]     dropped
    requested_n_pcs = 40; max_possible = min(40, n_obs - 1, n_vars)                     [:107-110]
    sc.tl.pca(adata, svd_solver="arpack", n_comps=max_possible)    ALL genes             [:112]  
    n_pcs_used = min(40, actual); < 2 -> ValueError                                     [:115-124]
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=n_pcs_used)                            [:128]
    sc.tl.umap(adata)                                                                   [:131]
    sc.tl.leiden(adata, flavor="igraph", n_iterations=2)   resolution 1 (default)       [:134]
    4 plots, point size = n_RNA_barcodes * 20                                           [:140-188]
barcodemapping.R (Skin .../mcRNA/barcodemapping.R):
    seacell_clusters = data.frame(SEACell = colnames(sobj), leiden = sobj$leiden)       [:49-53]
    barcode_map = SEACell per cell; leiden = seacell_clusters[SEACell, "leiden"]; Sample_id   [:56-59]
    n unique SEACells == n metacells; n rows == n cells, else stop()                     [:68-78]
    -> read by AddMetadata.R:44 -> ArchR columns SEACell, seacells_leiden (now: mc_call_peaks)
Changes (each traced to a decision):
  * seed 42 for PCA / neighbours / UMAP / Leiden (scanpy's default was 0).
  * the metacell cluster column is called "seacells_leiden" here already (the old name inside ArchR
    groups peaks by sample x seacells_leiden). Leiden directed=False written out.
  * PC cap / neighbours / resolution from the config, old values as defaults (fixed cap 40, no elbow;
    all genes).
  * raw summed counts in layers['counts'] (old: 'raw', then copied to 'counts' by RenameRawSlot.py:24).
  * cell_to_metacell.tsv: barcode, Sample_ID, SEACell, seacells_leiden; barcodes WITHOUT "sample#".
  * checks fail hard, CLEO-E303 / E210: every cell in exactly one metacell, every metacell has cells, the
    assignment table and the metacell object agree. Seurat .rds conversion (SeuratObjectRNA.R) not ported (h5mu).
  * one 4-panel PNG instead of 4 PNGs, same point sizes.
The metacell object: X = log1p CP10k, layers['counts'], obs n_cells / Sample_ID / Condition / Donor /
Timepoint / seacells_leiden, obsm X_pca / X_umap. Metacell names stay "SEACell-N" (unique within a sample).
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from cleo_errors import cleo_fail  # noqa: E402
from cleo_log import CleoLog  # noqa: E402
from cleo_rna import set_seeds  # noqa: E402

COUNTS_LAYER = "counts"
CLUSTER_KEY = "seacells_leiden"


def embed_metacells(mc, n_pcs, n_neighbors, leiden_resolution, seed, sample="", log=None):
    """In place. .X must be summed raw counts. Returns n_pcs_used."""
    import scanpy as sc

    sc.pp.normalize_total(mc, target_sum=1e4)  # [:91]
    sc.pp.log1p(mc)  # [:92]
    n_comps = min(int(n_pcs), mc.n_obs - 1, mc.n_vars)  # [:110]
    if n_comps < 2:  # [:120-124]
        cleo_fail("E210", f"{sample}: only {n_comps} PCs possible for {mc.n_obs} metacells")
    sc.tl.pca(mc, svd_solver="arpack", n_comps=n_comps, mask_var=None, random_state=seed)  # all genes [:112]
    used = min(int(n_pcs), mc.obsm["X_pca"].shape[1])  # [:115-116]
    sc.pp.neighbors(mc, n_neighbors=int(n_neighbors), n_pcs=used, random_state=seed)  # [:128]
    sc.tl.umap(mc, random_state=seed)  # [:131]
    sc.tl.leiden(mc, resolution=float(leiden_resolution), flavor="igraph", n_iterations=2, directed=False,
                 random_state=seed, key_added=CLUSTER_KEY)  # [:134]
    if log is not None:
        log.counts("metacell PCs used (cap, all genes)", n=used)
        log.counts(f"metacell leiden clusters ({CLUSTER_KEY})", n=mc.obs[CLUSTER_KEY].nunique())
    return used


def check_tables(tab, mc, sample):
    """ / barcodemapping.R:68-78: the assignment table and the metacell object agree."""
    if tab["barcode"].duplicated().any():
        cleo_fail("E303", f"{sample}: duplicated barcodes in the assignment table")
    if tab["SEACell"].isna().any():
        cleo_fail("E303", f"{sample}: cells without a metacell")
    if set(tab["SEACell"]) != set(mc.obs_names):
        cleo_fail("E303", f"{sample}: {tab['SEACell'].nunique()} metacells in the table vs {mc.n_obs} in the object")
    n = tab["SEACell"].value_counts().reindex(mc.obs_names)
    if (n.values != mc.obs["n_cells"].values).any():
        cleo_fail("E303", f"{sample}: cells per metacell differ between the table and the object")
    if (mc.obs["n_cells"] <= 0).any():
        cleo_fail("E303", f"{sample}: metacells with 0 cells")


def barcode_map(tab, mc, sample):
    """barcodemapping.R:49-78 in pandas. tab: barcode, Sample_ID, SEACell. Adds seacells_leiden; checks."""
    clusters = mc.obs[CLUSTER_KEY].astype(str)
    out = tab.copy()
    out["Sample_ID"] = sample
    out[CLUSTER_KEY] = out["SEACell"].map(clusters)
    if out["SEACell"].nunique() != mc.n_obs:  # [:68-72]
        cleo_fail("E303", f"{sample}: {out['SEACell'].nunique()} metacells in the table vs {mc.n_obs} in the object")
    if out[CLUSTER_KEY].isna().any():
        cleo_fail("E303", f"{sample}: cells whose metacell has no {CLUSTER_KEY} cluster")
    return out[["barcode", "Sample_ID", "SEACell", CLUSTER_KEY]]


def plot_metacells(mc, path, title):
    """The 4 old plots (:140-188) in one figure; point size = cells per metacell x 20 (old :145)."""
    import matplotlib.pyplot as plt
    import scanpy as sc

    size = mc.obs["n_cells"] * 20
    fig, axs = plt.subplots(1, 4, figsize=(22, 5))
    for ax, basis, color, t in ((axs[0], "pca", None, "PCA"), (axs[1], "pca", CLUSTER_KEY, "PCA, clusters"),
                                (axs[2], "umap", None, "UMAP"), (axs[3], "umap", CLUSTER_KEY, "UMAP, clusters")):
        sc.pl.embedding(mc, basis=basis, color=color, size=size, ax=ax, show=False, title=t)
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
    mc = sc.read_h5ad(snakemake.input.h5ad)
    tab = pd.read_csv(snakemake.input.assignments, sep="\t", dtype=str)
    check_tables(tab, mc, sample)
    mc.obs["Sample_ID"] = sample
    for col, val in (("Condition", p.condition), ("Donor", p.donor), ("Timepoint", p.timepoint)):
        mc.obs[col] = str(val)  # [:57-60]
    mc.X = mc.layers[COUNTS_LAYER].copy()
    log.counts("metacells x genes (CP10k + log1p over these genes)", n=f"{mc.n_obs} x {mc.n_vars}")
    used = embed_metacells(mc, p.n_pcs, p.n_neighbors, p.leiden_resolution, seed, sample=sample, log=log)
    bm = barcode_map(tab, mc, sample)
    per = bm.groupby(CLUSTER_KEY).agg(metacells=("SEACell", "nunique"), cells=("barcode", "size"))
    log.info(f"{CLUSTER_KEY}: metacells / cells per cluster: "
             + ", ".join(f"{c}:{r.metacells}/{r.cells}" for c, r in per.iterrows()))
    mc.uns["cleo_metacell_embedding"] = {"X": "log1p(normalize_total target_sum=1e4)", "counts_layer": COUNTS_LAYER,
                                         "n_pcs_cap": int(p.n_pcs), "n_pcs_used": int(used),
                                         "n_neighbors": int(p.n_neighbors),
                                         "leiden_resolution": float(p.leiden_resolution), "seed": seed}
    plot_metacells(mc, snakemake.output.embedding_png, f"{p.condition} - {sample} - metacells")
    mc.write(snakemake.output.h5ad)
    bm.to_csv(snakemake.output.cell_map, sep="\t", index=False)
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
