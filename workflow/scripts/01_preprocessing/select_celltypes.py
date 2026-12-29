"""Rule prep_select_celltypes: keep the Leiden clusters the user chose for this sample.
Runs only when preprocessing.celltype_selection.enabled is true AND the clusters file exists.

Ported from manually_select_celltypes.py (T2D <T2D pipeline>/scripts/preprocessing/scRNA/):
    clusters_df = pd.read_csv(csv); strip column names, Sample_ID, Select_Clusters        [:44-47]
    sample_row = clusters_df[clusters_df['Sample_ID'] == sample]; empty -> ValueError     [:52-58]
    selected = [c.strip() for c in raw.split(",") if c.strip() != ""]                     [:60-61]
    missing clusters -> WARNING, ignored                                                  [:66-73]  <- CHANGED: fail
    adata.obs['manual_selection'] = leiden if selected else 'other'                       [:79-81]
    palette: tab20 resampled to n selected, '#%02x%02x%02x', others '#d3d3d3'              [:87-91]
    UMAP figure: all clusters | selected highlighted (others grey) | one panel per marker  [:93-135]
    adata[adata.obs['leiden'].astype(str).isin(selected)]                                 [:139-140]
Changes (each traced to a decision):
  * a missing cluster stops the run, CLEO-E208.
  * a sample missing from the file, listed twice, or with no clusters: CLEO-E207 (PLAN "fail hard" also
    checks every sample when the workflow starts).
  * fingerprint: the file's Clusters_Fingerprint for this sample must equal the fingerprint of the
    clusters in the embedded object, else CLEO-E212 (the embedding was re-run; the numbers may mean other cells).
  * the selected barcodes are saved, one per line, plus a table of cells kept per cluster.
  * marker sanity check, report only: mean marker expression in kept vs removed cells.
  * a marker gene not in the data is skipped with warning CLEO-W209.
  * cmap: matplotlib.cm.get_cmap (old :88) was removed in matplotlib 3.9 -> matplotlib.colormaps[...].resampled(n),
    same colours, same hex formula.
  * the selected cells are written with their clusters; prep_embed_rna_selected then re-embeds them.
No random step; the seed is set anyway.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from cleo_errors import cleo_fail, cleo_warn  # noqa: E402
from cleo_log import CleoLog  # noqa: E402
from cleo_rna import clusters_fingerprint, set_seeds  # noqa: E402

REQUIRED_COLUMNS = ["Sample_ID", "Select_Clusters", "Clusters_Fingerprint"]


def read_selection_table(csv_path):
    """The old parsing (:44-47), plus the fingerprint column. Returns a DataFrame of strings."""
    import pandas as pd

    df = pd.read_csv(csv_path, dtype=str, keep_default_na=False, encoding="utf-8-sig")
    df.columns = df.columns.str.strip()
    missing = [c for c in REQUIRED_COLUMNS if c not in df.columns]
    if missing:
        cleo_fail("E207", f"{csv_path}: missing columns {missing}; found {list(df.columns)} (needed: "
                          f"{','.join(REQUIRED_COLUMNS)}; copy the template made next to the cluster PDF)")
    for c in REQUIRED_COLUMNS:
        df[c] = df[c].astype(str).str.strip()
    return df


def read_selection(csv_path, sample):
    """Returns (cluster ids as strings, fingerprint written in the file)."""
    df = read_selection_table(csv_path)
    row = df[df["Sample_ID"] == sample]
    if row.empty:
        cleo_fail("E207", f"sample {sample!r} not found in {csv_path}; samples there: {df['Sample_ID'].tolist()}")
    if len(row) > 1:
        cleo_fail("E207", f"sample {sample!r} appears {len(row)} times in {csv_path}")
    selected = [c.strip() for c in row["Select_Clusters"].values[0].split(",") if c.strip() != ""]
    if not selected:
        cleo_fail("E207", f"sample {sample!r} has no clusters listed in {csv_path}")
    return selected, row["Clusters_Fingerprint"].values[0]


def check_fingerprint(adata, expected, sample, csv_path):
    now = clusters_fingerprint(adata.obs_names, adata.obs["leiden"].astype(str))
    if now != expected:
        cleo_fail("E212", f"{sample}: fingerprint in {csv_path} is {expected!r}, the clusters now give {now!r}")
    return now


def select(adata, selected, sample):
    available = adata.obs["leiden"].astype(str).unique().tolist()
    missing = [c for c in selected if c not in available]
    if missing:  # old :70-73 only warned
        cleo_fail("E208", f"{sample}: clusters {missing} not found; clusters in this sample: "
                          f"{sorted(available, key=int)}")
    return adata.obs["leiden"].astype(str).isin(selected).to_numpy()


def present_markers(adata, markers, sample):
    missing = [g for g in markers if g not in adata.var_names]
    if missing:
        cleo_warn("W209", f"{sample}: not in the data, skipped: {', '.join(missing)}")
    return [g for g in markers if g in adata.var_names]


def marker_check(adata, mask, markers):
    """Mean log1p-CP10k of each marker in kept vs removed cells (report only)."""
    import numpy as np

    out = []
    for g in markers:
        kept = float(np.asarray(adata[mask, g].X.mean())) if mask.any() else float("nan")
        rem = float(np.asarray(adata[~mask, g].X.mean())) if (~mask).any() else float("nan")
        out.append((g, kept, rem))
    return out


def plot_selection(adata, selected, markers, sample, path):
    """Old figure (:79-135), same panels and colours."""
    import matplotlib
    import matplotlib.pyplot as plt
    import scanpy as sc

    adata.obs["manual_selection"] = adata.obs["leiden"].astype(str).apply(lambda x: x if x in selected else "other")
    cmap = matplotlib.colormaps["tab20"].resampled(len(selected))  # = cm.get_cmap('tab20', n) [:88]
    palette = {c: "#%02x%02x%02x" % tuple(int(v * 255) for v in cmap(i)[:3]) for i, c in enumerate(selected)}
    palette["other"] = "#d3d3d3"
    n = 2 + len(markers)
    fig, axes = plt.subplots(1, n, figsize=(7 * n, 6))
    sc.pl.umap(adata, color="leiden", title=f"{sample} — all leiden clusters", ax=axes[0], show=False,
               frameon=False, legend_loc="on data")
    sc.pl.umap(adata, color="manual_selection", title=f"{sample} — selected clusters ({', '.join(selected)})",
               ax=axes[1], show=False, frameon=False, legend_loc="on data", palette=palette, groups=selected)
    for i, g in enumerate(markers):
        sc.pl.umap(adata, color=g, title=f"{sample} — {g}", ax=axes[2 + i], show=False, frameon=False)
    plt.tight_layout()
    plt.savefig(path, dpi=150, bbox_inches="tight")
    plt.close()
    del adata.obs["manual_selection"]
    adata.uns.pop("manual_selection_colors", None)


def main(snakemake):
    import matplotlib

    matplotlib.use("Agg")
    import pandas as pd
    import scanpy as sc

    sys.stdout = sys.stderr = open(snakemake.log[0], "w")
    log = CleoLog(snakemake)
    p = snakemake.params
    set_seeds(p.seed)
    sample = snakemake.wildcards.sample
    csv_path = snakemake.input.clusters_file
    adata = sc.read_h5ad(snakemake.input.h5ad)
    selected, expected_fp = read_selection(csv_path, sample)
    fp = check_fingerprint(adata, expected_fp, sample, csv_path)
    log.info(f"clusters fingerprint {fp} matches the selection file")
    log.info(f"clusters to keep: {selected}")
    mask = select(adata, selected, sample)
    if not mask.any():
        cleo_fail("E201", f"{sample}: 0 cells in the selected clusters")
    markers = present_markers(adata, list(p.marker_genes), sample)
    for g, kept, rem in marker_check(adata, mask, markers):
        log.info(f"marker {g}: mean log1p-CP10k kept = {kept:.3f}, removed = {rem:.3f}")
    plot_selection(adata, selected, markers, sample, snakemake.output.umap_png)
    sel = adata[mask].copy()
    log.counts("cells, selected clusters", before=adata.n_obs, after=sel.n_obs)
    counts = sel.obs["leiden"].astype(str).value_counts()
    tbl = pd.DataFrame({"Sample_ID": sample, "leiden": counts.index, "n_cells_kept": counts.values})
    tbl["n_cells_in_cluster"] = tbl["leiden"].map(adata.obs["leiden"].astype(str).value_counts()).astype(int)
    tbl.sort_values("leiden", key=lambda s: s.astype(int)).to_csv(snakemake.output.table, sep="\t", index=False)
    with open(snakemake.output.barcodes, "w") as fh:
        fh.write("".join(f"{b}\n" for b in sel.obs_names))
    sel.uns["cleo_selection"] = {"clusters_file": str(csv_path), "clusters": selected, "clusters_fingerprint": fp,
                                 "cells_before": int(adata.n_obs), "cells_after": int(sel.n_obs)}
    sel.write(snakemake.output.h5ad)
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
