"""Rule prep_rna_qc2_genes: RNA QC part 2 = drop mitochondrial + ribosomal GENES, THEN normalise.

Ported from RNA_QC_part2.py, T2D version (the T2D order is used for every dataset). Old lines (T2D
<T2D pipeline>/scripts/preprocessing/scRNA/RNA_QC_part2.py):
    adata.layers["raw"] = adata.X.copy()                 [:32]  raw counts kept in a layer
    bdata = adata.copy()                                  [:35]
    bdata = bdata[:, ~bdata.var["mt"]].copy()            [:54]  mito flag from part 1 (prefix "MT-")
    bdata = bdata[:, ~bdata.var["ribo"]].copy()          [:55]  ribo flag from part 1 (prefix RPS/RPL)  <- CHANGED
    sc.pp.normalize_total(bdata, target_sum=1e4)          [:62]  (keep)
    sc.pp.log1p(bdata)                                    [:63]  (keep)
Skin / monocytes normalised BEFORE dropping the genes (MONO RNA_QC_part2.py:38-39 then :52-53); Cleo uses the T2D order.

Changes:
  * ribosomal genes = an EXACT list: by default KEGG_RIBOSOME (MSigDB) plus RPS14,
    which KEGG_RIBOSOME lacks (workflow/resources/ribosomal_genes_KEGG_RIBOSOME.txt, 89 symbols, RPS14 included);
    a user list can replace it. Exact symbol match, no prefix: the old RPS/RPL prefix also removed
    RPS6KA*/RPS6KB* (kinases). The log lists the genes removed and the listed genes absent from the sample. The prefix flag var['ribo'] from part 1 is NOT used here.
  * mito genes = the part-1 flag var['mt'] (name starts "MT-"), exactly as old.
  * raw counts layer called 'counts', not 'raw'.
  * the old side output "{sample}_normalised.h5ad" (ALL genes normalised, T2D :40-45) is not written: nothing read it.
    The main output is {sample}.qc_genes.h5ad.
  * QC metrics are recomputed on the kept genes ; the part-1 numbers are kept next to them
    with a 'qc1_' prefix. The part-1 prefix-based ribo flag becomes var['qc1_ribo_prefix'], so it
    is never mistaken for the list later.
  * metacells.rna_cells: when it is not 'all', only the cells listed in
    {sample}.rna_metacell_barcodes.txt (prep_combine_doublet_calls) are kept here, so every later RNA step (embedding,
    selection, SEACells) sees only those cells. With 'all' (default) nothing is read and every SOLO singlet stays.
  * seed set from the config; there is no random step here.
  * fail hard with coded errors; standard log lines (CONVENTIONS 5, 6).
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from cleo_errors import cleo_fail  # noqa: E402
from cleo_log import CleoLog  # noqa: E402
from cleo_rna import read_lines, set_seeds  # noqa: E402

COUNTS_LAYER = "counts"  # old name "raw" (RNA_QC_part2.py:32); "counts" = Cleo's h5mu contract (E111)
TARGET_SUM = 1e4  # as old: normalize_total(target_sum=1e4) + log1p
QC1_PREFIX = "qc1_"  # part-1 QC metrics keep this prefix


def read_gene_list(path):
    """One gene symbol per line; blank lines and '#' lines ignored. Fails E206."""
    if path is None or not os.path.isfile(str(path)):
        cleo_fail("E206", f"ribosomal gene list {path!r} does not exist")
    genes = read_lines(path)
    if not genes:
        cleo_fail("E206", f"{path} has no gene symbols")
    return list(dict.fromkeys(genes))  # unique, order kept


def check_input(adata, sample):
    """Proof the input is the SOLO singlets object: raw integer counts in .X and the part-1 'mt' flag."""
    import numpy as np

    if "mt" not in adata.var.columns:
        cleo_fail("E205", f"{sample}: var['mt'] (set by prep_rna_qc1_cells) is missing")
    X = adata.X.data if hasattr(adata.X, "data") else np.asarray(adata.X)
    if X.size and not np.allclose(X, np.round(X)):
        cleo_fail("E205", f"{sample}: .X is not raw integer counts")
    if adata.n_obs == 0:
        cleo_fail("E201", f"{sample}: 0 cells in the input")


def keep_listed_cells(adata, barcodes, sample):
    """keep only the listed cells (rna_metacell_barcodes.txt). Every listed cell must be a SOLO singlet here:
    the list is a subset of the singlets by construction (combine_doublet_calls.py), so anything else is a mix-up."""
    listed = list(dict.fromkeys(barcodes))
    extra = sorted(set(listed) - set(adata.obs_names))
    if extra:
        cleo_fail("E205", f"{sample}: {len(extra)} cells in rna_metacell_barcodes.txt are not in the SOLO singlets "
                          f"(e.g. {extra[:3]})")
    mask = adata.obs_names.isin(listed)
    if not mask.any():
        cleo_fail("E201", f"{sample}: 0 cells left after metacells.rna_cells")
    return adata[mask].copy()


def drop_genes_then_normalise(adata, ribo_genes, sample="", log=None):
    """T2D order. Returns (new AnnData, metrics dict). .X = log1p(CP10k) over KEPT genes only;
    layers[COUNTS_LAYER] = raw counts of the kept genes."""
    import scanpy as sc

    adata = adata.copy()
    adata.layers[COUNTS_LAYER] = adata.X.copy()  # [:32]
    is_mt = adata.var["mt"].astype(bool).to_numpy()
    listed = set(ribo_genes)
    is_ribo = adata.var_names.isin(listed)  # exact symbol match
    absent = sorted(listed.difference(adata.var_names))
    m = {
        "sample": sample, "cells": adata.n_obs, "genes_input": adata.n_vars,
        "n_mito_genes_removed": int(is_mt.sum()), "n_ribo_genes_removed": int((is_ribo & ~is_mt).sum()),
        "n_ribo_list": len(listed), "n_ribo_list_absent": len(absent),
    }
    removed_ribo = adata.var_names[is_ribo & ~is_mt].tolist()
    adata = adata[:, ~is_mt].copy()  # [:54]
    adata = adata[:, ~adata.var_names.isin(listed)].copy()  # [:55], exact list instead of the prefix flag
    m["genes_kept"] = adata.n_vars
    if adata.n_vars == 0:
        cleo_fail("E204", f"{sample}: 0 genes left after removing mito + ribosomal genes")
    if log is not None:
        log.counts("genes, minus mito (var['mt'], MT- prefix)", before=m["genes_input"],
                   after=m["genes_input"] - m["n_mito_genes_removed"])
        log.counts("genes, minus ribosomal list (exact names)", before=m["genes_input"] - m["n_mito_genes_removed"],
                   after=adata.n_vars)
        log.info(f"ribosomal genes removed ({len(removed_ribo)}): {', '.join(removed_ribo)}")
        if absent:
            log.info(f"listed ribosomal genes not in this sample ({len(absent)}): {', '.join(absent)}")
    sc.pp.normalize_total(adata, target_sum=TARGET_SUM)  # [:62]
    sc.pp.log1p(adata)  # [:63]
    return adata, m


def recompute_qc_metrics(adata):
    """QC metrics on the KEPT genes (from layers['counts']); the part-1 columns keep their values under a
    'qc1_' prefix. Renamed: every obs/var column that the new calculation writes, the part-1 mito/ribo metric columns,
    obs 'n_genes' (filter_cells) and var 'n_cells' (filter_genes); var 'ribo' -> 'qc1_ribo_prefix'."""
    import scanpy as sc

    obs_new, var_new = sc.pp.calculate_qc_metrics(adata, layer=COUNTS_LAYER, inplace=False, log1p=True)
    old_obs = [c for c in adata.obs.columns if c in obs_new.columns or c == "n_genes"
               or c.endswith(("_mt", "_ribo"))]
    old_var = [c for c in adata.var.columns if c in var_new.columns or c == "n_cells"]
    adata.obs = adata.obs.rename(columns={c: QC1_PREFIX + c for c in old_obs})
    adata.var = adata.var.rename(columns={c: QC1_PREFIX + c for c in old_var})
    if "ribo" in adata.var.columns:
        adata.var = adata.var.rename(columns={"ribo": QC1_PREFIX + "ribo_prefix"})
    for c in obs_new.columns:
        adata.obs[c] = obs_new[c].values
    for c in var_new.columns:
        adata.var[c] = var_new[c].values
    return old_obs, list(obs_new.columns)


def main(snakemake):
    import pandas as pd
    import scanpy as sc

    sys.stdout = sys.stderr = open(snakemake.log[0], "w")
    log = CleoLog(snakemake)
    p = snakemake.params
    sample = snakemake.wildcards.sample
    set_seeds(p.seed)
    adata = sc.read_h5ad(snakemake.input.h5ad)
    check_input(adata, sample)
    log.counts("cells x genes in (SOLO singlets)", n=f"{adata.n_obs} x {adata.n_vars}")
    n_singlets = adata.n_obs
    if str(p.rna_cells) != "all":
        adata = keep_listed_cells(adata, read_lines(snakemake.input.rna_cells), sample)
        log.counts(f"cells, metacells.rna_cells = {p.rna_cells} (rna_metacell_barcodes.txt)", before=n_singlets,
                   after=adata.n_obs)
    else:
        log.info("metacells.rna_cells = all: every SOLO singlet is kept (no ATAC input)")
    ribo = read_gene_list(snakemake.input.ribo_list)
    log.info(f"ribosomal gene list: {snakemake.input.ribo_list} ({len(ribo)} symbols)")
    adata, metrics = drop_genes_then_normalise(adata, ribo, sample=sample, log=log)
    old_cols, new_cols = recompute_qc_metrics(adata)
    log.info(f"QC metrics recomputed on the kept genes ({len(new_cols)} columns); part-1 values kept as qc1_*: "
             f"{', '.join(old_cols)}")
    metrics.update({"cells_singlets": n_singlets, "rna_cells": str(p.rna_cells),
                    "median_total_counts_kept_genes": float(adata.obs["total_counts"].median()),
                    "median_n_genes_kept_genes": float(adata.obs["n_genes_by_counts"].median())})
    log.counts("cells x genes out", n=f"{adata.n_obs} x {adata.n_vars}")
    adata.uns["cleo_rna_qc_genes"] = {
        "X": f"log1p(normalize_total target_sum={TARGET_SUM:g}) on kept genes",
        "counts_layer": COUNTS_LAYER, "ribosomal_genes_file": str(snakemake.input.ribo_list),
        "n_ribosomal_genes_listed": len(ribo),
        "order": "drop mito + ribosomal genes, then normalise (T2D order, decision row 6)",
        "rna_cells": str(p.rna_cells), "seed": int(p.seed),
    }
    adata.write(snakemake.output.h5ad)
    pd.DataFrame([metrics]).to_csv(snakemake.output.metrics, sep="\t", index=False)
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
