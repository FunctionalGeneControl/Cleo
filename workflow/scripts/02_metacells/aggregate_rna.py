"""Rule mc_aggregate_rna: sum the raw RNA counts of the member cells of each metacell.

Ported from the summing step of GenerateRNAMetacells.py:104 (Skin; T2D/MONO identical except the layer name):
    SEACell_ad = SEACells.core.summarize_by_SEACell(adata, SEACells_label='SEACell', summarize_layer='counts')
What that function does in SEACells 0.3.3 (core.py:770-802):
    metacells = ad.obs['SEACell'].unique()                       -> order of first appearance
    for each metacell: sum of ad[cells].layers[layer] over cells  (ad.raw is None in these objects, so the 'raw'
                                                                  branch using ad.raw.X is not taken)
    meta_ad.X = csr(sums); meta_ad.layers['raw'] = csr(sums); var_names copied; obs = metacell ids only
Here ( "own sum", approved): the same sums as one sparse matrix product (indicator matrix x counts), the same
metacell order, in the scanpy env; tested equal to the SEACells loop copied verbatim (tests/rna_part2). Raw summed
counts in layers['counts'] ( "ensure raw is saved as a layer called counts") and in .X (normalised later,
in mc_embed_metacells_rna). obs['n_cells'] = members per metacell (old n_RNA_barcodes, RNAMetacellsDimRed.py:48-52).
Hard checks (E303): every cell has exactly one metacell, the barcodes match the cells object, no metacell has 0
cells, and the total counts of cells and metacells are equal (the draft only logged that).
Cells are the SEACells input cells (assignment table = the cells object of mc_assign_metacells).
No random step; the seed is set anyway.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from cleo_errors import cleo_fail  # noqa: E402
from cleo_log import CleoLog  # noqa: E402
from cleo_rna import set_seeds  # noqa: E402

COUNTS_LAYER = "counts"


def check_assignments(adata, tab, sample):
    """Every cell has exactly one metacell, and the barcodes match the cells object (fail hard, E303)."""
    if tab["barcode"].duplicated().any():
        cleo_fail("E303", f"{sample}: duplicated barcodes in the assignment table")
    a, b = set(adata.obs_names), set(tab["barcode"])
    if a != b:
        cleo_fail("E303", f"{sample}: {len(a - b)} cells without a metacell, {len(b - a)} assigned barcodes not "
                          f"in the cells object")
    if tab["SEACell"].isna().any() or (tab["SEACell"].astype(str).str.strip() == "").any():
        cleo_fail("E303", f"{sample}: empty metacell labels")


def sum_by_metacell(adata, labels, layer=COUNTS_LAYER):
    """labels: array aligned with adata.obs_names. Returns AnnData (metacells x genes) in first-appearance order."""
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    labels = np.asarray(labels).astype(str)
    order = pd.unique(labels)  # first appearance, as summarize_by_SEACell's .unique()
    code = pd.Categorical(labels, categories=order).codes
    ind = sp.csr_matrix((np.ones(len(code)), (code, np.arange(len(code)))), shape=(len(order), len(code)))
    X = adata.layers[layer]
    X = X if sp.issparse(X) else sp.csr_matrix(X)
    sums = (ind @ X).tocsr()
    out = ad.AnnData(X=sums.copy(), obs=pd.DataFrame(index=pd.Index(order, name=None)), var=adata.var[[]].copy())
    out.layers[COUNTS_LAYER] = sums
    out.obs["n_cells"] = np.bincount(code, minlength=len(order)).astype(int)
    return out


def main(snakemake):
    import numpy as np
    import pandas as pd
    import scanpy as sc

    sys.stdout = sys.stderr = open(snakemake.log[0], "w")
    log = CleoLog(snakemake)
    sample = snakemake.wildcards.sample
    set_seeds(snakemake.params.seed)
    adata = sc.read_h5ad(snakemake.input.h5ad)
    if COUNTS_LAYER not in adata.layers:
        cleo_fail("E205", f"{sample}: layers['{COUNTS_LAYER}'] missing in the cells object")
    tab = pd.read_csv(snakemake.input.assignments, sep="\t", dtype=str)
    check_assignments(adata, tab, sample)
    labels = tab.set_index("barcode").loc[adata.obs_names, "SEACell"].values
    mc = sum_by_metacell(adata, labels)
    if (mc.obs["n_cells"] == 0).any():
        cleo_fail("E303", f"{sample}: metacells with 0 cells")
    tot_cells = float(adata.layers[COUNTS_LAYER].sum(dtype=np.float64))  # float64: float32 totals round above 2^24
    tot_mc = float(mc.layers[COUNTS_LAYER].sum(dtype=np.float64))
    log.counts("cells -> metacells", before=adata.n_obs, after=mc.n_obs)
    log.counts("total counts, cells vs metacells", n=f"{tot_cells:.0f} vs {tot_mc:.0f}")
    if tot_cells != tot_mc:  # a hard check (integer counts: exact)
        cleo_fail("E303", f"{sample}: total counts differ, cells {tot_cells:.0f} vs metacells {tot_mc:.0f}")
    mc.obs["Sample_ID"] = sample
    mc.write(snakemake.output.h5ad)
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
