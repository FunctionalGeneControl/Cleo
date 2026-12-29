"""Rule mc_build_multiome: one metacell MuData per sample (modalities 'rna' and 'atac'): the metacell format
that every later module reads (metacell_multiome(), rules/common/entry.smk).

Port of multiome_metasobj.R (Skin = T2D = MONO V2), which joined the metacell RNA Seurat object and the metacell ATAC
matrix:
    keep <- cells_sobj[cells_sobj %in% cells_sparse]          RNA metacells that have an ATAC column, RNA order  [:77-86]
    stop() if no overlap                                                                                      [:80-82]
    stopifnot(identical(colnames(sparseResMat), Cells(sobj)))                                                 [:89]
    drop metacells whose ATAC counts sum to 0 ("RNA-only")                                                    [:103-125]
Here the ATAC side (mc_aggregate_atac) has already dropped, with warning CLEO-W320 and a reason in
{sample}.metacell_atac_coverage.tsv, the metacells with 0 ATAC cells, 0 ATAC counts, or below the optional minimums
(rows 29/30). This rule keeps exactly the metacells present on BOTH sides, in RNA order (= old), logs every RNA
metacell it drops with the coverage reason (hand-over item 5), and re-checks: no ATAC metacell missing on the RNA side,
no kept metacell with 0 ATAC counts (E303).
Each modality is stored as made upstream (no re-normalisation; X = log1p CP10k for both, layers['counts'] = summed
raw counts). Normalisation is per metacell, so dropping metacells does not change the others' values (the old
Finalise_metasobj.R normalised after the join; the result is the same). The RNA embedding (X_pca, X_umap,
seacells_leiden) was computed on all RNA metacells and is kept as is.
No random step; the seed is set anyway.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from cleo_errors import cleo_fail  # noqa: E402
from cleo_log import CleoLog  # noqa: E402
from cleo_rna import set_seeds  # noqa: E402

COUNTS_LAYER = "counts"


def join_metacells(rna, atac, sample):
    """Returns (rna subset, atac subset in the same order, list of dropped RNA metacells). Fails E303."""
    import numpy as np

    for name, a in (("RNA", rna), ("ATAC", atac)):
        if COUNTS_LAYER not in a.layers:
            cleo_fail("E303", f"{sample}: {name} metacells have no layers['{COUNTS_LAYER}']")
        if not a.obs_names.is_unique:
            cleo_fail("E303", f"{sample}: duplicated {name} metacell names")
    extra = sorted(set(atac.obs_names) - set(rna.obs_names))
    if extra:
        cleo_fail("E303", f"{sample}: {len(extra)} ATAC metacells are not RNA metacells, e.g. {extra[:3]}")
    keep = [m for m in rna.obs_names if m in set(atac.obs_names)]  # RNA order (old :77-86)
    if not keep:
        cleo_fail("E303", f"{sample}: no metacell has both RNA and ATAC")  # old :80-82
    dropped = [m for m in rna.obs_names if m not in set(keep)]
    r = rna[keep].copy()
    a = atac[keep].copy()
    if list(r.obs_names) != list(a.obs_names):  # old :89
        cleo_fail("E303", f"{sample}: RNA and ATAC metacells are not in the same order")
    zero = np.asarray(a.layers[COUNTS_LAYER].sum(axis=1)).ravel() == 0
    if zero.any():  # old :103-125; mc_aggregate_atac already drops these, so this must never happen
        cleo_fail("E303", f"{sample}: {int(zero.sum())} kept metacells have 0 ATAC counts")
    return r, a, dropped


def main(snakemake):
    import mudata as md
    import pandas as pd
    import scanpy as sc

    sys.stdout = sys.stderr = open(snakemake.log[0], "w")
    log = CleoLog(snakemake)
    sample = snakemake.wildcards.sample
    set_seeds(snakemake.params.seed)
    rna = sc.read_h5ad(snakemake.input.rna)
    atac = sc.read_h5ad(snakemake.input.atac)
    cov = pd.read_csv(snakemake.input.coverage, sep="\t", dtype={"SEACell": str}).set_index("SEACell")
    log.counts("metacells: RNA / ATAC (after mc_aggregate_atac)", n=f"{rna.n_obs} / {atac.n_obs}")
    r, a, dropped = join_metacells(rna, atac, sample)
    for m in dropped:
        why = cov["drop_reason"].get(m, "not in the coverage table") if "drop_reason" in cov else "?"
        log.info(f"dropped RNA metacell {m}: {why}")
    log.counts("metacells with RNA and ATAC (kept)", before=rna.n_obs, after=r.n_obs)
    log.counts("features: rna genes / atac peaks (CP10k + log1p of each modality is over exactly these)", n=f"{r.n_vars} / {a.n_vars}")
    if not r.var_names.is_unique or not a.var_names.is_unique:
        cleo_fail("E303", f"{sample}: gene or peak names are not unique")
    mdata = md.MuData({"rna": r, "atac": a})
    mdata.uns["cleo_metacells"] = {"sample": sample, "rna_metacells_made": int(rna.n_obs),
                                   "metacells_kept": int(r.n_obs), "metacells_dropped_no_atac": len(dropped),
                                   "X": "log1p(CP10k) in both modalities; raw summed counts in layers['counts']"}
    mdata.write(snakemake.output.h5mu)
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
