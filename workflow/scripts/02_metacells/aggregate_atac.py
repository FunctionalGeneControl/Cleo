"""Rule mc_aggregate_atac (ATAC port).

One sample: sum the per-cell peak counts (mc_count_peaks) over the member cells of each metacell, log the ATAC
coverage of every metacell, then normalise.

Port of the pooling half of MetacellingATACmatrices.R (Skin = T2D, :93-152) and of the ATAC part of
multiome_metasobj.R (:103-127) + Finalise_metasobj.R (:47-53). Changes:
  * metacells come from ALL good RNA cells; ATAC is summed over the members that HAVE a usable ATAC
    profile. Per-metacell coverage is logged (n RNA members, n ATAC members, fraction). The minimum coverage is
    "TBD after seeing the distribution", so both minimums default to report-only (null).
  * sums start at 0 (old matrix started as NA, :94). A metacell with 0 ATAC members cannot be normalised;
    it is dropped with warning W320. This is the SAME OUTCOME as the old code, now logged: there, such metacells
    never became ATAC columns (columns come from ArchR cells only, :55-59 and :94-96) and multiome_metasobj.R:77-86
    then dropped them from the RNA side too. (Earlier notes said they "stay NA"; that does not
    happen with the code as written: checked with tests/atac/old_pooling_verbatim.R.)
    Also as old (multiome_metasobj.R:103-125): a metacell that has ATAC members but 0 summed counts is
    dropped too, reason "0 counts" (rare; normalisation cannot scale an all-zero row).
  * peak names come from peaks.tsv in the order mc_count_peaks guaranteed (checked there, E321).
  * no TF-IDF; X = log1p(CP10k) = normalize_total(1e4) + log1p, same as the RNA side. Raw summed
    counts are kept in layers['counts'].
  * Same summing code as the RNA side (indicator matrix x counts, metacells in order of first appearance in the
    cell -> metacell table), so RNA and ATAC metacells are built identically (aggregate_rna.py).
No randomness; the seed is set anyway.
entry_point h5mu_qc: the same code sums the per-cell peak counts of the user's .h5mu (prep_split_h5mu_qc,
same Matrix Market + barcodes + peaks.tsv layout); only uns['cleo_atac']['count_unit'] differs (params.count_unit).
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from cleo_errors import cleo_fail, cleo_warn  # noqa: E402
from cleo_log import CleoLog  # noqa: E402

COUNTS_LAYER = "counts"
COUNT_UNIT_ARCHR = "ArchR PeakMatrix insertions, ceiling 4"  # entry raw (unchanged); h5mu_qc passes params.count_unit


def read_counts(mtx_path, barcodes_path, peaks_path):
    """Matrix Market written by count_peaks.R: peaks (rows) x cells (columns). Returns (cells x peaks CSR,
    barcodes, peaks DataFrame)."""
    import pandas as pd
    import scipy.io
    import scipy.sparse as sp

    m = scipy.io.mmread(mtx_path)
    m = sp.csr_matrix(m.T)  # cells x peaks
    with open(barcodes_path) as fh:
        bcs = [x.strip() for x in fh if x.strip()]
    peaks = pd.read_csv(peaks_path, sep="\t", dtype={"name": str})
    if m.shape != (len(bcs), len(peaks)):
        cleo_fail("E321", f"count matrix {m.shape} vs {len(bcs)} barcodes x {len(peaks)} peaks")
    if len(set(bcs)) != len(bcs):
        cleo_fail("E303", "duplicated barcodes in the ATAC cell list")
    return m, bcs, peaks


def aggregate(counts, barcodes, cell_map):
    """counts: cells x peaks (CSR) for the cells with ATAC; barcodes: their names; cell_map: DataFrame with columns
    barcode, SEACell (ALL RNA members). Returns (sums: metacells x peaks CSR, coverage DataFrame indexed by SEACell,
    in first-appearance order of cell_map)."""
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    if cell_map["barcode"].duplicated().any():
        cleo_fail("E303", "duplicated barcodes in cell_to_metacell")
    extra = set(barcodes) - set(cell_map["barcode"])
    if extra:
        cleo_fail("E303", f"{len(extra)} ATAC cells are not members of any metacell, e.g. {sorted(extra)[:3]}")
    order = pd.unique(cell_map["SEACell"].astype(str))
    lab = cell_map.set_index("barcode")["SEACell"].astype(str)
    code = pd.Categorical(lab.loc[barcodes].values, categories=order).codes
    ind = sp.csr_matrix((np.ones(len(code)), (code, np.arange(len(code)))), shape=(len(order), len(code)))
    sums = (ind @ counts).tocsr()
    cov = pd.DataFrame(index=pd.Index(order, name="SEACell"))
    cov["n_rna_cells"] = cell_map.groupby(cell_map["SEACell"].astype(str)).size().reindex(order).astype(int).values
    cov["n_atac_cells"] = np.bincount(code, minlength=len(order)).astype(int)
    cov["atac_fraction"] = cov["n_atac_cells"] / cov["n_rna_cells"]
    cov["atac_total_counts"] = np.asarray(sums.sum(axis=1)).ravel()
    return sums, cov


def apply_minimums(cov, min_cells, min_fraction):
    """Adds columns keep / reason. Always dropped, as the old code: zero ATAC members, then ATAC members but
    0 summed counts (old multiome_metasobj.R:103-125). The two minimums are report-only while null."""
    keep = cov["n_atac_cells"] > 0
    reason = pd_where(~keep, "no ATAC cells", "")
    zero = keep & (cov["atac_total_counts"] == 0)
    reason = reason.mask(zero, "0 counts")
    keep &= ~zero
    if min_cells is not None:
        bad = keep & (cov["n_atac_cells"] < int(min_cells))
        reason = reason.mask(bad, f"n_atac_cells < {min_cells}")
        keep &= ~bad
    if min_fraction is not None:
        bad = keep & (cov["atac_fraction"] < float(min_fraction))
        reason = reason.mask(bad, f"atac_fraction < {min_fraction}")
        keep &= ~bad
    cov = cov.copy()
    cov["kept"] = keep
    cov["drop_reason"] = reason
    return cov


def pd_where(cond, a, b):
    import pandas as pd

    return pd.Series([a if c else b for c in cond], index=cond.index)


def build_anndata(sums, cov, peaks, sample, count_unit=COUNT_UNIT_ARCHR):
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scanpy as sc

    kept = cov["kept"].values
    X = sums[kept]
    var = peaks.set_index("name")
    var.index.name = None
    obs = cov.loc[kept, ["n_rna_cells", "n_atac_cells", "atac_fraction", "atac_total_counts"]].copy()
    obs.index.name = None
    obs.insert(0, "Sample_ID", sample)
    a = ad.AnnData(X=X.astype(np.float32), obs=obs, var=var)
    a.layers[COUNTS_LAYER] = X.astype(np.int64)  # ArchR counts are whole numbers (ceiling 4); h5mu_qc: checked whole (E112)
    sc.pp.normalize_total(a, target_sum=1e4)     # CP10k
    sc.pp.log1p(a)                               # log1p (no TF-IDF)
    a.uns["cleo_atac"] = {"normalisation": "log1p(CP10k)", "count_unit": count_unit}
    return a


def main(snakemake):
    import numpy as np
    import pandas as pd

    sys.stdout = sys.stderr = open(snakemake.log[0], "w")
    log = CleoLog(snakemake)
    p = snakemake.params
    sample = snakemake.wildcards.sample
    np.random.seed(int(p.seed))

    counts, bcs, peaks = read_counts(snakemake.input.mtx, snakemake.input.barcodes, snakemake.input.peaks_tsv)
    cell_map = pd.read_csv(snakemake.input.cell_map, sep="\t", dtype=str)
    sums, cov = aggregate(counts, bcs, cell_map)
    if int(round(sums.sum())) != int(round(counts.sum())):  # hard check
        cleo_fail("E321", f"{sample}: total counts cells {counts.sum()} != metacells {sums.sum()}")
    cov = apply_minimums(cov, p.min_atac_cells, p.min_atac_fraction)

    log.counts("metacells (from RNA)", n=len(cov))
    log.counts("RNA member cells -> with ATAC", before=int(cov["n_rna_cells"].sum()), after=int(cov["n_atac_cells"].sum()))
    q = cov["atac_fraction"].quantile([0, 0.1, 0.25, 0.5, 0.75, 1]).round(3).to_dict()
    log.info(f"ATAC coverage per metacell (fraction of members with ATAC), quantiles: {q}")
    log.info(f"ATAC members per metacell, quantiles: {cov['n_atac_cells'].quantile([0, 0.1, 0.5, 1]).to_dict()}")
    dropped = cov[~cov["kept"]]
    if len(dropped):
        cleo_warn("W320", f"{sample}: {len(dropped)} metacells dropped: "
                          + "; ".join(f"{i} ({r})" for i, r in dropped["drop_reason"].items()))
    if p.min_atac_cells is None and p.min_atac_fraction is None:
        log.info("NOTE minimum ATAC coverage not set yet (D8): report only; only metacells with 0 ATAC cells or 0 "
                 "ATAC counts dropped")
    if not cov["kept"].any():
        cleo_fail("E202", f"{sample}: no metacell has ATAC cells")
    log.counts("metacells kept for ATAC", before=len(cov), after=int(cov["kept"].sum()))

    cov.reset_index().to_csv(snakemake.output.coverage, sep="\t", index=False)
    a = build_anndata(sums, cov, peaks, sample, getattr(p, "count_unit", COUNT_UNIT_ARCHR))
    a.write_h5ad(snakemake.output.h5ad)
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
