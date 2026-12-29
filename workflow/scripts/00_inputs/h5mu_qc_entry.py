"""entry_point h5mu_qc: ONE multi-sample MuData of QC'd cells -> the per-sample cell-level files that
module 02 reads, so SEACells, the ATAC summing and the multiome object run with the SAME code as entry_point raw.

Two rules use this script (params.step):
  check  (rule input_check_h5mu_qc, global, module 00): reads the object once and FAILS HARD on
           CLEO-E114  file missing / not a readable .h5mu
           CLEO-E110  modality 'rna' or 'atac' missing
           CLEO-E111  the configured counts layer missing
           CLEO-E112  counts that are not whole numbers >= 0 (NaN / inf included); tests the VALUES, not the dtype
           CLEO-E115  the two modalities do not hold the same cells (or a modality has duplicated cell names)
           CLEO-E116  sample_column missing, or a cell without a value
           CLEO-E117  object samples vs metadata samples (sample_map) do not match one to one
           CLEO-E118  a peak name that cannot be read as chr-start-end, duplicated peak / gene names
         and writes: a check table (every check, PASS + numbers), a cells-per-sample table, the peak-set BED (sorted;
         chr, start, end, name) and peaks.tsv (name, chr, start0, end in the OBJECT's peak order = matrix column order).
  split  (rule prep_split_h5mu_qc, per sample, module 01): the cells of one sample, written as
           RNA: {sample}.h5mu_qc_cells.h5ad. Gene QC = the raw route's RNA QC part 2: mito genes
                 flagged by qc_rna_cells.flag_genes (MT- prefix) and the ribosomal list (rule input ribo_list, read by
                 qc_rna_genes.read_gene_list, E206) are removed, THEN X = log1p(CP10k) over the kept genes, by
                 qc_rna_genes.drop_genes_then_normalise itself (T2D order). layers['counts'] = raw counts
                 of the kept genes (float32 CSR, as the raw route's 10x reader gives); obs = the cells (names unchanged).
                 This is what prep_rna_qc2_genes writes for entry raw, so prep_embed_rna (HVGs, PCA, elbow, neighbours,
                 Leiden) and SEACells run unchanged on it.
           ATAC: {sample}.atac_cell_counts.mtx.gz (Matrix Market, peaks x cells, integer) + {sample}.atac_cell_barcodes.txt
                 = the format mc_count_peaks writes for entry raw, rows in peaks.tsv order (checked by NAME), so
                 mc_aggregate_atac sums them with its own code.
No CELL is filtered: GRETA's cells are used as they are, so every benchmark method sees the same cells. CP10k is computed
over the object's genes minus mito / ribosomal genes (RNA) and over the object's peaks (ATAC, in mc_aggregate_atac).

Peak names: names are kept EXACTLY (they are the feature names of every later module); the BED reads
"chr1-9930-10430" as chr1, start 9930, end 10430 (start = the first number in the name, no -1), the same reading as the
Skin reproduction's GRETA BED (tests/reproduction/module03/export_skin_counts.R:41-44).
No random step; the seed is set anyway.
"""
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "01_preprocessing"))
from cleo_errors import cleo_fail  # noqa: E402

TARGET_SUM = 1e4  # = qc_rna_genes.py TARGET_SUM: normalize_total(1e4) + log1p
# chr + separator + start + separator + end. chr part may hold '_' or '.' (e.g. chrUn_KI270742v1); start/end whole numbers.
PEAK_RE = re.compile(r"^(chr[A-Za-z0-9_.]+?)[-:_]([0-9]+)[-_]([0-9]+)$")


# ── pure helpers (tested in tests/h5mu_qc) ──────────────────────────────────────────────────────────────────────────
def read_object(path):
    import mudata as md

    if not os.path.isfile(path):
        cleo_fail("E114", f"{path}: file not found")
    try:
        return md.read_h5mu(path)
    except Exception as e:  # noqa: BLE001 - any reader failure is the same user problem
        cleo_fail("E114", f"{path}: cannot be read as MuData ({type(e).__name__}: {e})")


def get_modality(mdata, mod, path):
    if mod not in mdata.mod:
        cleo_fail("E110", f"{path}: no modality '{mod}' (found {sorted(mdata.mod)})")
    return mdata.mod[mod]


def counts_csr(adata, layer, what):
    """The counts layer as a CSR matrix (cells x features). E111 if missing, E112 if a value is not a whole number >= 0."""
    import numpy as np
    import scipy.sparse as sp

    if layer not in adata.layers:
        cleo_fail("E111", f"{what}: no layers['{layer}'] (layers: {sorted(adata.layers)})")
    X = adata.layers[layer]
    X = sp.csr_matrix(X) if not sp.issparse(X) else X.tocsr()
    v = X.data
    bad = ~np.isfinite(v) | (v < 0) | (v != np.round(v))
    if bad.any():
        cleo_fail("E112", f"{what}: layers['{layer}'] holds {int(bad.sum())} values that are not whole numbers >= 0 "
                          f"(e.g. {v[bad][:3].tolist()})")
    return X


def check_cells(rna, atac):
    """Same cells in both modalities (any order). Returns the ATAC row order that matches the RNA cells."""
    for name, a in (("rna", rna), ("atac", atac)):
        if not a.obs_names.is_unique:
            d = a.obs_names[a.obs_names.duplicated()].unique().tolist()
            cleo_fail("E115", f"modality '{name}' has duplicated cell names, e.g. {d[:3]}")
    r, a = set(rna.obs_names), set(atac.obs_names)
    if r != a:
        cleo_fail("E115", f"{len(r - a)} rna cells are not in atac (e.g. {sorted(r - a)[:3]}), {len(a - r)} atac cells are "
                          f"not in rna (e.g. {sorted(a - r)[:3]})")
    return atac.obs_names.get_indexer(rna.obs_names)


def sample_values(mdata, rna, column):
    """Values of the sample column for the rna cells, as text. Global obs first, then the rna obs (E116)."""
    import pandas as pd

    if column in mdata.obs.columns:
        src, where = mdata.obs[column], "global obs"
    elif column in rna.obs.columns:
        src, where = rna.obs[column], "rna obs"
    else:
        cleo_fail("E116", f"no obs column '{column}' (global obs: {list(mdata.obs.columns)}; rna obs: {list(rna.obs.columns)})")
    if not src.index.is_unique:
        cleo_fail("E115", f"{where} has duplicated cell names")
    vals = src.reindex(rna.obs_names)
    miss = vals.isna() | (vals.astype(str).str.strip() == "")
    if miss.any():
        cleo_fail("E116", f"{int(miss.sum())} cells have no value in {where} column '{column}' (e.g. "
                          f"{list(rna.obs_names[miss.values][:3])})")
    return pd.Series(vals.astype(str).values, index=rna.obs_names, name=column), where


def map_samples(values, sample_map, metadata_samples):
    """values: Series of sample-column values. Returns a Series of Sample_IDs. E117 unless object samples and metadata
    samples match one to one."""
    found = sorted(values.unique())
    smap = {str(k): str(v) for k, v in (sample_map or {}).items()} if sample_map else {v: v for v in found}
    meta = list(metadata_samples)
    unmapped = [v for v in found if v not in smap]
    if unmapped:
        cleo_fail("E117", f"object values {unmapped} of the sample column are not in inputs.h5mu_qc.sample_map {smap}")
    unused = [k for k in smap if k not in found]
    if unused:
        cleo_fail("E117", f"inputs.h5mu_qc.sample_map lists {unused}, but the object has no cells with that value "
                          f"(values found: {found})")
    targets = [smap[v] for v in found]
    dup = sorted({t for t in targets if targets.count(t) > 1})
    if dup:
        cleo_fail("E117", f"several object values map to the same Sample_ID {dup}; one value per sample")
    not_meta = [t for t in targets if t not in meta]
    if not_meta:
        cleo_fail("E117", f"object samples {not_meta} are not in the metadata (Sample_IDs: {meta})")
    absent = [s for s in meta if s not in targets]
    if absent:
        cleo_fail("E117", f"metadata samples {absent} have no cells in the object (object samples after the map: {targets})")
    return values.map(smap)


def parse_peaks(names):
    """Peak names -> DataFrame name, chr, start0, end (object order). start0 = the first number. E118."""
    import pandas as pd

    names = [str(n) for n in names]
    rows, bad = [], []
    for n in names:
        m = PEAK_RE.match(n)
        if not m or int(m.group(2)) >= int(m.group(3)):
            bad.append(n)
            continue
        rows.append((n, m.group(1), int(m.group(2)), int(m.group(3))))
    if bad:
        cleo_fail("E118", f"{len(bad)} of {len(names)} peak names cannot be read as chr-start-end with start < end "
                          f"(e.g. {bad[:3]})")
    df = pd.DataFrame(rows, columns=["name", "chr", "start0", "end"])
    if df["name"].duplicated().any():
        cleo_fail("E118", f"duplicated peak names, e.g. {df['name'][df['name'].duplicated()].tolist()[:3]}")
    if df.duplicated(["chr", "start0", "end"]).any():
        cleo_fail("E118", "two peak names give the same region (e.g. chr1-10-20 and chr1_10_20)")
    return df


def check_genes(rna):
    names = rna.var_names
    if (names.astype(str).str.strip() == "").any():
        cleo_fail("E118", "empty gene names in the rna modality")
    if not names.is_unique:
        cleo_fail("E118", f"duplicated gene names in the rna modality, e.g. {names[names.duplicated()].unique().tolist()[:3]}")


def sorted_bed(peaks):
    """BED order: chromosome (C-locale text order), start, end (= the Skin reproduction BED's radix order)."""
    return peaks.sort_values(["chr", "start0", "end"], kind="mergesort")[["chr", "start0", "end", "name"]]


def rna_cells(rna, X_counts, cells, sample, values, ribo_genes, mito_prefix, log=None):
    """AnnData of one sample's RNA cells after the raw route's gene QC: mito (prefix) + ribosomal (list) genes removed,
    THEN X = log1p(CP10k) over the kept genes; layers['counts'] = raw counts of the kept genes (float32).
    Reuses qc_rna_cells.flag_genes and qc_rna_genes.drop_genes_then_normalise (no re-implementation)."""
    import anndata as ad
    import numpy as np
    import pandas as pd
    from qc_rna_cells import flag_genes
    from qc_rna_genes import drop_genes_then_normalise

    idx = rna.obs_names.get_indexer(cells)
    C = X_counts[idx].astype(np.float32)
    obs = pd.DataFrame({"h5mu_sample_value": values.loc[cells].values}, index=pd.Index(cells, name=None))
    a = ad.AnnData(X=C, obs=obs, var=pd.DataFrame(index=pd.Index(rna.var_names.astype(str), name=None)))
    flag_genes(a, mito_prefix)                     # var['mt'] (and the part-1 prefix flag var['ribo'], not used for removal)
    a.var = a.var[["mt"]]                          # only the mito flag goes on (as the raw route reads it)
    a, m = drop_genes_then_normalise(a, ribo_genes, sample=sample, log=log)
    a.var = a.var.drop(columns=["mt"])
    a.uns["cleo_h5mu_qc"] = {"sample": sample, "X": f"log1p(normalize_total target_sum={TARGET_SUM:g}) over the "
                                                        f"{a.n_vars} kept genes",
                             "cells": "as in the object (no cell QC)",
                             "gene_qc": "mito (prefix " + mito_prefix + ") + ribosomal list removed BEFORE normalisation "
                                        "(qc_rna_genes.drop_genes_then_normalise, = raw route RNA QC part 2)",
                             "genes_input": m["genes_input"], "n_mito_genes_removed": m["n_mito_genes_removed"],
                             "n_ribo_genes_removed": m["n_ribo_genes_removed"], "genes_kept": m["genes_kept"]}
    return a, m


def write_mtx_gz(path, cells_by_peaks):
    """Matrix Market peaks x cells, integer, gzip (what count_peaks.R writes; aggregate_atac.read_counts transposes)."""
    import gzip
    import io

    import numpy as np
    import scipy.io

    M = cells_by_peaks.T.tocoo()
    M = M.astype(np.int64)
    buf = io.BytesIO()
    scipy.io.mmwrite(buf, M, field="integer")
    with gzip.open(path, "wb", compresslevel=6) as fh:
        fh.write(buf.getvalue())


# ── steps ───────────────────────────────────────────────────────────────────────────────────────────────────────────
def load_checked(path, p):
    """Read + every check of the 'check' step. Returns a dict with what both steps need."""
    import numpy as np

    mdata = read_object(path)
    rna = get_modality(mdata, "rna", path)
    atac = get_modality(mdata, "atac", path)
    if p["atac_features"] != "precounted_peaks":
        cleo_fail("E013", f"inputs.h5mu_qc.atac_features = {p['atac_features']!r}: only precounted_peaks is supported")
    order = check_cells(rna, atac)
    check_genes(rna)
    peaks = parse_peaks(atac.var_names)
    Xr = counts_csr(rna, p["rna_layer"], "modality 'rna'")
    Xa = counts_csr(atac, p["atac_layer"], "modality 'atac'")[order]  # ATAC rows in RNA cell order
    values, where = sample_values(mdata, rna, p["sample_column"])
    ids = map_samples(values, p["sample_map"], p["samples"])
    return {"mdata": mdata, "rna": rna, "atac": atac, "Xr": Xr, "Xa": Xa, "peaks": peaks, "values": values,
            "where": where, "ids": ids, "rna_zero": int((np.asarray(Xr.sum(axis=1)).ravel() == 0).sum()),
            "atac_zero": int((np.asarray(Xa.sum(axis=1)).ravel() == 0).sum())}


def run_check(snakemake, log, p):
    import pandas as pd

    o = load_checked(snakemake.input.h5mu, p)
    rna, peaks, ids = o["rna"], o["peaks"], o["ids"]
    log.counts("cells (rna = atac, same names)", n=rna.n_obs)
    log.counts("genes / peaks in the object", n=f"{rna.n_vars} / {len(peaks)}")
    log.info(f"sample column '{p['sample_column']}' read from the {o['where']}")
    per = (pd.DataFrame({"value": o["values"].values, "Sample_ID": ids.values})
           .groupby(["Sample_ID", "value"]).size().rename("n_cells").reset_index())
    per = per.set_index("Sample_ID").loc[list(p["samples"])].reset_index()  # metadata order
    for _, r in per.iterrows():
        log.counts(f"cells of {r['Sample_ID']} (object value {r['value']})", n=int(r["n_cells"]))
    log.counts("cells with 0 RNA counts / 0 ATAC counts (report only; kept)", n=f"{o['rna_zero']} / {o['atac_zero']}")
    chroms = sorted(peaks["chr"].unique())
    log.info(f"peak chromosomes ({len(chroms)}): {chroms}")
    w = peaks["end"] - peaks["start0"]
    log.info(f"peak widths (end - start): min {int(w.min())}, median {float(w.median()):g}, max {int(w.max())}")
    rows = [("modalities rna + atac", "PASS", ""),
            ("same cells in rna and atac", "PASS", f"{rna.n_obs} cells"),
            (f"rna layers['{p['rna_layer']}'] whole numbers >= 0", "PASS", f"{o['Xr'].nnz} non-zero values"),
            (f"atac layers['{p['atac_layer']}'] whole numbers >= 0", "PASS", f"{o['Xa'].nnz} non-zero values"),
            ("gene names unique", "PASS", f"{rna.n_vars} genes"),
            ("peak names read as chr-start-end, unique", "PASS", f"{len(peaks)} peaks on {len(chroms)} chromosomes"),
            (f"sample column '{p['sample_column']}' ({o['where']})", "PASS", ", ".join(sorted(o['values'].unique()))),
            ("object samples = metadata samples (sample_map)", "PASS",
             "; ".join(f"{r.value} -> {r.Sample_ID}: {r.n_cells} cells" for r in per.itertuples())),
            ("cells with 0 RNA counts (report only)", "INFO", str(o["rna_zero"])),
            ("cells with 0 ATAC counts (report only)", "INFO", str(o["atac_zero"]))]
    pd.DataFrame(rows, columns=["check", "result", "detail"]).to_csv(snakemake.output.check, sep="\t", index=False)
    per[["Sample_ID", "value", "n_cells"]].to_csv(snakemake.output.samples, sep="\t", index=False)
    sorted_bed(peaks).to_csv(snakemake.output.peaks_bed, sep="\t", header=False, index=False)
    peaks.to_csv(snakemake.output.peaks_tsv, sep="\t", index=False)


def run_split(snakemake, log, p):
    import numpy as np
    import pandas as pd

    sample = snakemake.wildcards.sample
    o = load_checked(snakemake.input.h5mu, p)
    ref = pd.read_csv(snakemake.input.peaks_tsv, sep="\t", dtype={"name": str})
    if ref["name"].tolist() != o["peaks"]["name"].tolist():  # by NAME, never by position (E321)
        cleo_fail("E321", f"{sample}: the object's peaks differ from {snakemake.input.peaks_tsv} (rerun input_check_h5mu_qc)")
    ids = o["ids"]
    cells = ids.index[ids.values == sample]
    if len(cells) == 0:
        cleo_fail("E117", f"{sample}: no cells in the object")
    from qc_rna_genes import read_gene_list

    ribo = read_gene_list(snakemake.input.ribo_list)          # E206 (md5 of the builtin file: E806 at start-up)
    log.info(f"ribosomal gene list: {snakemake.input.ribo_list} ({len(ribo)} symbols); mito prefix {snakemake.params.mito_prefix!r}")
    a, m = rna_cells(o["rna"], o["Xr"], cells, sample, o["values"], ribo, snakemake.params.mito_prefix, log=log)
    log.counts(f"{sample}: genes before / mito removed / ribosomal removed / after",
               n=f"{m['genes_input']} / {m['n_mito_genes_removed']} / {m['n_ribo_genes_removed']} / {m['genes_kept']}")
    log.counts(f"{sample}: cells x genes (RNA, X = log1p CP10k over the kept genes)", n=f"{a.n_obs} x {a.n_vars}")
    rows = o["rna"].obs_names.get_indexer(cells)
    Xa = o["Xa"][rows]
    log.counts(f"{sample}: cells x peaks (ATAC per-cell counts, as in the object)", n=f"{Xa.shape[0]} x {Xa.shape[1]}")
    log.counts(f"{sample}: total RNA counts (kept genes) / ATAC counts", n=f"{int(round(float(a.layers['counts'].sum(dtype=np.float64))))} / {int(Xa.sum())}")
    a.write_h5ad(snakemake.output.rna)
    write_mtx_gz(snakemake.output.mtx, Xa)
    with open(snakemake.output.barcodes, "w") as fh:
        fh.write("\n".join(cells) + "\n")


def main(snakemake):
    import numpy as np

    sys.stdout = sys.stderr = open(snakemake.log[0], "w")
    from cleo_log import CleoLog

    log = CleoLog(snakemake)
    np.random.seed(int(snakemake.params.seed))
    p = {k: getattr(snakemake.params, k) for k in ("sample_column", "sample_map", "rna_layer", "atac_layer",
                                                   "atac_features", "samples")}
    if snakemake.params.step == "check":
        run_check(snakemake, log, p)
    elif snakemake.params.step == "split":
        run_split(snakemake, log, p)
    else:
        cleo_fail("E901", f"unknown step {snakemake.params.step!r}")
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
