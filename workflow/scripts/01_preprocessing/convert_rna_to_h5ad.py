"""Rule prep_convert_rna_to_h5ad: 10x-style .h5 (CellBender filtered output, or Cell Ranger filtered matrix) -> .h5ad.

Ported from h5ad_conversion.py (byte-identical in the Skin, T2D and monocyte V2 pipelines):
    adata = sc.read_10x_h5(input_h5)        # h5ad_conversion.py:13  (scanpy default gex_only=True)
    adata.var_names_make_unique()           # h5ad_conversion.py:16
Same two calls here. What is new: gex_only=True is written out, the feature types in the file are counted and
logged, and the script fails with a coded error instead of writing a wrong object.

Why Gene Expression only: Cell Ranger ARC .h5 files hold both 'Gene Expression' and 'Peaks' (ATAC) features.
CellBender is run with --exclude-feature-types Peaks, which leaves the Peaks rows UNCHANGED in its
output, so the CellBender .h5 still contains them. read_10x_h5(gex_only=True) keeps the Gene Expression rows only.
ATAC is taken from the fragments files later (ArchR), never from this matrix.

.X holds the counts exactly as stored in the .h5 (raw UMI counts after ambient removal). Nothing is normalised here.
Barcodes (obs_names) are kept exactly as in the .h5 (e.g. AAACAGCCAAACAACA-1); they are not renamed or prefixed.
Metadata (uns['cleo_conversion']) stores the source .h5 path RELATIVE to the Snakemake working directory (the folder
snakemake is launched from), never an absolute cluster path.
Seed (C-i rows 26/31): python random + numpy are seeded from the config `seed` (nothing here is random; the rule
"seed in every script" is kept anyway).
"""
import os
import random
import sys
from collections import Counter

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from cleo_errors import cleo_fail  # noqa: E402
from cleo_log import CleoLog  # noqa: E402

GEX = "Gene Expression"


def feature_type_counts(path):
    """Count features per type straight from the HDF5 file (Cell Ranger v3 / CellBender layout: /matrix/features)."""
    import h5py

    with h5py.File(path, "r") as f:
        if "matrix" not in f or "features" not in f["matrix"] or "feature_type" not in f["matrix"]["features"]:
            return None
        types = [t.decode() if isinstance(t, bytes) else str(t) for t in f["matrix"]["features"]["feature_type"][:]]
    return Counter(types)


def convert(path, sample):
    """Read the .h5, keep Gene Expression features only, make gene names unique. Returns (adata, info dict)."""
    import scanpy as sc

    types = feature_type_counts(path)
    if types is None:
        cleo_fail("E203", f"{sample}: {path} has no /matrix/features/feature_type table (not a Cell Ranger v3 / CellBender .h5?)")
    if types.get(GEX, 0) == 0:
        cleo_fail("E203", f"{sample}: {path} has no '{GEX}' features; feature types found: {dict(types)}")

    adata = sc.read_10x_h5(path, gex_only=True)  # explicit; scanpy's default is also gex_only=True

    # Belt and braces: the object must now hold exactly the Gene Expression features of the file.
    kept_types = set(adata.var["feature_types"].astype(str)) if "feature_types" in adata.var else {"<missing>"}
    if kept_types != {GEX} or adata.n_vars != types[GEX]:
        cleo_fail("E203", f"{sample}: after reading, var feature types = {kept_types}, n_vars = {adata.n_vars}; "
                          f"expected only '{GEX}' with {types[GEX]} features")
    if adata.n_obs == 0:
        cleo_fail("E201", f"{sample}: the input .h5 contains 0 cells (barcodes): {path}")
    if not adata.obs_names.is_unique:
        cleo_fail("E205", f"{sample}: duplicated cell barcodes in {path}")

    n_dup_genes = int(adata.var_names.duplicated().sum())
    adata.var_names_make_unique()
    info = {"feature_types_in_file": dict(types), "n_duplicate_gene_names_renamed": n_dup_genes}
    return adata, info


def main(snakemake):
    sys.stdout = sys.stderr = open(snakemake.log[0], "w")  # everything goes to the rule log
    log = CleoLog(snakemake)
    random.seed(int(snakemake.params.seed))
    np.random.seed(int(snakemake.params.seed))
    sample = snakemake.wildcards.sample
    path = snakemake.input.h5

    adata, info = convert(path, sample)
    for ftype, n in sorted(info["feature_types_in_file"].items()):
        log.counts(f"features of type '{ftype}' in the .h5", n=n)
    log.counts("features kept (Gene Expression only)", before=sum(info["feature_types_in_file"].values()), after=adata.n_vars)
    log.info(f"gene names made unique: {info['n_duplicate_gene_names_renamed']} duplicate names renamed (suffix -1, -2, ...)")
    log.counts("cells x genes", n=f"{adata.n_obs} x {adata.n_vars}")
    log.info(f"first barcodes (kept exactly as in the .h5): {list(adata.obs_names[:3])}")

    adata.uns["cleo_conversion"] = {
        "source_h5": os.path.relpath(path),  # relative to the working directory
        "source_h5_relative_to": "snakemake working directory",
        "gex_only": True,
        "X": "raw counts as stored in the .h5 (not normalised)",
        **{f"n_features_{k.replace(' ', '_')}": int(v) for k, v in info["feature_types_in_file"].items()},
    }
    adata.write(snakemake.output.h5ad)
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
