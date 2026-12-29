"""Rule feat_subset_metacells: one sample's metacell MuData restricted to the run's variable genes and peaks.
Module 03 port.

Port of Skin FilterMetaSobj.R:40-44:
    RNA  <- subset(RNA,  features = intersect(union HVGs, rownames))
    ATAC <- subset(ATAC, features = intersect(ELS HVPs,   rownames))
subset() keeps the existing normalised 'data' (log1p CP10k over ALL features, made before subsetting); the 245-feature
run read that same 'data' (featureSelection.smk:73, :82). So here X, layers['counts'], obs, obsm and uns are kept
exactly as they are, only the feature columns are reduced, in the order of variable_genes.tsv / variable_peaks.tsv.
Nothing is re-normalised.
Change: Skin's intersect() silently dropped a listed feature that a sample lacked; here that is an error
(CLEO-E404), because every later module needs every feature in every sample (no dummy columns, E501).
Feature names are read as text and must match the object exactly (no "_" -> "-" conversion anywhere).
Python, not Seurat: the h5mu is read and written with mudata (the version that wrote it, mc_build_multiome).
No random step; the seed is set anyway.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from cleo_errors import cleo_fail  # noqa: E402
from cleo_log import CleoLog  # noqa: E402
from cleo_rna import set_seeds  # noqa: E402


def read_feature_list(path):
    import pandas as pd

    tab = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, na_filter=False, quoting=3)
    if "feature" not in tab.columns:
        cleo_fail("E901", f"{path}: no 'feature' column")
    feats = list(tab["feature"])
    if len(set(feats)) != len(feats):
        cleo_fail("E404", f"{path}: duplicated feature names")
    return feats


def subset_modality(adata, features, sample, modality):
    """Columns of adata in the given order; CLEO-E404 if any is missing."""
    present = set(adata.var_names)
    missing = [f for f in features if f not in present]
    if missing:
        cleo_fail("E404", f"{sample}: {len(missing)} of {len(features)} variable {modality} features are not in this sample's "
                          f"metacell object, e.g. {missing[:3]}")
    return adata[:, features].copy()


def main(snakemake):
    import mudata as md

    sys.stdout = sys.stderr = open(snakemake.log[0], "w")
    log = CleoLog(snakemake)
    sample = snakemake.wildcards.sample
    set_seeds(snakemake.params.seed)
    mdata = md.read_h5mu(snakemake.input.mc)
    for mod in ("rna", "atac"):
        if mod not in mdata.mod:
            cleo_fail("E110", f"{snakemake.input.mc}: no modality '{mod}' (found {list(mdata.mod)})")
    genes = read_feature_list(snakemake.input.genes)
    peaks = read_feature_list(snakemake.input.peaks)
    rna = subset_modality(mdata.mod["rna"], genes, sample, "gene")
    atac = subset_modality(mdata.mod["atac"], peaks, sample, "peak")
    log.counts(f"{sample}: genes", before=mdata.mod["rna"].n_vars, after=rna.n_vars)
    log.counts(f"{sample}: peaks", before=mdata.mod["atac"].n_vars, after=atac.n_vars)
    log.counts(f"{sample}: metacells (unchanged)", n=rna.n_obs)
    out = md.MuData({"rna": rna, "atac": atac})
    out.uns.update(dict(mdata.uns))
    out.uns["cleo_features"] = {"n_genes": int(rna.n_vars), "n_peaks": int(atac.n_vars),
                                "X": "unchanged: log1p(CP10k) computed over ALL features before subsetting",
                                "genes_file": os.path.basename(snakemake.input.genes),
                                "peaks_file": os.path.basename(snakemake.input.peaks)}
    out.write(snakemake.output.h5mu)
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
