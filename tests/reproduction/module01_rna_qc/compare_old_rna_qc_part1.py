"""Reproduction test: OLD h5ad conversion + RNA QC part 1 vs the NEW Cleo code, on the same SYNTHETIC input.

    python tests/reproduction/module01_rna_qc/compare_old_rna_qc_part1.py <synthetic.h5> [--pipeline-dir DIR --sample S]

Run it in the scanpy env (workflow/envs/scanpy.yaml). Make the input with .test/make_synthetic_rna_h5.py.
OLD = the exact lines of the old scripts (byte-identical in Skin, T2D and monocytes V2), copied below with their
source lines. NEW = the functions in workflow/scripts/01_preprocessing/{convert_rna_to_h5ad,qc_rna_cells}.py.
Checks: same kept barcodes (same order), same kept genes (same order), same counts matrix, same QC columns.
The old code only has a fixed mito cut, so the comparison uses the new MANUAL mito mode (rna_qc.mito.mode: manual,
operator '<' as before). The new AUTO mode is tested separately in check_mito_cut.py.
  Case A: the old lines verbatim (they hard-code 4000 and 30) vs new code with config 100 / 3 / 4000 / manual 30.
  Case B: other thresholds (200 / 5 / 1000 / manual 10): old lines with the numbers substituted vs new code reading
          them as parameters (shows the config is now really used).
  --pipeline-dir: also compare the files the Snakemake rules wrote (raw.h5ad, qc.h5ad, valid_barcodes.txt); that run
          must use mito mode manual (overlay .test/config/rna_synthetic_manual.yaml).
Negative checks: a Peaks-only file stops with CLEO-E203; impossible thresholds stop with CLEO-E201.
"""
import argparse
import contextlib
import io
import os
import subprocess
import sys

import numpy as np
import scanpy as sc

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "workflow", "scripts", "01_preprocessing"))
import convert_rna_to_h5ad as new_conv  # noqa: E402
import qc_rna_cells as new_qc  # noqa: E402


def old_convert(input_h5):
    # <Skin pipeline>/scripts/preprocessing/scRNA/h5ad_conversion.py:13,16
    adata = sc.read_10x_h5(input_h5)
    adata.var_names_make_unique()
    return adata


def old_qc_part1_verbatim(adata, min_genes, min_cells):
    # <Skin pipeline>/scripts/preprocessing/scRNA/RNA_QC_part1.py:53-55, 88-89, 96-97 (verbatim)
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo"], inplace=True, log1p=True)
    sc.pp.filter_cells(adata, min_genes=min_genes)
    sc.pp.filter_genes(adata, min_cells=min_cells)
    adata = adata[adata.obs.n_genes_by_counts < 4000, :]
    adata = adata[adata.obs.pct_counts_mt < 30, :]
    return adata


def old_qc_part1_substituted(adata, min_genes, min_cells, max_genes, max_mito):
    # same lines as above; only the two hard-coded numbers (4000, 30) replaced by variables
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo"], inplace=True, log1p=True)
    sc.pp.filter_cells(adata, min_genes=min_genes)
    sc.pp.filter_genes(adata, min_cells=min_cells)
    adata = adata[adata.obs.n_genes_by_counts < max_genes, :]
    adata = adata[adata.obs.pct_counts_mt < max_mito, :]
    return adata


def manual(min_genes, min_cells, max_genes, max_mito):
    """New-code arguments for MANUAL mito mode (the old behaviour: keep pct_counts_mt < max_mito)."""
    return dict(min_genes=min_genes, min_cells=min_cells, max_genes=max_genes, mito_mode="manual", mito_n_mads=3,
                mito_manual_max_percent=max_mito, mito_prefix="MT-", sample="test")


def same(a, b, label):
    """Assert two AnnData objects hold the same cells, genes, counts and QC columns."""
    assert list(a.obs_names) == list(b.obs_names), f"{label}: kept barcodes differ"
    assert list(a.var_names) == list(b.var_names), f"{label}: kept genes differ"
    xa = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)
    xb = b.X.toarray() if hasattr(b.X, "toarray") else np.asarray(b.X)
    assert np.array_equal(xa, xb), f"{label}: counts differ"
    for col in ["n_genes_by_counts", "total_counts", "pct_counts_mt", "pct_counts_ribo", "n_genes"]:
        assert np.allclose(a.obs[col].to_numpy(float), b.obs[col].to_numpy(float)), f"{label}: obs[{col}] differs"
    for col in ["mt", "ribo", "n_cells"]:
        assert (a.var[col].to_numpy() == b.var[col].to_numpy()).all(), f"{label}: var[{col}] differs"
    print(f"PASS {label}: {a.n_obs} cells x {a.n_vars} genes identical (barcodes, genes, counts, QC columns)")


def expect_fail(fn, code, label):
    err = io.StringIO()
    with contextlib.redirect_stderr(err):
        try:
            fn()
        except SystemExit as e:
            assert e.code == 1 and f"[CLEO-{code}]" in err.getvalue(), f"{label}: wrong failure: {err.getvalue()}"
            print(f"PASS {label}: stopped with CLEO-{code}")
            return
    raise AssertionError(f"{label}: did not stop")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("h5")
    ap.add_argument("--pipeline-dir", help="results/01_preprocessing/sample/<S>/rna folder written by Snakemake")
    ap.add_argument("--sample", default="S1_ctrl")
    a = ap.parse_args()
    print(f"scanpy {sc.__version__}; input {a.h5}")

    # conversion
    old_raw = old_convert(a.h5)
    new_raw, info = new_conv.convert(a.h5, "test")
    assert list(old_raw.obs_names) == list(new_raw.obs_names) and list(old_raw.var_names) == list(new_raw.var_names)
    assert np.array_equal(old_raw.X.toarray(), new_raw.X.toarray())
    print(f"PASS conversion: {new_raw.n_obs} cells x {new_raw.n_vars} genes identical; feature types in file: "
          f"{info['feature_types_in_file']}; duplicate gene names renamed: {info['n_duplicate_gene_names_renamed']}")
    assert set(new_raw.var["feature_types"]) == {"Gene Expression"}

    # case A: verbatim old lines vs new code with the config values
    old_a = old_qc_part1_verbatim(old_raw.copy(), 100, 3)
    new_a, m_a = new_qc.filter_cells_and_genes(new_raw.copy(), **manual(100, 3, 4000, 30))
    same(old_a, new_a, "case A (100/3/4000/30, old lines verbatim)")
    steps = ["cells_input", "cells_after_min_genes", "genes_input", "genes_after_min_cells", "cells_after_max_genes",
             "cells_after_max_mito"]
    print("     counts: " + ", ".join(f"{k}={m_a[k]}" for k in steps))
    assert m_a["cells_after_max_mito"] == 239, f"expected 239 cells (as before), got {m_a['cells_after_max_mito']}"
    print("     mito report: " + ", ".join(f"{k}={m_a[k]:.3f}" for k in m_a
                                          if k.startswith(("mito_input_", "mito_entering_"))))

    # case B: other thresholds
    old_b = old_qc_part1_substituted(old_raw.copy(), 200, 5, 1000, 10)
    new_b, _ = new_qc.filter_cells_and_genes(new_raw.copy(), **manual(200, 5, 1000, 10))
    same(old_b, new_b, "case B (200/5/1000/10, old lines with numbers substituted)")

    # pipeline outputs
    if a.pipeline_dir:
        s = a.sample
        pr = sc.read_h5ad(os.path.join(a.pipeline_dir, f"{s}.raw.h5ad"))
        assert list(pr.obs_names) == list(old_raw.obs_names) and list(pr.var_names) == list(old_raw.var_names)
        assert np.array_equal(pr.X.toarray(), old_raw.X.toarray())
        print(f"PASS pipeline {s}.raw.h5ad == old conversion")
        pq = sc.read_h5ad(os.path.join(a.pipeline_dir, f"{s}.qc.h5ad"))
        same(old_a, pq, f"pipeline {s}.qc.h5ad vs old lines verbatim")
        with open(os.path.join(a.pipeline_dir, f"{s}.valid_barcodes.txt")) as fh:
            bcs = fh.read().splitlines()
        assert bcs == list(old_a.obs_names), "valid_barcodes.txt differs from the old kept barcodes"
        assert all(b.endswith("-1") and "#" not in b for b in bcs)
        print(f"PASS pipeline {s}.valid_barcodes.txt: {len(bcs)} barcodes == old kept cells, format like {bcs[0]}")

    # negative checks
    peaks_only = a.h5 + ".peaks_only.h5"
    subprocess.run([sys.executable, os.path.join(ROOT, ".test", "make_synthetic_rna_h5.py"), peaks_only, "--peaks-only"],
                   check=True, stdout=subprocess.DEVNULL)
    expect_fail(lambda: new_conv.convert(peaks_only, "test"), "E203", "Peaks-only .h5")
    os.remove(peaks_only)
    expect_fail(lambda: new_qc.filter_cells_and_genes(new_raw.copy(), **manual(10**6, 3, 4000, 30)), "E201",
                "min_genes larger than any cell")
    expect_fail(lambda: new_qc.filter_cells_and_genes(new_raw.copy(), **manual(100, 10**6, 4000, 30)), "E204",
                "min_cells larger than the number of cells")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
