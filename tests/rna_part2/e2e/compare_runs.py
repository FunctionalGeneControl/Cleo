"""Are two e2e runs identical (seed 42 everywhere)? Compares the RNA part-2 / metacell outputs of two run folders.
Usage: python compare_runs.py <run_dir_1> <run_dir_2>
"""
import os
import sys

import mudata as md
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

a, b = sys.argv[1:3]
fails = []


def dense(x):
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def same_h5ad(p, q, keys_obs, obsm=()):
    x, y = sc.read_h5ad(p), sc.read_h5ad(q)
    ok = (list(x.obs_names) == list(y.obs_names) and list(x.var_names) == list(y.var_names)
          and np.array_equal(dense(x.X), dense(y.X)))
    for k in keys_obs:
        ok &= (x.obs[k].astype(str).values == y.obs[k].astype(str).values).all()
    for k in obsm:
        ok &= np.array_equal(x.obsm[k], y.obsm[k])
    return ok


def same_tsv(p, q):
    return pd.read_csv(p, sep="\t", dtype=str).equals(pd.read_csv(q, sep="\t", dtype=str))


checks = []
for s in ("S1", "S2"):
    rna = f"output/results/01_preprocessing/sample/{s}/rna"
    mcd = f"output/results/02_metacells/sample/{s}"
    checks += [
        (f"{s} SOLO calls", lambda p, q: same_tsv(p, q), f"{rna}/{s}.doublet_calls.tsv"),
        (f"{s} qc_genes.h5ad", lambda p, q: same_h5ad(p, q, []), f"{rna}/{s}.qc_genes.h5ad"),
        (f"{s} embedded.h5ad (X, leiden, PCA, UMAP)", lambda p, q: same_h5ad(p, q, ["leiden"], ("X_pca", "X_umap")), f"{rna}/{s}.embedded.h5ad"),
        (f"{s} metacell_assignments.tsv", lambda p, q: same_tsv(p, q), f"{mcd}/{s}.metacell_assignments.tsv"),
        (f"{s} metacell_rna.h5ad (X, seacells_leiden, UMAP)", lambda p, q: same_h5ad(p, q, ["seacells_leiden"], ("X_pca", "X_umap")), f"{mcd}/{s}.metacell_rna.h5ad"),
        (f"{s} cell_to_metacell.tsv", lambda p, q: same_tsv(p, q), f"{mcd}/{s}.cell_to_metacell.tsv"),
        (f"{s} metacell_atac.h5ad", lambda p, q: same_h5ad(p, q, []), f"{mcd}/{s}.metacell_atac.h5ad"),
    ]
    if os.path.exists(os.path.join(a, f"{rna}/{s}.selected.embedded.h5ad")):
        checks.append((f"{s} selected.embedded.h5ad", lambda p, q: same_h5ad(p, q, ["leiden"], ("X_pca",)), f"{rna}/{s}.selected.embedded.h5ad"))
checks.append(("peaks.bed", lambda p, q: open(p).read() == open(q).read(), "output/results/02_metacells/global/atac/peaks.bed"))
for name, fn, rel in checks:
    ok = fn(os.path.join(a, rel), os.path.join(b, rel))
    print(("SAME " if ok else "DIFF ") + name)
    if not ok:
        fails.append(name)
for s in ("S1", "S2"):
    rel = f"output/results/02_metacells/sample/{s}/{s}.metacells.h5mu"
    x, y = md.read_h5mu(os.path.join(a, rel)), md.read_h5mu(os.path.join(b, rel))
    ok = all(list(x[m].obs_names) == list(y[m].obs_names) and np.array_equal(dense(x[m].X), dense(y[m].X)) for m in ("rna", "atac"))
    print(("SAME " if ok else "DIFF ") + f"{s} metacells.h5mu (rna + atac)")
    if not ok:
        fails.append(rel)
print("RUNS IDENTICAL" if not fails else f"{len(fails)} DIFFERENCES")
sys.exit(1 if fails else 0)
