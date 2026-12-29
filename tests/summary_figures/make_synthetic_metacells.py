"""Synthetic module 02 / 05 per-sample files for the feature panels (run after make_synthetic.py; argv[1] = its folder):
<out>/metacells/<s>.metacell_{atac,rna}.h5ad (layers['counts'] = whole numbers; ATAC var peakType; RNA X = log1p(CP10k)
of the counts) and <out>/05_cleo/sample/<s>/<s>.feature_matrix.parquet (column metacell + one per-sample z-scored column
per network feature: RNA features = z of X, peaks = z of log1p(CP10k)). Made-up numbers, deterministic (seed 11)."""
import os
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

OUT = os.path.abspath(sys.argv[1])
R = os.path.join(OUT, "05_cleo")
rng = np.random.default_rng(11)
feat = pd.read_csv(f"{R}/global/features/selected_features.tsv", sep="\t")
PEAKS = list(feat.feature[feat.type == "Enhancer"]) + [f"chr2_{1000 * i}_{1000 * i + 500}" for i in range(1, 33)]
GENES = list(feat.feature[feat.type != "Enhancer"]) + [f"OTHER{i}" for i in range(1, 33)]
N_MC = 40
samples = sorted(s for g in os.listdir(f"{R}/group") for s in
                 [f[: -len(".calibration.tsv")] for f in os.listdir(f"{R}/group/{g}/real/calibration") if f.endswith(".calibration.tsv")])
os.makedirs(f"{OUT}/metacells", exist_ok=True)
for k, s in enumerate(samples):
    mcs = [f"SEACell-{i}" for i in range(N_MC + 5)]              # 5 extra metacells not kept by the network
    A = rng.poisson(rng.uniform(0.2, 3, len(PEAKS)), (len(mcs), len(PEAKS))).astype(np.int64)
    G = rng.poisson(rng.uniform(0.5, 20, len(GENES)), (len(mcs), len(GENES))).astype(np.int64)
    A[:, 0] = rng.poisson(1.0 + 0.3 * k, len(mcs)); G[:, 0] = rng.poisson(2.0 + k, len(mcs))
    xa_all = np.log1p(1e4 * A / A.sum(1, keepdims=True))      # module 02: ATAC X = log1p(CP10k), counts in layers
    a = ad.AnnData(X=sp.csr_matrix(xa_all.astype(np.float32)), obs=pd.DataFrame(index=mcs),
                   var=pd.DataFrame(dict(peakType=["Distal" if i % 3 else "Promoter" for i in range(len(PEAKS))]), index=PEAKS))
    a.layers["counts"] = sp.csr_matrix(A)
    a.write_h5ad(f"{OUT}/metacells/{s}.metacell_atac.h5ad")
    xg = np.log1p(1e4 * G / G.sum(1, keepdims=True))
    r = ad.AnnData(X=sp.csr_matrix(xg), obs=pd.DataFrame(index=mcs), var=pd.DataFrame(index=GENES))
    r.layers["counts"] = sp.csr_matrix(G)
    r.write_h5ad(f"{OUT}/metacells/{s}.metacell_rna.h5ad")
    keep = mcs[:N_MC]
    fm = {"metacell": keep}
    xa = xa_all.astype(np.float32).astype(float)
    for f, t in zip(feat.feature, feat.type):
        v = (xa[:N_MC, PEAKS.index(f)] if t == "Enhancer" else xg[:N_MC, GENES.index(f)])
        fm[f] = (v - v.mean()) / v.std(ddof=1)
    os.makedirs(f"{R}/sample/{s}", exist_ok=True)
    pd.DataFrame(fm).to_parquet(f"{R}/sample/{s}/{s}.feature_matrix.parquet", index=False)
print(f"synthetic metacells + feature matrices: {len(samples)} samples")

# an ATAC h5ad set of "another run" (same samples and metacell names, other values) -> the feature panel must stop (E591)
os.makedirs(f"{OUT}/metacells_other_run", exist_ok=True)
for s in samples:
    a = ad.read_h5ad(f"{OUT}/metacells/{s}.metacell_atac.h5ad")
    perm = rng.permutation(a.n_obs)
    b = a[perm].copy(); b.obs_names = a.obs_names
    b.write_h5ad(f"{OUT}/metacells_other_run/{s}.metacell_atac.h5ad")
print("synthetic other-run ATAC h5ad written")
