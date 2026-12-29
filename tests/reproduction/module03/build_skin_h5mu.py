"""Skin reproduction of module 03, step 2 of 3: the exported Skin metacells as Cleo metacell objects (the test-only route CLEO_TEST_METACELL_DIR).
Usage: python build_skin_h5mu.py <export_dir from export_skin_counts.R> <h5mu_out_dir> [float64|float32]
One {sample}.h5mu per donor with modalities 'rna' (16,384 genes) and 'atac' (65,536 GRETA peaks), each with
layers['counts'] = Skin's raw counts and X = log1p CP10k, metacells x features, in the same layout
mc_build_multiome writes (RNA counts as float64 whole numbers, ATAC counts int64; module 02 report section 3).
X fix: the exported 'data' of the _Normal assays is Seurat "RC" = CP10k, NOT logged
(the comment here used to say log1p). X = log1p(that) = Skin's LogNormalize 'data' of the RNA / ATAC assays, i.e. what
module 02 writes as X for real data and what Skin's featureMatrix.R read (prep RESULTS.txt §2: max diff 5e-8). Stored
as float64 by default, so the module 05 matrix test can compare to ~1e-12; "float32" = the dtype real runs store
(aggregate_atac.py:122), for the drift measurement. Modules 03 / 04 never read X (counts only), so their results do
not change.
"""
import os
import sys

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

src, out = sys.argv[1:3]
x_dtype = np.float32 if len(sys.argv) > 3 and sys.argv[3] == "float32" else np.float64
os.makedirs(out, exist_ok=True)
for s in ("KerS1", "KerS2"):
    mods = {}
    for m, mod, dtype in (("RNA", "rna", np.float64), ("ATAC", "atac", np.int64)):
        rd = lambda k: [x.rstrip("\n") for x in open(os.path.join(src, f"{s}_{m}_{k}.txt"))]
        feats, mcs = rd("features"), rd("metacells")
        cnt = sp.csr_matrix(scipy.io.mmread(os.path.join(src, f"{s}_{m}_counts.mtx")).T)
        dat = sp.csr_matrix(scipy.io.mmread(os.path.join(src, f"{s}_{m}_data.mtx")).T)
        a = ad.AnnData(X=dat.astype(np.float64).log1p().astype(x_dtype), obs=pd.DataFrame(index=mcs), var=pd.DataFrame(index=feats))
        a.layers["counts"] = cnt.astype(dtype)
        assert np.array_equal(a.layers["counts"].data, np.round(a.layers["counts"].data))
        mods[mod] = a
        print(s, mod, a.shape)
    md.MuData(mods).write(os.path.join(out, f"{s}.h5mu"))
