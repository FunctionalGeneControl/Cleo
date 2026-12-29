"""Compare two e2e run folders (tests/atac/e2e/run_e2e.sh): peak set, metacell ATAC, cell calls, ATAC QC tables.
Usage: python compare_runs.py <run_dir_a> <run_dir_b> [--counts-only]
--counts-only: compare only the metacell ATAC of the peaks both runs share (user BED vs called peaks)."""
import filecmp
import sys

import anndata as ad
import numpy as np

a_dir, b_dir = sys.argv[1], sys.argv[2]
shared_only = "--counts-only" in sys.argv
R = "output/results"
if not shared_only:
    for f in ("02_metacells/global/atac/peaks.bed", "02_metacells/global/atac/peaks.tsv"):
        print(f, "identical:", filecmp.cmp(f"{a_dir}/{R}/{f}", f"{b_dir}/{R}/{f}", shallow=False))
for s in ("S1", "S2"):
    a = ad.read_h5ad(f"{a_dir}/{R}/02_metacells/sample/{s}/{s}.metacell_atac.h5ad")
    b = ad.read_h5ad(f"{b_dir}/{R}/02_metacells/sample/{s}/{s}.metacell_atac.h5ad")
    if shared_only:
        common = [p for p in a.var_names if p in set(b.var_names)]
        a, b = a[:, common], b[:, common]
        print(s, f"shared peaks: {len(common)}", end=" | ")
    same = list(a.obs_names) == list(b.obs_names) and list(a.var_names) == list(b.var_names) and \
        np.array_equal(a.layers["counts"].toarray(), b.layers["counts"].toarray())
    if not shared_only:
        same = same and np.allclose(a.X.toarray(), b.X.toarray())
    print(s, "metacell ATAC identical (names, counts" + ("" if shared_only else ", X") + "):", same)
    if not shared_only:
        p = f"{R}/01_preprocessing/sample/{s}"
        print(s, "cell_calls identical:", filecmp.cmp(f"{a_dir}/{p}/{s}.cell_calls.tsv", f"{b_dir}/{p}/{s}.cell_calls.tsv", shallow=False),
              "| atac_qc_cells identical:", filecmp.cmp(f"{a_dir}/{p}/atac/{s}.atac_qc_cells.tsv", f"{b_dir}/{p}/atac/{s}.atac_qc_cells.tsv", shallow=False),
              "| coverage identical:", filecmp.cmp(f"{a_dir}/{R}/02_metacells/sample/{s}/{s}.metacell_atac_coverage.tsv",
                                                    f"{b_dir}/{R}/02_metacells/sample/{s}/{s}.metacell_atac_coverage.tsv", shallow=False))
