"""Checks of one finished RNA part-2 e2e run (run_e2e.sh): independent recounts + the OLD code run verbatim on the
run's own intermediate files. One line per check; exit 1 if any check fails.

Usage: python check_e2e.py <run_dir> <data_dir> <off|sel> <rna_cells>

Old code used (verbatim lines, only inputs replaced):
  T2D RNA_QC_part2.py:32, :35, :54-55, :62-63 (var['ribo'] = the decided exact list instead of the RPS/RPL prefix)
  Skin GenerateRNAMetacells.py:58-91 (+ np.random.seed(42); kernel on X_pca := the elbow PCs, the decided input)
  SEACells 0.3.3 summarize_by_SEACell (the function the old :104 called), layer 'counts' as Skin
  Skin RNAMetacellsDimRed.py:91-134 (+ random_state 42 on pca / neighbors / umap / leiden: the decided seed)
  Skin barcodemapping.R:49-59, :68-78 logic (per cell: its metacell's cluster)
  Skin MetacellingATACmatrices.R pooling loop: tests/atac/old_pooling_verbatim.R (Rscript)
  Skin multiome_metasobj.R:77-86 (keep RNA metacells that have an ATAC column, RNA order)
"""
import os
import subprocess
import sys
import tempfile

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp

run, data, mode, rna_cells = sys.argv[1:5]
HERE = os.path.dirname(os.path.abspath(__file__))
CLEO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
R = os.path.join(run, "output", "results")
RIBO = [x.strip() for x in open(os.path.join(CLEO, "workflow/resources/ribosomal_genes_KEGG_RIBOSOME.txt"))
        if x.strip() and not x.startswith("#")]
fails = []


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""), flush=True)
    if not ok:
        fails.append(name)


def dense(x):
    return x.toarray() if sp.issparse(x) else np.asarray(x)


for s in ("S1", "S2"):
    rna = os.path.join(R, "01_preprocessing/sample", s, "rna")
    mcd = os.path.join(R, "02_metacells/sample", s)
    print(f"== {s}")
    valid = [x.strip() for x in open(os.path.join(rna, f"{s}.valid_barcodes.txt")) if x.strip()]
    truth_valid = [x.strip() for x in open(os.path.join(data, f"{s}.valid_barcodes.txt")) if x.strip()]
    check("RNA QC part 1 valid barcodes = the synthetic ATAC-valid list (setup)", set(valid) == set(truth_valid),
          f"{len(valid)} vs {len(truth_valid)}")

    # ── QC part 2 ───────────────────────────────────────────────────────────────────────────────────────────────
    singlets = sc.read_h5ad(os.path.join(rna, f"{s}.singlets.h5ad"))
    q = sc.read_h5ad(os.path.join(rna, f"{s}.qc_genes.h5ad"))
    if rna_cells == "all":
        expect_cells = list(singlets.obs_names)
    else:
        listed = set(x.strip() for x in open(os.path.join(R, "01_preprocessing/sample", s, f"{s}.rna_metacell_barcodes.txt")) if x.strip())
        expect_cells = [b for b in singlets.obs_names if b in listed]
    check(f"QC2 cells = SOLO singlets{'' if rna_cells == 'all' else ' in rna_metacell_barcodes.txt'} (rna_cells={rna_cells})",
          list(q.obs_names) == expect_cells, f"{q.n_obs} cells")
    old_in = singlets[expect_cells].copy()
    old_in.var["ribo"] = old_in.var_names.isin(RIBO)      # the decided exact list replaces the prefix flag
    adata = old_in
    adata.layers["raw"] = adata.X.copy()                     # :32
    bdata = adata.copy()                                     # :35
    bdata = bdata[:, ~bdata.var["mt"]].copy()                # :54
    bdata = bdata[:, ~bdata.var["ribo"]].copy()              # :55
    sc.pp.normalize_total(bdata, target_sum=1e4)             # :62
    sc.pp.log1p(bdata)                                       # :63
    check("QC2 = old T2D RNA_QC_part2 lines (same genes, X identical, counts identical)",
          list(q.var_names) == list(bdata.var_names) and np.array_equal(dense(q.X), dense(bdata.X))
          and np.array_equal(dense(q.layers["counts"]), dense(bdata.layers["raw"])), f"{q.n_vars} genes")
    check("QC2 removed every MT- and every listed ribosomal gene (incl. RPS14, Q-1); kept RPS6KA1, RPS6KB1",
          not any(g.startswith("MT-") or g in set(RIBO) for g in q.var_names) and "RPS14" in RIBO
          and "RPS14" not in q.var_names and all(g in q.var_names for g in ("RPS6KA1", "RPS6KB1")))
    check("QC2 recomputed metrics + qc1_ copies", "qc1_total_counts" in q.obs and np.allclose(
        q.obs["total_counts"], dense(q.layers["counts"]).sum(1)))

    # ── embedding ───────────────────────────────────────────────────────────────────────────────────────────────
    e = sc.read_h5ad(os.path.join(rna, f"{s}.embedded.h5ad"))
    k = int(e.uns["cleo_embedding"]["n_pcs_used"])
    check("embedding: elbow PCs within 10-50, X_pca_elbow = first k PCs, 2000 HVGs",
          10 <= k <= 50 and np.array_equal(e.obsm["X_pca_elbow"], e.obsm["X_pca"][:, :k])
          and int(e.var["highly_variable"].sum()) == 2000, f"k = {k}, raw elbow {e.uns['cleo_embedding']['elbow_raw']}")
    cells_in = e
    if mode == "sel":
        se = sc.read_h5ad(os.path.join(rna, f"{s}.selected.embedded.h5ad"))
        sel_bc = [x.strip() for x in open(os.path.join(rna, f"{s}.selected_barcodes.txt")) if x.strip()]
        csv = pd.read_csv(os.path.join(run, "config/selected_clusters.csv"), dtype=str, keep_default_na=False)
        chosen = [c.strip() for c in csv.set_index("Sample_ID").loc[s, "Select_Clusters"].split(",")]
        expect = list(e.obs_names[e.obs["leiden"].astype(str).isin(chosen)])
        check("selection: selected barcodes = cells of the chosen clusters (old :139-140)", sel_bc == expect and
              list(se.obs_names) == expect, f"{len(expect)} of {e.n_obs} cells, clusters {chosen}")
        check("selection: re-embedded on its own (leiden_preselection kept, new elbow)",
              (se.obs["leiden_preselection"].isin(chosen)).all() and "X_pca_elbow" in se.obsm,
              f"k = {se.uns['cleo_embedding']['n_pcs_used']}")
        ins = se[:, "INS"].X.mean() if "INS" in se.var_names else float("nan")
        check("selection: kept cells are the INS-high (type A) cells", float(ins) > float(e[:, "INS"].X.mean()))
        cells_in = se

    # ── SEACells vs the old calls ───────────────────────────────────────────────────────────────────────────────
    asg = pd.read_csv(os.path.join(mcd, f"{s}.metacell_assignments.tsv"), sep="\t", dtype=str)
    check("assignments cover exactly the SEACells input cells", list(asg["barcode"]) == list(cells_in.obs_names))
    import SEACells

    old = cells_in.copy()
    old.obsm["X_pca"] = old.obsm["X_pca_elbow"].copy()     # decided input: kernel on the elbow PCs
    n_req = 30 if mode == "off" else 15
    np.random.seed(42)                                     # decided seed
    model = SEACells.core.SEACells(old,
                                   build_kernel_on='X_pca',
                                   n_SEACells=n_req,
                                   n_waypoint_eigs=10,
                                   convergence_epsilon=1e-5)
    model.construct_kernel_matrix()
    model.initialize_archetypes()
    model.fit(min_iter=10, max_iter=100)
    for _ in range(5):
        model.step()
    check("SEACells labels = old GenerateRNAMetacells.py calls (seed 42, elbow PCs)",
          (old.obs["SEACell"].astype(str).values == asg["SEACell"].values).all(),
          f"{asg['SEACell'].nunique()} metacells")
    cwm = sc.read_h5ad(os.path.join(mcd, f"{s}.cells_with_metacells.h5ad"))
    check("cells_with_metacells.h5ad has the same labels (P-D46)", (cwm.obs["SEACell"].astype(str).values == asg["SEACell"].values).all())

    # ── summing vs summarize_by_SEACell ─────────────────────────────────────────────────────────────────────────
    mcc = sc.read_h5ad(os.path.join(mcd, f"{s}.metacell_rna_counts.h5ad"))
    oldsum = SEACells.core.summarize_by_SEACell(cwm, SEACells_label="SEACell", summarize_layer="counts")
    check("metacell RNA counts = SEACells.summarize_by_SEACell (old :104), same order",
          list(mcc.obs_names) == list(oldsum.obs_names) and np.array_equal(dense(mcc.layers["counts"]), dense(oldsum.layers["raw"])))
    check("total counts cells = metacells", float(dense(cells_in.layers["counts"]).sum()) == float(dense(mcc.layers["counts"]).sum()))

    # ── metacell embedding vs old RNAMetacellsDimRed.py ────────────────────────────────────────────────────────
    mr = sc.read_h5ad(os.path.join(mcd, f"{s}.metacell_rna.h5ad"))
    adata = mcc.copy()
    adata.X = adata.layers["counts"].copy()
    sc.pp.normalize_total(adata, target_sum=1e4)                                        # :91
    sc.pp.log1p(adata)                                                                  # :92
    requested_n_pcs = 40                                                                # :107
    max_possible_pcs = min(requested_n_pcs, adata.n_obs - 1, adata.n_vars)              # :110
    sc.tl.pca(adata, svd_solver="arpack", n_comps=max_possible_pcs, random_state=42)    # :112 (+ seed)
    actual_pcs = adata.obsm["X_pca"].shape[1]                                           # :115
    n_pcs_used = min(requested_n_pcs, actual_pcs)                                       # :116
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=n_pcs_used, random_state=42)           # :128 (+ seed)
    sc.tl.umap(adata, random_state=42)                                                  # :131 (+ seed)
    sc.tl.leiden(adata, flavor="igraph", n_iterations=2, random_state=42)               # :134 (+ seed)
    check("metacell X + clusters = old RNAMetacellsDimRed.py (+ seed 42)",
          np.allclose(dense(mr.X), dense(adata.X), atol=1e-6)
          and (mr.obs["seacells_leiden"].astype(str).values == adata.obs["leiden"].astype(str).values).all(),
          f"{mr.obs['seacells_leiden'].nunique()} clusters, {mr.n_obs} metacells")
    cm = pd.read_csv(os.path.join(mcd, f"{s}.cell_to_metacell.tsv"), sep="\t", dtype=str)
    lk = mr.obs["seacells_leiden"].astype(str)
    check("cell_to_metacell.tsv: every cell, its metacell's cluster (barcodemapping.R:56-59, :68-78)",
          list(cm["barcode"]) == list(asg["barcode"]) and (cm["SEACell"].values == asg["SEACell"].values).all()
          and (cm["seacells_leiden"].values == cm["SEACell"].map(lk).values).all() and (cm["Sample_ID"] == s).all())

    # ── ATAC pooling vs the old R loop; join vs multiome_metasobj.R ─────────────────────────────────────────────
    mtx = os.path.join(mcd, "atac", f"{s}.atac_cell_counts.mtx.gz")
    bcs = [x.strip() for x in open(os.path.join(mcd, "atac", f"{s}.atac_cell_barcodes.txt")) if x.strip()]
    with tempfile.TemporaryDirectory() as td:
        m = scipy.io.mmread(mtx)
        scipy.io.mmwrite(os.path.join(td, "counts.mtx"), sp.csr_matrix(m))
        open(os.path.join(td, "atac_cells.txt"), "w").write("\n".join(bcs) + "\n")
        cm.rename(columns={"barcode": "Cell"})[["Cell", "SEACell"]].to_csv(os.path.join(td, "cells.tsv"), sep="\t", index=False)
        subprocess.run(["Rscript", os.path.join(CLEO, "tests/atac/old_pooling_verbatim.R"), os.path.join(td, "counts.mtx"),
                        os.path.join(td, "cells.tsv"), td], check=True, capture_output=True)
        oldmat = pd.read_csv(os.path.join(td, "old_resMat.tsv"), sep="\t", index_col=0)
    ma = sc.read_h5ad(os.path.join(mcd, f"{s}.metacell_atac.h5ad"))
    new = pd.DataFrame(dense(ma.layers["counts"]).T, columns=ma.obs_names)
    same = all(np.array_equal(oldmat[c].values, new[c].values) for c in ma.obs_names if c in oldmat.columns)
    check("metacell ATAC sums = old MetacellingATACmatrices.R loop (verbatim)",
          set(ma.obs_names) <= set(oldmat.columns) and same, f"{ma.n_obs} ATAC metacells, old {oldmat.shape[1]}")
    mu = md.read_h5mu(os.path.join(mcd, f"{s}.metacells.h5mu"))
    keep = [x for x in mr.obs_names if x in set(ma.obs_names)]       # multiome_metasobj.R:78
    check("metacells.h5mu: RNA order, metacells with RNA and ATAC only (multiome_metasobj.R:77-86)",
          list(mu["rna"].obs_names) == keep == list(mu["atac"].obs_names)
          and np.array_equal(dense(mu["rna"].layers["counts"]), dense(mr[keep].layers["counts"]))
          and np.array_equal(dense(mu["atac"].layers["counts"]), dense(ma[keep].layers["counts"])),
          f"{len(keep)} of {mr.n_obs} RNA metacells kept")

print(f"\n{'ALL CHECKS PASSED' if not fails else str(len(fails)) + ' CHECKS FAILED: ' + '; '.join(fails)}")
sys.exit(1 if fails else 0)
