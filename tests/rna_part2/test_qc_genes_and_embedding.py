"""RNA QC part 2 and the single-cell embedding, checked against the OLD code copied verbatim.

Old T2D part 2: <T2D pipeline>/scripts/preprocessing/scRNA/RNA_QC_part2.py:32, :35, :54-55, :62-63
Old MONO part 2: <Monocytes V2 pipeline>/scripts/preprocessing/scRNA/RNA_QC_part2.py:32, :38-39, :52-53
Old embedding:   <T2D pipeline>/scripts/preprocessing/scRNA/RNA_DimRed.py:70, :73, :76, :80
"""
import numpy as np
import pandas as pd
import pytest
import scanpy as sc
import scipy.sparse as sp
from conftest import RIBO_BUILTIN, make_counts

from cleo_rna import read_lines
from embed_rna import KERNEL_KEY, choose_n_pcs, embed
from qc_rna_genes import COUNTS_LAYER, drop_genes_then_normalise, keep_listed_cells, read_gene_list, recompute_qc_metrics


def dense(x):
    return x.toarray() if sp.issparse(x) else np.asarray(x)


# ── old code, verbatim (prints removed) ──────────────────────────────────────────────────────────────────────────
def old_t2d_part2(adata):
    adata.layers["raw"] = adata.X.copy()                     # :32
    bdata = adata.copy()                                     # :35
    sc.pp.normalize_total(adata, target_sum=1e4)             # :40  (side copy, all genes)
    sc.pp.log1p(adata)                                       # :41
    bdata = bdata[:, ~bdata.var["mt"]].copy()                # :54
    bdata = bdata[:, ~bdata.var["ribo"]].copy()              # :55
    sc.pp.normalize_total(bdata, target_sum=1e4)             # :62
    sc.pp.log1p(bdata)                                       # :63
    return adata, bdata


def old_mono_part2(adata):
    adata.layers["raw"] = adata.X.copy()                     # :32
    sc.pp.normalize_total(adata, target_sum=1e4)             # :38
    sc.pp.log1p(adata)                                       # :39
    adata = adata[:, ~adata.var["mt"]].copy()                # :52
    adata = adata[:, ~adata.var["ribo"]].copy()              # :53
    return adata


def old_t2d_dimred(adata):
    sc.tl.pca(adata, svd_solver='arpack')                    # :70
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=40)         # :73
    sc.tl.umap(adata)                                        # :76
    sc.tl.leiden(adata, resolution=1, flavor="igraph", n_iterations=2, directed=False)  # :80 (config resolution 1)
    return adata


# ── RNA QC part 2 ────────────────────────────────────────────────────────────────────────────────────────────────
def test_same_as_old_t2d_when_list_equals_old_prefix(counts):
    """Given the genes the old prefix flagged as the 'list', the port equals old T2D exactly (atol 0)."""
    prefix_genes = counts.var_names[counts.var["ribo"]].tolist()
    _, old = old_t2d_part2(counts.copy())
    new, m = drop_genes_then_normalise(counts.copy(), prefix_genes)
    assert list(new.var_names) == list(old.var_names) and list(new.obs_names) == list(old.obs_names)
    np.testing.assert_allclose(dense(new.X), dense(old.X), rtol=0, atol=0)
    np.testing.assert_array_equal(dense(new.layers[COUNTS_LAYER]), dense(old.layers["raw"]))
    assert m["n_mito_genes_removed"] == 3 and m["n_ribo_genes_removed"] == len(prefix_genes)


def test_builtin_list_vs_prefix(counts):
    """the shipped list = KEGG_RIBOSOME (MSigDB, 88 symbols) plus RPS14, which KEGG_RIBOSOME lacks.
    It keeps the kinases RPS6KA1 / RPS6KB1 (the old prefix removed them) and removes RPS14; RPL22L1 IS in KEGG_RIBOSOME,
    so it is removed (as by the old prefix)."""
    ribo = read_gene_list(RIBO_BUILTIN)
    assert len(ribo) == 89 and len(set(ribo)) == 89 and "RPS14" in ribo and "RPL22L1" in ribo and "MRPL13" in ribo
    assert ribo == sorted(ribo)                                   # file kept alphabetical
    head = open(RIBO_BUILTIN).read()
    assert "KEGG_RIBOSOME (MSigDB) plus RPS14 (RPS14 added; not in KEGG_RIBOSOME)" in head
    new, m = drop_genes_then_normalise(counts.copy(), ribo)
    for g in ("RPS6KA1", "RPS6KB1"):
        assert g in new.var_names
    for g in ("RPS3", "RPS27A", "RPL10", "RPL41", "RPLP0", "RPL22L1", "RPS14", "MT-CO1"):
        assert g not in new.var_names
    assert m["n_ribo_genes_removed"] == 7
    np.testing.assert_allclose(np.expm1(dense(new.X)).sum(1), 1e4, rtol=1e-5)  # T2D order: kept genes only


def test_mono_order_differs(counts):
    """The MONO/Skin order (normalise, then drop) gives other values; the port follows T2D."""
    prefix_genes = counts.var_names[counts.var["ribo"]].tolist()
    mono = old_mono_part2(counts.copy())
    new, _ = drop_genes_then_normalise(counts.copy(), prefix_genes)
    assert list(mono.var_names) == list(new.var_names)
    assert not np.allclose(dense(mono.X), dense(new.X))


def test_gene_list_reading(tmp_path):
    with pytest.raises(SystemExit):
        read_gene_list(str(tmp_path / "nope.txt"))
    p = tmp_path / "empty.txt"
    p.write_text("# only a comment\n\n")
    with pytest.raises(SystemExit):
        read_gene_list(str(p))
    p.write_text("RPS3\n# c\nRPL10\nRPS3\n")
    assert read_gene_list(str(p)) == ["RPS3", "RPL10"]


def test_rna_cells_filter(counts, capsys):
    """keep only listed cells; a listed cell that is not a singlet stops the run (E205)."""
    keep = list(counts.obs_names[::3])
    a = keep_listed_cells(counts, keep, "S1")
    assert list(a.obs_names) == [b for b in counts.obs_names if b in set(keep)]
    with pytest.raises(SystemExit):
        keep_listed_cells(counts, keep + ["NOT_A_CELL-1"], "S1")
    assert "CLEO-E205" in capsys.readouterr().err


def test_qc_metrics_recomputed_with_qc1_prefix(counts):
    """metrics recomputed on the kept genes; part-1 values kept as qc1_*; prefix flag renamed."""
    a = counts.copy()
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt", "ribo"], inplace=True, log1p=True)  # as part 1
    a.obs["n_genes"] = a.obs["n_genes_by_counts"]
    old_total = a.obs["total_counts"].to_numpy().copy()
    new, _ = drop_genes_then_normalise(a, read_gene_list(RIBO_BUILTIN))
    recompute_qc_metrics(new)
    np.testing.assert_allclose(new.obs["qc1_total_counts"], old_total)
    np.testing.assert_allclose(new.obs["total_counts"], dense(new.layers[COUNTS_LAYER]).sum(1), rtol=1e-6)
    assert (new.obs["total_counts"] <= new.obs["qc1_total_counts"]).all()
    assert (new.obs["total_counts"] < new.obs["qc1_total_counts"]).mean() > 0.9  # mito/ribo counts left out
    for c in ("qc1_pct_counts_mt", "qc1_pct_counts_ribo", "qc1_n_genes", "qc1_n_genes_by_counts"):
        assert c in new.obs.columns
    assert "pct_counts_mt" not in new.obs.columns and "ribo" not in new.var.columns
    assert "qc1_ribo_prefix" in new.var.columns


# ── elbow ────────────────────────────────────────────────────────────────────────────────────────────────────────
def curve(knee, n=50, steep=0.08, flat=0.002):
    x = np.arange(1, n + 1)
    y = np.where(x <= knee, steep * (knee - x) / knee + flat * (n - knee) / n + flat, flat * (n - x) / n + flat)
    return y / y.sum()


@pytest.mark.parametrize("knee", [15, 20, 30])
def test_kneedle_finds_planted_knee(knee):
    k, raw = choose_n_pcs(curve(knee), 10, 50)
    assert abs(raw - knee) <= 1 and k == raw


def test_clamp_fixed_and_no_elbow(capsys):
    k, raw = choose_n_pcs(curve(5), 10, 50)
    assert raw <= 6 and k == 10
    k, raw = choose_n_pcs(curve(40), 10, 30)
    assert raw >= 39 and k == 30
    assert choose_n_pcs(curve(20), 10, 50, fixed=40) == (40, None)
    with pytest.raises(SystemExit):
        choose_n_pcs(curve(20), 10, 50, fixed=60)
    with pytest.raises(SystemExit):
        choose_n_pcs(np.linspace(0.05, 0.01, 50), 10, 50)
    assert capsys.readouterr().err.count("CLEO-E210") == 2


# ── embedding ────────────────────────────────────────────────────────────────────────────────────────────────────
def normalised(c):
    return drop_genes_then_normalise(c.copy(), read_gene_list(RIBO_BUILTIN))[0]


def test_embedding_equals_old_with_old_settings(counts, monkeypatch):
    """Old settings (all genes as 'HVGs', 40 PCs for the graph, seed 0 = scanpy's default) -> exactly the old PCA,
    Leiden and UMAP. So the only differences are the decided ones (HVGs, elbow, seed 42)."""
    a = normalised(counts)
    old = old_t2d_dimred(a.copy())

    def all_hv(ad, **kw):
        ad.var["highly_variable"] = True

    monkeypatch.setattr(sc.pp, "highly_variable_genes", all_hv)
    new = a.copy()
    embed(new, n_hvg=0, hvg_flavor="seurat", n_pcs_computed=50, n_pcs_min=10, n_pcs_max=50, kneedle_s=1.0,
          n_pcs_fixed=40, n_neighbors=10, leiden_resolution=1.0, seed=0)
    np.testing.assert_allclose(np.abs(new.obsm["X_pca"]), np.abs(old.obsm["X_pca"]), rtol=1e-4, atol=1e-4)
    assert (new.obs["leiden"].values == old.obs["leiden"].values).all()
    np.testing.assert_allclose(new.obsm["X_umap"], old.obsm["X_umap"], atol=1e-4)


def run_embed(c, seed=42):
    a = normalised(c)
    f = embed(a, n_hvg=200, hvg_flavor="seurat", n_pcs_computed=50, n_pcs_min=10, n_pcs_max=50, kneedle_s=1.0,
              n_pcs_fixed=None, n_neighbors=10, leiden_resolution=1.0, seed=seed)
    return a, f


def test_embedding_reproducible_and_kernel_key(counts):
    a1, f1 = run_embed(counts)
    a2, f2 = run_embed(counts)
    assert f1 == f2 and (a1.obs["leiden"].values == a2.obs["leiden"].values).all()
    np.testing.assert_array_equal(a1.obsm["X_umap"], a2.obsm["X_umap"])
    assert a1.obsm[KERNEL_KEY].shape == (a1.n_obs, f1["n_pcs_used"])
    np.testing.assert_array_equal(a1.obsm[KERNEL_KEY], a1.obsm["X_pca"][:, :f1["n_pcs_used"]])
    assert int(a1.var["highly_variable"].sum()) == 200 and 10 <= f1["n_pcs_used"] <= 50
    assert a1.uns["cleo_embedding"]["seed"] == 42


def test_seed_changes_the_umap(counts):
    a42, _ = run_embed(counts, 42)
    a0, _ = run_embed(counts, 0)
    assert not np.allclose(a42.obsm["X_umap"], a0.obsm["X_umap"])


def test_too_small_sample_fails(capsys):
    tiny = make_counts(n_cells=8, n_genes=60)
    a = normalised(tiny)
    with pytest.raises(SystemExit):
        embed(a, n_hvg=50, hvg_flavor="seurat", n_pcs_computed=50, n_pcs_min=10, n_pcs_max=50, kneedle_s=1.0,
              n_pcs_fixed=None, n_neighbors=5, leiden_resolution=1.0, seed=42)
    assert "CLEO-E210" in capsys.readouterr().err
