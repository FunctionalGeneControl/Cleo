"""Cell-type selection, SEACells, summing, metacell embedding and the RNA+ATAC join, against the OLD code where it
exists (copied verbatim, file:line in each function). Synthetic data only.

Old selection:   <T2D pipeline>/scripts/preprocessing/scRNA/manually_select_celltypes.py:44-73, :139-140
Old SEACells:    <Skin pipeline>/scripts/metacelling/mcRNA/GenerateRNAMetacells.py:58-91
Old summing:     SEACells 0.3.3 core.py:770-802 (summarize_by_SEACell), called at GenerateRNAMetacells.py:104
Old metacell DR: <Skin pipeline>/scripts/metacelling/mcRNA/RNAMetacellsDimRed.py:91-134
Old join:        <Skin pipeline>/scripts/metacelling/mcATAC/multiome_metasobj.R:77-89, :103-125
"""
import numpy as np
import pandas as pd
import pytest
import scanpy as sc
import scipy.sparse as sp
from conftest import RIBO_BUILTIN

from aggregate_rna import COUNTS_LAYER, check_assignments, sum_by_metacell
from assign_metacells import converged_by_rss, size_checks
from build_multiome import join_metacells
from cleo_rna import clusters_fingerprint
from embed_metacells_rna import barcode_map, check_tables, embed_metacells
from embed_rna import embed
from qc_rna_genes import drop_genes_then_normalise, read_gene_list
from select_celltypes import check_fingerprint, present_markers, read_selection, select


def prepared(counts, n_hvg=200, seed=42):
    a, _ = drop_genes_then_normalise(counts.copy(), read_gene_list(RIBO_BUILTIN))
    embed(a, n_hvg=n_hvg, hvg_flavor="seurat", n_pcs_computed=50, n_pcs_min=10, n_pcs_max=50, kneedle_s=1.0,
          n_pcs_fixed=None, n_neighbors=10, leiden_resolution=1.0, seed=seed)
    return a


@pytest.fixture(scope="module")
def emb():
    from conftest import make_counts

    return prepared(make_counts())


# ── selection ────────────────────────────────────────────────────────────────────────────────────────────────────
def old_select(adata, csv_path, sample_name):
    """manually_select_celltypes.py, verbatim parsing/selection lines (:44-47, :52-61, :67-73, :139-140)."""
    clusters_df = pd.read_csv(csv_path)
    clusters_df.columns = clusters_df.columns.str.strip()
    clusters_df['Sample_ID'] = clusters_df['Sample_ID'].str.strip()
    clusters_df['Select_Clusters'] = clusters_df['Select_Clusters'].astype(str).str.strip()
    sample_row = clusters_df[clusters_df['Sample_ID'] == sample_name]
    raw_clusters = sample_row['Select_Clusters'].values[0]
    selected_clusters = [c.strip() for c in raw_clusters.split(",") if c.strip() != ""]
    available_clusters = adata.obs['leiden'].astype(str).unique().tolist()
    missing_clusters = [c for c in selected_clusters if c not in available_clusters]
    if missing_clusters:
        selected_clusters = [c for c in selected_clusters if c in available_clusters]
    selection_mask = adata.obs['leiden'].astype(str).isin(selected_clusters)
    return adata[selection_mask].copy()


def test_selection_same_cells_as_old(emb, tmp_path):
    fp = clusters_fingerprint(emb.obs_names, emb.obs["leiden"].astype(str))
    csv = tmp_path / "sel.csv"
    csv.write_text(f'Sample_ID,Select_Clusters,Clusters_Fingerprint\nS1," 0, 2 ",{fp}\nS2,1,x\n')
    selected, expected = read_selection(str(csv), "S1")
    assert selected == ["0", "2"] and expected == fp
    check_fingerprint(emb, expected, "S1", str(csv))
    mask = select(emb, selected, "S1")
    old = old_select(emb, str(csv), "S1")
    assert list(emb.obs_names[mask]) == list(old.obs_names)


def test_selection_failures(emb, tmp_path, capsys):
    csv = tmp_path / "sel.csv"
    csv.write_text("Sample_ID,Select_Clusters,Clusters_Fingerprint\nS1,0,abc\nS1,1,abc\nS3,,abc\n")
    for sample in ("S2", "S1", "S3"):  # missing sample, twice, no clusters -> E207
        with pytest.raises(SystemExit):
            read_selection(str(csv), sample)
    with pytest.raises(SystemExit):  # cluster that does not exist -> E208 (old code only warned, :70-73)
        select(emb, ["0", "999"], "S1")
    with pytest.raises(SystemExit):  # embedding changed -> E212
        check_fingerprint(emb, "000000000000", "S1", str(csv))
    old_fmt = tmp_path / "old.csv"
    old_fmt.write_text("Sample_ID,Select_Clusters\nS1,0\n")
    with pytest.raises(SystemExit):  # old two-column file: fingerprint required -> E207
        read_selection(str(old_fmt), "S1")
    err = capsys.readouterr().err
    assert err.count("CLEO-E207") == 4 and "CLEO-E208" in err and "CLEO-E212" in err


def test_fingerprint_properties(emb):
    lab = emb.obs["leiden"].astype(str)
    fp = clusters_fingerprint(emb.obs_names, lab)
    assert len(fp) == 12
    order = np.random.default_rng(0).permutation(emb.n_obs)
    assert clusters_fingerprint(emb.obs_names[order], lab.values[order]) == fp  # row order does not matter
    swapped = lab.replace({"0": "1", "1": "0"})
    assert clusters_fingerprint(emb.obs_names, swapped) != fp  # renumbered clusters are caught


def test_missing_marker_warns_and_skips(emb, capsys):
    assert present_markers(emb, ["INS", "NOTAGENE", "GCG"], "S1") == ["INS", "GCG"]
    assert "CLEO-W209" in capsys.readouterr().err


def test_reembed_keeps_preselection_clusters(emb):
    """re-embedding the selected cells recomputes HVGs/PCA/Leiden on them only; the clusters the
    selection was made on stay available (embed_rna.py main() copies them to obs['leiden_preselection'])."""
    sel = emb[select(emb, ["0"], "S1")].copy()
    sel.obs["leiden_preselection"] = sel.obs["leiden"].astype(str).values
    del sel.obs["leiden"]
    f = embed(sel, n_hvg=200, hvg_flavor="seurat", n_pcs_computed=50, n_pcs_min=10, n_pcs_max=50, kneedle_s=1.0,
              n_pcs_fixed=None, n_neighbors=10, leiden_resolution=1.0, seed=42)
    assert (sel.obs["leiden_preselection"] == "0").all() and f["cells"] == sel.n_obs
    assert not np.allclose(sel.obsm["X_pca"][:, :2], emb[sel.obs_names].obsm["X_pca"][:, :2])


# ── summing (vs SEACells' own function, verbatim) ────────────────────────────────────────────────────────────────
def seacells_summarize_verbatim(ad, SEACells_label="SEACell", summarize_layer="raw"):
    """SEACells 0.3.3 core.py:770-802; tqdm, purity and docstring removed."""
    from scipy.sparse import csr_matrix

    metacells = ad.obs[SEACells_label].unique()
    summ_matrix = pd.DataFrame(0.0, index=metacells, columns=ad.var_names)
    for m in summ_matrix.index:
        cells = ad.obs_names[ad.obs[SEACells_label] == m]
        if summarize_layer == 'X':
            summ_matrix.loc[m, :] = np.ravel(ad[cells, :].X.sum(axis=0))
        elif summarize_layer == 'raw' and ad.raw != None:  # noqa: E711
            summ_matrix.loc[m, :] = np.ravel(ad[cells, :].raw.X.sum(axis=0))
        else:
            summ_matrix.loc[m, :] = np.ravel(ad[cells, :].layers[summarize_layer].sum(axis=0))
    meta_ad = sc.AnnData(csr_matrix(summ_matrix), dtype=csr_matrix(summ_matrix).dtype)
    meta_ad.obs_names, meta_ad.var_names = summ_matrix.index.astype(str), ad.var_names
    meta_ad.layers['raw'] = csr_matrix(summ_matrix)
    return meta_ad


def assigned(c, n_mc=25, seed=1):
    a = c.copy()
    a.layers[COUNTS_LAYER] = a.X.copy()
    rng = np.random.default_rng(seed)
    a.obs["SEACell"] = [f"SEACell-{i}" for i in rng.integers(0, n_mc, a.n_obs)]
    return a


def test_sum_equals_seacells_summarize(counts, capsys):
    a = assigned(counts)
    old = seacells_summarize_verbatim(a, summarize_layer=COUNTS_LAYER)  # Skin :104 summarize_layer='counts'
    new = sum_by_metacell(a, a.obs["SEACell"].values)
    assert list(new.obs_names) == list(old.obs_names)
    np.testing.assert_array_equal(new.layers[COUNTS_LAYER].toarray(), old.layers["raw"].toarray())
    old_n = a.obs["SEACell"].value_counts().loc[new.obs_names].to_numpy()  # RNAMetacellsDimRed.py:48-52
    np.testing.assert_array_equal(new.obs["n_cells"].to_numpy(), old_n)
    tab = pd.DataFrame({"barcode": a.obs_names, "SEACell": a.obs["SEACell"].values})
    check_assignments(a, tab, "S1")
    with pytest.raises(SystemExit):
        check_assignments(a, tab.iloc[1:], "S1")
    assert "CLEO-E303" in capsys.readouterr().err


# ── SEACells ─────────────────────────────────────────────────────────────────────────────────────────────────────
def old_generate_rna_metacells(adata, n=20):
    """GenerateRNAMetacells.py:58-91 verbatim SEACells calls (plots/prints removed; n_SEACells 20 for synthetic data)."""
    import SEACells

    model = SEACells.core.SEACells(adata,
                                   build_kernel_on='X_pca',
                                   n_SEACells=n,
                                   n_waypoint_eigs=10,
                                   convergence_epsilon=1e-5)
    model.construct_kernel_matrix()
    model.initialize_archetypes()
    model.fit(min_iter=10, max_iter=100)
    for _ in range(5):
        model.step()
    return adata.obs["SEACell"].astype(str).copy()


def test_seacells_equals_old_with_same_pcs_and_seed(emb):
    """Kernel on ALL PCs (as old) + np.random.seed(42): the port's fit gives the old labels exactly."""
    pytest.importorskip("SEACells")
    from assign_metacells import fit_seacells

    a = emb.copy()
    a.obsm["X_pca_elbow"] = a.obsm["X_pca"].copy()
    old = a.copy()
    np.random.seed(42)
    old_lab = old_generate_rna_metacells(old)
    new = a.copy()
    fit_seacells(new, 20, 10, 15, 1e-5, 10, 100, 5, 42)
    assert (new.obs["SEACell"].astype(str).values == old_lab.values).all()


def test_seacells_reproducible_and_not_converged_fails(emb, capsys):
    pytest.importorskip("SEACells")
    from assign_metacells import fit_seacells

    a1, a2 = emb.copy(), emb.copy()
    m1, *_ = fit_seacells(a1, 20, 10, 15, 1e-5, 10, 100, 5, 42)
    m2, *_ = fit_seacells(a2, 20, 10, 15, 1e-5, 10, 100, 5, 42)
    assert (a1.obs["SEACell"].values == a2.obs["SEACell"].values).all()
    np.testing.assert_allclose(m1.RSS_iters, m2.RSS_iters)
    with pytest.raises(SystemExit):
        fit_seacells(emb.copy(), 20, 10, 15, 1e-5, 1, 1, 5, 42)
    assert "CLEO-E302" in capsys.readouterr().err


def test_convergence_recheck_and_size_warning(capsys):
    thr = 1e-5 * 100.0
    assert converged_by_rss([100.0, 50.0, 49.9999], thr) == (True, 2)
    assert converged_by_rss([100.0, 50.0, 40.0, 35.0], thr) == (False, None)
    labels = ["A"] * 50 + ["B"] * 50 + [f"S{i}" for i in range(4)]  # 4 of 6 metacells hold 1 cell
    size_checks(labels, 6, "S1")
    assert "CLEO-W301" in capsys.readouterr().err
    size_checks(["A"] * 50 + [f"S{i}" for i in range(1)] + [f"M{i}" for i in range(19) for _ in range(3)], 21, "S1")
    assert "CLEO-W301" not in capsys.readouterr().err  # 1 of 21 = 4.8 % < 5 %


# ── metacell embedding (vs old, verbatim) ────────────────────────────────────────────────────────────────────────
def test_metacell_embedding_equals_old_seed0(counts):
    a = assigned(counts, n_mc=60, seed=3)
    mc = sum_by_metacell(a, a.obs["SEACell"].values)
    old = mc.copy()
    old.X = old.layers[COUNTS_LAYER].copy()
    sc.pp.normalize_total(old, target_sum=1e4)                                  # :91
    sc.pp.log1p(old)                                                            # :92
    max_possible_pcs = min(40, old.n_obs - 1, old.n_vars)                       # :110
    sc.tl.pca(old, svd_solver="arpack", n_comps=max_possible_pcs)               # :112
    n_pcs_used = min(40, old.obsm["X_pca"].shape[1])                            # :115-116
    sc.pp.neighbors(old, n_neighbors=10, n_pcs=n_pcs_used)                      # :128
    sc.tl.umap(old)                                                             # :131
    sc.tl.leiden(old, flavor="igraph", n_iterations=2)                          # :134
    new = mc.copy()
    new.X = new.layers[COUNTS_LAYER].copy()
    embed_metacells(new, 40, 10, 1.0, 0)
    assert (new.obs["seacells_leiden"].values == old.obs["leiden"].values).all()
    np.testing.assert_allclose(new.obsm["X_umap"], old.obsm["X_umap"], atol=1e-4)


def test_cell_map_and_checks(counts, capsys):
    a = assigned(counts, n_mc=40)
    mc = sum_by_metacell(a, a.obs["SEACell"].values)
    mc.X = mc.layers[COUNTS_LAYER].copy()
    tab = pd.DataFrame({"barcode": a.obs_names, "Sample_ID": "S1", "SEACell": a.obs["SEACell"].values})
    check_tables(tab, mc, "S1")
    assert embed_metacells(mc, 40, 10, 1.0, 42) == min(40, mc.n_obs - 1)
    bm = barcode_map(tab, mc, "S1")
    assert list(bm.columns) == ["barcode", "Sample_ID", "SEACell", "seacells_leiden"]
    assert len(bm) == a.n_obs and (bm.groupby("SEACell")["seacells_leiden"].nunique() == 1).all()
    bad = tab.copy()
    bad.loc[0, "SEACell"] = "SEACell-999"
    with pytest.raises(SystemExit):
        check_tables(bad, mc, "S1")
    assert "CLEO-E303" in capsys.readouterr().err


# ── RNA + ATAC join (mc_build_multiome) vs old multiome_metasobj.R ───────────────────────────────────────────────
def test_join_drops_metacells_without_atac(counts, capsys):
    import anndata as ad

    a = assigned(counts, n_mc=10)
    rna = sum_by_metacell(a, a.obs["SEACell"].values)
    keep = [m for i, m in enumerate(rna.obs_names) if i % 3]           # ATAC side lost every 3rd metacell (W320)
    order = list(reversed(keep))                                        # ATAC in another order
    X = sp.csr_matrix(np.random.default_rng(0).poisson(2.0, size=(len(order), 30)).astype(float))
    atac = ad.AnnData(X=X.copy(), obs=pd.DataFrame(index=order), var=pd.DataFrame(index=[f"p{i}" for i in range(30)]))
    atac.layers[COUNTS_LAYER] = X
    r, at, dropped = join_metacells(rna, atac, "S1")
    old_keep = [m for m in rna.obs_names if m in set(atac.obs_names)]  # multiome_metasobj.R:78 (Seurat order)
    assert list(r.obs_names) == old_keep == list(at.obs_names)
    assert dropped == [m for m in rna.obs_names if m not in set(keep)]
    np.testing.assert_array_equal(at.layers[COUNTS_LAYER].toarray(), atac[old_keep].layers[COUNTS_LAYER].toarray())
    extra = atac.copy()
    extra.obs_names = [*order[:-1], "SEACell-999"]
    with pytest.raises(SystemExit):
        join_metacells(rna, extra, "S1")
    zero = atac.copy()
    zero.layers[COUNTS_LAYER] = sp.csr_matrix(zero.layers[COUNTS_LAYER].shape)
    with pytest.raises(SystemExit):
        join_metacells(rna, zero, "S1")
    assert capsys.readouterr().err.count("CLEO-E303") == 2
