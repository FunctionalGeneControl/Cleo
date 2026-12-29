"""workflow/scripts/00_inputs/h5mu_qc_entry.py: every fail-hard check (coded errors), the GRETA peak-name reading,
and the per-sample outputs checked against values recomputed here independently from the synthetic object."""
import gzip
import os

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
import pytest
import scipy.io
import scipy.sparse as sp

from conftest import PARAMS, REPO, SM

import make_synthetic_h5mu_qc as mk  # noqa: E402

import aggregate_atac as agg  # noqa: E402  (the real module 02 summing code)
import h5mu_qc_entry as h5q  # noqa: E402


def expect_code(capsys, code, fn, *a, **k):
    with pytest.raises(SystemExit):
        fn(*a, **k)
    err = capsys.readouterr().err
    assert f"[CLEO-{code}]" in err, err
    return err


# ── peak names ──────────────────────────────────────────────────────────────────────────────────────────────────────
def test_greta_peak_names_read_as_in_the_skin_reproduction():
    df = h5q.parse_peaks(["chr1-9930-10430", "chrX_100_600", "chr10:5-505", "chrUn_KI270742v1-10-60"])
    assert df.to_dict("list") == {"name": ["chr1-9930-10430", "chrX_100_600", "chr10:5-505", "chrUn_KI270742v1-10-60"],
                                  "chr": ["chr1", "chrX", "chr10", "chrUn_KI270742v1"],
                                  "start0": [9930, 100, 5, 10], "end": [10430, 600, 505, 60]}  # start = the number


@pytest.mark.parametrize("bad", ["1-100-200", "chr1-200-100", "chr1-100-100", "chr1-10", "chr1-a-b", "peak_1", "chr1-1.5-20"])
def test_unreadable_peak_names_fail_E118(capsys, bad):
    expect_code(capsys, "E118", h5q.parse_peaks, ["chr1-1-501", bad])


def test_duplicated_peaks_fail_E118(capsys):
    expect_code(capsys, "E118", h5q.parse_peaks, ["chr1-1-501", "chr1-1-501"])
    expect_code(capsys, "E118", h5q.parse_peaks, ["chr1-1-501", "chr1_1_501"])   # same region, two names


def test_sorted_bed_is_chr_text_order_then_start():
    df = h5q.parse_peaks(["chr2-5-10", "chr10-1-9", "chr1-300-400", "chr1-20-30"])
    assert h5q.sorted_bed(df)["name"].tolist() == ["chr1-20-30", "chr1-300-400", "chr10-1-9", "chr2-5-10"]


# ── samples ─────────────────────────────────────────────────────────────────────────────────────────────────────────
def _vals(v):
    return pd.Series(v, index=[f"c{i}" for i in range(len(v))])


def test_sample_map_ok_and_identity():
    ids = h5q.map_samples(_vals(["S1", "S2", "S1"]), {"S1": "KerS1", "S2": "KerS2"}, ["KerS1", "KerS2"])
    assert ids.tolist() == ["KerS1", "KerS2", "KerS1"]
    assert h5q.map_samples(_vals(["A", "B"]), None, ["A", "B"]).tolist() == ["A", "B"]


@pytest.mark.parametrize("vals,smap,meta,what", [
    (["S1", "S2", "S3"], {"S1": "KerS1", "S2": "KerS2"}, ["KerS1", "KerS2"], "not in inputs.h5mu_qc.sample_map"),
    (["S1"], {"S1": "KerS1", "S2": "KerS2"}, ["KerS1", "KerS2"], "has no cells with that value"),
    (["S1", "S2"], {"S1": "KerS1", "S2": "KerS9"}, ["KerS1", "KerS2"], "are not in the metadata"),
    (["S1", "S2"], {"S1": "KerS1", "S2": "KerS2"}, ["KerS1", "KerS2", "KerS3"], "have no cells in the object"),
    (["S1", "S2"], {"S1": "KerS1", "S2": "KerS1"}, ["KerS1"], "map to the same Sample_ID"),
    (["A", "B"], None, ["A"], "are not in the metadata"),
])
def test_sample_mismatch_fails_E117(capsys, vals, smap, meta, what):
    err = expect_code(capsys, "E117", h5q.map_samples, _vals(vals), smap, meta)
    assert what in err


def test_sample_column_missing_or_empty_fails_E116(capsys, synth_mdata):
    m = synth_mdata
    expect_code(capsys, "E116", h5q.sample_values, m, m.mod["rna"], "donor")
    m2 = m.copy()
    m2.obs["batch"] = m2.obs["batch"].astype(object)
    m2.obs.iloc[3, m2.obs.columns.get_loc("batch")] = np.nan
    expect_code(capsys, "E116", h5q.sample_values, m2, m2.mod["rna"], "batch")


def test_sample_column_from_rna_obs_when_not_global(synth_mdata):
    m = synth_mdata.copy()
    rna = m.mod["rna"]
    rna.obs["sample_x"] = np.where(rna.obs_names.str.startswith("S1_"), "S1", "S2")
    if "sample_x" in m.obs.columns:          # mudata may copy mod columns into the global obs (prefixed or not)
        m.obs = m.obs.drop(columns="sample_x")
    vals, where = h5q.sample_values(m, rna, "sample_x")
    assert where == "rna obs" and set(vals) == {"S1", "S2"}
    assert (vals[rna.obs_names.str.startswith("S1_")] == "S1").all()


# ── cells and counts ────────────────────────────────────────────────────────────────────────────────────────────────
def _ad(cells, X=None):
    X = sp.csr_matrix(np.ones((len(cells), 2))) if X is None else X
    return ad.AnnData(X=X, obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=["f1", "f2"]))


def test_cells_must_match_E115(capsys):
    expect_code(capsys, "E115", h5q.check_cells, _ad(["a", "b", "c"]), _ad(["a", "b", "d"]))
    r = _ad(["a", "b", "c"])
    a = _ad(["a", "b", "c"])
    a.obs_names = pd.Index(["a", "a", "c"])
    expect_code(capsys, "E115", h5q.check_cells, r, a)
    assert h5q.check_cells(_ad(["a", "b", "c"]), _ad(["c", "a", "b"])).tolist() == [1, 2, 0]


@pytest.mark.parametrize("vals", [[1.0, 2.5], [1.0, -1.0], [1.0, np.nan], [1.0, np.inf]])
def test_counts_must_be_whole_non_negative_E112(capsys, vals):
    a = _ad(["a"], sp.csr_matrix(np.array([vals])))
    a.layers["counts"] = a.X.copy()
    expect_code(capsys, "E112", h5q.counts_csr, a, "counts", "test")


def test_counts_layer_missing_E111_and_dense_accepted(capsys):
    a = _ad(["a", "b"], sp.csr_matrix(np.array([[1.0, 0], [0, 2.0]])))
    expect_code(capsys, "E111", h5q.counts_csr, a, "counts", "test")
    a.layers["counts"] = np.array([[1, 0], [0, 2]], dtype=np.int32)          # dense integers are fine
    X = h5q.counts_csr(a, "counts", "test")
    assert sp.isspmatrix_csr(X) and X.toarray().tolist() == [[1, 0], [0, 2]]


def test_duplicated_gene_names_E118(capsys):
    a = _ad(["a"])
    a.var_names = pd.Index(["G", "G"])
    expect_code(capsys, "E118", h5q.check_genes, a)


# ── whole steps on the synthetic object ─────────────────────────────────────────────────────────────────────────────
RIBO_FILE = os.path.join(REPO, "workflow", "resources", "ribosomal_genes_KEGG_RIBOSOME.txt")
REMOVED = ["MT-CO1", "MT-ND1", "MT-ATP6", "RPS3", "RPL10", "RPL41", "RPS14"]


def run_step(step, tmp, h5mu, sample=None, peaks_tsv=None, params=None):
    p = dict(PARAMS, step=step, **(params or {}))
    if step == "check":
        out = {k: str(tmp / f) for k, f in (("check", "check.tsv"), ("samples", "samples.tsv"),
                                            ("peaks_bed", "peaks.bed"), ("peaks_tsv", "peaks.tsv"))}
        sm = SM("input_check_h5mu_qc", {"h5mu": h5mu}, out, p, str(tmp / "check.log"))
    else:
        out = {"rna": str(tmp / f"{sample}.h5mu_qc_cells.h5ad"), "mtx": str(tmp / f"{sample}.atac_cell_counts.mtx.gz"),
               "barcodes": str(tmp / f"{sample}.atac_cell_barcodes.txt")}
        sm = SM("prep_split_h5mu_qc", {"h5mu": h5mu, "check": str(tmp / "check.tsv"), "peaks_tsv": peaks_tsv,
                                       "ribo_list": RIBO_FILE}, out, dict(p, mito_prefix="MT-"),
                str(tmp / f"split_{sample}.log"), {"sample": sample})
    h5q.main(sm)
    return out


def test_check_and_split_end_to_end(tmp_path, synth_file):
    import sys as _sys
    so, se = _sys.stdout, _sys.stderr
    try:
        chk = run_step("check", tmp_path, synth_file)
        outs = {s: run_step("split", tmp_path, synth_file, s, chk["peaks_tsv"]) for s in ("KerS1", "KerS2")}
    finally:
        _sys.stdout, _sys.stderr = so, se
    m = md.read_h5mu(synth_file)
    rna, atac = m.mod["rna"], m.mod["atac"]
    tab = pd.read_csv(chk["check"], sep="\t")
    assert set(tab["result"]) <= {"PASS", "INFO"} and (tab["result"] == "PASS").sum() == 8
    smp = pd.read_csv(chk["samples"], sep="\t")
    assert smp.to_dict("list") == {"Sample_ID": ["KerS1", "KerS2"], "value": ["S1", "S2"], "n_cells": [120, 120]}
    # peaks.tsv = object order; BED = reading, sorted, names unchanged
    pt = pd.read_csv(chk["peaks_tsv"], sep="\t")
    assert pt["name"].tolist() == list(atac.var_names)
    bed = pd.read_csv(chk["peaks_bed"], sep="\t", header=None, names=["chr", "s", "e", "name"])
    assert len(bed) == atac.n_vars and set(bed["name"]) == set(atac.var_names)
    for _, r in bed.iterrows():
        c, s, e = r["name"].split("-")
        assert (r["chr"], r["s"], r["e"]) == (c, int(s), int(e))
    assert bed.equals(bed.sort_values(["chr", "s", "e"], kind="mergesort").reset_index(drop=True))
    seen = []
    for s, o in outs.items():
        val = {"KerS1": "S1", "KerS2": "S2"}[s]
        cells = list(m.obs_names[m.obs["batch"].astype(str) == val])
        a = ad.read_h5ad(o["rna"])
        kept = [g for g in rna.var_names if g not in REMOVED]               # raw route gene QC: mito + ribo list out
        assert sorted(a.obs_names) == sorted(cells) and list(a.var_names) == kept
        assert len(rna.var_names) - len(kept) == mk.N_MITO + mk.N_RIBO == 7
        assert "RPS6KA1" in a.var_names and "TP63" in a.var_names           # list, not the RPS prefix
        ref = rna[a.obs_names][:, kept].layers["counts"]
        ref = ref.toarray() if sp.issparse(ref) else ref
        C = a.layers["counts"].toarray()
        assert np.array_equal(C, ref)
        cp10k = C / C.sum(axis=1, keepdims=True) * 1e4      # independent CP10k + log1p, over the KEPT genes only
        assert np.allclose(a.X.toarray() if sp.issparse(a.X) else a.X, np.log1p(cp10k), atol=1e-5)
        log = open(tmp_path / f"split_{s}.log").read()
        n0 = len(rna.var_names)
        assert f"{s}: genes before / mito removed / ribosomal removed / after: {n0} / 3 / 4 / {n0 - 7}" in log, log
        assert a.uns["cleo_h5mu_qc"]["n_mito_genes_removed"] == 3 and a.uns["cleo_h5mu_qc"]["n_ribo_genes_removed"] == 4
        bcs = [x.strip() for x in open(o["barcodes"]) if x.strip()]
        assert bcs == list(a.obs_names)
        with gzip.open(o["mtx"]) as fh:
            M = scipy.io.mmread(fh)
        assert M.shape == (atac.n_vars, len(bcs))           # peaks x cells (count_peaks.R layout)
        X, b2, pk = agg.read_counts(o["mtx"], o["barcodes"], chk["peaks_tsv"])   # the REAL module 02 reader
        aref = atac[bcs].layers["counts"]
        aref = aref.toarray() if sp.issparse(aref) else aref
        assert b2 == bcs and np.array_equal(X.toarray(), aref) and pk["name"].tolist() == list(atac.var_names)
        seen += bcs
    assert sorted(seen) == sorted(m.obs_names)               # every cell once, none dropped


def test_split_sums_with_the_module02_code_equal_a_direct_sum(tmp_path, synth_file):
    import sys as _sys
    so, se = _sys.stdout, _sys.stderr
    try:
        chk = run_step("check", tmp_path, synth_file)
        o = run_step("split", tmp_path, synth_file, "KerS2", chk["peaks_tsv"])
    finally:
        _sys.stdout, _sys.stderr = so, se
    X, bcs, peaks = agg.read_counts(o["mtx"], o["barcodes"], chk["peaks_tsv"])
    rng = np.random.default_rng(1)
    cm = pd.DataFrame({"barcode": bcs, "SEACell": [f"SEACell-{i}" for i in rng.integers(0, 12, len(bcs))]})
    sums, cov = agg.aggregate(X, bcs, cm)
    atac = md.read_h5mu(synth_file).mod["atac"]
    dense = pd.DataFrame(atac[bcs].layers["counts"].toarray(), index=bcs)
    direct = dense.groupby(cm.set_index("barcode").loc[bcs, "SEACell"].values).sum().loc[list(cov.index)]
    assert np.array_equal(sums.toarray(), direct.values)
    assert (cov["n_atac_cells"] == cov["n_rna_cells"]).all() and (cov["atac_fraction"] == 1).all()   # every cell has ATAC
    cov = agg.apply_minimums(cov, 3, None)
    a = agg.build_anndata(sums, cov, peaks, "KerS2", "per-cell peak counts of the input .h5mu")
    assert a.uns["cleo_atac"]["count_unit"].startswith("per-cell peak counts") and a.n_vars == atac.n_vars


def test_split_refuses_a_changed_peak_table_E321(tmp_path, synth_file, capsys):
    import sys as _sys
    so, se = _sys.stdout, _sys.stderr
    try:
        chk = run_step("check", tmp_path, synth_file)
        pt = pd.read_csv(chk["peaks_tsv"], sep="\t")
        pt.iloc[[0, 1]] = pt.iloc[[1, 0]].values             # two rows swapped
        bad = str(tmp_path / "peaks_swapped.tsv")
        pt.to_csv(bad, sep="\t", index=False)
        with pytest.raises(SystemExit):
            run_step("split", tmp_path, synth_file, "KerS1", bad)
    finally:
        _sys.stdout, _sys.stderr = so, se
    assert "[CLEO-E321]" in open(tmp_path / "split_KerS1.log").read()


def _check_fails(tmp_path, h5mu, code, params=None):
    import sys as _sys
    so, se = _sys.stdout, _sys.stderr
    try:
        with pytest.raises(SystemExit):
            run_step("check", tmp_path, h5mu, params=params)
    finally:
        _sys.stdout, _sys.stderr = so, se
    log = open(tmp_path / "check.log").read()
    assert f"[CLEO-{code}]" in log, log
    return log


def test_whole_file_errors(tmp_path, synth_mdata):
    _check_fails(tmp_path, str(tmp_path / "nope.h5mu"), "E114")
    junk = tmp_path / "junk.h5mu"
    junk.write_text("not hdf5")
    _check_fails(tmp_path, str(junk), "E114")
    only_rna = md.MuData({"rna": synth_mdata.mod["rna"].copy()})
    only_rna.write(str(tmp_path / "rna_only.h5mu"))
    _check_fails(tmp_path, str(tmp_path / "rna_only.h5mu"), "E110")
    m = synth_mdata.copy()
    a = m.mod["atac"]
    a.var_names = pd.Index([n.replace("-", ":", 1) if i % 2 else "bad" + n for i, n in enumerate(a.var_names)])
    m.write(str(tmp_path / "badpeaks.h5mu"))
    _check_fails(tmp_path, str(tmp_path / "badpeaks.h5mu"), "E118")
    m = synth_mdata.copy()
    m.mod["rna"].layers["counts"] = m.mod["rna"].layers["counts"] * 0.5
    m.write(str(tmp_path / "halfcounts.h5mu"))
    _check_fails(tmp_path, str(tmp_path / "halfcounts.h5mu"), "E112")


def test_layer_and_sample_errors_through_main(tmp_path, synth_file):
    _check_fails(tmp_path, synth_file, "E111", params={"atac_layer": "raw"})
    _check_fails(tmp_path, synth_file, "E116", params={"sample_column": "donor"})
    _check_fails(tmp_path, synth_file, "E117", params={"sample_map": {"S1": "KerS1"}})
    _check_fails(tmp_path, synth_file, "E117", params={"samples": ["KerS1", "KerS2", "KerS3"]})


def test_gene_qc_is_the_raw_route_code_order_and_missing_list_E206(tmp_path, synth_file, capsys):
    """Removal BEFORE CP10k (raw route RNA QC part 2): X sums to 1e4 over the KEPT genes per cell; a missing list -> E206."""
    import qc_rna_genes
    import sys as _sys
    m = md.read_h5mu(synth_file)
    rna = m.mod["rna"]
    vals = pd.Series(m.obs["batch"].astype(str).reindex(rna.obs_names).values, index=rna.obs_names)
    cells = list(rna.obs_names[:20])
    X = h5q.counts_csr(rna, "counts", "rna")
    so, se = _sys.stdout, _sys.stderr
    a, met = h5q.rna_cells(rna, X, cells, "KerS1", vals, qc_rna_genes.read_gene_list(RIBO_FILE), "MT-")
    _sys.stdout, _sys.stderr = so, se
    assert met["n_mito_genes_removed"] == 3 and met["n_ribo_genes_removed"] == 4
    assert np.allclose(np.expm1(a.X.toarray()).sum(axis=1), 1e4, rtol=1e-4)
    assert not any(g.startswith("MT-") for g in a.var_names) and "mt" not in a.var.columns
    expect_code(capsys, "E206", qc_rna_genes.read_gene_list, str(tmp_path / "no_such_list.txt"))


def test_dense_int_layers_and_plain_cell_names(tmp_path):
    """counts stored as DENSE int32 in both modalities and cell names without the batch prefix give the same outputs
    as the sparse float object (cells assigned by the sample column only)."""
    import sys as _sys
    ref = mk.make(n_per=60, n_genes=300, n_peaks=400, seed=11, plain_names=True)
    alt = mk.make(n_per=60, n_genes=300, n_peaks=400, seed=11, plain_names=True, dense_int=True)
    assert isinstance(alt.mod["atac"].layers["counts"], np.ndarray) and alt.mod["atac"].layers["counts"].dtype == np.int32
    assert not any(c.startswith(("S1_", "S2_")) for c in alt.obs_names)
    outs = {}
    for tag, m in (("ref", ref), ("alt", alt)):
        d = tmp_path / tag
        d.mkdir()
        f = str(d / "o.h5mu")
        m.write(f)
        so, se = _sys.stdout, _sys.stderr
        try:
            chk = run_step("check", d, f)
            outs[tag] = run_step("split", d, f, "KerS2", chk["peaks_tsv"])
        finally:
            _sys.stdout, _sys.stderr = so, se
    a, b = ad.read_h5ad(outs["ref"]["rna"]), ad.read_h5ad(outs["alt"]["rna"])
    assert list(a.obs_names) == list(b.obs_names) and list(a.var_names) == list(b.var_names)
    assert np.array_equal(a.layers["counts"].toarray(), b.layers["counts"].toarray())
    assert np.allclose(a.X.toarray(), b.X.toarray())
    cells = list(ref.obs_names[ref.obs["batch"].astype(str) == "S2"])
    assert sorted(a.obs_names) == sorted(cells)
    with gzip.open(outs["ref"]["mtx"]) as f1, gzip.open(outs["alt"]["mtx"]) as f2:
        assert (scipy.io.mmread(f1) != scipy.io.mmread(f2)).nnz == 0
