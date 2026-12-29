"""Tests for the pure logic of combine_doublet_calls.py and aggregate_atac.py (no ArchR needed).

Run (from the repo root):  <python with pandas, scipy, anndata, scanpy, pytest> -m pytest tests/atac -q
The reproduction test calls Rscript tests/atac/old_pooling_verbatim.R (the old R loop, copied verbatim).
"""
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
import scipy.io
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.join(HERE, "..", "..", "workflow", "scripts")
sys.path.insert(0, os.path.join(SCRIPTS, "02_metacells"))
sys.path.insert(0, os.path.join(SCRIPTS, "01_preprocessing"))
sys.path.insert(0, os.path.join(SCRIPTS, "common"))  # cleo_errors.py reads the real error_registry.yaml next to it

import aggregate_atac as agg  # noqa: E402
import combine_doublet_calls as cdc  # noqa: E402


# ── combine_doublet_calls ──────────────────────────────────────────────────────────────────────────────────────
def _tables():
    valid = ["A-1", "B-1", "C-1", "D-1", "E-1"]
    solo = pd.DataFrame({"barcode": valid, "solo_prob_doublet": [.9, .1, .2, .1, .7],
                         "solo_prob_singlet": [.1, .9, .8, .9, .3],
                         "solo_call": ["doublet", "singlet", "singlet", "singlet", "doublet"]})
    atac = pd.DataFrame({"barcode": valid, "in_fragments": [True, True, True, False, True],
                         "atac_qc_pass": [True, True, True, False, False],
                         "archr_doublet": [True, True, False, False, False]})
    return valid, solo, atac


# A = doublet by both, B = ArchR-only doublet, C = clean with ATAC, D = good RNA cell without ATAC, E = SOLO-only doublet
def test_atac_side_is_the_same_for_every_rna_cells_setting():
    valid, solo, atac = _tables()
    for setting in cdc.RNA_CELLS:
        out = cdc.combine(valid, solo, atac, setting).set_index("barcode")
        assert out["doublet_any"].tolist() == [True, True, False, False, True]
        assert out["keep_atac"].tolist() == [False, False, True, False, False]      # either caller removes the ATAC


def test_rna_cells_all_is_the_old_behaviour():
    valid, solo, atac = _tables()
    out = cdc.combine(valid, solo, atac, "all").set_index("barcode")
    assert out["keep_rna"].tolist() == [False, True, True, True, False]             # B (ArchR-only) and D kept for RNA


def test_rna_cells_drop_atac_doublets():
    valid, solo, atac = _tables()
    out = cdc.combine(valid, solo, atac, "drop_atac_doublets").set_index("barcode")
    assert out["keep_rna"].tolist() == [False, False, True, True, False]            # B leaves RNA too; D (no ATAC) stays


def test_rna_cells_paired_only():
    valid, solo, atac = _tables()
    out = cdc.combine(valid, solo, atac, "paired_only").set_index("barcode")
    assert out["keep_rna"].tolist() == out["keep_atac"].tolist() == [False, False, True, False, False]


def test_rna_cells_unknown_value_fails():
    valid, solo, atac = _tables()
    with pytest.raises(SystemExit):
        cdc.combine(valid, solo, atac, "paired")


def test_overlap_table_counts():
    valid, solo, atac = _tables()
    t = cdc.overlap_table(cdc.combine(valid, solo, atac, "all"))
    assert t.loc["doublet", "ArchR doublet"] == 1 and t.loc["singlet", "ArchR doublet"] == 1
    assert t.loc["singlet", "ArchR not doublet"] == 1


@pytest.mark.parametrize("break_it", ["missing", "extra", "dup", "label", "archr_on_failed"])
def test_combine_fails_hard(break_it):
    valid, solo, atac = _tables()
    if break_it == "missing":
        solo = solo.iloc[1:]
    elif break_it == "extra":
        atac = pd.concat([atac, atac.iloc[[0]].assign(barcode="Z-1")])
    elif break_it == "dup":
        solo = pd.concat([solo, solo.iloc[[0]]])
    elif break_it == "label":
        solo.loc[0, "solo_call"] = "Doublet"
    elif break_it == "archr_on_failed":
        atac.loc[3, "archr_doublet"] = True
    with pytest.raises(SystemExit):
        cdc.combine(valid, solo, atac, "all")


# ── aggregate_atac ─────────────────────────────────────────────────────────────────────────────────────────────
def _toy(seed=42):
    rng = np.random.default_rng(seed)
    cell_map = pd.DataFrame({"barcode": [f"c{i}-1" for i in range(23)],
                             "SEACell": ["SEACell-2"] * 5 + ["SEACell-0"] * 6 + ["SEACell-1"] * 7 + ["SEACell-3"] * 5})
    # ATAC for some members only: SEACell-3 gets none, SEACell-1 one cell, others partial
    atac = ["c0-1", "c1-1", "c2-1", "c5-1", "c6-1", "c7-1", "c8-1", "c9-1", "c10-1", "c11-1"]
    rng.shuffle(atac)
    counts = sp.csr_matrix(rng.integers(0, 5, size=(len(atac), 40)) * (rng.random((len(atac), 40)) < 0.3))
    return counts, list(atac), cell_map


def test_sums_coverage_and_order():
    counts, bcs, cell_map = _toy()
    sums, cov = agg.aggregate(counts, bcs, cell_map)
    assert list(cov.index) == ["SEACell-2", "SEACell-0", "SEACell-1", "SEACell-3"]  # first appearance, as RNA side
    assert cov["n_rna_cells"].tolist() == [5, 6, 7, 5]
    assert cov["n_atac_cells"].tolist() == [3, 6, 1, 0]
    dense = counts.toarray()
    for i, mcell in enumerate(cov.index):
        members = [k for k, b in enumerate(bcs) if b in set(cell_map.loc[cell_map.SEACell == mcell, "barcode"])]
        assert np.array_equal(sums[i].toarray().ravel(), dense[members].sum(axis=0))
    assert sums.sum() == counts.sum()
    assert np.all(sums[3].toarray() == 0)                                            # starts at 0, not NA


def test_minimums_report_only_by_default_and_zero_dropped():
    counts, bcs, cell_map = _toy()
    _, cov = agg.aggregate(counts, bcs, cell_map)
    c = agg.apply_minimums(cov, None, None)
    assert c["kept"].tolist() == [True, True, True, False]
    assert c.loc["SEACell-3", "drop_reason"] == "no ATAC cells"
    c = agg.apply_minimums(cov, 2, None)
    assert c["kept"].tolist() == [True, True, False, False]
    c = agg.apply_minimums(cov, None, 0.7)
    assert c["kept"].tolist() == [False, True, False, False]


def test_zero_count_metacell_dropped_as_old_code():
    """ATAC members but 0 summed counts -> dropped, reason '0 counts' (old multiome_metasobj.R:103-125)."""
    counts, bcs, cell_map = _toy()
    i = bcs.index("c0-1")                                                           # SEACell-2 members with ATAC: c0, c1, c2
    counts = counts.tolil()
    for b in ("c0-1", "c1-1", "c2-1"):
        counts[bcs.index(b), :] = 0
    counts = counts.tocsr()
    _, cov = agg.aggregate(counts, bcs, cell_map)
    c = agg.apply_minimums(cov, None, None)
    assert i >= 0 and c.loc["SEACell-2", "n_atac_cells"] == 3 and c.loc["SEACell-2", "atac_total_counts"] == 0
    assert c.loc["SEACell-2", "kept"] == False and c.loc["SEACell-2", "drop_reason"] == "0 counts"  # noqa: E712
    assert c.loc["SEACell-3", "drop_reason"] == "no ATAC cells" and c["kept"].tolist() == [False, True, True, False]


def test_atac_cell_outside_metacells_fails():
    counts, bcs, cell_map = _toy()
    bcs = bcs[:-1] + ["stranger-1"]
    with pytest.raises(SystemExit):
        agg.aggregate(counts, bcs, cell_map)


def test_build_anndata_log1p_cp10k_and_counts_layer():
    counts, bcs, cell_map = _toy()
    sums, cov = agg.aggregate(counts, bcs, cell_map)
    cov = agg.apply_minimums(cov, None, None)
    peaks = pd.DataFrame({"name": [f"chr1_{100 + 600 * i}_{600 + 600 * i}" for i in range(40)],
                          "chr": "chr1", "start0": [99 + 600 * i for i in range(40)], "end": [600 + 600 * i for i in range(40)]})
    a = agg.build_anndata(sums, cov, peaks, "S1")
    assert a.n_obs == 3 and a.n_vars == 40
    raw = a.layers["counts"].toarray()
    expect = np.log1p(raw / raw.sum(axis=1, keepdims=True) * 1e4)
    assert np.allclose(a.X.toarray(), expect, atol=1e-5)
    assert np.array_equal(raw, sums[:3].toarray())


def test_same_numbers_as_old_R_loop(tmp_path):
    """Reproduction test: old MetacellingATACmatrices.R loop (verbatim) vs the new sparse sum."""
    counts, bcs, cell_map = _toy(7)
    scipy.io.mmwrite(str(tmp_path / "counts.mtx"), sp.csr_matrix(counts.T))       # peaks x cells, as the old matrix
    open(tmp_path / "atac_cells.txt", "w").write("\n".join(bcs) + "\n")
    cell_map.rename(columns={"barcode": "Cell"}).to_csv(tmp_path / "cells.tsv", sep="\t", index=False)
    subprocess.run(["Rscript", os.path.join(HERE, "old_pooling_verbatim.R"), str(tmp_path / "counts.mtx"),
                    str(tmp_path / "cells.tsv"), str(tmp_path)], check=True)
    old = pd.read_csv(tmp_path / "old_resMat.tsv", sep="\t", index_col=0)
    old_alloc = pd.read_csv(tmp_path / "old_allocations.tsv", sep="\t").set_index("SEACell")
    sums, cov = agg.aggregate(counts, bcs, cell_map)
    # Old: metacells with 0 ATAC cells are not columns at all (never NA; see old_pooling_verbatim.R comment).
    has_atac = cov.index[cov["n_atac_cells"] > 0]
    assert sorted(old.columns) == sorted(has_atac)
    assert old_alloc.loc[has_atac, "n_ATAC_barcodes"].tolist() == cov.loc[has_atac, "n_atac_cells"].tolist()
    assert not old.isna().any().any()
    new = pd.DataFrame(sums.toarray().T, columns=cov.index)
    for m in has_atac:
        assert np.array_equal(old[m].values, new[m].values), m                      # identical sums
    dropped = agg.apply_minimums(cov, None, None)
    assert set(dropped.index[~dropped["kept"]]) == set(cov.index) - set(old.columns)  # new drops exactly the old-missing ones
