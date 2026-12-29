"""Tests for the RNA QC part 1 mito filter, on SYNTHETIC data only.

    python tests/reproduction/module01_rna_qc/check_mito_cut.py <synthetic.h5>

Run it in the scanpy env (workflow/envs/scanpy.yaml). Make the input with .test/make_synthetic_rna_h5.py.
  1. MANUAL mode, exact boundary. scanpy stores mito % in float32 and computes it as total_mt / total * 100, so a
     count ratio of exactly 30 % gives 30.0000019 %: a real "exactly 30.0" cell cannot be made from counts. The
     synthetic file has 2 cells at EXACTLY 25.0 % (ratio 1/4, exact in float32). At manual_max_percent = 25 they must
     be removed ('<', the old operator). A mutated copy of the script with '<=' must FAIL this check.
  2. AUTO mode on the synthetic file: the cut is recomputed independently (python 'statistics' module, not numpy, on
     the cells entering the mito filter) and must equal the script's cut; the kept cells must be exactly those with
     mito % <= cut.
  3. AUTO mode, exact boundary (unit level): a cell exactly AT the cut is kept, the next float above it is removed.
     A mutated copy with '<' must FAIL this check.
  4. AUTO mode, MAD = 0 (or not a number) stops with CLEO-E211 (no silent fallback).
  5. MANUAL mode reports what auto WOULD give: mito_auto_cut = the independent median + 3 x MAD,
     mito_auto_cells_removed = the cells above it; in auto mode mito_auto_cut = the cut used. In manual mode MAD = 0
     does NOT stop the run (mito_auto_cut = NaN, mito_auto_valid = False).
"""
import os
import statistics
import sys
import types

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
QC_PATH = os.path.join(ROOT, "workflow", "scripts", "01_preprocessing", "qc_rna_cells.py")
sys.path.insert(0, os.path.join(ROOT, "workflow", "scripts", "01_preprocessing"))
sys.path.insert(0, HERE)
import convert_rna_to_h5ad as conv  # noqa: E402
import qc_rna_cells as qc  # noqa: E402
from compare_old_rna_qc_part1 import expect_fail  # noqa: E402

SCALE = 1.4826  # R mad() constant, written here again on purpose (not imported from the script)


def args(mode, max_mito=30, n_mads=3):
    return dict(min_genes=100, min_cells=3, max_genes=4000, mito_mode=mode, mito_n_mads=n_mads,
                mito_manual_max_percent=max_mito, mito_prefix="MT-", sample="test")


def mutant(old, new):
    """The QC script with one operator swapped, loaded as a module (same file path, so its imports still work)."""
    src = open(QC_PATH).read()
    assert src.count(old) == 1, f"mutation target not found exactly once: {old!r}"
    mod = types.ModuleType("qc_mutant")
    mod.__file__ = QC_PATH
    exec(compile(src.replace(old, new), QC_PATH, "exec"), mod.__dict__)
    return mod


def pct_entering(raw):
    """Mito % (scanpy's own float32 values) of the cells that enter the mito filter (n_genes >= 100 and < 4000)."""
    import scanpy as sc

    a = raw.copy()
    qc.flag_genes(a, "MT-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt", "ribo"], inplace=True, log1p=True)
    keep = (a.obs["n_genes_by_counts"] >= 100) & (a.obs["n_genes_by_counts"] < 4000)
    return a.obs.loc[keep, "pct_counts_mt"]


# ---- 1. manual mode, exact boundary ------------------------------------------------------------------------------
def check_manual_boundary(module, raw):
    pct = pct_entering(raw)
    exact = pct.index[pct.to_numpy() == np.float32(25.0)]
    assert len(exact) == 2, f"expected 2 cells at exactly 25.0 % mito, found {len(exact)}"
    out, m = module.filter_cells_and_genes(raw.copy(), **args("manual", max_mito=25))
    assert m["mito_operator"] == "<" and m["mito_cut"] == 25
    assert not set(exact) & set(out.obs_names), "cells at exactly 25.0 % were KEPT; manual mode must use '<'"
    return exact


def test_manual_boundary(raw):
    exact = check_manual_boundary(qc, raw)
    pct30 = pct_entering(raw)
    n30 = int(((pct30 > 29.99) & (pct30 < 30.01)).sum())
    print(f"PASS manual mode: the {len(exact)} cells at exactly 25.0 % mito are removed at manual_max_percent = 25 ('<'). "
          f"(The {n30} '30 %' cells are {float(pct30[(pct30 > 29.99) & (pct30 < 30.01)].iloc[0])!r} % in float32.)")
    bad = mutant("adata = adata[adata.obs.pct_counts_mt < mito_manual_max_percent, :]",
                 "adata = adata[adata.obs.pct_counts_mt <= mito_manual_max_percent, :]")
    try:
        check_manual_boundary(bad, raw)
    except AssertionError:
        print("PASS mutation: a copy of the script using '<=' in manual mode FAILS the check above")
        return
    raise AssertionError("the '<=' mutant passed the manual boundary check: the check is too weak")


# ---- 2. auto mode on the synthetic file --------------------------------------------------------------------------
def test_auto_synthetic(raw):
    pct = pct_entering(raw)
    vals = [float(v) for v in pct.to_numpy()]  # float32 -> float64, as the script
    med = statistics.median(vals)
    mad = SCALE * statistics.median([abs(v - med) for v in vals])
    expected_cut = med + 3 * mad
    out, m = qc.filter_cells_and_genes(raw.copy(), **args("auto"))
    assert m["mito_mode"] == "auto" and m["mito_operator"] == "<="
    assert m["mito_median"] == med and m["mito_mad_scaled"] == mad, (m["mito_median"], med, m["mito_mad_scaled"], mad)
    assert m["mito_cut"] == expected_cut, f"cut {m['mito_cut']!r} != independent {expected_cut!r}"
    expected_kept = [b for b, v in zip(pct.index, vals) if v <= expected_cut]
    assert list(out.obs_names) == expected_kept, "auto mode kept a different set of cells"
    assert m["cells_removed_mito"] == len(vals) - len(expected_kept)
    # report: both populations are in the metrics
    for pop in ("input", "entering"):
        for k in ("pct_cells_gt5", "pct_cells_gt10", "pct_cells_gt20", "pct_cells_5to30", "median", "mad_scaled",
                  "median_plus_3mad"):
            assert f"mito_{pop}_{k}" in m, f"missing metric mito_{pop}_{k}"
    print(f"PASS auto mode: median {med:.4f} %, scaled MAD {mad:.4f}, cut {expected_cut:.4f} % (independent = script); "
          f"{len(expected_kept)} of {len(vals)} entering cells kept, all with mito % <= cut")


# ---- 3. auto mode, exact boundary (unit) -------------------------------------------------------------------------
def boundary_values():
    """31 values; the two highest are placeholders replaced by 'cut' and the next float above it. They stay the two
    highest values and stay far from the median, so median and MAD do not depend on their exact value."""
    base = [1.0 + 0.25 * i for i in range(29)]  # 1.0 .. 8.0
    med = statistics.median(base + [100.0, 101.0])
    mad = SCALE * statistics.median([abs(v - med) for v in base + [100.0, 101.0]])
    cut = med + 3 * mad
    vals = np.array(base + [cut, np.nextafter(cut, np.inf)], dtype=np.float64)
    return vals, cut


def check_auto_boundary(module):
    vals, cut = boundary_values()
    med, mad, got_cut = module.mito_cut_auto(vals, 3, "unit")
    assert got_cut == cut, (got_cut, cut)
    keep = module.mito_keep_auto(vals, got_cut)
    assert keep[-2], "the cell exactly AT the cut was removed; auto mode must keep it (<=, as scater)"
    assert not keep[-1], "the cell just above the cut was kept"
    assert keep[:-2].all()


def test_auto_boundary():
    check_auto_boundary(qc)
    _, cut = boundary_values()
    print(f"PASS auto boundary: a cell at exactly the cut ({cut!r}) is kept, the next float above it is removed")
    bad = mutant("return np.asarray(pct_mt, dtype=np.float64) <= cut", "return np.asarray(pct_mt, dtype=np.float64) < cut")
    try:
        check_auto_boundary(bad)
    except AssertionError:
        print("PASS mutation: a copy of the script using '<' in auto mode FAILS the check above")
        return
    raise AssertionError("the '<' mutant passed the auto boundary check: the check is too weak")


# ---- 4. MAD = 0 -> CLEO-E211 -------------------------------------------------------------------------------------
def test_mad_zero(raw):
    expect_fail(lambda: qc.mito_cut_auto(np.array([5.0, 5.0, 5.0, 5.0, 7.0]), 3, "unit"), "E211",
                "auto mode, MAD = 0 (more than half the cells share one mito %)")
    expect_fail(lambda: qc.mito_cut_auto(np.array([1.0, np.nan, 3.0]), 3, "unit"), "E211",
                "auto mode, mito % not a number")
    no_mt = raw.copy()
    expect_fail(lambda: qc.filter_cells_and_genes(no_mt, **{**args("auto"), "mito_prefix": "NOSUCH-"}), "E211",
                "auto mode on a sample with no mito genes (all 0 %)")


# ---- 5. manual mode reports what auto would give ----------------------------------------------------------
def test_manual_reports_auto(raw):
    pct = pct_entering(raw)
    vals = [float(v) for v in pct.to_numpy()]
    med = statistics.median(vals)
    mad = SCALE * statistics.median([abs(v - med) for v in vals])
    expected_cut = med + 3 * mad
    n_above = sum(v > expected_cut for v in vals)
    out, m = qc.filter_cells_and_genes(raw.copy(), **args("manual", max_mito=20))
    assert m["mito_cut"] == 20 and m["mito_operator"] == "<"
    assert m["mito_median"] == med and m["mito_mad_scaled"] == mad
    assert m["mito_auto_valid"] is True and m["mito_auto_cut"] == expected_cut, (m["mito_auto_cut"], expected_cut)
    assert m["mito_auto_cells_removed"] == n_above
    assert m["cells_removed_mito"] == sum(not v < 20 for v in vals), "manual 20 must still be the cut applied"
    _, m_auto = qc.filter_cells_and_genes(raw.copy(), **args("auto"))
    assert m_auto["mito_auto_cut"] == m_auto["mito_cut"] and m_auto["mito_auto_cells_removed"] == m_auto["cells_removed_mito"]
    print(f"PASS manual mode report: cut used 20 % ({m['cells_removed_mito']} removed); auto would give "
          f"{expected_cut:.4f} % (independent = script) and remove {n_above}; in auto mode the two columns agree")
    # MAD = 0 in manual mode: report only, no E211
    _, m0 = qc.filter_cells_and_genes(raw.copy(), **{**args("manual", max_mito=20), "mito_prefix": "NOSUCH-"})
    assert m0["mito_mad_scaled"] == 0 and m0["mito_auto_valid"] is False
    assert np.isnan(m0["mito_auto_cut"]) and np.isnan(m0["mito_auto_cells_removed"])
    print("PASS manual mode, MAD = 0 (no mito genes): no E211; mito_auto_cut = NaN, mito_auto_valid = False")


def main():
    h5 = sys.argv[1]
    raw, _ = conv.convert(h5, "test")
    test_manual_boundary(raw)
    test_auto_synthetic(raw)
    test_auto_boundary()
    test_mad_zero(raw)
    test_manual_reports_auto(raw)
    print("ALL MITO CHECKS PASSED")


if __name__ == "__main__":
    main()
