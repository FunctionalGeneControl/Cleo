"""Run summary: one test per log parser on synthetic logs in the CURRENT format (synthetic_logs.py), plus the
same parsers on the REAL T2D / monocyte logs copied to the laptop (cross-log consistency checks; skipped where those
folders do not exist). Real numbers are never written into this file.

Run:  python -m pytest tests/run_summary -q
      CLEO_REAL_LOGS_DIR=<folder with atac_results/ features_results/> to point the real-log tests elsewhere.
"""
import glob
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "workflow", "scripts", "10_reports"))
sys.path.insert(0, HERE)
import run_summary_lib as L  # noqa: E402
import synthetic_logs as S  # noqa: E402

REAL = os.environ.get("CLEO_REAL_LOGS_DIR", "")   # optional folder of real run logs; tests skipped when unset


def log_of(tmp_path, text, name="x.log"):
    p = tmp_path / name
    p.write_text(text)
    return L.read_log(str(p))


# ── generic reader ───────────────────────────────────────────────────────────────────────────────────────────────────
def test_status_finished_failed_incomplete_missing(tmp_path):
    assert log_of(tmp_path, S.convert("S1", 10)).status == "finished"
    failed = "======== CLEO | rule x | {} ========\n\n[CLEO-E302] SEACells did not converge.\n  Detail : S1: no convergence\n"
    lg = log_of(tmp_path, failed)
    assert lg.status == "failed" and lg.errors == [("E302", "SEACells did not converge.", "S1: no convergence")]
    assert log_of(tmp_path, "Traceback (most recent call last):\n  x\n").status == "failed"
    assert log_of(tmp_path, "======== CLEO | rule x | {} ========\nCOUNT  cells in: 5\n").status == "incomplete"
    assert L.read_log(str(tmp_path / "nope.log")) is None


def test_params_python_r_and_cellbender_forms(tmp_path):
    lg = log_of(tmp_path, S.cellbender("S1", 5000, 4800))
    assert lg.params["expected_cells"] == "4800" and lg.params["fpr"] == "0.01" and lg.params["exclude_feature_types"] == "Peaks"
    lg = log_of(tmp_path, S.call_peaks(["A", "B"], {"A": (2, 1), "B": (2, 1)}, {"A": .1, "B": .2}))
    assert lg.params["samples"] == "A, B"


def test_count_skips_sample_prefix_and_does_not_confuse_keys(tmp_path):
    lg = log_of(tmp_path, S.rank("S1", "peaks", 80, 1000, 500, 40))
    assert lg.count("metacells x peaks in the object (= the feature universe)", sample="S1") == "80 x 1000"
    assert lg.count("peaks in this sample's own top list", sample="S1") is None   # key must end at ': '


def test_value_helpers():
    assert L.to_num("7,241,352") == 7241352 and L.to_num("0.403") == 0.403 and L.to_num("NA") is None
    assert L.before_after("6720 -> 3569") == (6720, 3569) and L.before_after("x") == (None, None)
    assert L.pair("419 x 271682, 3944332 non-zero", "x") == (419, 271682)
    assert L.per_sample_list("A 1 / 2 | B 3 / 4") == {"A": [1, 2], "B": [3, 4]}
    assert L.parse_quantiles("{0.0: 1.0, 0.5: 4.0}") == {0.0: 1.0, 0.5: 4.0}


def test_unreadable_and_odd_logs_never_raise(tmp_path):
    p = tmp_path / "bin.log"
    p.write_bytes(b"\xff\xfe\x00garbage COUNT  cells in: \x00\n")
    lg = L.read_log(str(p))
    for parser in (L.parse_cellbender, L.parse_qc1, L.parse_solo, L.parse_assign, L.parse_aggregate_atac,
                   L.parse_build_multiome, L.parse_call_peaks, L.parse_combine_genes, L.parse_combine_peaks):
        res = L.safe(parser, lg)
        assert isinstance(res, dict)   # all fields None, or _error: never an exception
    boom = lambda log: 1 / 0  # noqa: E731
    assert "_error" in L.safe(boom, lg)


# ── one test per parser (synthetic, current format) ──────────────────────────────────────────────────────────────────
def test_cellbender(tmp_path):
    r = L.parse_cellbender(log_of(tmp_path, S.cellbender("S1", 5000, 4000)))
    assert (r["found_cells"], r["expected_cells"], r["found_to_expected"], r["fraction_counts_removed"]) == (5000, 4000, 1.25, 0.004)


def test_convert_qc1(tmp_path):
    assert L.parse_convert(log_of(tmp_path, S.convert("S1", 77)))["raw_cells"] == 77
    r = L.parse_qc1(log_of(tmp_path, S.qc1("S1", 100, 90)))
    assert (r["qc1_in"], r["qc1_cells"], r["mito_mode"]) == (100, 90, "manual")


def test_solo(tmp_path):
    r = L.parse_solo(log_of(tmp_path, S.solo("S1", 1000, 250, attempt=2)))
    assert (r["solo_in"], r["solo_doublets"], r["solo_doublet_pct"], r["singlets"], r["solo_attempt"]) == (1000, 250, 25.0, 750, 2)


def test_arrow_scored_and_refused(tmp_path):
    r = L.parse_arrow(log_of(tmp_path, S.arrow("S1", 1000, 990, 900, 8)))
    assert (r["valid_barcodes"], r["in_fragments"], r["atac_qc_pass"], r["archr_doublets"], r["archr_refused"]) == (1000, 990, 900, 8, False)
    assert r["median_tss"] == 9.5 and r["median_frags"] == 7146
    r = L.parse_arrow(log_of(tmp_path, S.arrow("S2", 1000, 990, 900, 0, refused_r=0.853)))
    assert r["archr_refused"] and r["archr_r"] == 0.853 and r["archr_doublets"] is None


def test_refusal_from_table(tmp_path):
    p = tmp_path / "t.tsv"
    p.write_text("barcode\tatac_qc_pass\tDoubletScore\nA\tTRUE\t-1\nB\tTRUE\t-1\nC\tFALSE\tNA\n")
    assert L.archr_refused_from_table(str(p)) is True
    p.write_text("barcode\tatac_qc_pass\tDoubletScore\nA\tTRUE\t0.5\nB\tTRUE\t-1\n")
    assert L.archr_refused_from_table(str(p)) is False
    p.write_text("barcode\tatac_qc_pass\tDoubletScore\tarchr_doublets_scored\nA\tTRUE\tNA\tFALSE\n")
    assert L.archr_refused_from_table(str(p)) is True
    assert L.archr_refused_from_table(str(tmp_path / "none.tsv")) is None


def test_combine_doublets(tmp_path):
    r = L.parse_combine_doublets(log_of(tmp_path, S.combine_doublets("S1", 100, 60)))
    assert (r["keep_atac"], r["doublets_either"], r["rna_cells_setting"]) == (60, 10, "all")


def test_assign(tmp_path):
    r = L.parse_assign(log_of(tmp_path, S.assign("S1", 569, 100, 5, mn=1, mx=13)))
    assert (r["mc_cells_in"], r["mc_requested"], r["mc_nonempty"], r["seacells_iterations"], r["seacells_converged_at"],
            r["seacells_extra_steps"], r["rna_per_mc_min"], r["rna_per_mc_median"], r["rna_per_mc_max"]) == \
           (569, 100, 100, 31, 31, 5, 1, 5, 13)


def test_aggregate_atac_and_multiome(tmp_path):
    r = L.parse_aggregate_atac(log_of(tmp_path, S.agg_atac("S1", 100, 4, 500, 400)))
    assert (r["mc_atac_in"], r["mc_kept_atac"], r["mc_dropped_atac"], r["atac_per_mc_min"], r["atac_per_mc_median"]) == (100, 96, 4, 1.0, 6.0)
    assert r["drop_reasons"] == {"n_atac_cells < 3": 4} and r["min_atac_cells"] == "3"
    m = L.parse_build_multiome(log_of(tmp_path, S.multiome("S1", 100, 4)))
    assert (m["mc_final"], m["final_drop_reasons"], m["mc_genes"], m["mc_peaks"]) == (96, {"n_atac_cells < 3": 4}, 20000, 1000)


def test_count_peaks(tmp_path):
    t = S.r_head("mc_count_peaks", "S1") + "COUNT  cells x peaks: 419 x 271682, 3944332 non-zero, total 7,241,352\n" + S.DONE
    assert L.parse_count_peaks(log_of(tmp_path, t))["atac_cells_counted"] == 419


def test_rank_and_subset(tmp_path):
    r = L.parse_rank(log_of(tmp_path, S.rank("S1", "genes", 70, 27849, 12437, 1000)), sample="S1", what="genes")
    assert (r["genes_universe"], r["genes_metacells"], r["genes_detected"], r["genes_own_top"]) == (27849, 70, 12437, 1000)
    t = (S.py_head("feat_subset_metacells", "S1") + "COUNT  S1: genes: 27849 -> 1000\nCOUNT  S1: peaks: 271682 -> 3109\n"
         "COUNT  S1: metacells (unchanged): 70\n" + S.DONE)
    assert L.parse_subset(log_of(tmp_path, t), sample="S1") == {"final_genes": 1000, "final_peaks": 3109, "final_metacells": 70}


def test_call_peaks_and_frip_names(tmp_path):
    lg = log_of(tmp_path, S.call_peaks(["S2", "S1"], {"S1": (10, 8), "S2": (5, 3)}, {"S1": 0.4, "S2": 0.15}))
    r = L.parse_call_peaks(lg)
    assert r["usable_atac"] == {"S2": (5, 3), "S1": (10, 8)} and r["n_peaks"] == 1000
    assert (r["blacklist_overlap"], r["peaks_before_blacklist"], r["blacklist_regions"]) == (2, 1002, 1362)
    assert (r["width_min"], r["width_max"], r["width_expected"]) == (501, 501, "501")
    assert L.frip_from_log(r["frip_unnamed"], r["samples_param"]) == {"S1": 0.4, "S2": 0.15}   # sorted order, not param order
    # an order that differs between C and case-insensitive collation: names are NOT attached
    assert L.frip_from_log([0.1, 0.2], ["b_x", "A_y"]) == {"A_y": 0.1, "b_x": 0.2}
    assert L.frip_from_log([0.1, 0.2], ["a_x", "B_y"]) is None
    assert L.frip_from_log([0.1], ["a", "b"]) is None


def test_frip_from_table(tmp_path):
    p = tmp_path / "atac_cells_final_qc.tsv"
    p.write_text("cell\tSample\tFRIP\nc1\tA\t0.2\nc2\tA\t0.4\nc3\tB\t0.5\nc4\tB\tNA\n")
    assert L.frip_from_table(str(p)) == {"A": pytest.approx(0.3), "B": 0.5}


BINARY = b"\x00\xff\xfe\x80\x81 not text\tFRIP\n\x9c\x00"   # not UTF-8, with NUL bytes (a corrupt or truncated copy)


@pytest.mark.parametrize("reader,name", [(L.archr_refused_from_table, "S1.atac_qc_cells.tsv"),
                                         (L.frip_from_table, "atac_cells_final_qc.tsv"),
                                         (L.frip_from_table, "atac_cells_final_qc.tsv.gz"),
                                         (L.metrics_from_csv, "S1.ambient_removed_metrics.csv")])
def test_binary_tables_never_raise(tmp_path, reader, name):
    """a binary / non-UTF-8 table gives an Unreadable (falsy, with a note), never an error."""
    p = tmp_path / name
    p.write_bytes(BINARY)
    res = reader(str(p))
    assert isinstance(res, L.Unreadable) and not res
    assert str(p) in res.note and res.note.endswith("shown as not available")
    assert reader(str(tmp_path / "missing.tsv")) is None                       # missing stays None (not run yet)


def test_metrics_from_csv(tmp_path):
    p = tmp_path / "S1.ambient_removed_metrics.csv"
    p.write_text("found_cells,7918\nexpected_cells,5696\nratio_of_found_cells_to_expected_cells,1.390\n")
    assert L.metrics_from_csv(str(p)) == {"found_cells": 7918, "expected_cells": 5696,
                                          "ratio_of_found_cells_to_expected_cells": pytest.approx(1.39)}


def test_combine_genes_and_peaks(tmp_path):
    g = L.parse_combine_genes(log_of(tmp_path, S.combine_genes(["S1", "S2"], {"S1": 40, "S2": 41})))
    assert g["detected_every_any"] == (8000, 12000) and (g["n_variable"], g["n_written"]) == (100, 101)
    assert g["forced"] == [{"gene": "INS", "combined": 0.05, "already": False}] and g["forced_added"] == "INS"
    assert g["own_top"]["S2"] == (100, 41, 101) and g["spearman"]["pairs"] == 1 and g["in_every_own_top"] == 5
    assert g["identity_added"] is None                                          # logs from before the identity-TF rule
    # identity TFs: the new "written" label, the identity lines are not read as forced genes
    txt = S.combine_genes(["S1", "S2"], {"S1": 40, "S2": 41}).replace(
        "COUNT  variable genes written (incl. force_include): 101\n",
        "REPORT identity TF PDX1: worst-sample mean-expression rank 50 of 9000 (0.0056, S1) | lowest variability percentile 0.140 (S2) | added\n"
        "COUNT  identity TFs added (not already selected): PDX1\nCOUNT  variable genes written (incl. force_include and identity TFs): 102\n")
    g = L.parse_combine_genes(log_of(tmp_path, txt))
    assert g["n_written"] == 102 and g["identity_added"] == "PDX1" and [x["gene"] for x in g["forced"]] == ["INS"]
    p = L.parse_combine_peaks(log_of(tmp_path, S.combine_peaks(["S1", "S2"], {"S1": 900, "S2": 100}, {"S1": 3, "S2": 4})))
    assert p["per_sample"] == {"S1": [900], "S2": [100]} and (p["n_before_els"], p["n_after_els"]) == (10, 8)
    assert p["makeup"] == {"kept": 8, "dELS": 5, "pELS": 4, "pELS_no_dELS": 3, "PLS": 1} and p["els_all"] == (600, 990)
    assert p["own_top"]["S2"] == (50, 4, 10) and p["top_percent"] == "10"


def test_qc2_embed_select(tmp_path):
    """No real logs of these three on the laptop: lines as printed by qc_rna_genes.py:148-165, embed_rna.py:86-87,152,167
    and select_celltypes.py:143-153."""
    t = (S.py_head("prep_rna_qc2_genes", "S1", [("seed", 42), ("rna_cells", "paired_only")])
         + "COUNT  cells x genes in (SOLO singlets): 3569 x 27948\n"
         "COUNT  cells, metacells.rna_cells = paired_only (rna_metacell_barcodes.txt): 3569 -> 1597\n"
         "COUNT  cells x genes out: 1597 x 27849\n" + S.DONE)
    r = L.parse_qc2(log_of(tmp_path, t))
    assert (r["qc2_in"], r["qc2_rna_cells_kept"], r["qc2_cells"]) == (3569, 1597, 1597)
    t = (S.py_head("prep_embed_rna", "S1", [("n_pcs", "auto")]) + "COUNT  cells x genes in (all cells): 3569 x 27849\n"
         "COUNT  highly variable genes: 2000\nCOUNT  PCs: computed -> elbow (raw) -> used (clamped): 50 -> 7 -> 10\n"
         "INFO   cells per leiden cluster: 0:900, 1:800, 2:700\n" + S.DONE)
    r = L.parse_embed(log_of(tmp_path, t))
    assert (r["embed_cells"], r["n_pcs_used"], r["n_clusters"]) == (3569, 10, 3)
    t = (S.py_head("prep_select_celltypes", "S1") + "INFO   clusters fingerprint abc matches the selection file\n"
         "INFO   clusters to keep: ['1', '3']\nCOUNT  cells, selected clusters: 3569 -> 569\n" + S.DONE)
    r = L.parse_select(log_of(tmp_path, t))
    assert (r["select_in"], r["selected_cells"], r["selected_clusters"]) == (3569, 569, "['1', '3']")


# ── the real laptop logs (T2D, monocytes): every log parses, and the logs agree with each other ──────────────────────
def real_dirs():
    out = []
    for run in ("T2D", "monocytes"):
        pre = os.path.join(REAL, "atac_results", run, "01_preprocessing", "sample")
        mc = os.path.join(REAL, "features_results", f"{run}_minatac3")
        if os.path.isdir(pre) and os.path.isdir(mc):
            out.append((run, pre, mc))
    return out


@pytest.mark.skipif(not real_dirs(), reason="real laptop logs not found (set CLEO_REAL_LOGS_DIR)")
@pytest.mark.parametrize("run,pre,mc", real_dirs() or [(None, None, None)])
def test_real_logs_parse_and_agree(run, pre, mc):
    cp = L.parse_call_peaks(L.read_log(os.path.join(mc, "02_metacells", "global", "mc_call_peaks.log")))
    cg = L.parse_combine_genes(L.read_log(os.path.join(mc, "03_features", "global", "feat_combine_genes.log")))
    pk = L.parse_combine_peaks(L.read_log(os.path.join(mc, "03_features", "global", "feat_combine_peaks.log")))
    samples = sorted(os.listdir(pre))
    assert samples and set(cp["usable_atac"]) == set(samples) == set(cg["own_top"]) == set(pk["per_sample"])
    assert cp["width_min"] == cp["width_max"] == int(cp["width_expected"]) and cp["n_peaks"] > 0
    assert len(cp["frip_unnamed"]) == len(samples) and L.frip_from_log(cp["frip_unnamed"], cp["samples_param"]) is not None
    assert pk["n_after_els"] <= pk["n_before_els"] and pk["makeup"]["kept"] == pk["n_after_els"]
    for s in samples:
        lg = lambda d, r: L.read_log(os.path.join(d, r + ".log"))  # noqa: E731
        p01 = os.path.join(pre, s)
        p02 = os.path.join(mc, "02_metacells", "sample", s)
        p03 = os.path.join(mc, "03_features", "sample", s)
        logs = [lg(p01, r) for r in ("prep_remove_ambient_rna", "prep_convert_rna_to_h5ad", "prep_rna_qc1_cells",
                                     "prep_remove_rna_doublets", "prep_build_atac_arrow", "prep_combine_doublet_calls")]
        logs += [lg(p02, r) for r in ("mc_assign_metacells", "mc_aggregate_atac", "mc_build_multiome", "mc_count_peaks")]
        logs += [lg(p03, r) for r in ("feat_rank_genes", "feat_rank_peaks", "feat_subset_metacells")]
        assert all(x is not None and x.status == "finished" for x in logs), s
        cb, cv, q1, so, ar, cd, asn, aa, bm, cnt, rg, rp, sub = logs
        cb, cv, q1 = L.parse_cellbender(cb), L.parse_convert(cv), L.parse_qc1(q1)
        so, ar, cd = L.parse_solo(so), L.parse_arrow(ar, sample=s), L.parse_combine_doublets(cd)
        asn, aa, bm = L.parse_assign(asn), L.parse_aggregate_atac(aa), L.parse_build_multiome(bm)
        rg, rp = L.parse_rank(rg, sample=s, what="genes"), L.parse_rank(rp, sample=s, what="peaks")
        sub = L.parse_subset(sub, sample=s)
        assert None not in (cb["found_cells"], cb["expected_cells"], q1["qc1_cells"], so["solo_doublets"], ar["atac_qc_pass"],
                            cd["keep_atac"], asn["rna_per_mc_median"], aa["atac_per_mc_median"], bm["mc_final"]), s
        assert cb["found_cells"] == cv["raw_cells"] == q1["qc1_in"]                     # CellBender -> h5ad -> QC part 1
        assert q1["qc1_cells"] == so["solo_in"] == ar["valid_barcodes"]                 # QC part 1 -> SOLO and ArchR
        assert so["singlets"] == so["solo_in"] - so["solo_doublets"]
        assert ar["atac_qc_pass"] <= ar["in_fragments"] <= ar["valid_barcodes"]
        assert asn["mc_cells_in"] <= so["singlets"] and asn["mc_cells_in"] == cp["usable_atac"][s][0] == aa["rna_members"]
        assert aa["atac_members"] == cp["usable_atac"][s][1] == L.parse_count_peaks(cnt)["atac_cells_counted"]
        assert aa["mc_kept_atac"] == bm["mc_final"] == rg["genes_metacells"] == rp["peaks_metacells"] == sub["final_metacells"]
        assert sum(aa["drop_reasons"].values()) == aa["mc_dropped_atac"] == sum(bm["final_drop_reasons"].values())
        assert asn["rna_per_mc_min"] <= asn["rna_per_mc_median"] <= asn["rna_per_mc_max"]
        assert rp["peaks_universe"] == cp["n_peaks"] and rp["peaks_detected"] == pk["per_sample"][s][0]
        assert [rg["genes_universe"], rg["genes_detected"]] == cg["per_sample"][s]
        assert cg["own_top"][s][2] == cg["n_variable"] and pk["own_top"][s][2] == pk["n_before_els"]
        assert sub["final_genes"] == cg["n_written"] and sub["final_peaks"] == pk["n_after_els"]


@pytest.mark.skipif(not real_dirs(), reason="real laptop logs not found")
def test_real_refusals_found_from_tables():
    """Older logs predate the refusal report; the tables show it (5 of 7 monocytes, 7 of 19 T2D, as recorded in
    build_atac_arrow.R:133)."""
    expect = {"monocytes": 5, "T2D": 7}
    for run, *_ in real_dirs():
        tabs = glob.glob(os.path.join(REAL, "atac_results", run, "*.atac_qc_cells.tsv"))
        assert sum(bool(L.archr_refused_from_table(t)) for t in tabs) == expect[run]
